//! Runs every dataset of one species end to end and writes one report per
//! dataset: samples, cross-validated learner results under both split
//! schemes, the catalog baseline and panel simulations, MIC regression, the
//! final interpretable models, and annotation for every feature they use.

use crate::annotate::{self, FeatureNote};
use crate::bits::{BitMatrix, Bits};
use crate::bvbrc::{self, Client, GenomeRecord};
use crate::catalog::{self, Catalog, FamilyHit};
use crate::confine::Writes;
use crate::curate::{Breakpoint, Call, Censor, DatasetSpec, Mic, Phenotype, Selection};
use crate::dna::KmerSpace;
use crate::fnv::Fnv;
use crate::layout::{Layout, remove_if_present};
use crate::learn::eval::{
    self, EvalConfig, FinalModels, FoldSplit, LassoFitAudit, LassoOnlyEvent, LassoProgress,
    LearnerResult, MicInput, MicResult, SplitResult,
};
use crate::learn::gbt::GbtParams;
use crate::learn::micplan;
use crate::learn::tie::TieRule;
use crate::learn::tree::ForestParams;
use crate::learn::{BinaryMetrics, NoCall, binary_metrics};
use crate::matrix::{Dataset, FeatureMatrix, MatrixSummary};
use crate::panels;
use crate::probes;
use crate::species::{self, Structure};
use anyhow::{Context, Result};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::time::Instant;

/// Schema 2 lets a learner row hold null scores (no call), null fold
/// balanced accuracy, and null metrics when it called no isolate. A schema-1
/// reader stops at its version check instead of reading them as numbers.
/// Revision 14 writes none of these nulls on a learner row (it scores null
/// fits) but keeps schema 2: its one new field, `called_metrics`, is
/// optional, and a schema-2 reader that ignores it reads every number right.
/// The same holds for `fold_models` and each sample's `rule_groups`, added
/// later without a new schema or revision: they record what the evaluation
/// already computed, and no existing field changes with them
/// (docs/report-rule-fields.md).
pub const REPORT_SCHEMA: u32 = 2;
/// Revision 8 added the lasso solver evidence; revision 9 changes only the
/// lasso's active-set solve (docs/lasso-stopping.md). Revision 10 adds the
/// species identity check (docs/species-check.md) and keeps k-mer-identical
/// duplicates whole in one outer fold (docs/duplicate-isolation.md).
/// Revision 11 keeps those groups whole in the random split's inner tuning
/// too (`eval::tuning_groups`), and revision 12 in the final models' tuning
/// (`eval::final_tuning`). Revision 13 reads each gene-panel target only for
/// its own drugs and organisms (`panels`, `panels-v2`): a report's `panels`
/// rows change and an out-of-scope panel moves to `unsupported_assays`.
/// Revision 14 scores a null fit's samples at its fold's training prevalence,
/// so every learner's `metrics` cover every sample; `called_metrics` keeps
/// revision 13's figure (`eval::pool_folds`, docs/equal-scoring.md).
pub const EVALUATION_REVISION: u32 = 14;

#[derive(Serialize)]
pub struct EvaluationAudit {
    pub revision: u32,
    pub valid: bool,
    /// Why the metrics are not valid; empty when they are.
    pub reasons: Vec<String>,
    /// What a valid audit covers.
    pub scope: String,
}

fn evaluation_audit(
    splits: &[SplitResult],
    final_lasso: Option<&LassoFitAudit>,
) -> EvaluationAudit {
    let mut reasons = Vec::new();
    for split in splits.iter().filter(|s| s.unavailable_reason.is_none()) {
        let lasso = split.learners.iter().find(|l| l.learner == "lasso");
        match lasso.and_then(|l| l.lasso_fits.as_deref()) {
            None => reasons.push(format!(
                "{} split has no per-fold lasso solver status",
                split.scheme
            )),
            Some(fits) if fits.len() != split.folds => reasons.push(format!(
                "{} split has {} lasso solver records for {} folds",
                split.scheme,
                fits.len(),
                split.folds
            )),
            Some(fits) => {
                for (fold, fit) in fits.iter().enumerate() {
                    if fit.has_unconverged() {
                        reasons.push(format!(
                            "{} split outer fold {fold} has an unconverged two-class lasso fit",
                            split.scheme
                        ));
                    }
                }
            }
        }
    }
    match final_lasso {
        None => reasons.push("final model has no lasso solver status".into()),
        Some(fit) if fit.has_unconverged() => {
            reasons.push("final model has an unconverged two-class lasso fit".into())
        }
        Some(_) => {}
    }
    EvaluationAudit {
        revision: EVALUATION_REVISION,
        valid: reasons.is_empty(),
        reasons,
        scope: "Internal cross-validation on public BV-BRC genomes scored against reported R/S labels. Feature selection and tuning use only each outer fold's training samples; inner tuning shares that outer-training feature set. MIC thresholds are fitted within training folds. This is not external or clinical validation.".into(),
    }
}

#[derive(Serialize)]
pub struct Counts {
    pub samples: usize,
    pub resistant: usize,
    pub susceptible: usize,
    /// Samples whose label was inferred from MIC: 0, since samples carry
    /// reported calls only.
    pub labels_from_mic: usize,
    /// Matrix genomes whose resistant or susceptible label for this drug was
    /// inferred from MIC, left out of training and testing. Out of
    /// `samples` + this, the matrix genomes with either label.
    pub labels_from_mic_excluded: usize,
    pub features: usize,
    pub patterns: usize,
    pub kmers: u64,
    /// k of the species matrix the features come from.
    pub k: usize,
    pub lineages: usize,
    pub min_support: u32,
    /// Fewest resistant and fewest susceptible samples the dataset needed.
    pub min_class: usize,
}

#[derive(Serialize)]
pub struct Sample {
    pub id: String,
    pub resistant: bool,
    pub from_mic: bool,
    pub mic: Option<Mic>,
    pub lineage: u32,
    pub country: Option<String>,
    pub year: Option<String>,
    pub host: Option<String>,
    pub mlst: Option<String>,
    /// Indices into `catalog_groups`.
    pub groups: Vec<u16>,
    pub catalog_resistant: Option<bool>,
    /// The groups of `groups`, in the same order, whose hit in this genome
    /// counts for the drug's rule (`catalog::counts_for`): the genome's own
    /// allele of the group has a class or subclass the rule names. Empty
    /// when none does. Absent when the drug has no rule, where
    /// `catalog_resistant` is null, and on reports written before the field.
    ///
    /// Under a rule with one requirement, `catalog_resistant` is true
    /// exactly when this list is not empty. A rule with two requirements
    /// (trimethoprim with a sulfonamide) needs a counting group for each,
    /// and the list does not say which requirement a group met, so a
    /// genome called susceptible can list groups.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rule_groups: Option<Vec<u16>>,
}

/// One catalog gene group among a dataset's samples. A genome has at most
/// one hit per group, its best-matching allele (`catalog::family_calls`),
/// and the alleles of one group can carry different classes and subclasses.
/// `class`, `subclass` and `counts_for_rule` describe one allele: that of
/// the first sample, in sample order, that has the group. `n_resistant` and
/// `n_susceptible` count every sample that has it, whatever its allele.
#[derive(Serialize)]
pub struct GroupRow {
    pub group: String,
    pub class: String,
    pub subclass: String,
    /// Whether that first sample's allele counts for the drug's rule
    /// (`catalog::counts_for`). It is not a statement about every genome
    /// with the group: where a group's alleles differ in class or subclass,
    /// some genomes' hits count and others do not, and this flag follows
    /// whichever sample came first. Each genome's own answer is
    /// `Sample::rule_groups`. The catalog's call and its metrics read each
    /// genome's own hits (`Sample::catalog_resistant`) and never this flag.
    pub counts_for_rule: bool,
    pub n_resistant: usize,
    pub n_susceptible: usize,
}

#[derive(Serialize)]
pub struct CatalogBaseline {
    pub version: String,
    pub rule: Vec<Vec<String>>,
    pub metrics: BinaryMetrics,
    pub groups: Vec<GroupRow>,
}

#[derive(Serialize)]
pub struct PanelResult {
    pub id: String,
    pub name: String,
    pub mirrors: String,
    pub targets: Vec<String>,
    pub metrics: BinaryMetrics,
    /// Target groups detected, with resistant / susceptible carrier counts.
    pub detected: Vec<(String, usize, usize)>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub no_call: Option<NoCall>,
}

#[derive(Debug, PartialEq, Eq, Serialize)]
pub struct UnsupportedAssay {
    pub id: String,
    pub name: String,
    pub mirrors: String,
    pub reason: String,
}

#[derive(Serialize)]
pub struct FeatureCard {
    #[serde(flatten)]
    pub note: FeatureNote,
    /// Presence over samples: base64 of little-endian u64 words.
    pub bits: String,
}

/// What each outer fold's model reads, for every split that ran: the record
/// that lets a reader count whether the folds chose the features the final
/// models did. It repeats no score and changes none.
#[derive(Serialize)]
pub struct FoldModels {
    /// One entry per split that ran, in `splits` order; a split with an
    /// `unavailable_reason` fitted no model and has no entry.
    pub splits: Vec<FoldSplit>,
    /// The presence pattern of every feature a fold's scm, cart or lasso
    /// names (`FoldSplit::pattern_features`), ascending by feature, whether
    /// or not it also has a card in `features`. The forest's and boosting's
    /// lists are the top of a ranking and their features get no pattern
    /// here, so those two compare by id alone.
    pub features: Vec<FoldFeature>,
}

#[derive(Serialize)]
pub struct FoldFeature {
    /// A row of the dataset matrix, as in `models` and `features`.
    pub feature: u32,
    /// Presence over samples, encoded as `FeatureCard::bits`.
    pub bits: String,
}

/// `splits` with the presence pattern, in `x`, of each feature their scm,
/// cart and lasso fold models name.
fn fold_models(splits: Vec<FoldSplit>, x: &BitMatrix) -> FoldModels {
    let named: BTreeSet<u32> = splits
        .iter()
        .flat_map(FoldSplit::pattern_features)
        .collect();
    FoldModels {
        features: named
            .into_iter()
            .map(|feature| FoldFeature {
                feature,
                bits: base64(x.row(feature as usize)),
            })
            .collect(),
        splits,
    }
}

#[derive(Serialize)]
pub struct DatasetReport {
    pub schema: u32,
    /// Missing on legacy reports, which have not passed this validity audit.
    pub evaluation: EvaluationAudit,
    /// From `input_fingerprint`; missing on reports written before it.
    pub input_fingerprint: String,
    /// The cross-validation and learner settings behind `splits`, `mic`, and
    /// `models`. Missing on reports written before it was recorded.
    pub eval_config: EvalConfig,
    pub id: String,
    pub species: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub drug_class: String,
    pub breakpoint: Option<Breakpoint>,
    /// How the species' genomes were chosen, from the curated dataset. Left
    /// out when curation recorded none, so such a report is unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub selection: Option<Selection>,
    pub counts: Counts,
    pub lineage_threshold: f32,
    pub catalog_groups: Vec<String>,
    pub samples: Vec<Sample>,
    /// The k-mer-identical duplicate groups (`kset_duplicates`) as sample
    /// indices. Each sits whole in one test fold of every entry in `splits`
    /// that ran; `mic` draws its own folds and may split one. Left out when
    /// there are none, so such a report is unchanged.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub kset_duplicates: Vec<Vec<usize>>,
    pub splits: Vec<SplitResult>,
    pub catalog: Option<CatalogBaseline>,
    pub panels: Vec<PanelResult>,
    pub unsupported_assays: Vec<UnsupportedAssay>,
    pub mic: Option<MicResult>,
    pub models: FinalModels,
    pub features: Vec<FeatureCard>,
    /// Missing on reports written before the fold models were kept: such a
    /// report records none, which is not a report whose folds fitted none.
    pub fold_models: FoldModels,
    pub seconds: f64,
}

pub fn base64(words: &[u64]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let bytes: Vec<u8> = words.iter().flat_map(|w| w.to_le_bytes()).collect();
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b = [
            chunk[0],
            *chunk.get(1).unwrap_or(&0),
            *chunk.get(2).unwrap_or(&0),
        ];
        let n = ((b[0] as u32) << 16) | ((b[1] as u32) << 8) | b[2] as u32;
        for (i, shift) in [18, 12, 6, 0].into_iter().enumerate() {
            if i <= chunk.len() {
                out.push(ALPHABET[((n >> shift) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

/// Feature ids the final models refer to, in a fixed order of importance.
pub(crate) fn model_features(m: &FinalModels) -> BTreeSet<u32> {
    let mut f = BTreeSet::new();
    for (rule, step) in m.scm.rules.iter().zip(&m.scm.steps) {
        f.insert(rule.feature);
        f.extend(step.equivalent.iter().take(5).map(|r| r.feature));
    }
    f.extend(
        m.cart
            .nodes
            .iter()
            .filter_map(|n| n.split.as_ref().map(|s| s.feature)),
    );
    if let Some(l) = &m.lasso {
        let mut c = l.coef.clone();
        c.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
        f.extend(c.iter().take(30).map(|c| c.0));
    }
    f.extend(m.rf_importance.iter().take(30).map(|w| w.feature));
    f.extend(m.gbt_importance.iter().take(30).map(|w| w.feature));
    f
}

pub struct SpeciesInputs {
    pub matrix: FeatureMatrix,
    pub structure: Structure,
    pub hits: HashMap<String, Vec<FamilyHit>>,
    pub contigs: HashMap<String, u32>,
    pub phenotypes: Vec<Phenotype>,
    pub genomes: HashMap<String, GenomeRecord>,
    pub datasets: Vec<DatasetSpec>,
}

/// Reads what `grm learn` evaluates for a species, with the catalog of its
/// gene calls (see `species::catalog_of_calls`). Fails when the counts record
/// no kset digests, or when structure.json or matrix.json was not built from
/// counted.json as it is (`species::not_built_from`); `grm pipeline` recounts
/// and rebuilds those before it learns.
pub fn load_inputs(layout: &Layout, slug: &str) -> Result<(SpeciesInputs, Option<Catalog>)> {
    let t = Instant::now();
    let matrix = FeatureMatrix::load(&layout.matrix_dir(slug))?;
    let counted = species::load_counted(layout, slug)?;
    anyhow::ensure!(
        counted.pending.is_empty(),
        "counted.json has {} selected genomes pending from a disk-sparse run; resume `grm pipeline --disk-sparse` before learning",
        counted.pending.len()
    );
    if let Some(g) = counted.undigested() {
        anyhow::bail!(
            "counted.json records no kset digest for {} (it predates them); rerun `grm count --species {slug}`",
            g.genome_id
        );
    }
    let structure: Structure = serde_json::from_slice(
        &std::fs::read(layout.species_dir(slug).join("structure.json"))
            .context("run `grm structure` first")?,
    )?;
    let (mut why, mut rerun) = (Vec::new(), Vec::new());
    for (stage, k, genomes, digests) in [
        (
            "structure",
            structure.k,
            &structure.genomes,
            &structure.kset_digests,
        ),
        (
            "matrix",
            matrix.summary.k,
            &matrix.summary.genomes,
            &matrix.summary.kset_digests,
        ),
    ] {
        if let Some(reason) = species::not_built_from(&counted, k, genomes, digests) {
            why.push(format!("{stage}.json {reason}"));
            rerun.push(format!("`grm {stage}`"));
        }
    }
    anyhow::ensure!(
        why.is_empty(),
        "{}; rerun {}",
        why.join("; "),
        rerun.join(" and ")
    );
    let catalog = species::catalog_of_calls(layout, &counted, &KmerSpace::new(matrix.summary.k))?;
    let datasets: Vec<DatasetSpec> =
        serde_json::from_slice(&std::fs::read(layout.curated().join("datasets.json"))?)?;
    let datasets: Vec<DatasetSpec> = datasets
        .into_iter()
        .filter(|d| d.species_slug == slug)
        .collect();
    let species = datasets
        .first()
        .map(|d| d.species.clone())
        .unwrap_or_default();
    let in_matrix: BTreeSet<&str> = matrix.summary.genomes.iter().map(String::as_str).collect();
    let phenotypes: Vec<Phenotype> =
        bvbrc::read_jsonl::<Phenotype>(&layout.curated().join("phenotypes.jsonl"))?
            .into_iter()
            .filter(|p| p.species == species && in_matrix.contains(p.genome_id.as_str()))
            .collect();
    let genomes: HashMap<String, GenomeRecord> =
        bvbrc::read_jsonl::<GenomeRecord>(&layout.genomes())?
            .into_iter()
            .filter(|g| in_matrix.contains(g.genome_id.as_str()))
            .map(|g| (g.genome_id.clone(), g))
            .collect();
    let hits = counted
        .genomes
        .iter()
        .map(|g| (g.genome_id.clone(), g.genes.clone()))
        .collect();
    let contigs = counted
        .genomes
        .iter()
        .map(|g| (g.genome_id.clone(), g.stats.contigs))
        .collect();
    eprintln!(
        "  {slug}: loaded {} patterns over {} genomes, {} phenotypes in {:.0}s",
        matrix.summary.n_patterns,
        matrix.summary.genomes.len(),
        phenotypes.len(),
        t.elapsed().as_secs_f64()
    );
    let input = SpeciesInputs {
        matrix,
        structure,
        hits,
        contigs,
        phenotypes,
        genomes,
        datasets,
    };
    Ok((input, catalog))
}

/// Probe set for `assay` from its verified wild-type sequences, with calls
/// for every genome in `genomes` order, or the reason the assay is not
/// scored; unreadable ksets are an error.
fn build_probe_set(
    layout: &Layout,
    genomes: &[String],
    k: usize,
    spec: &DatasetSpec,
    assay: &probes::Assay,
) -> Result<std::result::Result<probes::ProbeSet, String>> {
    let dir = layout.kset_dir(&spec.species_slug);
    let ksets: Vec<std::path::PathBuf> = genomes
        .iter()
        .map(|g| dir.join(format!("{g}.kset")))
        .collect();
    let space = KmerSpace::new(k);
    match probes::build_probes(assay, &ksets, &space) {
        Ok(set) => Ok(Ok(set)),
        Err(e) if e.is::<probes::KsetsUnreadable>() => {
            Err(e.context(format!("{}: probe assay {}", spec.id, assay.id)))
        }
        Err(e) => {
            eprintln!(
                "    {}: probe assay {} unavailable: {e:#}",
                spec.id, assay.id
            );
            Ok(Err(format!("{e:#}")))
        }
    }
}

fn probe_panel(
    assay: &probes::Assay,
    set: &probes::ProbeSet,
    columns: &[usize],
    truth: &[bool],
) -> PanelResult {
    let tally = |want: probes::ProbeCall| {
        columns
            .iter()
            .zip(truth)
            .filter(|&(&c, _)| set.calls[c] == want)
            .fold(
                (0, 0),
                |(r, s), (_, &t)| if t { (r + 1, s) } else { (r, s + 1) },
            )
    };
    let (called, calls): (Vec<bool>, Vec<f64>) = columns
        .iter()
        .zip(truth)
        .filter(|&(&c, _)| set.calls[c] != probes::ProbeCall::NoCall)
        .map(|(&c, &t)| {
            (
                t,
                (set.calls[c] == probes::ProbeCall::MutationDetected) as u8 as f64,
            )
        })
        .unzip();
    let (n_r, n_s) = tally(probes::ProbeCall::MutationDetected);
    let (x_r, x_s) = tally(probes::ProbeCall::NoCall);
    PanelResult {
        id: assay.id.into(),
        name: assay.name.into(),
        mirrors: assay.mirrors.into(),
        targets: set
            .regions
            .iter()
            .map(|r| {
                format!(
                    "{} {}..{} ({} bp, {} probe k-mers) on {}, {}",
                    r.gene,
                    r.start,
                    r.end,
                    r.end - r.start + 1,
                    r.probe_kmers,
                    r.record,
                    r.source
                )
            })
            .collect(),
        metrics: binary_metrics(&called, &calls, 0.5, false),
        detected: vec![("mutation detected".into(), n_r, n_s)],
        no_call: Some(NoCall {
            resistant: x_r,
            susceptible: x_s,
        }),
    }
}

type ProbeCache = HashMap<&'static str, std::result::Result<probes::ProbeSet, String>>;

fn probe_results(
    assays: &[&probes::Assay],
    probe_cache: &ProbeCache,
    columns: &[usize],
    truth: &[bool],
) -> (Vec<PanelResult>, Vec<UnsupportedAssay>) {
    let mut panels = Vec::new();
    let mut unsupported = Vec::new();
    for assay in assays {
        match &probe_cache[assay.id] {
            Ok(set) => panels.push(probe_panel(assay, set, columns, truth)),
            Err(reason) => unsupported.push(UnsupportedAssay {
                id: assay.id.into(),
                name: assay.name.into(),
                mirrors: assay.mirrors.into(),
                reason: reason.clone(),
            }),
        }
    }
    (panels, unsupported)
}

/// The gene panels for `drug`, scored on a `species` dataset over each
/// sample's catalog gene calls, and the reason for each panel that would
/// report no result there.
fn gene_panels(
    drug: &str,
    species: &str,
    sample_hits: &[&[FamilyHit]],
    truth: &[bool],
) -> (Vec<PanelResult>, Vec<UnsupportedAssay>) {
    let mut scored = Vec::new();
    let mut unsupported = Vec::new();
    for (panel, targets) in panels::for_dataset(drug, species) {
        let targets = match targets {
            Ok(t) => t,
            Err(why) => {
                unsupported.push(UnsupportedAssay {
                    id: panel.id.into(),
                    name: panel.name.into(),
                    mirrors: panel.mirrors.into(),
                    reason: why.reason().into(),
                });
                continue;
            }
        };
        let found: Vec<Vec<String>> = sample_hits
            .iter()
            .map(|h| panels::detected(&targets, h))
            .collect();
        let scores: Vec<f64> = found.iter().map(|f| (!f.is_empty()) as u8 as f64).collect();
        let mut detected: BTreeMap<String, (usize, usize)> = BTreeMap::new();
        for (f, &is_r) in found.iter().zip(truth) {
            for g in f {
                let e = detected.entry(g.clone()).or_default();
                if is_r { e.0 += 1 } else { e.1 += 1 }
            }
        }
        scored.push(PanelResult {
            id: panel.id.into(),
            name: panel.name.into(),
            mirrors: panel.mirrors.into(),
            targets: targets.iter().map(|t| t.gene.to_string()).collect(),
            metrics: binary_metrics(truth, &scores, 0.5, false),
            detected: detected.into_iter().map(|(g, (r, s))| (g, r, s)).collect(),
            no_call: None,
        });
    }
    (scored, unsupported)
}

// Keep the public analysis API and its positional call contract unchanged.
#[allow(clippy::too_many_arguments)]
pub fn analyze_dataset(
    layout: &Layout,
    client: &Client,
    input: &SpeciesInputs,
    spec: &DatasetSpec,
    catalog: Option<&Catalog>,
    cfg: &EvalConfig,
    probe_cache: &mut ProbeCache,
    fingerprint: String,
) -> Result<Option<DatasetReport>> {
    match analyze_dataset_as(
        layout,
        client,
        input,
        spec,
        catalog,
        cfg,
        probe_cache,
        fingerprint,
        Writes::Stock,
    )? {
        Some((report, staged)) => {
            if let Some(batch) = staged {
                batch.commit_standalone()?;
            }
            Ok(Some(report))
        }
        None => Ok(None),
    }
}

/// `analyze_dataset`, caching fetched annotations as `writes` says (see
/// `annotate::annotate_as`), and returning any staged `--exp-engine` sidecar
/// batch so the caller can commit it transactionally with the report write.
#[allow(clippy::too_many_arguments)]
fn analyze_dataset_as(
    layout: &Layout,
    client: &Client,
    input: &SpeciesInputs,
    spec: &DatasetSpec,
    catalog: Option<&Catalog>,
    cfg: &EvalConfig,
    probe_cache: &mut ProbeCache,
    fingerprint: String,
    writes: Writes,
) -> Result<Option<(DatasetReport, Option<crate::learn::exp_engine::StagedBatch>)>> {
    let started = Instant::now();
    let Some(EvalInputs {
        cohort:
            Cohort {
                rows,
                columns,
                n_resistant: n_r,
                labels_from_mic_excluded,
                ..
            },
        resistant,
        min_support,
        ds,
        groups,
        duplicates,
        concept_rows: _,
    }) = eval_inputs(input, spec)?
    else {
        return Ok(None);
    };
    let n = rows.len();
    let mics: Vec<Option<Mic>> = rows.iter().map(|p| p.mic).collect();
    eprintln!(
        "    {}: {n} samples ({n_r} R), {} features",
        spec.id,
        ds.n_features()
    );

    // Region-probe assays (Xpert-style wild-type probes), built once per
    // species and assay, then read for this dataset's samples.
    let assays: Vec<&probes::Assay> = probes::for_species(&spec.species)
        .into_iter()
        .filter(|a| a.drugs.contains(&spec.antibiotic.as_str()))
        .collect();
    for assay in &assays {
        if !probe_cache.contains_key(assay.id) {
            let set = build_probe_set(
                layout,
                &input.matrix.summary.genomes,
                input.matrix.summary.k,
                spec,
                assay,
            )?;
            probe_cache.insert(assay.id, set);
        }
    }

    // Opt-in masked feature-bundle report (`grm learn --exp-bundle-report`):
    // fix the dictionary from the dataset matrix, stable k-mer names, and
    // cohort mask BEFORE fitting or inspecting any model display.
    let bundle_cfg = (!experiment_arm_active())
        .then(crate::learn::bundle_report::learn_config)
        .flatten();
    let bundle_inputs = bundle_cfg
        .as_ref()
        .map(|bcfg| {
            crate::learn::bundle_report::PreparedDictionaryInputs::from_dataset(
                &input.matrix,
                &ds,
                Bits::ones(n),
                bcfg.band,
            )
        })
        .transpose()?;
    let bundle_dict = bundle_inputs
        .as_ref()
        .map(|inputs| inputs.dictionary(&ds.x))
        .transpose()?;

    let mut out = eval::evaluate(
        &spec.id,
        &ds.x,
        &ds.y,
        &groups,
        &duplicates,
        min_support,
        Some(MicInput {
            mic: &mics,
            breakpoint: spec.breakpoint,
        }),
        cfg,
    )?;
    // The C5 experiment's folds file, off by default (`learn::settings`):
    // it names genomes and changes no fit or report.
    if let Some(dir) = crate::learn::settings::folds_dir() {
        let genomes: Vec<String> = rows.iter().map(|p| p.genome_id.clone()).collect();
        crate::learn::settings::write_drawn_folds(
            dir,
            &spec.id,
            &genomes,
            &ds.y,
            &groups,
            &out.splits,
            cfg,
        )?;
    }
    // The C3 experiment (`input_arms`) writes its counts and the C9 writer's
    // per-fold calls; its rows carry no k-mer to annotate, so no report.
    // The C4 experiment (`screen_arm`) writes its counts and those calls
    // too, and no report.
    if experiment_arm_active() {
        return Ok(None);
    }

    // Catalog baseline: the same calls in every split, since nothing trains.
    let truth = &resistant;
    let rule = catalog::drug_rule(&spec.antibiotic);
    let sample_hits: Vec<&[FamilyHit]> = rows
        .iter()
        .map(|p| {
            input
                .hits
                .get(&p.genome_id)
                .map(Vec::as_slice)
                .unwrap_or(&[])
        })
        .collect();
    let catalog_v2 = catalog::catalog_v2_enabled();
    let catalog_calls: Option<Vec<bool>> = rule.as_ref().map(|r| {
        sample_hits
            .iter()
            .map(|h| {
                if catalog_v2 {
                    catalog::explain_v2(r, h, &spec.species, &spec.antibiotic).0
                } else {
                    catalog::explain(r, h).0
                }
            })
            .collect()
    });
    let catalog_baseline = match (&rule, &catalog_calls, catalog) {
        (Some(r), Some(calls), Some(cat)) => {
            let scores: Vec<f64> = calls.iter().map(|&c| c as u8 as f64).collect();
            let metrics = binary_metrics(truth, &scores, 0.5, false);
            for split in &mut out.splits {
                if split.unavailable_reason.is_some() {
                    continue;
                }
                split.learners.push(LearnerResult {
                    learner: "catalog".into(),
                    metrics: Some(metrics.clone()),
                    called_metrics: None,
                    fold_balanced_accuracy: vec![],
                    roc: vec![],
                    scores: scores.clone(),
                    conformal: vec![],
                    fold_complexity: vec![],
                    seconds: 0.0,
                    no_call: None,
                    lasso_fits: None,
                });
            }
            let mut table: BTreeMap<String, GroupRow> = BTreeMap::new();
            for (h, &is_r) in sample_hits.iter().zip(truth) {
                for hit in h.iter() {
                    let row = table.entry(hit.group.clone()).or_insert_with(|| GroupRow {
                        group: hit.group.clone(),
                        class: hit.class.clone(),
                        subclass: hit.subclass.clone(),
                        counts_for_rule: if catalog_v2 {
                            catalog::counts_for_v2(r, hit, &spec.species, &spec.antibiotic)
                        } else {
                            catalog::counts_for(r, hit)
                        },
                        n_resistant: 0,
                        n_susceptible: 0,
                    });
                    if is_r {
                        row.n_resistant += 1
                    } else {
                        row.n_susceptible += 1
                    }
                }
            }
            let mut groups: Vec<GroupRow> = table.into_values().collect();
            groups.sort_by(|a, b| {
                (b.n_resistant + b.n_susceptible).cmp(&(a.n_resistant + a.n_susceptible))
            });
            Some(CatalogBaseline {
                version: cat.version.clone(),
                rule: r
                    .iter()
                    .map(|g| g.iter().map(|t| t.to_string()).collect())
                    .collect(),
                metrics,
                groups,
            })
        }
        _ => None,
    };

    let (mut panels, mut unsupported_assays) =
        gene_panels(&spec.antibiotic, &spec.species, &sample_hits, truth);
    let (probe_panels, unsupported_probes) = probe_results(&assays, probe_cache, &columns, truth);
    panels.extend(probe_panels);
    unsupported_assays.extend(unsupported_probes);

    // Catalog group dictionary for the sample table.
    let mut dict: BTreeMap<String, u16> = BTreeMap::new();
    for h in &sample_hits {
        for hit in h.iter() {
            let next = dict.len() as u16;
            dict.entry(hit.group.clone()).or_insert(next);
        }
    }
    let samples: Vec<Sample> = rows
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let meta = input.genomes.get(&p.genome_id);
            Sample {
                id: p.genome_id.clone(),
                resistant: resistant[i],
                from_mic: p.label_from_mic,
                mic: p.mic,
                lineage: groups[i],
                country: meta.and_then(|m| m.isolation_country.clone()),
                year: meta.and_then(|m| m.collection_year.clone()),
                host: meta.and_then(|m| m.host_name.clone()),
                mlst: meta.and_then(|m| m.mlst.clone()),
                groups: sample_hits[i].iter().map(|h| dict[&h.group]).collect(),
                catalog_resistant: catalog_calls.as_ref().map(|c| c[i]),
                rule_groups: rule.as_ref().map(|r| {
                    sample_hits[i]
                        .iter()
                        .filter(|h| {
                            if catalog_v2 {
                                catalog::counts_for_v2(r, h, &spec.species, &spec.antibiotic)
                            } else {
                                catalog::counts_for(r, h)
                            }
                        })
                        .map(|h| dict[&h.group])
                        .collect()
                }),
            }
        })
        .collect();
    let mut catalog_groups = vec![String::new(); dict.len()];
    for (g, i) in dict {
        catalog_groups[i as usize] = g;
    }

    let wanted = model_features(&out.finals);
    let notes = annotate::annotate_as(
        layout,
        client,
        &input.matrix,
        &ds,
        &wanted,
        catalog,
        &input.contigs,
        writes,
    )?;
    let features: Vec<FeatureCard> = notes
        .into_iter()
        .map(|note| {
            let bits = base64(ds.x.row(note.feature as usize));
            FeatureCard { note, bits }
        })
        .collect();
    // `grm learn --save-models`, off by default: the final forest, boosted
    // model and lasso whole, in a file of their own. No report field moves.
    if let Some(dir) = crate::saved_models::dir() {
        let kept = out
            .kept
            .as_ref()
            .with_context(|| format!("{}: the evaluation kept no final models", spec.id))?;
        save_models(
            &dir,
            layout,
            &input.matrix,
            &input.contigs,
            &ds,
            &spec.id,
            cfg,
            &fingerprint,
            kept,
            out.finals.lasso.as_ref(),
            &features,
        )?;
    }

    let n_kmers: u64 = (0..ds.n_features())
        .flat_map(|f| {
            ds.patterns_of(f)
                .iter()
                .map(|&p| input.matrix.kmers_of(p as usize).len() as u64)
        })
        .sum();
    out.lineage_threshold = Some(input.structure.lineages.threshold as f64);
    let report = DatasetReport {
        schema: REPORT_SCHEMA,
        evaluation: evaluation_audit(&out.splits, out.finals.lasso_fit.as_ref()),
        input_fingerprint: fingerprint,
        eval_config: cfg.clone(),
        id: spec.id.clone(),
        species: spec.species.clone(),
        species_slug: spec.species_slug.clone(),
        antibiotic: spec.antibiotic.clone(),
        drug_class: spec.drug_class.clone(),
        breakpoint: spec.breakpoint,
        selection: spec.selection.clone(),
        counts: Counts {
            samples: n,
            resistant: n_r,
            susceptible: n - n_r,
            labels_from_mic: rows.iter().filter(|p| p.label_from_mic).count(),
            labels_from_mic_excluded,
            features: ds.n_features(),
            patterns: ds.feature_patterns.len(),
            kmers: n_kmers,
            k: input.matrix.summary.k,
            lineages: groups.iter().collect::<BTreeSet<_>>().len(),
            min_support,
            min_class: spec.min_class,
        },
        lineage_threshold: input.structure.lineages.threshold,
        catalog_groups,
        samples,
        kset_duplicates: duplicates,
        splits: out.splits,
        catalog: catalog_baseline,
        panels,
        unsupported_assays,
        mic: out.mic,
        models: out.finals,
        features,
        fold_models: fold_models(out.fold_models, &ds.x),
        seconds: started.elapsed().as_secs_f64(),
    };
    // Nested selective calling (`learn::selective`), burden/neighborhood
    // (`learn::burden_neighborhood`), and masked feature-bundle
    // (`learn::bundle_report`) experiments, all off by default: write zero-ID
    // companion files recording run settings and the companion report's
    // seconds-stripped SHA-256, and change no fit, report, or EVALUATION_REVISION.
    if crate::learn::selective::enabled()
        || crate::learn::burden_neighborhood::exp_enabled()
        || bundle_cfg.is_some()
    {
        let report_bytes = serde_json::to_vec(&report)?;
        let report_val: serde_json::Value = serde_json::from_slice(&report_bytes)?;
        let report_sha = crate::learn::selective::strip_seconds_sha256(&report_val);
        if let (Some(bcfg), Some(inputs), Some(dict)) = (
            bundle_cfg.as_ref(),
            bundle_inputs.as_ref(),
            bundle_dict.as_ref(),
        ) {
            crate::learn::bundle_report::write_drawn_reports(
                bcfg,
                dict,
                inputs.tied_universe_policy,
                &spec.id,
                &spec.species_slug,
                &spec.antibiotic,
                &ds.x,
                &ds.y,
                &groups,
                &report.kset_duplicates,
                min_support,
                cfg,
                &report.splits,
                &report.fold_models.splits,
                &report.models,
                Some(report_sha.clone()),
            )?;
        }
        if crate::learn::selective::enabled() || crate::learn::burden_neighborhood::exp_enabled() {
            let genomes: Vec<String> = rows.iter().map(|p| p.genome_id.clone()).collect();
            if crate::learn::selective::enabled() {
                crate::learn::selective::record_drawn(
                    layout,
                    &spec.id,
                    &spec.species_slug,
                    &spec.antibiotic,
                    &genomes,
                    &ds.x,
                    &ds.y,
                    &groups,
                    &report.kset_duplicates,
                    min_support,
                    cfg,
                    &report.splits,
                    Some(report_sha.clone()),
                )?;
            }
            if crate::learn::burden_neighborhood::exp_enabled() {
                crate::learn::burden_neighborhood::record_drawn(
                    &spec.id,
                    &spec.species_slug,
                    &spec.antibiotic,
                    &genomes,
                    &ds.x,
                    &ds.y,
                    &groups,
                    min_support,
                    cfg,
                    &report.splits,
                    Some(report_sha),
                )?;
            }
        }
    }
    let staged_engine = crate::learn::exp_engine::stage_drawn(
        &spec.id,
        &spec.species_slug,
        &spec.antibiotic,
        &report.input_fingerprint,
        &ds.x,
        &ds.y,
        &groups,
        min_support,
        cfg,
        &report.splits,
    )?;
    Ok(Some((report, staged_engine)))
}

/// Writes the dataset's final forest, boosted model and lasso, as `out`
/// kept them, to `dir` (`crate::saved_models`). A feature the report lists
/// keeps the report's k-mer; the others get theirs by `annotate`'s rule.
#[allow(clippy::too_many_arguments)]
pub(crate) fn save_models(
    dir: &std::path::Path,
    layout: &Layout,
    matrix: &FeatureMatrix,
    contigs: &HashMap<String, u32>,
    ds: &Dataset,
    dataset: &str,
    cfg: &EvalConfig,
    fingerprint: &str,
    kept: &eval::KeptModels,
    lasso: Option<&crate::learn::lasso::LassoModel>,
    cards: &[FeatureCard],
) -> Result<std::path::PathBuf> {
    let used = crate::saved_models::used(&kept.forest, &kept.gbt, lasso);
    let mut kmers: BTreeMap<u32, (usize, String)> = cards
        .iter()
        .filter(|c| used.contains(&c.note.feature))
        .map(|c| (c.note.feature, (c.note.n_kmers, c.note.kmer.clone())))
        .collect();
    let rest: BTreeSet<u32> = used
        .iter()
        .copied()
        .filter(|f| !kmers.contains_key(f))
        .collect();
    kmers.extend(annotate::feature_kmers_as_listed(
        layout, matrix, ds, &rest, contigs,
    )?);
    let saved = crate::saved_models::SavedModels::new(
        dataset,
        cfg,
        fingerprint,
        matrix.summary.k,
        kept,
        lasso,
        &kmers,
    )?;
    // The release keeps this line: a check against the report cannot see
    // a leaf value, a boosted base or an unlisted k-mer, and this SHA-256,
    // which every `grm predict --models` row carries, can.
    let path = saved.write(dir)?;
    let bytes = std::fs::read(&path).with_context(|| format!("read {}", path.display()))?;
    eprintln!(
        "    {dataset}: saved models sha256 {}",
        crate::research::sha256(&bytes)
    );
    Ok(path)
}

/// What `evaluate` reads for one dataset.
struct EvalInputs<'a> {
    cohort: Cohort<'a>,
    /// Each cohort row's reported call.
    resistant: Vec<bool>,
    /// The support floor `ds` was projected at.
    min_support: u32,
    ds: Dataset,
    /// Each sample's lineage.
    groups: Vec<u32>,
    /// The cohort's k-mer-identical duplicate groups (`kset_duplicates`).
    duplicates: Vec<Vec<usize>>,
    /// Leading program/concept rows in `ds.x` when a program input arm
    /// (`program` or `k31-program`) built `ds`, or 0 otherwise.
    concept_rows: usize,
}

/// The dataset's cohort, its projection at the dataset's support floor, and
/// its lineages, as `analyze_dataset` evaluates them; None when a class falls
/// short of the dataset's class minimum.
fn eval_inputs<'a>(input: &'a SpeciesInputs, spec: &DatasetSpec) -> Result<Option<EvalInputs<'a>>> {
    let c = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
    if !c.meets_min_class {
        return Ok(None);
    }
    let min_support = eval::support_floor(c.rows.len());
    project_cohort(input, c, min_support, &spec.id, "drawn").map(Some)
}

/// Whether the C3 input arm (`input_arms`) or the C4 screen arm
/// (`learn::screen_arm`) is on: either writes its own files and no report.
fn experiment_arm_active() -> bool {
    crate::input_arms::active().is_some() || crate::learn::screen_arm::active().is_some()
}

/// `eval_inputs` for a cohort already drawn, projected at `min_support`.
/// With the C3 experiment on (`input_arms`), the projection is the arm's
/// matrix in place of K31's, and `dataset` and `tag` name its counts file.
fn project_cohort<'a>(
    input: &'a SpeciesInputs,
    c: Cohort<'a>,
    min_support: u32,
    dataset: &str,
    tag: &str,
) -> Result<EvalInputs<'a>> {
    let resistant: Vec<bool> = c.rows.iter().map(|p| p.reported == Some(Call::R)).collect();
    // Per-fit candidates are a subset of the projection only when the species
    // matrix kept every k-mer that min_support could admit.
    anyhow::ensure!(
        input.matrix.summary.min_support <= min_support,
        "the species matrix was built with min_support {} above the dataset's {min_support}; rebuild it with `grm matrix --min-support {min_support}` or lower",
        input.matrix.summary.min_support
    );
    let ds = Dataset::project(&input.matrix, c.columns.clone(), &resistant, min_support);
    let (ds, concept_rows) = if crate::input_arms::active().is_some() {
        let ids: Vec<String> = c.rows.iter().map(|p| p.genome_id.clone()).collect();
        let ds = crate::input_arms::apply(
            ds,
            dataset,
            tag,
            &ids,
            &input.matrix.summary.genomes,
            min_support,
        )?;
        let concepts = crate::input_arms::concept_rows(dataset).unwrap_or(0);
        (ds, concepts)
    } else {
        (ds, 0)
    };
    let groups = c
        .columns
        .iter()
        .map(|&col| input.structure.lineages.labels[col])
        .collect();
    let duplicates = kset_duplicates(&c.columns, &input.matrix.summary.kset_digests);
    Ok(EvalInputs {
        cohort: c,
        resistant,
        min_support,
        ds,
        groups,
        duplicates,
        concept_rows,
    })
}

/// One dataset's cohort as `analyze_dataset` evaluates it, for an arm of an
/// input comparison (`ablate::arm`).
pub struct ArmInputs {
    /// Each sample's genome id, in cohort order.
    pub sample_ids: Vec<String>,
    /// Each sample's species-matrix column.
    pub columns: Vec<usize>,
    /// Reported resistant.
    pub y: Bits,
    /// The dataset's per-fit support floor.
    pub min_support: u32,
    /// The dataset's K projection, which `evaluate` reads.
    pub x: BitMatrix,
    pub lineage: Vec<u32>,
    /// The k-mer-identical duplicate groups (`kset_duplicates`).
    pub duplicates: Vec<Vec<usize>>,
}

/// `eval_inputs` for an arm; None when a class falls short of the dataset's
/// class minimum.
pub fn arm_inputs(input: &SpeciesInputs, spec: &DatasetSpec) -> Result<Option<ArmInputs>> {
    let Some(e) = eval_inputs(input, spec)? else {
        return Ok(None);
    };
    Ok(Some(ArmInputs {
        sample_ids: e.cohort.rows.iter().map(|p| p.genome_id.clone()).collect(),
        columns: e.cohort.columns.clone(),
        y: e.ds.y.clone(),
        min_support: e.min_support,
        x: e.ds.x,
        lineage: e.groups,
        duplicates: e.duplicates,
    }))
}

/// The `format` of every `FoldFileResult`.
pub const FOLD_RESULT_FORMAT: &str = "grm-fold-file-result-v1";

/// One sample a fold file's partition scored.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct TestedSample {
    pub genome_id: String,
    pub resistant: bool,
    /// The outer fold whose fits scored it.
    pub fold: usize,
}

/// A dataset's cohort as a fold file divides it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct FoldFileCounts {
    pub samples: usize,
    pub resistant: usize,
    /// Samples in a test fold.
    pub tested: usize,
    /// Samples that train in every fold and are never scored.
    pub train: usize,
    /// Samples in no fold.
    pub unused: usize,
}

/// What `grm learn --fold-file` writes: one dataset's learners scored on the
/// outer partition a fold file supplies (`learn::foldfile`, docs/fold-file.md).
/// It is not a dataset report. It holds no lineage split, catalog baseline,
/// MIC regression or final model, `grm report` does not read it, and it
/// scores only the samples the file tests.
#[derive(Serialize)]
pub struct FoldFileResult {
    /// `FOLD_RESULT_FORMAT`.
    pub format: String,
    pub evaluation_revision: u32,
    /// SHA-256 of the fold file's bytes (`foldfile::LoadedFoldFile::sha256`).
    pub fold_file_sha256: String,
    /// `input_fingerprint`, as the dataset's report records it for the same
    /// inputs and settings.
    pub input_fingerprint: String,
    pub eval_config: EvalConfig,
    pub id: String,
    pub species_slug: String,
    pub antibiotic: String,
    /// The fold file's name for its partition.
    pub scheme: String,
    /// The per-fit support floor: `eval::support_floor` of the samples the
    /// file tests or trains (`eval::supplied_support_floor`).
    pub min_support: u32,
    pub counts: FoldFileCounts,
    /// Each outer fold as counts, in fold order.
    pub folds: Vec<eval::FoldCounts>,
    /// The scored samples. `split.test_fold` and every learner's `scores`
    /// are in this order.
    pub samples: Vec<TestedSample>,
    pub split: SplitResult,
    pub seconds: f64,
}

/// Where `evaluate_fold_file` writes the result for a dataset and scheme.
pub fn fold_result_path(out: &std::path::Path, dataset: &str, scheme: &str) -> std::path::PathBuf {
    out.join(format!("{dataset}.{scheme}.json"))
}

/// Scores the dataset a fold file names on the file's outer partition
/// (`eval::evaluate_assigned`), on the cohort, lineages and duplicate groups
/// `analyze_dataset` evaluates, projected at the support floor of the
/// samples the file tests or trains, and writes a `FoldFileResult` under
/// `out`. Samples the file leaves unused reach no fit. It writes nothing else: the dataset's
/// report, if it has one, is neither read nor changed. An existing result is
/// replaced only with `force`.
pub fn evaluate_fold_file(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
) -> Result<std::path::PathBuf> {
    evaluate_fold_file_with_studies(layout, slug, fold_file, out, force, cfg, None)
}

/// `evaluate_fold_file` with an optional genome-to-study/BioProject mapping
/// file (`--exp-study-file`) for `--exp-settings` trials that run
/// `staged_resid`. When `study_file` is `None`, `staged_resid` automatically
/// reads `bioproject_accession` from `bvbrc/genomes.jsonl` if present, and
/// falls back to a single study otherwise.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_fold_file_with_studies(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
    study_file: Option<&std::path::Path>,
) -> Result<std::path::PathBuf> {
    let started = Instant::now();
    crate::learn::exp_engine::preflight_output_dir(out)?;
    // The file's own faults are reported before the species' inputs load.
    let loaded = crate::learn::foldfile::load(fold_file)?;
    let external_groups = study_file.map(load_study_groups).transpose()?;
    let (input, catalog) = load_inputs(layout, slug)?;
    let file = &loaded.file;
    let spec = input
        .datasets
        .iter()
        .find(|d| d.id == file.dataset)
        .with_context(|| {
            format!(
                "fold file {}: {:?} is not a dataset of {slug}",
                fold_file.display(),
                file.dataset
            )
        })?;
    let path = fold_result_path(out, &spec.id, &file.scheme);
    crate::learn::exp_engine::preflight_assigned_companion_path(
        &spec.id,
        &file.scheme,
        cfg.seed,
        &path,
    )?;
    crate::learn::exp_engine::recover_incomplete_for_companion(&spec.id, &path)?;
    anyhow::ensure!(
        force || !path.exists(),
        "{} exists; pass --force to replace it",
        path.display()
    );
    let fingerprint = input_fingerprint(
        &input,
        spec,
        catalog.as_ref(),
        cfg,
        matrix_digest(&input.matrix),
    );
    let c = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
    anyhow::ensure!(
        c.meets_min_class,
        "{}: too few labeled genomes after download",
        spec.id
    );
    let sample_ids: Vec<String> = c.rows.iter().map(|p| p.genome_id.clone()).collect();
    let roles = file
        .roles(&spec.id, &sample_ids)
        .with_context(|| format!("fold file {}", fold_file.display()))?;
    // Projected at the floor of the genomes the file tests or trains, so
    // the genomes it leaves unused set no candidate (`evaluate_assigned`).
    let e = project_cohort(
        &input,
        c,
        eval::supplied_support_floor(&roles),
        &spec.id,
        &file.scheme,
    )?;
    // The evaluator refuses a fold that tests a genome and trains on its
    // copy, by sample number. Refuse it here first, by the ids the file uses.
    for group in &e.duplicates {
        for f in 0..file.folds() {
            let tested = group.iter().find(|&&i| roles[i] == eval::Role::Test(f));
            let trained = group.iter().find(|&&i| match roles[i] {
                eval::Role::Test(g) => g != f,
                eval::Role::Train => true,
                eval::Role::Unused => false,
            });
            if let (Some(&a), Some(&b)) = (tested, trained) {
                anyhow::bail!(
                    "fold file {}: test fold {f} tests genome {} and trains on genome {}, its k-mer-identical copy; test both in one fold or list one under unused",
                    fold_file.display(),
                    sample_ids[a],
                    sample_ids[b]
                );
            }
        }
    }
    // The C5 experiment, off by default (`learn::settings`): the trials of
    // its settings file on this partition, one result per trial, and no
    // fold file result.
    if let Some(settings) = crate::learn::settings::trials() {
        let studies = if let Some(ref map) = external_groups {
            anyhow::ensure!(
                sample_ids.iter().any(|id| map.contains_key(id)),
                "study groups file {} matches 0 of {} cohort genomes for {}",
                study_file.unwrap().display(),
                sample_ids.len(),
                spec.id
            );
            Some(study_base_groups(&sample_ids, map))
        } else {
            let bioprojects = cohort_bioprojects(&sample_ids, &input.genomes);
            (!bioprojects.is_empty()).then(|| study_base_groups(&sample_ids, &bioprojects))
        };
        let trials = crate::learn::settings::run_trials_with(
            &spec.id,
            &file.scheme,
            &e.ds.x,
            &e.ds.y,
            &e.groups,
            studies.as_deref(),
            Some(e.concept_rows),
            &e.duplicates,
            &roles,
            file.folds(),
            cfg,
            &settings,
            &loaded.sha256,
        )
        .with_context(|| format!("fold file {}", fold_file.display()))?;
        std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
        let mut written = out.to_path_buf();
        for trial in &trials {
            written = crate::learn::settings::trial_path(out, &spec.id, &file.scheme, trial.trial);
            write_atomic(&written, &serde_json::to_vec(trial)?)?;
        }
        return Ok(written);
    }
    // Opt-in masked feature-bundle report (`grm learn --exp-bundle-report`):
    // fix the dictionary over active (non-unused) fold-file samples BEFORE
    // fitting or inspecting any model display.
    let bundle_cfg = crate::learn::bundle_report::learn_config();
    let bundle_inputs = bundle_cfg
        .as_ref()
        .map(|bcfg| {
            let active = Bits::from_indices(
                e.ds.n_samples(),
                (0..e.ds.n_samples()).filter(|&i| roles[i] != eval::Role::Unused),
            );
            crate::learn::bundle_report::PreparedDictionaryInputs::from_dataset(
                &input.matrix,
                &e.ds,
                active,
                bcfg.band,
            )
        })
        .transpose()?;
    let bundle_dict = bundle_inputs
        .as_ref()
        .map(|inputs| inputs.dictionary(&e.ds.x))
        .transpose()?;

    let assigned = eval::evaluate_assigned(
        &spec.id,
        &file.scheme,
        &e.ds.x,
        &e.ds.y,
        &e.groups,
        &e.duplicates,
        &roles,
        file.folds(),
        cfg,
    )
    .with_context(|| format!("fold file {}", fold_file.display()))?;
    if let Some(dir) = crate::learn::settings::folds_dir() {
        crate::learn::settings::write_assigned_folds(
            dir,
            &spec.id,
            &file.scheme,
            &sample_ids,
            &e.ds.y,
            &e.groups,
            &roles,
            file.folds(),
            cfg,
        )?;
    }
    let samples: Vec<TestedSample> = assigned
        .tested
        .iter()
        .zip(&assigned.result.test_fold)
        .map(|(&i, &fold)| TestedSample {
            genome_id: sample_ids[i].clone(),
            resistant: e.resistant[i],
            fold,
        })
        .collect();
    let result = FoldFileResult {
        format: FOLD_RESULT_FORMAT.into(),
        evaluation_revision: EVALUATION_REVISION,
        fold_file_sha256: loaded.sha256.clone(),
        input_fingerprint: fingerprint,
        eval_config: cfg.clone(),
        id: spec.id.clone(),
        species_slug: slug.to_string(),
        antibiotic: spec.antibiotic.clone(),
        scheme: file.scheme.clone(),
        min_support: assigned.min_support,
        counts: FoldFileCounts {
            samples: sample_ids.len(),
            resistant: e.resistant.iter().filter(|&&r| r).count(),
            tested: samples.len(),
            train: roles.iter().filter(|r| **r == eval::Role::Train).count(),
            unused: roles.iter().filter(|r| **r == eval::Role::Unused).count(),
        },
        folds: assigned.folds,
        samples,
        split: assigned.result,
        seconds: started.elapsed().as_secs_f64(),
    };
    let result_bytes = serde_json::to_vec(&result)?;
    if crate::learn::selective::enabled()
        || crate::learn::burden_neighborhood::exp_enabled()
        || bundle_cfg.is_some()
    {
        let result_val: serde_json::Value = serde_json::from_slice(&result_bytes)?;
        let companion_sha = crate::learn::selective::strip_seconds_sha256(&result_val);
        if let (Some(bcfg), Some(inputs), Some(dict)) = (
            bundle_cfg.as_ref(),
            bundle_inputs.as_ref(),
            bundle_dict.as_ref(),
        ) {
            crate::learn::bundle_report::write_assigned_report(
                bcfg,
                dict,
                inputs.tied_universe_policy,
                &spec.id,
                slug,
                &spec.antibiotic,
                &loaded.sha256,
                &e.ds.x,
                &e.ds.y,
                &e.groups,
                &e.duplicates,
                &roles,
                &assigned.fold_models,
                &result.split,
                &assigned.tested,
                result.min_support,
                cfg,
                Some(companion_sha.clone()),
            )?;
        }
        if crate::learn::selective::enabled() {
            crate::learn::selective::record_assigned(
                layout,
                &spec.id,
                slug,
                &spec.antibiotic,
                &file.scheme,
                &loaded.sha256,
                &sample_ids,
                &e.ds.x,
                &e.ds.y,
                &e.groups,
                &e.duplicates,
                &roles,
                file.folds(),
                &assigned.tested,
                &result.split.test_fold,
                &result.split.learners,
                result.min_support,
                cfg,
                Some(companion_sha.clone()),
            )?;
        }
        if crate::learn::burden_neighborhood::exp_enabled() {
            crate::learn::burden_neighborhood::record_assigned(
                &spec.id,
                slug,
                &spec.antibiotic,
                &file.scheme,
                &loaded.sha256,
                &sample_ids,
                &e.ds.x,
                &e.ds.y,
                &e.groups,
                &roles,
                file.folds(),
                &assigned.tested,
                &result.split.test_fold,
                result.min_support,
                cfg,
                Some(companion_sha),
            )?;
        }
    }
    let staged_engine = crate::learn::exp_engine::stage_assigned(
        &spec.id,
        slug,
        &spec.antibiotic,
        &file.scheme,
        &result.input_fingerprint,
        &loaded.sha256,
        &e.ds.x,
        &e.ds.y,
        &e.groups,
        file.folds(),
        &result.split.test_fold,
        &result.split.learners,
        result.min_support,
        cfg,
    )?;
    if let Some(batch) = staged_engine {
        batch.publish_with_companion(&path, &result_bytes, force, false)?;
    } else {
        std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
        write_atomic(&path, &result_bytes)?;
    }
    Ok(path)
}

/// Which folds a `MicPlanResult` was fitted on.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "kebab-case")]
pub enum MicPlan {
    /// The lineage split `grm learn --seed` draws (`micplan::lineage_roles`).
    Lineage { seed: u64 },
    /// A fold file's outer folds.
    FoldFile {
        scheme: String,
        fold_file_sha256: String,
    },
}

/// Program-table options for AMRFinderPlus-backed `--exp-mic` arms
/// (`aft-amr`, `linear-aft-amr`, `hetero-aft-amr`, `amr-plus-k31-resid`, `tobit-amr`, and optional `tobit-re`).
#[derive(Clone, Debug)]
pub struct MicProgramConfig {
    pub tables: std::path::PathBuf,
    pub column: crate::input_arms::Column,
    pub rows: crate::input_arms::Rows,
    pub catalog_version: Option<String>,
}

/// Optional site/plate and assay-quality mapping files for `--exp-mic tobit-re`.
#[derive(Clone, Debug, Default)]
pub struct MicTobitReConfig {
    pub site_file: Option<std::path::PathBuf>,
    pub quality_file: Option<std::path::PathBuf>,
}

/// Provenance and counts for AMRFinderPlus program tables read by `--exp-mic`
/// arms. Holds counts, SHA-256 digests and column/rows only; never genome IDs,
/// gene/symbol names or any text as typed.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct MicProgramInputs {
    pub column: String,
    pub rows: String,
    pub tables_read: usize,
    pub tables_sha256: String,
    pub program_names_seen: usize,
    pub program_names_out_of_range: usize,
    pub program_names_collapsed: usize,
    pub program_rows: usize,
    /// SHA-256 of `--exp-mic-program-version` with its outer white space
    /// trimmed; the text itself is never written.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub catalog_version_sha256: Option<String>,
}

/// What `grm learn --exp-mic` writes for one dataset and plan
/// (`learn::micplan`, docs/mic-plan.md). It is not a dataset report: no
/// report is read or written to make it, and `grm report` does not read it.
/// `tested` holds one row per test genome with an MIC, with no genome id.
#[derive(Serialize)]
pub struct MicPlanResult {
    /// `micplan::FORMAT`.
    pub format: String,
    pub evaluation_revision: u32,
    /// `input_fingerprint`, as the dataset's report records it for the same
    /// inputs and settings.
    pub input_fingerprint: String,
    pub eval_config: EvalConfig,
    pub id: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub plan: MicPlan,
    pub arms: Vec<micplan::Arm>,
    pub min_support: u32,
    /// Cohort genomes, resistant ones, and the lineages among those the
    /// plan tests or trains.
    pub samples: usize,
    pub resistant: usize,
    pub n_groups: usize,
    /// None when every fold's test and training genomes hold both classes,
    /// else the first fold that does not (`micplan::class_check`).
    pub class_check: Option<String>,
    pub n_mic: usize,
    pub n_exact: usize,
    pub unavailable: Option<String>,
    pub released_unavailable: Option<String>,
    pub ordered_unavailable: Option<String>,
    pub median_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grouped_holdout_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censored_screen_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aft_amr_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub linear_aft_amr_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hetero_aft_amr_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub amr_plus_k31_resid_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_amr_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_re_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plate_clamped_sigma15_clip_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censoradmet_auglag_unavailable: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub program_inputs: Option<MicProgramInputs>,
    pub folds: Vec<micplan::FoldFit>,
    pub tested: Vec<micplan::TestedMic>,
    pub seconds: f64,
}

/// Validates `--exp-mic-program-*` options against the requested MIC arms
/// before loading species inputs or fitting.
pub fn validate_mic_program_config(
    arms: &[micplan::Arm],
    program: Option<&MicProgramConfig>,
) -> Result<()> {
    let needs_program = arms.iter().any(|a| a.requires_program_tables());
    let accepts_program = arms.iter().any(|a| a.accepts_program_tables());
    if needs_program && program.is_none() {
        anyhow::bail!(
            "--exp-mic arms aft-amr, linear-aft-amr, hetero-aft-amr, amr-plus-k31-resid, and tobit-amr require --exp-mic-program-tables DIR"
        );
    }
    if !accepts_program && program.is_some() {
        anyhow::bail!(
            "--exp-mic-program-tables requires at least one AMR arm (aft-amr, linear-aft-amr, hetero-aft-amr, amr-plus-k31-resid, tobit-amr, or tobit-re)"
        );
    }
    if let Some(cfg) = program {
        anyhow::ensure!(
            cfg.tables.is_dir(),
            "--exp-mic-program-tables {} is not a directory",
            cfg.tables.display()
        );
        if let Some(ref version) = cfg.catalog_version {
            anyhow::ensure!(
                !version.trim().is_empty(),
                "--exp-mic-program-version must be non-empty"
            );
        }
    }
    Ok(())
}

/// Validates `--exp-mic-site-file` and `--exp-mic-quality-file` against the
/// requested MIC arms before loading species inputs.
pub fn validate_mic_tobit_re_config(
    arms: &[micplan::Arm],
    re: Option<&MicTobitReConfig>,
) -> Result<()> {
    let Some(cfg) = re else {
        return Ok(());
    };
    if cfg.site_file.is_none() && cfg.quality_file.is_none() {
        return Ok(());
    }
    anyhow::ensure!(
        arms.contains(&micplan::Arm::TobitRe),
        "--exp-mic-site-file and --exp-mic-quality-file require the tobit-re arm"
    );
    if let Some(ref p) = cfg.site_file {
        anyhow::ensure!(
            p.is_file(),
            "--exp-mic-site-file {} is not a file",
            p.display()
        );
    }
    if let Some(ref p) = cfg.quality_file {
        anyhow::ensure!(
            p.is_file(),
            "--exp-mic-quality-file {} is not a file",
            p.display()
        );
    }
    Ok(())
}

fn validate_program_genome_id(id: &str) -> Result<()> {
    let file_name = format!("{id}.tsv");
    let mut components = std::path::Path::new(&file_name).components();
    let single_normal = matches!(
        (components.next(), components.next()),
        (Some(std::path::Component::Normal(_)), None)
    );
    anyhow::ensure!(
        !id.is_empty()
            && id != "."
            && id != ".."
            && !id.contains('/')
            && !id.contains('\\')
            && !id.contains(':')
            && !id.contains('\0')
            && single_normal,
        "invalid cohort genome id for program table lookup"
    );
    Ok(())
}

fn update_len_prefixed(ctx: &mut ring::digest::Context, bytes: &[u8]) {
    ctx.update(&(bytes.len() as u64).to_le_bytes());
    ctx.update(bytes);
}

/// Loads AMRFinderPlus per-genome tables for a cohort in a single pass per
/// file, hashes the exact raw bytes with SHA-256, parses calls from the same
/// buffer via `input_arms::read_table`, and builds the label-free program matrix.
/// Stops, naming the file, on a link, a carriage return with no line feed
/// after it and a table that is not UTF-8. A missing table stops it too,
/// naming the directory and how many cohort genomes have no table. A
/// header-only table is a genome with no call, as AMRFinderPlus writes one.
fn load_mic_program_block(
    cfg: &MicProgramConfig,
    sample_ids: &[String],
    min_support: u32,
) -> Result<(BitMatrix, MicProgramInputs)> {
    anyhow::ensure!(
        cfg.tables.is_dir(),
        "--exp-mic-program-tables {} is not a directory",
        cfg.tables.display()
    );
    let catalog_version_sha256 = match &cfg.catalog_version {
        Some(v) => {
            let trimmed = v.trim();
            anyhow::ensure!(
                !trimmed.is_empty(),
                "--exp-mic-program-version must be non-empty"
            );
            let digest = ring::digest::digest(&ring::digest::SHA256, trimmed.as_bytes());
            Some(
                digest
                    .as_ref()
                    .iter()
                    .map(|b| format!("{b:02x}"))
                    .collect::<String>(),
            )
        }
        None => None,
    };
    for id in sample_ids {
        validate_program_genome_id(id)?;
    }
    let missing = sample_ids
        .iter()
        .filter(|id| !cfg.tables.join(format!("{id}.tsv")).is_file())
        .count();
    if missing > 0 {
        anyhow::bail!(
            "{missing} of {} cohort genomes have no program table in {}; the arm fills no row",
            sample_ids.len(),
            cfg.tables.display()
        );
    }
    let mut order: Vec<usize> = (0..sample_ids.len()).collect();
    order.sort_unstable_by(|&a, &b| sample_ids[a].cmp(&sample_ids[b]));
    let mut ctx = ring::digest::Context::new(&ring::digest::SHA256);
    update_len_prefixed(&mut ctx, cfg.column.name().as_bytes());
    update_len_prefixed(&mut ctx, cfg.rows.name().as_bytes());
    let mut calls: Vec<BTreeSet<String>> = vec![BTreeSet::new(); sample_ids.len()];
    for idx in order {
        let id = &sample_ids[idx];
        let path = cfg.tables.join(format!("{id}.tsv"));
        let kind = std::fs::symlink_metadata(&path)
            .with_context(|| format!("read {}", path.display()))?
            .file_type();
        anyhow::ensure!(
            !kind.is_symlink(),
            "program table {} is a link; give the table itself",
            path.display()
        );
        let raw = std::fs::read(&path).with_context(|| format!("read {}", path.display()))?;
        anyhow::ensure!(
            !raw.iter()
                .enumerate()
                .any(|(i, &b)| b == b'\r' && raw.get(i + 1) != Some(&b'\n')),
            "program table {} has a carriage return with no line feed after it",
            path.display()
        );
        update_len_prefixed(&mut ctx, id.as_bytes());
        update_len_prefixed(&mut ctx, &raw);
        let text =
            String::from_utf8(raw).with_context(|| format!("read UTF-8 {}", path.display()))?;
        calls[idx] = crate::input_arms::read_table(&text, cfg.column, cfg.rows)
            .with_context(|| format!("table {}", path.display()))?;
    }
    let digest = ctx.finish();
    let tables_sha256: String = digest.as_ref().iter().map(|b| format!("{b:02x}")).collect();
    let block = crate::input_arms::program_block(&calls, min_support);
    let inputs = MicProgramInputs {
        column: cfg.column.name().to_string(),
        rows: cfg.rows.name().to_string(),
        tables_read: calls.len(),
        tables_sha256,
        program_names_seen: block.seen,
        program_names_out_of_range: block.out_of_range,
        program_names_collapsed: block.collapsed,
        program_rows: block.x.rows,
        catalog_version_sha256,
    };
    Ok((block.x, inputs))
}

fn load_mic_program_b01_block(
    cfg: &MicProgramConfig,
    sample_ids: &[String],
    min_support: u32,
    species_slug: &str,
    drug: &str,
    catalog_hits: &HashMap<String, Vec<catalog::FamilyHit>>,
) -> Result<BitMatrix> {
    let drug_rule = catalog::drug_rule(drug);
    let mut calls: Vec<BTreeSet<String>> = vec![BTreeSet::new(); sample_ids.len()];
    for (idx, id) in sample_ids.iter().enumerate() {
        let path = cfg.tables.join(format!("{id}.tsv"));
        let raw = std::fs::read(&path).with_context(|| format!("read {}", path.display()))?;
        let text =
            String::from_utf8(raw).with_context(|| format!("read UTF-8 {}", path.display()))?;
        let mut set = crate::input_arms::read_table_b01(&text, cfg.rows, species_slug, drug)
            .with_context(|| format!("table {}", path.display()))?;
        if let Some(ref rule) = drug_rule {
            let hits = catalog_hits.get(id).map(Vec::as_slice).unwrap_or(&[]);
            if catalog::explain_v2(rule, hits, species_slug, drug).0 {
                set.insert("rule::catalog_known_gene_v2".to_string());
            }
        }
        calls[idx] = set;
    }
    Ok(crate::input_arms::program_block(&calls, min_support).x)
}

/// Loads a genome-to-study/BioProject mapping from JSONL (plain or `.gz`,
/// including multi-member `.gz`, reading `genome_id` and
/// `bioproject_accession` / `study` / `group` with BV-BRC `value_text`
/// semantics) or strict two-column TSV (`genome_id\tgroup`, skipping an
/// optional header on the first non-empty line). One U+FEFF at the start of
/// the file is taken off before the format check. Stops, naming the file
/// and the line, on a malformed row, on a row whose group is blank, null or
/// missing, and on conflicting duplicate `genome_id` entries; stops on an
/// empty mapping.
fn load_study_groups(path: &std::path::Path) -> Result<HashMap<String, String>> {
    use std::io::{BufRead, BufReader};
    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
    {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let insert_unique = |map: &mut HashMap<String, String>,
                         line_no: usize,
                         id: String,
                         group: String|
     -> Result<()> {
        if let Some(prev) = map.insert(id.clone(), group.clone()) {
            anyhow::ensure!(
                prev == group,
                "{} line {line_no}: conflicting group for genome_id {id:?}: {prev:?} vs {group:?}",
                path.display()
            );
        }
        Ok(())
    };
    let mut map = HashMap::new();
    let mut jsonl = None;
    let mut first_non_empty = true;
    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let mut line = line.with_context(|| format!("read {} line {line_no}", path.display()))?;
        if idx == 0 && line.starts_with('\u{feff}') {
            line.drain(..'\u{feff}'.len_utf8());
        }
        let raw = line.trim_end_matches(&['\r', '\n'][..]);
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let is_first = std::mem::replace(&mut first_non_empty, false);
        if *jsonl.get_or_insert_with(|| trimmed.starts_with('{')) {
            let v: serde_json::Value = serde_json::from_str(trimmed)
                .with_context(|| format!("parse {} line {line_no}", path.display()))?;
            let id = v
                .get("genome_id")
                .cloned()
                .and_then(crate::bvbrc::value_text)
                .with_context(|| format!("{} line {line_no}: missing genome_id", path.display()))?;
            let g = ["bioproject_accession", "study", "group"]
                .into_iter()
                .find_map(|k| v.get(k).cloned().and_then(crate::bvbrc::value_text))
                .with_context(|| {
                    format!(
                        "{} line {line_no}: empty group (bioproject_accession, study and group are blank, null or missing)",
                        path.display()
                    )
                })?;
            insert_unique(&mut map, line_no, id, g)?;
        } else {
            let cols: Vec<&str> = raw.split('\t').collect();
            anyhow::ensure!(
                cols.len() == 2,
                "{} line {line_no}: expected 2 tab-separated columns, got {}",
                path.display(),
                cols.len()
            );
            let (id, group) = (cols[0].trim(), cols[1].trim());
            anyhow::ensure!(
                !id.is_empty() && !group.is_empty(),
                "{} line {line_no}: empty genome_id or group",
                path.display()
            );
            if is_first && id.eq_ignore_ascii_case("genome_id") {
                continue;
            }
            insert_unique(&mut map, line_no, id.to_string(), group.to_string())?;
        }
    }
    anyhow::ensure!(
        !map.is_empty(),
        "{}: no genome-to-study group entries found",
        path.display()
    );
    Ok(map)
}

/// Extracts non-empty `bioproject_accession` labels for `sample_ids` from
/// `genomes.jsonl` metadata.
fn cohort_bioprojects(
    sample_ids: &[String],
    genomes: &HashMap<String, GenomeRecord>,
) -> HashMap<String, String> {
    sample_ids
        .iter()
        .filter_map(|id| {
            genomes
                .get(id)
                .and_then(|g| g.bioproject_accession.as_deref())
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(|bp| (id.clone(), bp.to_string()))
        })
        .collect()
}

/// Maps cohort `sample_ids` to deterministic base group ids from a study /
/// BioProject map: shared non-empty labels share an id; missing labels get
/// distinct singleton ids (`docs/study-split.md`).
fn study_base_groups(sample_ids: &[String], by_id: &HashMap<String, String>) -> Vec<u32> {
    let mut ids_by_label: BTreeMap<&str, u32> = BTreeMap::new();
    let mut next_id = 0u32;
    sample_ids
        .iter()
        .map(
            |gid| match by_id.get(gid).map(|s| s.trim()).filter(|s| !s.is_empty()) {
                Some(label) => *ids_by_label.entry(label).or_insert_with(|| {
                    let id = next_id;
                    next_id += 1;
                    id
                }),
                None => {
                    let id = next_id;
                    next_id += 1;
                    id
                }
            },
        )
        .collect()
}

/// Loads a genome-to-label mapping (site/plate or quality tier) from JSONL
/// (plain or `.gz`, reading `genome_id` and the first present key in `keys`) or
/// strict two-column TSV (`genome_id\tvalue`, skipping an optional header).
fn load_genome_label_map(
    path: &std::path::Path,
    keys: &[&str],
    kind: &str,
) -> Result<HashMap<String, String>> {
    use std::io::{BufRead, BufReader};
    let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
    {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    };
    let insert_unique = |map: &mut HashMap<String, String>,
                         line_no: usize,
                         id: String,
                         val: String|
     -> Result<()> {
        if let Some(prev) = map.insert(id.clone(), val.clone()) {
            anyhow::ensure!(
                prev == val,
                "{} line {line_no}: conflicting {kind} for genome_id {id:?}: {prev:?} vs {val:?}",
                path.display()
            );
        }
        Ok(())
    };
    let mut map = HashMap::new();
    let mut jsonl = None;
    let mut first_non_empty = true;
    for (idx, line) in reader.lines().enumerate() {
        let line_no = idx + 1;
        let mut line = line.with_context(|| format!("read {} line {line_no}", path.display()))?;
        if idx == 0 && line.starts_with('\u{feff}') {
            line.drain(..'\u{feff}'.len_utf8());
        }
        let raw = line.trim_end_matches(&['\r', '\n'][..]);
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            continue;
        }
        let is_first = std::mem::replace(&mut first_non_empty, false);
        if *jsonl.get_or_insert_with(|| trimmed.starts_with('{')) {
            let v: serde_json::Value = serde_json::from_str(trimmed)
                .with_context(|| format!("parse {} line {line_no}", path.display()))?;
            let id = v
                .get("genome_id")
                .cloned()
                .and_then(crate::bvbrc::value_text)
                .with_context(|| format!("{} line {line_no}: missing genome_id", path.display()))?;
            let label = keys
                .iter()
                .find_map(|k| {
                    v.get(*k).and_then(|val| {
                        crate::bvbrc::value_text(val.clone())
                            .or_else(|| val.as_u64().map(|n| n.to_string()))
                            .or_else(|| val.as_i64().map(|n| n.to_string()))
                    })
                })
                .with_context(|| {
                    format!(
                        "{} line {line_no}: missing {kind} (expected one of {:?})",
                        path.display(),
                        keys
                    )
                })?;
            insert_unique(&mut map, line_no, id, label)?;
        } else {
            let cols: Vec<&str> = raw.split('\t').collect();
            anyhow::ensure!(
                cols.len() == 2,
                "{} line {line_no}: expected 2 tab-separated columns, got {}",
                path.display(),
                cols.len()
            );
            let (id, val) = (cols[0].trim(), cols[1].trim());
            anyhow::ensure!(
                !id.is_empty() && !val.is_empty(),
                "{} line {line_no}: empty genome_id or {kind}",
                path.display()
            );
            if is_first && id.eq_ignore_ascii_case("genome_id") {
                continue;
            }
            insert_unique(&mut map, line_no, id.to_string(), val.to_string())?;
        }
    }
    anyhow::ensure!(
        !map.is_empty(),
        "{}: no genome-to-{kind} entries found",
        path.display()
    );
    Ok(map)
}

/// Maps cohort `sample_ids` to deterministic site IDs `0..` (shared labels share
/// an id; any unmatched genomes share a single trailing unassigned bucket).
fn map_site_ids(sample_ids: &[String], by_id: &HashMap<String, String>) -> Vec<usize> {
    let mut labels: BTreeSet<&str> = BTreeSet::new();
    for gid in sample_ids {
        if let Some(lbl) = by_id.get(gid).map(|s| s.trim()).filter(|s| !s.is_empty()) {
            labels.insert(lbl);
        }
    }
    let id_of: BTreeMap<&str, usize> = labels
        .into_iter()
        .enumerate()
        .map(|(idx, lbl)| (lbl, idx))
        .collect();
    let fallback = id_of.len();
    sample_ids
        .iter()
        .map(|gid| {
            by_id
                .get(gid)
                .map(|s| s.trim())
                .and_then(|lbl| id_of.get(lbl).copied())
                .unwrap_or(fallback)
        })
        .collect()
}

/// Maps cohort `sample_ids` to deterministic assay quality codes `0..` (preserving
/// numeric order when all matched labels parse as `usize`, otherwise sorting
/// lexicographically; unmatched genomes share a trailing bucket).
fn map_quality_codes(sample_ids: &[String], by_id: &HashMap<String, String>) -> Vec<usize> {
    let mut labels: BTreeSet<&str> = BTreeSet::new();
    for gid in sample_ids {
        if let Some(lbl) = by_id.get(gid).map(|s| s.trim()).filter(|s| !s.is_empty()) {
            labels.insert(lbl);
        }
    }
    let all_numeric = !labels.is_empty() && labels.iter().all(|s| s.parse::<usize>().is_ok());
    let id_of: BTreeMap<&str, usize> = if all_numeric {
        let mut parsed: Vec<(usize, &str)> = labels
            .into_iter()
            .map(|s| (s.parse::<usize>().unwrap(), s))
            .collect();
        parsed.sort_unstable();
        parsed
            .into_iter()
            .enumerate()
            .map(|(idx, (_, s))| (s, idx))
            .collect()
    } else {
        labels
            .into_iter()
            .enumerate()
            .map(|(idx, s)| (s, idx))
            .collect()
    };
    let fallback = id_of.len();
    sample_ids
        .iter()
        .map(|gid| {
            by_id
                .get(gid)
                .map(|s| s.trim())
                .and_then(|lbl| id_of.get(lbl).copied())
                .unwrap_or(fallback)
        })
        .collect()
}

/// Where `grm learn --exp-mic` writes the result for a dataset and plan
/// name: `<dataset>.lineage-s<seed>.mic.json` or `<dataset>.<scheme>.mic.json`.
pub fn mic_plan_path(out: &std::path::Path, dataset: &str, plan: &str) -> std::path::PathBuf {
    out.join(format!("{dataset}.{plan}.mic.json"))
}

/// The arms on one plan, as a result. `refusal` makes the plan fit nothing.
#[allow(clippy::too_many_arguments)]
fn mic_plan_result(
    spec: &DatasetSpec,
    slug: &str,
    fingerprint: String,
    cfg: &EvalConfig,
    plan: MicPlan,
    arms: &[micplan::Arm],
    e: &EvalInputs,
    roles: &[eval::Role],
    folds: usize,
    refusal: Option<String>,
    grouping: Option<&micplan::HoldoutGrouping<'_>>,
    program_x: Option<&BitMatrix>,
    program_b01_x: Option<&BitMatrix>,
    program_inputs: Option<MicProgramInputs>,
    tobit_re: Option<&micplan::TobitReInputs<'_>>,
    started: Instant,
) -> MicPlanResult {
    let mics: Vec<Option<Mic>> = e.cohort.rows.iter().map(|p| p.mic).collect();
    let used: Vec<u32> = (0..roles.len())
        .filter(|&i| roles[i] != eval::Role::Unused)
        .map(|i| e.groups[i])
        .collect();
    let fit = match refusal {
        None => micplan::fit_plan_with_b01_options(
            &e.ds.x,
            &e.ds.y,
            &mics,
            roles,
            folds,
            e.min_support,
            cfg,
            arms,
            grouping,
            program_x,
            program_b01_x,
            tobit_re,
        ),
        Some(why) => micplan::refused(why, arms, &mics, roles),
    };
    MicPlanResult {
        format: micplan::FORMAT.into(),
        evaluation_revision: EVALUATION_REVISION,
        input_fingerprint: fingerprint,
        eval_config: cfg.clone(),
        id: spec.id.clone(),
        species_slug: slug.to_string(),
        antibiotic: spec.antibiotic.clone(),
        plan,
        arms: fit.arms.clone(),
        min_support: e.min_support,
        samples: roles.len(),
        resistant: e.resistant.iter().filter(|&&r| r).count(),
        n_groups: used.iter().collect::<BTreeSet<_>>().len(),
        class_check: micplan::class_check(&e.ds.y, roles, folds),
        n_mic: fit.n_mic,
        n_exact: fit.n_exact,
        tested: fit.tested(&mics, &e.ds.y),
        unavailable: fit.unavailable,
        released_unavailable: fit.released_unavailable,
        ordered_unavailable: fit.ordered_unavailable,
        median_unavailable: fit.median_unavailable,
        grouped_holdout_unavailable: fit.grouped_holdout_unavailable,
        censored_screen_unavailable: fit.censored_screen_unavailable,
        aft_unavailable: fit.aft_unavailable,
        aft_amr_unavailable: fit.aft_amr_unavailable,
        linear_aft_amr_unavailable: fit.linear_aft_amr_unavailable,
        hetero_aft_amr_unavailable: fit.hetero_aft_amr_unavailable,
        amr_plus_k31_resid_unavailable: fit.amr_plus_k31_resid_unavailable,
        tobit_unavailable: fit.tobit_unavailable,
        tobit_amr_unavailable: fit.tobit_amr_unavailable,
        tobit_re_unavailable: fit.tobit_re_unavailable,
        plate_clamped_sigma15_clip_unavailable: fit.plate_clamped_sigma15_clip_unavailable,
        censoradmet_auglag_unavailable: fit.censoradmet_auglag_unavailable,
        program_inputs,
        folds: fit.folds,
        seconds: started.elapsed().as_secs_f64(),
    }
}

/// `grm learn --exp-mic` without a fold file: the MIC arms on the lineage
/// split at `cfg.seed` for each of the species' datasets (or the named
/// subset), on the cohort, projection and lineages `analyze_dataset`
/// evaluates. Writes `mic_plan_path(out, dataset, "lineage-s<seed>")` and
/// nothing else. Every result it would write is checked first: one that
/// exists is refused unless `force`.
pub fn mic_plan_species(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    out: &std::path::Path,
) -> Result<Vec<std::path::PathBuf>> {
    mic_plan_species_with_options(layout, slug, only, force, cfg, arms, out, None)
}

/// `mic_plan_species` with optional AMRFinderPlus program-table options for
/// `aft-amr`, `linear-aft-amr`, `hetero-aft-amr`, `amr-plus-k31-resid`, `tobit-amr`, and `tobit-re`.
#[allow(clippy::too_many_arguments)]
pub fn mic_plan_species_with_options(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    out: &std::path::Path,
    program: Option<&MicProgramConfig>,
) -> Result<Vec<std::path::PathBuf>> {
    mic_plan_species_with_tobit_options(layout, slug, only, force, cfg, arms, out, program, None)
}

/// `mic_plan_species_with_options` with optional `--exp-mic-site-file` and
/// `--exp-mic-quality-file` inputs for `tobit-re`.
#[allow(clippy::too_many_arguments)]
pub fn mic_plan_species_with_tobit_options(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    out: &std::path::Path,
    program: Option<&MicProgramConfig>,
    tobit_re_cfg: Option<&MicTobitReConfig>,
) -> Result<Vec<std::path::PathBuf>> {
    validate_mic_program_config(arms, program)?;
    validate_mic_tobit_re_config(arms, tobit_re_cfg)?;
    let external_sites = tobit_re_cfg
        .and_then(|c| c.site_file.as_deref())
        .map(|p| {
            load_genome_label_map(
                p,
                &[
                    "site",
                    "plate",
                    "lab",
                    "bioproject_accession",
                    "study",
                    "group",
                ],
                "site",
            )
        })
        .transpose()?;
    let external_quality = tobit_re_cfg
        .and_then(|c| c.quality_file.as_deref())
        .map(|p| {
            load_genome_label_map(
                p,
                &[
                    "quality",
                    "quality_code",
                    "tier",
                    "method",
                    "platform",
                    "group",
                ],
                "quality",
            )
        })
        .transpose()?;
    let (input, catalog) = load_inputs(layout, slug)?;
    let digest = matrix_digest(&input.matrix);
    let specs: Vec<&DatasetSpec> = input
        .datasets
        .iter()
        .filter(|d| only.is_empty() || only.iter().any(|o| *o == d.antibiotic || *o == d.id))
        .collect();
    let plan = format!("lineage-s{}", cfg.seed);
    let paths: Vec<_> = specs
        .iter()
        .map(|s| mic_plan_path(out, &s.id, &plan))
        .collect();
    for path in &paths {
        anyhow::ensure!(
            force || !path.exists(),
            "{} exists; pass --force to replace it",
            path.display()
        );
    }
    std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
    let mut written = Vec::new();
    for (spec, path) in specs.into_iter().zip(paths) {
        let started = Instant::now();
        let fingerprint = input_fingerprint(&input, spec, catalog.as_ref(), cfg, digest);
        let Some(e) = eval_inputs(&input, spec)? else {
            eprintln!(
                "    {}: too few labeled genomes after download, skipped",
                spec.id
            );
            continue;
        };
        let sample_ids: Vec<String> = e.cohort.rows.iter().map(|p| p.genome_id.clone()).collect();
        let loaded_program = program
            .map(|pcfg| load_mic_program_block(pcfg, &sample_ids, e.min_support))
            .transpose()?;
        let need_b01 = arms.iter().any(|a| {
            matches!(
                a,
                micplan::Arm::OofAugLagEnsB01OrigVal
                    | micplan::Arm::OofAugLagEnsB01
                    | micplan::Arm::OofAugLagEnsB01K31Guarded
                    | micplan::Arm::OofAugLagEnsB01K31Shuffled
            )
        });
        let loaded_b01 = if need_b01 {
            program
                .map(|pcfg| {
                    load_mic_program_b01_block(
                        pcfg,
                        &sample_ids,
                        e.min_support,
                        slug,
                        &spec.antibiotic,
                        &input.hits,
                    )
                })
                .transpose()?
        } else {
            None
        };
        let site_ids_owned: Option<Vec<usize>> = if let Some(ref map) = external_sites {
            anyhow::ensure!(
                sample_ids.iter().any(|id| map.contains_key(id)),
                "site file {} matches 0 of {} cohort genomes for {}",
                tobit_re_cfg.unwrap().site_file.as_ref().unwrap().display(),
                sample_ids.len(),
                spec.id
            );
            Some(map_site_ids(&sample_ids, map))
        } else if arms.contains(&micplan::Arm::TobitRe) {
            let genome_bps: HashMap<String, String> = sample_ids
                .iter()
                .filter_map(|id| {
                    input
                        .genomes
                        .get(id)
                        .and_then(|g| g.bioproject_accession.as_deref())
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .map(|bp| (id.clone(), bp.to_string()))
                })
                .collect();
            (!genome_bps.is_empty()).then(|| map_site_ids(&sample_ids, &genome_bps))
        } else {
            None
        };
        let quality_codes_owned: Option<Vec<usize>> = if let Some(ref map) = external_quality {
            anyhow::ensure!(
                sample_ids.iter().any(|id| map.contains_key(id)),
                "quality file {} matches 0 of {} cohort genomes for {}",
                tobit_re_cfg
                    .unwrap()
                    .quality_file
                    .as_ref()
                    .unwrap()
                    .display(),
                sample_ids.len(),
                spec.id
            );
            Some(map_quality_codes(&sample_ids, map))
        } else {
            None
        };
        let tobit_re_inputs = (site_ids_owned.is_some() || quality_codes_owned.is_some())
            .then_some(micplan::TobitReInputs {
                site_ids: site_ids_owned.as_deref(),
                lineage_ids: None,
                quality_codes: quality_codes_owned.as_deref(),
            });
        let roles = micplan::lineage_roles(&e.ds.y, &e.groups, cfg);
        // The lineage split's own rules: `eval::check_split_plan`'s count of
        // lineages, and `eval::check_inputs`' rule that k-mer-identical
        // copies share a lineage, so that no fold tests a genome and trains
        // on its copy. `evaluate` stops on either; here the result says why.
        let split_copy = e.duplicates.iter().find_map(|g| {
            g.iter()
                .find(|&&i| e.groups[i] != e.groups[g[0]])
                .map(|&i| (g[0], i))
        });
        let refusal = if BTreeSet::from_iter(&e.groups).len() < cfg.folds * 2 {
            Some("fewer than twice as many lineages as folds".to_string())
        } else {
            split_copy.map(|(a, b)| {
                format!("k-mer-identical samples {a} and {b} are in different lineages")
            })
        };
        let grouping = micplan::HoldoutGrouping {
            primary: &e.groups,
            primary_unit: "lineage",
            primary_note: None,
            lineages: None,
            duplicates: &e.duplicates,
        };
        let (program_x, program_inputs) = match loaded_program {
            Some((px, info)) => (Some(px), Some(info)),
            None => (None, None),
        };
        let result = mic_plan_result(
            spec,
            slug,
            fingerprint,
            cfg,
            MicPlan::Lineage { seed: cfg.seed },
            arms,
            &e,
            &roles,
            cfg.folds,
            refusal,
            Some(&grouping),
            program_x.as_ref(),
            loaded_b01.as_ref(),
            program_inputs,
            tobit_re_inputs.as_ref(),
            started,
        );
        write_atomic(&path, &serde_json::to_vec(&result)?)?;
        eprintln!("    {}: MIC plan result in {:.1}s", spec.id, result.seconds);
        written.push(path);
    }
    Ok(written)
}

/// `grm learn --exp-mic --fold-file`: the MIC arms on the outer folds of the
/// fold file, for the dataset it names. The file, the cohort, the projection
/// at the floor of the genomes the file tests or trains, and the refusal of
/// a fold that tests a genome and trains on its copy are
/// `evaluate_fold_file`'s. Writes `mic_plan_path(out, dataset, scheme)` and
/// nothing else; an existing result is replaced only with `force`.
pub fn mic_plan_fold_file(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
) -> Result<std::path::PathBuf> {
    mic_plan_fold_file_with_groups(layout, slug, fold_file, out, force, cfg, arms, None)
}

/// `mic_plan_fold_file` with an optional study/BioProject group mapping file
/// (`--exp-mic-groups`). When supplied (or when `genomes.jsonl` carries
/// `bioproject_accession`), copy-connected study groups are kept whole in the
/// inner holdout of `grouped-holdout`, `censored-screen`, and `aft`; otherwise
/// multi-fold plans use copy-connected outer-fold groups with an explicit
/// fallback note (and single-training-block plans fall back to copy-connected
/// lineages).
#[allow(clippy::too_many_arguments)]
pub fn mic_plan_fold_file_with_groups(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    study_groups_path: Option<&std::path::Path>,
) -> Result<std::path::PathBuf> {
    mic_plan_fold_file_with_options(
        layout,
        slug,
        fold_file,
        out,
        force,
        cfg,
        arms,
        study_groups_path,
        None,
    )
}

/// `mic_plan_fold_file_with_groups` with optional AMRFinderPlus program-table
/// options for `aft-amr`, `linear-aft-amr`, `hetero-aft-amr`,
/// `amr-plus-k31-resid`, `tobit-amr`, and `tobit-re`.
#[allow(clippy::too_many_arguments)]
pub fn mic_plan_fold_file_with_options(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    study_groups_path: Option<&std::path::Path>,
    program: Option<&MicProgramConfig>,
) -> Result<std::path::PathBuf> {
    mic_plan_fold_file_with_tobit_options(
        layout,
        slug,
        fold_file,
        out,
        force,
        cfg,
        arms,
        study_groups_path,
        program,
        None,
    )
}

/// `mic_plan_fold_file_with_options` with optional `--exp-mic-site-file` and
/// `--exp-mic-quality-file` inputs for `tobit-re`.
#[allow(clippy::too_many_arguments)]
pub fn mic_plan_fold_file_with_tobit_options(
    layout: &Layout,
    slug: &str,
    fold_file: &std::path::Path,
    out: &std::path::Path,
    force: bool,
    cfg: &EvalConfig,
    arms: &[micplan::Arm],
    study_groups_path: Option<&std::path::Path>,
    program: Option<&MicProgramConfig>,
    tobit_re_cfg: Option<&MicTobitReConfig>,
) -> Result<std::path::PathBuf> {
    validate_mic_program_config(arms, program)?;
    validate_mic_tobit_re_config(arms, tobit_re_cfg)?;
    let started = Instant::now();
    let loaded = crate::learn::foldfile::load(fold_file)?;
    let external_groups = study_groups_path.map(load_study_groups).transpose()?;
    let external_sites = tobit_re_cfg
        .and_then(|c| c.site_file.as_deref())
        .map(|p| {
            load_genome_label_map(
                p,
                &[
                    "site",
                    "plate",
                    "lab",
                    "bioproject_accession",
                    "study",
                    "group",
                ],
                "site",
            )
        })
        .transpose()?;
    let external_quality = tobit_re_cfg
        .and_then(|c| c.quality_file.as_deref())
        .map(|p| {
            load_genome_label_map(
                p,
                &[
                    "quality",
                    "quality_code",
                    "tier",
                    "method",
                    "platform",
                    "group",
                ],
                "quality",
            )
        })
        .transpose()?;
    let (input, catalog) = load_inputs(layout, slug)?;
    let file = &loaded.file;
    let spec = input
        .datasets
        .iter()
        .find(|d| d.id == file.dataset)
        .with_context(|| {
            format!(
                "fold file {}: {:?} is not a dataset of {slug}",
                fold_file.display(),
                file.dataset
            )
        })?;
    let path = mic_plan_path(out, &spec.id, &file.scheme);
    anyhow::ensure!(
        force || !path.exists(),
        "{} exists; pass --force to replace it",
        path.display()
    );
    let fingerprint = input_fingerprint(
        &input,
        spec,
        catalog.as_ref(),
        cfg,
        matrix_digest(&input.matrix),
    );
    let c = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
    anyhow::ensure!(
        c.meets_min_class,
        "{}: too few labeled genomes after download",
        spec.id
    );
    let sample_ids: Vec<String> = c.rows.iter().map(|p| p.genome_id.clone()).collect();
    let roles = file
        .roles(&spec.id, &sample_ids)
        .with_context(|| format!("fold file {}", fold_file.display()))?;
    let e = project_cohort(
        &input,
        c,
        eval::supplied_support_floor(&roles),
        &spec.id,
        &file.scheme,
    )?;
    for group in &e.duplicates {
        for f in 0..file.folds() {
            let tested = group.iter().find(|&&i| roles[i] == eval::Role::Test(f));
            let trained = group.iter().find(|&&i| match roles[i] {
                eval::Role::Test(g) => g != f,
                eval::Role::Train => true,
                eval::Role::Unused => false,
            });
            if let (Some(&a), Some(&b)) = (tested, trained) {
                anyhow::bail!(
                    "fold file {}: test fold {f} tests genome {} and trains on genome {}, its k-mer-identical copy; test both in one fold or list one under unused",
                    fold_file.display(),
                    sample_ids[a],
                    sample_ids[b]
                );
            }
        }
    }
    let loaded_program = program
        .map(|pcfg| load_mic_program_block(pcfg, &sample_ids, e.min_support))
        .transpose()?;
    let need_b01 = arms.iter().any(|a| {
        matches!(
            a,
            micplan::Arm::OofAugLagEnsB01OrigVal
                | micplan::Arm::OofAugLagEnsB01
                | micplan::Arm::OofAugLagEnsB01K31Guarded
                | micplan::Arm::OofAugLagEnsB01K31Shuffled
        )
    });
    let loaded_b01 = if need_b01 {
        program
            .map(|pcfg| {
                load_mic_program_b01_block(
                    pcfg,
                    &sample_ids,
                    e.min_support,
                    slug,
                    &spec.antibiotic,
                    &input.hits,
                )
            })
            .transpose()?
    } else {
        None
    };
    let site_ids_owned: Option<Vec<usize>> = if let Some(ref map) = external_sites {
        anyhow::ensure!(
            sample_ids.iter().any(|id| map.contains_key(id)),
            "site file {} matches 0 of {} cohort genomes for {}",
            tobit_re_cfg.unwrap().site_file.as_ref().unwrap().display(),
            sample_ids.len(),
            spec.id
        );
        Some(map_site_ids(&sample_ids, map))
    } else {
        None
    };
    let quality_codes_owned: Option<Vec<usize>> = if let Some(ref map) = external_quality {
        anyhow::ensure!(
            sample_ids.iter().any(|id| map.contains_key(id)),
            "quality file {} matches 0 of {} cohort genomes for {}",
            tobit_re_cfg
                .unwrap()
                .quality_file
                .as_ref()
                .unwrap()
                .display(),
            sample_ids.len(),
            spec.id
        );
        Some(map_quality_codes(&sample_ids, map))
    } else {
        None
    };
    let tobit_re_inputs = (site_ids_owned.is_some() || quality_codes_owned.is_some()).then_some(
        micplan::TobitReInputs {
            site_ids: site_ids_owned.as_deref(),
            lineage_ids: None,
            quality_codes: quality_codes_owned.as_deref(),
        },
    );
    let genome_bioprojects = cohort_bioprojects(&sample_ids, &input.genomes);
    let (primary_groups, primary_unit, primary_note) = if let Some(ref map) = external_groups {
        anyhow::ensure!(
            sample_ids.iter().any(|id| map.contains_key(id)),
            "study groups file {} matches 0 of {} cohort genomes for {}",
            study_groups_path.unwrap().display(),
            sample_ids.len(),
            spec.id
        );
        (study_base_groups(&sample_ids, map), "study", None)
    } else if !genome_bioprojects.is_empty() {
        (
            study_base_groups(&sample_ids, &genome_bioprojects),
            "study",
            None,
        )
    } else if file.folds() >= 2 && roles.iter().all(|r| !matches!(r, eval::Role::Train)) {
        let ids: Vec<u32> = roles
            .iter()
            .map(|r| match r {
                eval::Role::Test(f) => *f as u32,
                eval::Role::Train => file.folds() as u32,
                eval::Role::Unused => (file.folds() + 1) as u32,
            })
            .collect();
        (ids, "outer-fold", Some("no_study_groups_used_outer_folds"))
    } else {
        (
            e.groups.clone(),
            "lineage",
            Some("no_study_groups_used_lineages"),
        )
    };
    let grouping = micplan::HoldoutGrouping {
        primary: &primary_groups,
        primary_unit,
        primary_note,
        lineages: Some(&e.groups),
        duplicates: &e.duplicates,
    };
    let (program_x, program_inputs) = match loaded_program {
        Some((px, info)) => (Some(px), Some(info)),
        None => (None, None),
    };
    let result = mic_plan_result(
        spec,
        slug,
        fingerprint,
        cfg,
        MicPlan::FoldFile {
            scheme: file.scheme.clone(),
            fold_file_sha256: loaded.sha256.clone(),
        },
        arms,
        &e,
        &roles,
        file.folds(),
        None,
        Some(&grouping),
        program_x.as_ref(),
        loaded_b01.as_ref(),
        program_inputs,
        tobit_re_inputs.as_ref(),
        started,
    );
    std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
    write_atomic(&path, &serde_json::to_vec(&result)?)?;
    Ok(path)
}

/// Where `grm learn --exp-delta-mic` writes the sister-clade ΔMIC result for
/// one dataset: `<out>/<dataset>.delta_mic.json`.
pub fn delta_mic_path(out: &std::path::Path, dataset: &str) -> std::path::PathBuf {
    out.join(format!("{dataset}.delta_mic.json"))
}

/// What `grm learn --exp-delta-mic` writes for one dataset
/// (`learn::delta_mic_sister`). It is not a dataset report: no report is read
/// or written, `grm report` does not read it, and `EVALUATION_REVISION` stays
/// 14. Holds no genome IDs.
#[derive(Clone, Debug, Serialize)]
pub struct DeltaMicDatasetResult {
    /// `delta_mic_sister::CONTRACT` (`"grm-delta-mic-sister-v1"`).
    pub contract: &'static str,
    pub evaluation_revision: u32,
    pub input_fingerprint: String,
    pub id: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub samples_cohort: usize,
    pub samples_with_mic: usize,
    pub n_tips: usize,
    pub n_features: usize,
    /// `"newick"` when `--exp-tree` is supplied, else `"upgma-jaccard"`.
    pub tree_source: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resolved_polytomies: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lab_id_map: Option<BTreeMap<u32, String>>,
    pub config: crate::learn::delta_mic_sister::DeltaMicConfig,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unavailable: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub report: Option<crate::learn::delta_mic_sister::DeltaMicReport>,
    pub seconds: f64,
}

/// `grm learn --exp-delta-mic`: runs the sister-clade interval-censored ΔMIC
/// test (`learn::delta_mic_sister`) for each dataset of `slug` (or `only`),
/// filtering each cohort strictly to genomes with curated MICs, aligning to
/// `tree_path` (Newick) when provided or building a rooted binary UPGMA tree
/// from the active MIC cohort's projected genotype matrix, and writing
/// `<out>/<dataset>.delta_mic.json`. Does not alter any report or existing
/// `micplan` output; refuses to overwrite existing files unless `force`.
#[allow(clippy::too_many_arguments)]
pub fn delta_mic_species(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    out: &std::path::Path,
    tree_path: Option<&std::path::Path>,
    lab_file: Option<&std::path::Path>,
) -> Result<Vec<std::path::PathBuf>> {
    use crate::learn::delta_mic_sister::{self, DeltaMicConfig, MicInterval, MicObservation};
    use crate::learn::phylogeny::{self, DistanceMetric};

    // Validate external inputs before loading species matrices or creating output.
    let parsed_tree = tree_path.map(phylogeny::load_newick).transpose()?;
    let lab_records = lab_file.map(delta_mic_sister::load_lab_file).transpose()?;

    let (input, catalog) = load_inputs(layout, slug)?;
    let digest = matrix_digest(&input.matrix);
    let specs: Vec<&DatasetSpec> = input
        .datasets
        .iter()
        .filter(|d| only.is_empty() || only.iter().any(|o| *o == d.antibiotic || *o == d.id))
        .collect();
    let paths: Vec<_> = specs.iter().map(|s| delta_mic_path(out, &s.id)).collect();
    for path in &paths {
        anyhow::ensure!(
            force || !path.exists(),
            "{} exists; pass --force to replace it",
            path.display()
        );
    }
    std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;

    let mut written = Vec::new();
    for (spec, path) in specs.into_iter().zip(paths) {
        let started = Instant::now();
        let fingerprint = input_fingerprint(&input, spec, catalog.as_ref(), cfg, digest);
        let Some(e) = eval_inputs(&input, spec)? else {
            eprintln!(
                "    {}: too few labeled genomes after download, skipped",
                spec.id
            );
            continue;
        };

        let samples_cohort = e.cohort.rows.len();
        let mic_indices: Vec<usize> = e
            .cohort
            .rows
            .iter()
            .enumerate()
            .filter_map(|(i, p)| p.mic.map(|_| i))
            .collect();
        let dm_config = DeltaMicConfig::default();
        let n_features = e.ds.x.rows;

        let result = if mic_indices.len() < 2 {
            DeltaMicDatasetResult {
                contract: delta_mic_sister::CONTRACT,
                evaluation_revision: EVALUATION_REVISION,
                input_fingerprint: fingerprint,
                id: spec.id.clone(),
                species_slug: slug.to_string(),
                antibiotic: spec.antibiotic.clone(),
                samples_cohort,
                samples_with_mic: mic_indices.len(),
                n_tips: 0,
                n_features,
                tree_source: if parsed_tree.is_some() {
                    "newick".to_string()
                } else {
                    DistanceMetric::Jaccard.name().to_string()
                },
                resolved_polytomies: parsed_tree.as_ref().map(|t| t.resolved_polytomies),
                lab_id_map: None,
                config: dm_config,
                unavailable: Some(format!(
                    "fewer than 2 cohort genomes have a curated MIC ({})",
                    mic_indices.len()
                )),
                report: None,
                seconds: started.elapsed().as_secs_f64(),
            }
        } else {
            let active_mask = Bits::from_indices(e.ds.x.cols, mic_indices.iter().copied());
            let mut sub_x = BitMatrix::with_cols(mic_indices.len());
            for f in 0..e.ds.x.rows {
                let row = e.ds.x.row(f);
                let b = Bits::from_indices(
                    mic_indices.len(),
                    mic_indices
                        .iter()
                        .enumerate()
                        .filter_map(|(j, &col)| crate::bits::get(row, col).then_some(j)),
                );
                sub_x.push_row(b.words());
            }

            let tree_outcome = if let Some(ref parsed) = parsed_tree {
                let sample_ids: Vec<String> = mic_indices
                    .iter()
                    .map(|&i| e.cohort.rows[i].genome_id.clone())
                    .collect();
                let aligned = parsed
                    .align_samples(&sample_ids)
                    .with_context(|| format!("{}: align MIC cohort to --exp-tree", spec.id))?;
                Ok((
                    aligned.tree,
                    aligned.sample_tips,
                    "newick".to_string(),
                    Some(parsed.resolved_polytomies),
                ))
            } else {
                phylogeny::upgma_tree_from_bitmatrix(&e.ds.x, &active_mask, DistanceMetric::Jaccard)
                    .map(|upgma| {
                        let tips: Vec<usize> = mic_indices
                            .iter()
                            .map(|&col| {
                                upgma.sample_to_tip[col].expect("active MIC sample must have a tip")
                            })
                            .collect();
                        (upgma.tree, tips, upgma.metric.name().to_string(), None)
                    })
            };

            match tree_outcome {
                Err(why) => DeltaMicDatasetResult {
                    contract: delta_mic_sister::CONTRACT,
                    evaluation_revision: EVALUATION_REVISION,
                    input_fingerprint: fingerprint,
                    id: spec.id.clone(),
                    species_slug: slug.to_string(),
                    antibiotic: spec.antibiotic.clone(),
                    samples_cohort,
                    samples_with_mic: mic_indices.len(),
                    n_tips: 0,
                    n_features,
                    tree_source: DistanceMetric::Jaccard.name().to_string(),
                    resolved_polytomies: None,
                    lab_id_map: None,
                    config: dm_config,
                    unavailable: Some(format!("{why:#}")),
                    report: None,
                    seconds: started.elapsed().as_secs_f64(),
                },
                Ok((tree, sample_tips, tree_source, resolved_polytomies)) => {
                    let raw_labs: Vec<Option<String>> = mic_indices
                        .iter()
                        .map(|&i| {
                            lab_records
                                .as_ref()
                                .and_then(|m| m.get(&e.cohort.rows[i].genome_id))
                                .and_then(|r| r.lab_id.clone())
                        })
                        .collect();
                    let (lab_ids, lab_id_map) = delta_mic_sister::resolve_lab_ids(&raw_labs);
                    let observations: Vec<MicObservation> = mic_indices
                        .iter()
                        .enumerate()
                        .map(|(j, &i)| {
                            let mic = MicInterval::from_mic(
                                e.cohort.rows[i].mic.expect("filtered to MIC samples"),
                            );
                            let rep2 = lab_records
                                .as_ref()
                                .and_then(|m| m.get(&e.cohort.rows[i].genome_id))
                                .and_then(|r| r.rep2);
                            MicObservation {
                                tip: sample_tips[j],
                                mic,
                                rep2,
                                lab_id: lab_ids[j],
                            }
                        })
                        .collect();
                    let n_tips = tree.n_tips();
                    match delta_mic_sister::analyze(&tree, &sub_x, &observations, &dm_config) {
                        Ok(report) => DeltaMicDatasetResult {
                            contract: delta_mic_sister::CONTRACT,
                            evaluation_revision: EVALUATION_REVISION,
                            input_fingerprint: fingerprint,
                            id: spec.id.clone(),
                            species_slug: slug.to_string(),
                            antibiotic: spec.antibiotic.clone(),
                            samples_cohort,
                            samples_with_mic: mic_indices.len(),
                            n_tips,
                            n_features,
                            tree_source,
                            resolved_polytomies,
                            lab_id_map,
                            config: dm_config,
                            unavailable: None,
                            report: Some(report),
                            seconds: started.elapsed().as_secs_f64(),
                        },
                        Err(why) => DeltaMicDatasetResult {
                            contract: delta_mic_sister::CONTRACT,
                            evaluation_revision: EVALUATION_REVISION,
                            input_fingerprint: fingerprint,
                            id: spec.id.clone(),
                            species_slug: slug.to_string(),
                            antibiotic: spec.antibiotic.clone(),
                            samples_cohort,
                            samples_with_mic: mic_indices.len(),
                            n_tips,
                            n_features,
                            tree_source,
                            resolved_polytomies,
                            lab_id_map,
                            config: dm_config,
                            unavailable: Some(format!("{why:#}")),
                            report: None,
                            seconds: started.elapsed().as_secs_f64(),
                        },
                    }
                }
            }
        };

        write_atomic(&path, &serde_json::to_vec(&result)?)?;
        eprintln!(
            "    {}: delta-mic result ({} MIC samples, {} tips) in {:.1}s",
            spec.id, result.samples_with_mic, result.n_tips, result.seconds
        );
        written.push(path);
    }
    Ok(written)
}

/// `grm learn --exp-cohort` (plan block C1 part B, docs/cohort-draw.md):
/// for every cohort file in `cohorts` (`cutoff::cohort_name`) whose dataset
/// is one of the species' (or of the named subset), the release's rule on
/// the cohort and the cohort's final models on the dataset's other genomes
/// (`cutoff::fit_cohort`), at `cfg.seed`. The cohort is the dataset's
/// cohort rows (`cohort`) the file lists, checked against the file
/// (`cutoff::cohort_rows`), projected at its own support floor; its
/// lineages and copy groups are the species'. Writes
/// `cutoff::result_path(out, dataset, r, draw, seed)` and nothing else. A
/// result that exists is kept unless `force`, so a restart fits only the
/// missing ones. A refused file still gets a result, which says why.
pub fn cohort_draw_species(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    cohorts: &std::path::Path,
    out: &std::path::Path,
) -> Result<(Vec<std::path::PathBuf>, usize)> {
    use crate::cutoff;
    let mut files: Vec<(String, usize, usize, std::path::PathBuf)> = Vec::new();
    for entry in
        std::fs::read_dir(cohorts).with_context(|| format!("read {}", cohorts.display()))?
    {
        let path = entry?.path();
        let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
            continue;
        };
        if let Some((d, r, j)) = cutoff::parse_cohort_name(name) {
            files.push((d, r, j, path));
        }
    }
    files.sort();
    let (input, catalog) = load_inputs(layout, slug)?;
    let digest = matrix_digest(&input.matrix);
    let release_cfg = EvalConfig {
        seed: EvalConfig::default().seed,
        ..cfg.clone()
    };
    std::fs::create_dir_all(out).with_context(|| format!("create {}", out.display()))?;
    let (mut written, mut kept) = (Vec::new(), 0);
    for spec in input
        .datasets
        .iter()
        .filter(|d| only.is_empty() || only.iter().any(|o| *o == d.antibiotic || *o == d.id))
    {
        let mine: Vec<_> = files.iter().filter(|f| f.0 == spec.id).collect();
        if mine.is_empty() {
            continue;
        }
        let fingerprint = input_fingerprint(&input, spec, catalog.as_ref(), &release_cfg, digest);
        let c = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
        let ids: Vec<&str> = c.rows.iter().map(|p| p.genome_id.as_str()).collect();
        let resistant: Vec<bool> = c.rows.iter().map(|p| p.reported == Some(Call::R)).collect();
        let lineage: Vec<u32> = c
            .columns
            .iter()
            .map(|&col| input.structure.lineages.labels[col])
            .collect();
        let digests: Vec<&str> = c
            .columns
            .iter()
            .map(|&col| input.matrix.summary.kset_digests[col].as_str())
            .collect();
        for (_, r, draw, path) in mine {
            let target = cutoff::result_path(out, &spec.id, *r, *draw, cfg.seed);
            if target.exists() && !force {
                kept += 1;
                continue;
            }
            let started = Instant::now();
            let bytes = std::fs::read(path).with_context(|| format!("read {}", path.display()))?;
            let parsed: Result<cutoff::CohortFile> =
                serde_json::from_slice(&bytes).context("the cohort file is not a cohort");
            let rows = parsed.and_then(|f| {
                anyhow::ensure!(
                    (f.r, f.draw) == (*r, *draw),
                    "the cohort file's r and draw differ from its name's"
                );
                anyhow::ensure!(
                    c.meets_min_class,
                    "the dataset has a class short of its class minimum"
                );
                cutoff::cohort_rows(&f, &spec.id, &ids, &resistant, &lineage).map(|rows| (f, rows))
            });
            let mut result = cutoff::CohortResult {
                format: cutoff::FORMAT.into(),
                evaluation_revision: EVALUATION_REVISION,
                release_fingerprint: fingerprint.clone(),
                eval_config: cfg.clone(),
                id: spec.id.clone(),
                species_slug: slug.to_string(),
                antibiotic: spec.antibiotic.clone(),
                r: *r,
                draw: *draw,
                seed: cfg.seed,
                cohort_file_sha256: crate::research::sha256(&bytes),
                dataset: cutoff::Counts::of(resistant.iter().copied()),
                refused: None,
                cohort: None,
                scored: cutoff::Counts::default(),
                new_lineage: cutoff::Counts::default(),
                copies_left_out: cutoff::Counts::default(),
                estimates: vec![],
                truth: None,
                seconds: 0.0,
            };
            match rows {
                Err(e) => result.refused = Some(format!("{e:#}")),
                Ok((file, rows)) => {
                    let columns: Vec<usize> = rows.iter().map(|&i| c.columns[i]).collect();
                    let y: Vec<bool> = rows.iter().map(|&i| resistant[i]).collect();
                    let min_support = eval::support_floor(rows.len());
                    anyhow::ensure!(
                        input.matrix.summary.min_support <= min_support,
                        "the species matrix was built with min_support {} above the cohort's {min_support}",
                        input.matrix.summary.min_support
                    );
                    let ds = Dataset::project(&input.matrix, columns.clone(), &y, min_support);
                    let groups: Vec<u32> = rows.iter().map(|&i| lineage[i]).collect();
                    let duplicates = kset_duplicates(&columns, &input.matrix.summary.kset_digests);
                    let scored = cutoff::scored_set(&rows, &lineage, &digests);
                    let first = cutoff::lowest_patterns(&ds);
                    let scored_columns: Vec<usize> =
                        scored.rows.iter().map(|&i| c.columns[i]).collect();
                    let scored_x =
                        cutoff::feature_values(&input.matrix.patterns, &first, &scored_columns);
                    let scored_y: Vec<bool> = scored.rows.iter().map(|&i| resistant[i]).collect();
                    // The study plan's folds, in cohort row order.
                    let roles: Option<Vec<eval::Role>> = file.study_fold.as_ref().map(|folds| {
                        let fold_of: HashMap<&str, usize> = file
                            .genomes
                            .iter()
                            .map(String::as_str)
                            .zip(folds.iter().copied())
                            .collect();
                        rows.iter()
                            .map(|&i| eval::Role::Test(fold_of[ids[i]]))
                            .collect()
                    });
                    let fit = cutoff::fit_cohort(
                        &spec.id,
                        &cutoff::CohortInputs {
                            x: &ds.x,
                            y: &ds.y,
                            groups: &groups,
                            duplicates: &duplicates,
                            min_support,
                            study_roles: roles.as_deref(),
                            scored_x: &scored_x,
                            scored_y: &scored_y,
                            scored_new: &scored.new_lineage,
                        },
                        cfg,
                    );
                    result.cohort = Some(cutoff::CohortCounts {
                        samples: rows.len(),
                        resistant: y.iter().filter(|&&v| v).count(),
                        lineages: groups.iter().collect::<BTreeSet<_>>().len(),
                        copy_groups: duplicates.len(),
                        min_support,
                        features: ds.n_features(),
                    });
                    result.scored = cutoff::Counts::of(scored_y.iter().copied());
                    result.new_lineage = cutoff::Counts::of(
                        scored_y
                            .iter()
                            .zip(&scored.new_lineage)
                            .filter(|(_, n)| **n)
                            .map(|(&v, _)| v),
                    );
                    result.copies_left_out =
                        cutoff::Counts::of(scored.copies.iter().map(|&i| resistant[i]));
                    result.estimates = fit.estimates;
                    result.truth = Some(fit.truth);
                }
            }
            result.seconds = started.elapsed().as_secs_f64();
            write_atomic(&target, &serde_json::to_vec(&result)?)?;
            eprintln!(
                "    {} r{r} d{draw} s{}: cohort result in {:.1}s{}",
                spec.id,
                cfg.seed,
                result.seconds,
                if result.refused.is_some() {
                    ", refused"
                } else {
                    ""
                }
            );
            written.push(target);
        }
    }
    Ok((written, kept))
}

/// The samples whose genomes have the same kset digest, that is the same
/// canonical k-mer set: one ascending list of sample indices per group of two
/// or more, ordered by first member. `columns` holds each sample's matrix
/// column and `digests` each column's digest.
fn kset_duplicates(columns: &[usize], digests: &[String]) -> Vec<Vec<usize>> {
    let mut by_digest: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, &col) in columns.iter().enumerate() {
        by_digest.entry(digests[col].as_str()).or_default().push(i);
    }
    let mut groups: Vec<Vec<usize>> = by_digest.into_values().filter(|g| g.len() > 1).collect();
    groups.sort_unstable();
    groups
}

/// Runs only the lasso fits of each named dataset's evaluation
/// (`eval::lasso_only`), on the inputs, cohort, projection, and lineages
/// `analyze_dataset` would evaluate, after reporting each dataset's inputs and
/// input fingerprint. With `fit` false it reports the inputs alone.
/// `progress` sees each penalty point as it is solved. It reads `layout` and
/// writes nothing. The large-species lasso scan (`scripts/lasso-scan`) runs
/// it.
pub fn lasso_scan(
    layout: &Layout,
    slug: &str,
    ids: &[String],
    cfg: &EvalConfig,
    fit: bool,
    observe: &mut dyn FnMut(&str, &LassoOnlyEvent) -> Result<()>,
    progress: &mut dyn FnMut(&str, &LassoProgress),
) -> Result<()> {
    let (input, catalog) = load_inputs(layout, slug)?;
    let digest = matrix_digest(&input.matrix);
    for id in ids {
        let started = Instant::now();
        let spec = input
            .datasets
            .iter()
            .find(|d| d.id == *id)
            .with_context(|| format!("{slug} has no curated dataset {id}"))?;
        let fingerprint = input_fingerprint(&input, spec, catalog.as_ref(), cfg, digest);
        let e = eval_inputs(&input, spec)?
            .with_context(|| format!("{id} is short of its class minimum and has no report"))?;
        observe(
            id,
            &LassoOnlyEvent::Inputs {
                samples: e.resistant.len(),
                resistant: e.cohort.n_resistant,
                features: e.ds.n_features(),
                lineages: e.groups.iter().collect::<BTreeSet<_>>().len(),
                min_support: e.min_support,
                input_fingerprint: fingerprint,
                seconds: started.elapsed().as_secs_f64(),
            },
        )?;
        if fit {
            eval::lasso_only(
                id,
                &e.ds.x,
                &e.ds.y,
                &e.groups,
                &e.duplicates,
                e.min_support,
                cfg,
                &mut |event| observe(id, event),
                &mut |point| progress(id, point),
            )?;
        }
    }
    Ok(())
}

/// One dataset's samples among the species' matrix genomes.
struct Cohort<'a> {
    /// The drug's phenotypes with an unconflicted reported R or S call
    /// (`Phenotype::reported_label`), in species-matrix column order.
    rows: Vec<&'a Phenotype>,
    /// Each row's matrix column.
    columns: Vec<usize>,
    n_resistant: usize,
    /// Matrix genomes whose label for the drug was inferred from MIC; no
    /// learner trains or is scored on them.
    labels_from_mic_excluded: usize,
    /// Both classes have at least `spec.min_class` rows. A dataset short of
    /// that gets no report.
    meets_min_class: bool,
}

/// Selects a dataset's rows from the phenotypes of the matrix genomes, whose
/// columns `genomes` lists. `analyze_dataset` evaluates these rows and
/// `input_fingerprint` hashes them, so the two always agree.
fn cohort<'a>(spec: &DatasetSpec, phenotypes: &'a [Phenotype], genomes: &[String]) -> Cohort<'a> {
    let column_of: HashMap<&str, usize> = genomes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.as_str(), i))
        .collect();
    let drug: Vec<&Phenotype> = phenotypes
        .iter()
        .filter(|p| p.antibiotic == spec.antibiotic && column_of.contains_key(p.genome_id.as_str()))
        .collect();
    let mut rows: Vec<(&Phenotype, usize)> = drug
        .iter()
        .filter(|p| p.reported_label().is_some())
        .map(|&p| (p, column_of[p.genome_id.as_str()]))
        .collect();
    rows.sort_by_key(|&(_, c)| c);
    let (rows, columns): (Vec<&Phenotype>, Vec<usize>) = rows.into_iter().unzip();
    let n_resistant = rows.iter().filter(|p| p.reported == Some(Call::R)).count();
    Cohort {
        meets_min_class: n_resistant >= spec.min_class
            && rows.len() - n_resistant >= spec.min_class,
        labels_from_mic_excluded: drug.iter().filter(|p| p.label_from_mic).count(),
        rows,
        columns,
        n_resistant,
    }
}

/// Where `analyze_species` keeps a species' reports under `cfg`. The
/// release's seeds (`EvalConfig::default()`'s `seed` and no `learner_seed`)
/// keep `results/`, the one folder `grm report`, `grm intervals` and
/// `grm provenance` read. Any other seeds get
/// `draws/seed-<seed>[-learner-<learner_seed>]/` beside it, so a report of
/// another fold draw never replaces a released report and is never indexed.
pub fn reports_dir(layout: &Layout, slug: &str, cfg: &EvalConfig) -> std::path::PathBuf {
    let release = EvalConfig::default();
    if (cfg.seed, cfg.learner_seed) == (release.seed, release.learner_seed) {
        return layout.results_dir(slug);
    }
    let name = match cfg.learner_seed {
        None => format!("seed-{}", cfg.seed),
        Some(learner) => format!("seed-{}-learner-{learner}", cfg.seed),
    };
    layout.species_dir(slug).join("draws").join(name)
}

/// Runs the species' datasets (or the named subset), largest minority class
/// first, skipping datasets whose saved report is still current (see
/// `stale_reason`) unless `force`. Reports go to `reports_dir`.
pub fn analyze_species(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
) -> Result<Vec<String>> {
    analyze_species_in(
        layout,
        slug,
        only,
        force,
        cfg,
        &reports_dir(layout, slug, cfg),
    )
}

/// `analyze_species` with its reports kept in `dir`, the folder
/// `grm learn --exp-tie-out` names, in place of `reports_dir`.
pub fn analyze_species_in(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    dir: &std::path::Path,
) -> Result<Vec<String>> {
    analyze_species_as(layout, slug, only, force, cfg, dir, Writes::Stock)
}

/// `analyze_species` as `grm pipeline --disk-sparse` runs it: the reports'
/// directory is made only through real directories below the data root,
/// each report goes through a no-follow `<report>.json.part` that refuses a
/// link where the report belongs, and a fetched annotation is cached only
/// in a real `bvbrc/features` (see `confine`).
pub fn analyze_species_disk_sparse(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
) -> Result<Vec<String>> {
    let dir = reports_dir(layout, slug, cfg);
    analyze_species_as(layout, slug, only, force, cfg, &dir, Writes::Confined)
}

fn analyze_species_as(
    layout: &Layout,
    slug: &str,
    only: &[String],
    force: bool,
    cfg: &EvalConfig,
    dir: &std::path::Path,
    writes: Writes,
) -> Result<Vec<String>> {
    crate::learn::exp_engine::preflight_output_dir(dir)?;
    let (input, catalog) = load_inputs(layout, slug)?;
    let digest = matrix_digest(&input.matrix);
    let client = Client::new();
    let mut specs: Vec<&DatasetSpec> = input
        .datasets
        .iter()
        .filter(|d| only.is_empty() || only.iter().any(|o| *o == d.antibiotic || *o == d.id))
        .collect();
    specs.sort_by_key(|d| std::cmp::Reverse(d.n_resistant.min(d.n_susceptible)));
    for spec in &specs {
        let path = dir.join(format!("{}.json", spec.id));
        crate::learn::exp_engine::preflight_assigned_companion_path(
            &spec.id, "lineage", cfg.seed, &path,
        )?;
    }
    match writes {
        Writes::Stock => std::fs::create_dir_all(dir)?,
        Writes::Confined => crate::confine::Lane::new(&layout.root)?.create_dir_all(dir, false)?,
    }
    let mut written = Vec::new();
    let mut probe_cache = HashMap::new();
    for spec in specs {
        let path = dir.join(format!("{}.json", spec.id));
        crate::learn::exp_engine::recover_incomplete_for_companion(&spec.id, &path)?;
        let fingerprint = input_fingerprint(&input, spec, catalog.as_ref(), cfg, digest);
        let mut engine_replace_policy = if force {
            crate::learn::exp_engine::CompanionReplacePolicy::Force
        } else {
            crate::learn::exp_engine::CompanionReplacePolicy::NoClobber
        };
        let observed_existing = if !force {
            if crate::learn::exp_engine::enabled() {
                match std::fs::symlink_metadata(&path) {
                    Ok(_) => Some(crate::learn::exp_engine::read_existing_companion_safe(
                        &path,
                    )?),
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
                    Err(e) => return Err(e.into()),
                }
            } else if path.exists() {
                Some(crate::learn::exp_engine::ObservedCompanion {
                    bytes: std::fs::read(&path)?,
                    dev: 0,
                    ino: 0,
                    sha256: String::new(),
                })
            } else {
                None
            }
        } else {
            None
        };
        if let Some(observed) = observed_existing {
            let existing: serde_json::Value = serde_json::from_slice(&observed.bytes)?;
            match stale_reason(&existing, &fingerprint) {
                None if crate::learn::selective::enabled()
                    || crate::learn::burden_neighborhood::exp_enabled()
                    || crate::learn::bundle_report::enabled() =>
                {
                    let report_sha = crate::learn::selective::strip_seconds_sha256(&existing);
                    let report_min_support = existing["counts"]["min_support"]
                        .as_u64()
                        .and_then(|v| u32::try_from(v).ok());
                    let c = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
                    let need_selective = crate::learn::selective::enabled()
                        && !(c.meets_min_class
                            && report_min_support.is_some_and(|ms| {
                                let genomes: Vec<String> =
                                    c.rows.iter().map(|p| p.genome_id.clone()).collect();
                                crate::learn::selective::outputs_exist_drawn(
                                    layout,
                                    &spec.id,
                                    &spec.species_slug,
                                    &genomes,
                                    cfg,
                                    ms,
                                    &report_sha,
                                )
                            }));
                    let need_burden = crate::learn::burden_neighborhood::exp_enabled()
                        && !(c.meets_min_class
                            && report_min_support.is_some_and(|ms| {
                                crate::learn::burden_neighborhood::outputs_exist_drawn(
                                    &spec.id,
                                    cfg,
                                    ms,
                                    &report_sha,
                                )
                            }));
                    let bundle_cfg = crate::learn::bundle_report::learn_config();
                    let need_bundle = bundle_cfg.as_ref().is_some_and(|bcfg| {
                        let mut schemes: Vec<&str> = existing["splits"]
                            .as_array()
                            .into_iter()
                            .flatten()
                            .filter(|s| s["unavailable_reason"].is_null())
                            .filter_map(|s| s["scheme"].as_str())
                            .collect();
                        if !c.meets_min_class || schemes.is_empty() {
                            return true;
                        }
                        schemes.push("final");
                        !report_min_support.is_some_and(|ms| {
                            crate::learn::bundle_report::outputs_exist_drawn_matching(
                                &bcfg.out_dir,
                                &spec.id,
                                cfg.seed,
                                &schemes,
                                &report_sha,
                                cfg.screened_features,
                                ms as usize,
                            )
                        })
                    });
                    let bundle_cfg = bundle_cfg.filter(|_| need_bundle);
                    if (need_selective || need_burden || need_bundle)
                        && let Some(e) = eval_inputs(&input, spec)?
                    {
                        let genomes: Vec<String> =
                            e.cohort.rows.iter().map(|p| p.genome_id.clone()).collect();
                        let bundle_inputs = bundle_cfg
                            .as_ref()
                            .map(|bcfg| {
                                crate::learn::bundle_report::PreparedDictionaryInputs::from_dataset(
                                    &input.matrix,
                                    &e.ds,
                                    Bits::ones(e.ds.n_samples()),
                                    bcfg.band,
                                )
                            })
                            .transpose()?;
                        let bundle_dict = bundle_inputs
                            .as_ref()
                            .map(|inputs| inputs.dictionary(&e.ds.x))
                            .transpose()?;
                        let evaluated = if need_selective || need_bundle {
                            Some(eval::evaluate(
                                &spec.id,
                                &e.ds.x,
                                &e.ds.y,
                                &e.groups,
                                &e.duplicates,
                                e.min_support,
                                None,
                                cfg,
                            )?)
                        } else {
                            None
                        };
                        if let (Some(bcfg), Some(inputs), Some(dict), Some(out)) = (
                            bundle_cfg.as_ref(),
                            bundle_inputs.as_ref(),
                            bundle_dict.as_ref(),
                            evaluated.as_ref(),
                        ) {
                            crate::learn::bundle_report::write_drawn_reports(
                                bcfg,
                                dict,
                                inputs.tied_universe_policy,
                                &spec.id,
                                &spec.species_slug,
                                &spec.antibiotic,
                                &e.ds.x,
                                &e.ds.y,
                                &e.groups,
                                &e.duplicates,
                                e.min_support,
                                cfg,
                                &out.splits,
                                &out.fold_models,
                                &out.finals,
                                Some(report_sha.clone()),
                            )?;
                            eprintln!("    {}: report current, bundle reports written", spec.id);
                        }
                        if need_selective {
                            let out = evaluated.as_ref().expect("evaluated when need_selective");
                            crate::learn::selective::record_drawn(
                                layout,
                                &spec.id,
                                &spec.species_slug,
                                &spec.antibiotic,
                                &genomes,
                                &e.ds.x,
                                &e.ds.y,
                                &e.groups,
                                &e.duplicates,
                                e.min_support,
                                cfg,
                                &out.splits,
                                Some(report_sha.clone()),
                            )?;
                            eprintln!("    {}: report current, selective results written", spec.id);
                        }
                        if need_burden {
                            let splits_owned;
                            let splits_ref: &[SplitResult] = if let Some(out) = evaluated.as_ref() {
                                &out.splits
                            } else {
                                splits_owned = serde_json::from_value::<Vec<SplitResult>>(
                                    existing["splits"].clone(),
                                )?;
                                &splits_owned
                            };
                            crate::learn::burden_neighborhood::record_drawn(
                                &spec.id,
                                &spec.species_slug,
                                &spec.antibiotic,
                                &genomes,
                                &e.ds.x,
                                &e.ds.y,
                                &e.groups,
                                e.min_support,
                                cfg,
                                splits_ref,
                                Some(report_sha),
                            )?;
                            eprintln!("    {}: report current, burden results written", spec.id);
                        }
                    }
                    continue;
                }
                None => {
                    match crate::learn::exp_engine::decide_cached_report(
                        &spec.id,
                        None,
                        force,
                        crate::learn::exp_engine::enabled(),
                    )? {
                        crate::learn::exp_engine::CacheAction::SkipCurrent => continue,
                        crate::learn::exp_engine::CacheAction::Recompute => {}
                    }
                }
                Some(reason) => {
                    let _ = crate::learn::exp_engine::decide_cached_report(
                        &spec.id,
                        Some(reason),
                        force,
                        crate::learn::exp_engine::enabled(),
                    )?;
                    if crate::learn::exp_engine::enabled() {
                        engine_replace_policy =
                            crate::learn::exp_engine::CompanionReplacePolicy::ReplaceStaleIfUnchanged {
                                expected_dev: observed.dev,
                                expected_ino: observed.ino,
                                expected_bytes: observed.bytes.len() as u64,
                                expected_sha256: observed.sha256,
                            };
                    }
                    eprintln!("    {}: {reason}; recomputing report", spec.id);
                }
            }
        }
        match analyze_dataset_as(
            layout,
            &client,
            &input,
            spec,
            catalog.as_ref(),
            cfg,
            &mut probe_cache,
            fingerprint,
            writes,
        )? {
            Some((report, staged_engine)) => {
                let bytes = serde_json::to_vec(&report)?;
                if let Some(batch) = staged_engine {
                    batch.publish_with_companion_policy(
                        &path,
                        &bytes,
                        engine_replace_policy,
                        matches!(writes, Writes::Confined),
                    )?;
                } else {
                    match writes {
                        Writes::Stock => write_atomic(&path, &bytes)?,
                        Writes::Confined => crate::confine::write_atomic(&path, &bytes, false)?,
                    }
                }
                eprintln!(
                    "{}",
                    done_line(&spec.id, report.seconds, &report.evaluation, &report.splits)?
                );
                written.push(spec.id.clone());
            }
            None if experiment_arm_active() => {
                // An input or screen arm writes no report and removes none;
                // its results are the files `input_arms` or `screen_arm` and
                // the C9 writer made.
                eprintln!("    {}: input arm, no report written or removed", spec.id);
            }
            None => {
                eprintln!(
                    "    {}: too few labeled genomes after download, skipped",
                    spec.id
                );
                // `grm report` publishes any saved report for a curated
                // dataset, so one left from an earlier cohort has to go.
                // Under `--exp-engine`, serialize retirement of the companion
                // report and its committed manifest/snapshot/splits under the
                // shared per-companion lock instead of doing an unlocked unlink.
                let removed_earlier = if crate::learn::exp_engine::enabled() {
                    crate::learn::exp_engine::remove_companion_publication(
                        &spec.id,
                        &path,
                        engine_replace_policy,
                        matches!(writes, Writes::Confined),
                    )
                    .with_context(|| format!("remove {}", path.display()))?
                } else {
                    remove_if_present(&path)
                        .with_context(|| format!("remove {}", path.display()))?
                };
                if removed_earlier {
                    eprintln!("    {}: removed its earlier report", spec.id);
                }
                // So do its saved models, with --save-models.
                if let Some(dir) = crate::saved_models::dir() {
                    let saved = crate::saved_models::path(&dir, &spec.id);
                    if remove_if_present(&saved)
                        .with_context(|| format!("remove {}", saved.display()))?
                    {
                        eprintln!("    {}: removed its earlier saved models", spec.id);
                    }
                }
                // Remove earlier selective-calling outputs for this dataset too
                // so summarize.py does not write rows for a dataset with no report.
                let removed_selective = crate::learn::selective::remove_dataset_outputs(&spec.id)?;
                if removed_selective > 0 {
                    eprintln!(
                        "    {}: removed {} earlier selective {}",
                        spec.id,
                        removed_selective,
                        if removed_selective == 1 {
                            "file"
                        } else {
                            "files"
                        }
                    );
                }
                let removed_burden =
                    crate::learn::burden_neighborhood::remove_dataset_outputs(&spec.id)?;
                if removed_burden > 0 {
                    eprintln!(
                        "    {}: removed {} earlier burden {}",
                        spec.id,
                        removed_burden,
                        if removed_burden == 1 { "file" } else { "files" }
                    );
                }
                if let Some(bcfg) = crate::learn::bundle_report::learn_config() {
                    let removed = crate::learn::bundle_report::remove_dataset_outputs_for_seed(
                        &bcfg.out_dir,
                        &spec.id,
                        cfg.seed,
                    )?;
                    if removed > 0 {
                        eprintln!(
                            "    {}: removed {} earlier bundle {}",
                            spec.id,
                            removed,
                            if removed == 1 { "file" } else { "files" }
                        );
                    }
                }
            }
        }
    }
    Ok(written)
}

/// The log's done line for a report just written. A report whose evaluation
/// audit is invalid is an error instead: it stays on disk for review, the
/// species stops as it does on a lasso error, and `stale_reason` recomputes
/// it on resume rather than reusing it.
fn done_line(
    id: &str,
    seconds: f64,
    evaluation: &EvaluationAudit,
    splits: &[SplitResult],
) -> Result<String> {
    anyhow::ensure!(
        evaluation.valid,
        "{id}: report written, but its evaluation audit is not valid: {}",
        evaluation.reasons.join("; ")
    );
    Ok(format!(
        "    {id} done in {seconds:.0}s ({})",
        best_learner_words(splits)?
    ))
}

/// The log's words for the learner `grm report` will name best, picked by
/// the same rule from the saved splits.
fn best_learner_words(splits: &[SplitResult]) -> Result<String> {
    let rows = crate::report::learner_rows(&serde_json::to_value(splits)?);
    Ok(match crate::report::best_learner(&rows) {
        Some((best, ba)) => format!(
            "best random-split learner among those scored on every isolate: {} {ba:.3}",
            best.learner
        ),
        None => "no learner is scored on every isolate".into(),
    })
}

/// Readers such as scheduled report rebuilds see the old file or the new
/// one, never a partial write.
fn write_atomic(path: &std::path::Path, bytes: &[u8]) -> Result<()> {
    let tmp = path.with_extension("json.tmp");
    std::fs::write(&tmp, bytes).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, path).with_context(|| format!("replace {}", path.display()))
}

/// Bits helper for tests and callers that hold a raw row.
pub fn row_bits(x: &BitMatrix, f: usize) -> Bits {
    Bits::from_words(x.cols, x.row(f).to_vec())
}

/// Why a saved report has to be recomputed, or None when this evaluation
/// revision wrote it from the inputs `fingerprint` identifies, its
/// evaluation audit is valid, and every feature locus has its reference
/// annotation. An invalid report is never reused as a finished one.
fn stale_reason(report: &serde_json::Value, fingerprint: &str) -> Option<&'static str> {
    if report["evaluation"]["revision"].as_u64() != Some(EVALUATION_REVISION as u64) {
        return Some("evaluation audit revision changed");
    }
    // The fingerprint leaves annotation out, so a locus that records a failed
    // annotation download is what recomputes the report.
    let unannotated = report["features"].as_array().is_some_and(|features| {
        features
            .iter()
            .any(|f| f["locus"]["annotation_error"].is_string())
    });
    match report["input_fingerprint"].as_str() {
        None => Some("report has no input fingerprint"),
        Some(saved) if saved != fingerprint => Some("inputs changed since the report was written"),
        Some(_) if report["evaluation"]["valid"].as_bool() != Some(true) => {
            Some("saved report's evaluation audit is not valid")
        }
        Some(_) if unannotated => Some("a feature's reference annotation failed to download"),
        Some(_) => None,
    }
}

/// The digest of a species' loaded matrix that every dataset fingerprint
/// starts from (`dataset_fingerprint`).
pub fn species_digest(input: &SpeciesInputs) -> u64 {
    matrix_digest(&input.matrix)
}

/// The `input_fingerprint` `grm learn` records in a dataset's report for
/// these inputs and settings; `digest` is `species_digest(input)`.
pub fn dataset_fingerprint(
    input: &SpeciesInputs,
    spec: &DatasetSpec,
    catalog: Option<&Catalog>,
    cfg: &EvalConfig,
    digest: u64,
) -> String {
    input_fingerprint(input, spec, catalog, cfg, digest)
}

/// Identifies what a dataset's evaluation reads apart from code: the species
/// matrix (`matrix`, from `matrix_digest`, which covers every genome's kset
/// digest), the antibiotic, its class minimum and breakpoint, the lineage
/// threshold, the catalog calls version, every `cfg` setting, and, from
/// `cohort`, the count of MIC-inferred labels left out and each evaluation
/// row's genome, reported call, MIC, lineage number, and gene calls, in
/// column order. Genome metadata, contig counts, and the drug class change
/// only descriptive report fields, so they are left out. Code changes need a
/// new EVALUATION_REVISION.
fn input_fingerprint(
    input: &SpeciesInputs,
    spec: &DatasetSpec,
    catalog: Option<&Catalog>,
    cfg: &EvalConfig,
    matrix: u64,
) -> String {
    let mut h = Fnv::new();
    h.u64(matrix);
    h.str(&spec.antibiotic);
    h.u64(spec.min_class as u64);
    match spec.breakpoint {
        None => h.bytes(&[0]),
        Some(Breakpoint {
            r_above,
            agreement,
            n,
        }) => {
            h.bytes(&[1]);
            h.bytes(&r_above.to_le_bytes());
            h.u64(agreement.to_bits());
            h.u64(n as u64);
        }
    }
    h.bytes(&input.structure.lineages.threshold.to_bits().to_le_bytes());
    match catalog {
        None => h.bytes(&[0]),
        Some(c) => {
            h.bytes(&[1]);
            h.str(&c.calls_version());
        }
    }
    // Every setting is named, so a new one does not compile until it is
    // hashed here.
    let EvalConfig {
        folds,
        inner_folds,
        scm_max_rules,
        cart_max_depth,
        forest:
            ForestParams {
                n_trees,
                subsample,
                max_depth: forest_depth,
                min_leaf,
                seed: forest_seed,
                // Each fit takes its tie rule from `tie_rule`, hashed below.
                tie: _,
            },
        gbt:
            GbtParams {
                rounds,
                learning_rate,
                max_depth: gbt_depth,
                lambda,
                min_child_weight,
                colsample,
                patience,
                seed: gbt_seed,
                tie: _,
            },
        screened_features,
        lasso_lambdas,
        seed,
        learner_seed,
        tie_rule,
    } = cfg;
    for n in [
        *folds,
        *inner_folds,
        *scm_max_rules,
        *n_trees,
        *rounds,
        *patience,
        *screened_features,
        *lasso_lambdas,
    ] {
        h.u64(n as u64);
    }
    for n in [*cart_max_depth, *forest_depth, *min_leaf, *gbt_depth] {
        h.bytes(&n.to_le_bytes());
    }
    for x in [
        *subsample,
        *learning_rate,
        *lambda,
        *min_child_weight,
        *colsample,
    ] {
        h.u64(x.to_bits());
    }
    for n in [*seed, *forest_seed, *gbt_seed] {
        h.u64(n);
    }
    // Hashed only when set, so a report written without one, every release
    // report among them, keeps its key.
    if let Some(n) = learner_seed {
        h.bytes(&[1]);
        h.u64(*n);
    }
    // Production's rule adds nothing, so its fingerprints are unchanged; a
    // report fitted under the experiment never passes for a current one.
    if *tie_rule == TieRule::Exact {
        h.str("tie_rule=exact");
    }
    let Cohort {
        rows,
        columns,
        labels_from_mic_excluded,
        // Both follow from the rows and the class minimum hashed above.
        n_resistant: _,
        meets_min_class: _,
    } = cohort(spec, &input.phenotypes, &input.matrix.summary.genomes);
    h.u64(labels_from_mic_excluded as u64);
    for (p, c) in rows.into_iter().zip(columns) {
        h.str(&p.genome_id);
        h.bytes(&[(p.reported == Some(Call::R)) as u8]);
        match p.mic {
            None => h.bytes(&[0]),
            Some(Mic { log2, censor }) => {
                let censor: u8 = match censor {
                    Censor::Exact => 1,
                    Censor::AtMost => 2,
                    Censor::Above => 3,
                };
                h.bytes(&[censor]);
                h.bytes(&log2.to_le_bytes());
            }
        }
        h.bytes(&input.structure.lineages.labels[c].to_le_bytes());
        let hits = input.hits.get(&p.genome_id).map_or(&[][..], Vec::as_slice);
        h.u64(hits.len() as u64);
        for FamilyHit {
            family,
            group,
            allele,
            containment,
            class,
            subclass,
        } in hits
        {
            for text in [family, group, allele, class, subclass] {
                h.str(text);
            }
            h.bytes(&containment.to_bits().to_le_bytes());
        }
    }
    h.hex()
}

/// Digest of a loaded species matrix: its summary, with the kset digest
/// `grm count` recorded for each genome, then every pattern word, support
/// count, k-mer offset, and k-mer, read in place.
fn matrix_digest(matrix: &FeatureMatrix) -> u64 {
    let FeatureMatrix {
        summary,
        patterns,
        support,
        kmer_offsets,
        kmers,
    } = matrix;
    let MatrixSummary {
        k,
        genomes,
        min_support,
        n_patterns,
        kmers_distinct,
        kmers_kept,
        kmers_rare,
        kmers_core,
        kset_digests,
    } = summary;
    let mut h = Fnv::new();
    h.u64(*k as u64);
    h.u64(genomes.len() as u64);
    for g in genomes {
        h.str(g);
    }
    h.u64(kset_digests.len() as u64);
    for digest in kset_digests {
        h.str(digest);
    }
    h.bytes(&min_support.to_le_bytes());
    for n in [
        *n_patterns as u64,
        *kmers_distinct,
        *kmers_kept,
        *kmers_rare,
        *kmers_core,
    ] {
        h.u64(n);
    }
    for &w in &patterns.data {
        h.u64(w);
    }
    for s in support {
        h.bytes(&s.to_le_bytes());
    }
    for &o in kmer_offsets {
        h.u64(o);
    }
    for &x in kmers {
        h.u64(x);
    }
    h.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reports_are_reused_only_at_the_current_revision_and_fingerprint() {
        let key = "0123456789abcdef";
        let saved = |revision: u32, fingerprint: &str| {
            serde_json::json!({
                "evaluation": {"revision": revision, "valid": true},
                "input_fingerprint": fingerprint,
            })
        };
        assert_eq!(EVALUATION_REVISION, 14);
        assert_eq!(stale_reason(&saved(EVALUATION_REVISION, key), key), None);
        // Revision 8's solver could stop where revision 9's converges, a
        // revision-9 report may have scored a genome with its own copy in
        // training, a revision-10 report's random-split tuning may have put a
        // genome and its copy on both sides of a tuning partition, a
        // revision-11 report's final models may have, a revision-12
        // report's panel rows read every target for every panel drug and
        // organism, and a revision-13 report's metrics leave a null fit's
        // isolates out. The input fingerprint sees none of these changes.
        for old in [7, 8, 9, 10, 11, 12, 13] {
            assert_eq!(
                stale_reason(&saved(old, key), key),
                Some("evaluation audit revision changed"),
                "a same-fingerprint revision-{old} result must not enter revision 14"
            );
        }
        // A current report whose audit is invalid, or says nothing, is not a
        // finished one: an unconverged point that was not selected must not
        // pass for done on resume.
        for valid in [serde_json::json!(false), serde_json::json!(null)] {
            let mut report = saved(EVALUATION_REVISION, key);
            report["evaluation"]["valid"] = valid;
            assert_eq!(
                stale_reason(&report, key),
                Some("saved report's evaluation audit is not valid")
            );
        }
        // Only the evaluation revision, its validity, and the inputs
        // recompute a report; a schema bump alone keeps a current schema-1
        // report.
        assert_eq!(
            stale_reason(
                &serde_json::json!({
                    "schema": 1,
                    "evaluation": {"revision": EVALUATION_REVISION, "valid": true},
                    "input_fingerprint": key,
                }),
                key
            ),
            None
        );
        assert_eq!(
            stale_reason(&saved(EVALUATION_REVISION, "fedcba9876543210"), key),
            Some("inputs changed since the report was written")
        );
        assert_eq!(
            stale_reason(
                &serde_json::json!({"evaluation": {"revision": EVALUATION_REVISION}}),
                key
            ),
            Some("report has no input fingerprint")
        );
        for old in [
            saved(EVALUATION_REVISION - 1, key),
            serde_json::json!({"evaluation": {"revision": 1}}),
            serde_json::json!({"schema": 1}),
        ] {
            assert_eq!(
                stale_reason(&old, key),
                Some("evaluation audit revision changed"),
                "{old}"
            );
        }
    }

    #[test]
    fn a_report_with_a_locus_missing_its_annotation_is_recomputed() {
        let key = "0123456789abcdef";
        let saved = |locus: serde_json::Value| {
            serde_json::json!({
                "evaluation": {"revision": EVALUATION_REVISION, "valid": true},
                "input_fingerprint": key,
                "features": [{"feature": 0, "locus": null}, {"feature": 1, "locus": locus}],
            })
        };
        let annotated = serde_json::json!({"genome_id": "g0", "gene": "blaX"});
        assert_eq!(stale_reason(&saved(annotated), key), None);
        let missing = serde_json::json!({
            "genome_id": "g0",
            "gene": null,
            "annotation_error": "genome_feature: giving up after 5 attempts",
        });
        assert_eq!(
            stale_reason(&saved(missing), key),
            Some("a feature's reference annotation failed to download")
        );
    }

    /// `phenotype` with the call replaced by a label inferred from MIC.
    fn inferred(genome: &str, antibiotic: &str, label: Call) -> Phenotype {
        Phenotype {
            reported: None,
            label_from_mic: true,
            ..phenotype(genome, antibiotic, label, None)
        }
    }

    fn at_min_class(min_class: usize) -> DatasetSpec {
        DatasetSpec {
            min_class,
            ..dataset("fixture")
        }
    }

    #[test]
    fn cohorts_gate_on_the_dataset_min_class_and_count_mic_labels_left_out() {
        let mut phenotypes: Vec<Phenotype> = (0..24)
            .map(|i| phenotype(&format!("r{i}"), "fixture", Call::R, None))
            .collect();
        phenotypes.extend((0..30).map(|i| phenotype(&format!("s{i}"), "fixture", Call::S, None)));
        phenotypes.extend((0..10).map(|i| inferred(&format!("m{i}"), "fixture", Call::R)));
        phenotypes.push(Phenotype {
            reported: None,
            label: None,
            conflict: true,
            ..phenotype("c0", "fixture", Call::R, None)
        });
        phenotypes.push(phenotype("i0", "fixture", Call::I, None));
        phenotypes.push(inferred("o0", "other", Call::S));
        // Matrix columns run opposite to the listing order.
        let genomes: Vec<String> = phenotypes
            .iter()
            .rev()
            .map(|p| p.genome_id.clone())
            .collect();

        assert!(!cohort(&at_min_class(25), &phenotypes, &genomes).meets_min_class);
        let c = cohort(&at_min_class(10), &phenotypes, &genomes);
        assert!(c.meets_min_class);
        assert_eq!((c.rows.len(), c.n_resistant), (54, 24));
        assert_eq!(c.labels_from_mic_excluded, 10);
        let labeled = phenotypes
            .iter()
            .filter(|p| p.antibiotic == "fixture" && matches!(p.label, Some(Call::R | Call::S)))
            .count();
        assert_eq!(c.rows.len() + c.labels_from_mic_excluded, labeled);
        assert_eq!(c.rows[0].genome_id, "s29");
        for (p, &column) in c.rows.iter().zip(&c.columns) {
            assert_eq!(genomes[column], p.genome_id);
        }
        assert!(c.columns.windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn cohorts_admit_a_class_of_exactly_min_class() {
        let mut phenotypes: Vec<Phenotype> = (0..24)
            .map(|i| phenotype(&format!("r{i}"), "fixture", Call::R, None))
            .collect();
        phenotypes.extend((0..24).map(|i| phenotype(&format!("s{i}"), "fixture", Call::S, None)));
        let genomes: Vec<String> = phenotypes.iter().map(|p| p.genome_id.clone()).collect();

        let c = cohort(&at_min_class(24), &phenotypes, &genomes);
        assert!(c.meets_min_class);
        assert_eq!((c.rows.len(), c.n_resistant), (48, 24));
        assert!(!cohort(&at_min_class(25), &phenotypes, &genomes).meets_min_class);
    }

    #[test]
    fn audit_limits_validity_to_internal_cross_validation() {
        let convergence = crate::learn::lasso::Convergence {
            irls_steps: 3,
            sweep_cap_hits: 0,
            converged: true,
        };
        let clean = LassoFitAudit {
            path_points: 1,
            path_unconverged: 0,
            selected_point: Some(0),
            selected_convergence: Some(convergence),
            refit_convergence: Some(convergence),
        };
        let report = serde_json::to_value(evaluation_audit(&[], Some(&clean))).unwrap();
        assert_eq!(report["revision"], EVALUATION_REVISION);
        assert_eq!(report["valid"], true);
        assert_eq!(report["reasons"], serde_json::json!([]));
        assert!(
            report["scope"]
                .as_str()
                .unwrap()
                .contains("not external or clinical validation")
        );

        for bad in [
            LassoFitAudit {
                path_unconverged: 1,
                ..clean.clone()
            },
            LassoFitAudit {
                selected_convergence: Some(crate::learn::lasso::Convergence {
                    converged: false,
                    ..convergence
                }),
                ..clean.clone()
            },
            LassoFitAudit {
                refit_convergence: Some(crate::learn::lasso::Convergence {
                    converged: false,
                    ..convergence
                }),
                ..clean.clone()
            },
        ] {
            let audit = evaluation_audit(&[], Some(&bad));
            assert!(!audit.valid);
            assert!(!audit.reasons.is_empty());
        }
        assert!(!evaluation_audit(&[], None).valid);

        let split = SplitResult {
            scheme: "random".into(),
            folds: 1,
            n_groups: 2,
            test_fold: vec![],
            learners: vec![LearnerResult {
                learner: "lasso".into(),
                metrics: None,
                called_metrics: None,
                fold_balanced_accuracy: vec![],
                roc: vec![],
                scores: vec![],
                conformal: vec![],
                fold_complexity: vec![0.0],
                seconds: 0.0,
                no_call: None,
                lasso_fits: Some(vec![LassoFitAudit {
                    path_unconverged: 1,
                    ..clean.clone()
                }]),
            }],
            unavailable_reason: None,
        };
        assert!(!evaluation_audit(&[split], Some(&clean)).valid);
    }

    fn clean_lasso_fit() -> LassoFitAudit {
        let convergence = crate::learn::lasso::Convergence {
            irls_steps: 3,
            sweep_cap_hits: 0,
            converged: true,
        };
        LassoFitAudit {
            path_points: 4,
            path_unconverged: 0,
            selected_point: Some(2),
            selected_convergence: Some(convergence),
            refit_convergence: Some(convergence),
        }
    }

    /// A two-fold random split whose lasso row holds `fits`.
    fn lasso_split(fits: Option<Vec<LassoFitAudit>>) -> SplitResult {
        SplitResult {
            scheme: "random".into(),
            folds: 2,
            n_groups: 4,
            test_fold: vec![],
            learners: vec![LearnerResult {
                learner: "lasso".into(),
                metrics: None,
                called_metrics: None,
                fold_balanced_accuracy: vec![],
                roc: vec![],
                scores: vec![],
                conformal: vec![],
                fold_complexity: vec![0.0, 0.0],
                seconds: 0.0,
                no_call: None,
                lasso_fits: fits,
            }],
            unavailable_reason: None,
        }
    }

    #[test]
    fn every_available_split_needs_one_clean_lasso_record_per_fold() {
        let clean = clean_lasso_fit();
        let audit = |split| evaluation_audit(&[split], Some(&clean));
        let valid = audit(lasso_split(Some(vec![clean.clone(); 2])));
        assert!(valid.valid, "{:?}", valid.reasons);

        let missing = audit(lasso_split(None));
        assert!(!missing.valid);
        assert_eq!(
            missing.reasons,
            ["random split has no per-fold lasso solver status"]
        );
        for records in [1, 3] {
            let wrong = audit(lasso_split(Some(vec![clean.clone(); records])));
            assert!(!wrong.valid);
            assert_eq!(
                wrong.reasons,
                [format!(
                    "random split has {records} lasso solver records for 2 folds"
                )]
            );
        }
        // A split with no lasso row at all has no status either.
        let mut no_row = lasso_split(None);
        no_row.learners.clear();
        assert_eq!(
            audit(no_row).reasons,
            ["random split has no per-fold lasso solver status"]
        );
        // An unavailable split fits nothing and needs no record.
        let mut unavailable = lasso_split(None);
        unavailable.learners.clear();
        unavailable.unavailable_reason = Some("too few lineages".into());
        assert!(audit(unavailable).valid);
    }

    #[test]
    fn an_invalid_report_is_kept_but_never_logged_done() {
        let id = "fixture__meropenem";
        let clean = clean_lasso_fit();
        let line = done_line(id, 12.4, &evaluation_audit(&[], Some(&clean)), &[]).unwrap();
        assert_eq!(
            line,
            "    fixture__meropenem done in 12s (no learner is scored on every isolate)"
        );

        // An unconverged point that was not selected leaves a written report
        // whose audit is invalid: an error naming the dataset and why, and no
        // line the result checker would read as done.
        let excluded = LassoFitAudit {
            path_unconverged: 1,
            ..clean
        };
        let audit = evaluation_audit(&[], Some(&excluded));
        let error = done_line(id, 12.4, &audit, &[]).unwrap_err().to_string();
        assert!(
            error.starts_with("fixture__meropenem: report written"),
            "{error}"
        );
        assert!(
            error.contains("final model has an unconverged two-class lasso fit"),
            "{error}"
        );
        assert!(!error.contains(" done in "), "{error}");
        let saved = serde_json::json!({
            "evaluation": serde_json::to_value(&audit).unwrap(),
            "input_fingerprint": "0123456789abcdef",
        });
        assert_eq!(
            stale_reason(&saved, "0123456789abcdef"),
            Some("saved report's evaluation audit is not valid")
        );
    }

    #[test]
    fn the_log_names_the_best_learner_scored_on_every_isolate() {
        // `scored` marks a revision-14 row: its null-fit isolates are scored
        // at their fold's training prevalence and it carries
        // `called_metrics`. Older rows leave them out of `metrics`.
        let row = |learner: &str, ba: f64, in_null_folds: usize, scored: bool| LearnerResult {
            learner: learner.into(),
            metrics: Some(BinaryMetrics {
                balanced_accuracy: ba,
                ..Default::default()
            }),
            called_metrics: (scored && in_null_folds > 0).then(|| Some(BinaryMetrics::default())),
            fold_balanced_accuracy: vec![],
            roc: vec![],
            scores: vec![],
            conformal: vec![],
            fold_complexity: vec![],
            seconds: 0.0,
            no_call: Some(crate::learn::NoCall {
                resistant: in_null_folds,
                susceptible: 0,
            }),
            lasso_fits: None,
        };
        let split = |scheme: &str, learners| SplitResult {
            scheme: scheme.into(),
            folds: 5,
            n_groups: 12,
            test_fold: vec![],
            learners,
            unavailable_reason: None,
        };
        // Revision 14: the lasso's two null-fold isolates are in its rates,
        // so it competes and wins.
        let splits = [
            split(
                "random",
                vec![row("rf", 0.8124, 0, true), row("lasso", 0.9, 2, true)],
            ),
            split(
                "lineage",
                vec![row("rf", 0.7, 0, true), row("lasso", 0.6, 3, true)],
            ),
        ];
        assert_eq!(
            best_learner_words(&splits).unwrap(),
            "best random-split learner among those scored on every isolate: lasso 0.900"
        );
        // A revision-13 row whose rates leave two isolates out is passed over.
        let old = [
            split(
                "random",
                vec![row("rf", 0.8124, 0, false), row("lasso", 0.9, 2, false)],
            ),
            split(
                "lineage",
                vec![row("rf", 0.7, 0, false), row("lasso", 0.6, 0, false)],
            ),
        ];
        assert_eq!(
            best_learner_words(&old).unwrap(),
            "best random-split learner among those scored on every isolate: rf 0.812"
        );
        let partial = [split("random", vec![row("rf", 0.8, 1, false)])];
        assert_eq!(
            best_learner_words(&partial).unwrap(),
            "no learner is scored on every isolate"
        );
    }

    #[test]
    fn report_writes_replace_the_whole_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("d.json");
        std::fs::write(&path, b"old report, longer than the new one").unwrap();
        write_atomic(&path, b"{}").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"{}");
        assert!(!dir.path().join("d.json.tmp").exists());
        // The temporary is `<report>.json.tmp`: one left by an interrupted
        // write is written over and renamed away, and no other is made.
        std::fs::write(dir.path().join("d.json.tmp"), b"torn").unwrap();
        write_atomic(&path, b"[]").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"[]");
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    /// `grm learn` writes its reports through a linked results directory,
    /// or a linked species directory, as it always has: the link checks
    /// hold on the `--disk-sparse` path only.
    #[test]
    fn learn_writes_reports_through_a_linked_results_or_species_directory() {
        for linked in ["results", "species"] {
            let dir = tempfile::tempdir().unwrap();
            let layout = Layout::new(dir.path());
            let mut input = reported_inputs(&layout);
            input.contigs = input
                .matrix
                .summary
                .genomes
                .iter()
                .map(|g| (g.clone(), 1))
                .collect();
            input.datasets = vec![reported_dataset()];
            write_inputs(&layout, &input, "");
            let outside = tempfile::tempdir().unwrap();
            let at = match linked {
                "results" => layout.results_dir("fixture"),
                _ => layout.species_dir("fixture"),
            };
            let target = outside.path().join("moved");
            if at.exists() {
                std::fs::rename(&at, &target).unwrap();
            } else {
                std::fs::create_dir(&target).unwrap();
            }
            std::os::unix::fs::symlink(&target, &at).unwrap();
            let id = "fixture__meropenem";
            assert_eq!(learn(&layout).unwrap(), [id], "{linked}");
            assert!(at.is_symlink(), "{linked}");
            let report = match linked {
                "results" => target.join(format!("{id}.json")),
                _ => target.join(format!("results/{id}.json")),
            };
            assert!(report.is_file(), "{linked}");
        }
    }

    /// `grm pipeline --disk-sparse` keeps learn's link checks: a linked
    /// results directory is refused before anything is written, and so is a
    /// link where a report belongs, whose target keeps its bytes.
    #[test]
    fn the_disk_sparse_learn_writes_reports_only_through_real_directories() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let mut input = reported_inputs(&layout);
        input.contigs = input
            .matrix
            .summary
            .genomes
            .iter()
            .map(|g| (g.clone(), 1))
            .collect();
        input.datasets = vec![reported_dataset()];
        write_inputs(&layout, &input, "");
        let cfg = EvalConfig::default();
        let sparse = || analyze_species_disk_sparse(&layout, "fixture", &[], false, &cfg);
        let results = layout.results_dir("fixture");
        let outside = tempfile::tempdir().unwrap();
        if results.exists() {
            std::fs::remove_dir_all(&results).unwrap();
        }
        std::os::unix::fs::symlink(outside.path(), &results).unwrap();
        let err = sparse().unwrap_err();
        assert!(
            format!("{err:#}").contains("symlinked directory"),
            "{err:#}"
        );
        assert_eq!(std::fs::read_dir(outside.path()).unwrap().count(), 0);

        std::fs::remove_file(&results).unwrap();
        std::fs::create_dir(&results).unwrap();
        // A stale report (no evaluation recorded) behind a link.
        let victim = outside.path().join("victim.json");
        std::fs::write(&victim, b"{}").unwrap();
        let report = results.join("fixture__meropenem.json");
        std::os::unix::fs::symlink(&victim, &report).unwrap();
        let err = sparse().unwrap_err();
        assert!(format!("{err:#}").contains("symlink"), "{err:#}");
        assert_eq!(std::fs::read(&victim).unwrap(), b"{}");
        assert!(!results.join("fixture__meropenem.json.part").exists());

        std::fs::remove_file(&report).unwrap();
        assert_eq!(sparse().unwrap(), ["fixture__meropenem"]);
        assert!(report.is_file());
    }

    #[test]
    fn kset_duplicates_group_samples_by_digest_in_sample_order() {
        let digests: Vec<String> = ["a", "b", "a", "c", "b", "a", "d"]
            .map(String::from)
            .to_vec();
        // Samples 0..7 sit in columns 6, 0, 2, 4, 5, 1, 3: digests d a a b a b c.
        assert_eq!(
            kset_duplicates(&[6, 0, 2, 4, 5, 1, 3], &digests),
            [vec![1, 2, 4], vec![3, 5]]
        );
        assert!(kset_duplicates(&[0, 1, 3, 6], &digests).is_empty());
    }

    #[test]
    fn base64_matches_known_encoding() {
        // 0x0000000000616263 little endian is "cba\0\0\0\0\0".
        assert_eq!(base64(&[0x0000_0000_0061_6263]), "Y2JhAAAAAAA=");
    }

    use crate::probes::ProbeCall::{MutationDetected, NoCall, WildType};

    const WILD: &str = "GATTACAGCTATGAAACGTCTGGCAGTTCCGATCAGCTAATGCATCGGAACTTCAGGTCA";
    const MUTANT: &str = "GATTACAGCTATGAAACTTCTGGCAGTTCCGATCAGCTAATGCATCGGAACTTCAGGTCA";
    const ABSENT: &str = "CCGGTTAACCGGTTAACCGGTTAACCGGTTAACCGGTTAACC";

    const PROBED: probes::Assay = probes::Assay {
        id: "fixture_gyra",
        name: "fixture probes",
        mirrors: "fixture",
        species: "Fixture species",
        drugs: &["fixture"],
        regions: &[probes::Region {
            gene: "gyrA",
            span: probes::Span::Codons(3, 4),
            wild_type: Some(probes::WildType {
                source: "fixture wild type",
                record: "c1",
                cds_start: 11,
                cds_end: 40,
                strand: "+",
                cds: "ATGAAACGTCTGGCAGTTCCGATCAGCTAA",
                residues: "RL",
            }),
        }],
        unsupported: None,
    };

    const UNSOURCED: probes::Assay = probes::Assay {
        id: "fixture_katg",
        regions: &[probes::Region {
            gene: "katG",
            span: probes::Span::Codons(3, 4),
            wild_type: None,
        }],
        ..PROBED
    };

    const UNSUPPORTED: probes::Assay = probes::Assay {
        id: "fixture_qrdr",
        name: "fixture unsupported probes",
        unsupported: Some("fixture synonymous changes read as mutations"),
        ..PROBED
    };

    fn write_kset(layout: &Layout, id: &str, seq: &str) {
        write_kset_at(layout, id, seq, 7);
    }

    fn write_kset_at(layout: &Layout, id: &str, seq: &str, k: usize) {
        let space = KmerSpace::new(k);
        let dir = layout.kset_dir("fixture");
        std::fs::create_dir_all(&dir).unwrap();
        let fna = layout.root.join(format!("{id}.fna"));
        std::fs::write(&fna, format!(">c1\n{seq}\n")).unwrap();
        let (values, _) = crate::kset::count_file(&fna, &space, 1).unwrap();
        crate::kset::write(&dir.join(format!("{id}.kset")), id, &space, &values).unwrap();
    }

    fn probe_set(
        layout: &Layout,
        genomes: &[&str],
        assay: &probes::Assay,
    ) -> Result<std::result::Result<probes::ProbeSet, String>> {
        let genomes: Vec<String> = genomes.iter().map(|g| g.to_string()).collect();
        build_probe_set(layout, &genomes, 7, &dataset("fixture"), assay)
    }

    #[test]
    fn probe_assays_fail_instead_of_dropping_their_panel_without_ksets() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let cohort = ["g1", "r", "m", "g2"];
        let err = probe_set(&layout, &cohort, &PROBED).unwrap_err();
        assert!(err.is::<probes::KsetsUnreadable>(), "{err:#}");
        for id in ["g1", "r", "m"] {
            write_kset(&layout, id, WILD);
        }
        let err = probe_set(&layout, &cohort, &PROBED).unwrap_err();
        assert!(err.is::<probes::KsetsUnreadable>(), "{err:#}");
        assert!(format!("{err:#}").contains("g2.kset"), "{err:#}");
    }

    #[test]
    fn probe_assays_fail_on_a_kset_counted_at_another_k() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        for id in ["g1", "r"] {
            write_kset(&layout, id, WILD);
        }
        // A recount at k = 8 replaced this genome's kset after the matrix.
        write_kset_at(&layout, "m", WILD, 8);
        let cohort = ["g1", "r", "m"];
        let err = probe_set(&layout, &cohort, &PROBED).unwrap_err();
        assert!(err.is::<probes::KsetsUnreadable>(), "{err:#}");
        assert!(
            format!("{err:#}").contains("m.kset holds 8-mers, not the 7-mers"),
            "{err:#}"
        );
        let reason = probe_set(&layout, &cohort, &UNSUPPORTED)
            .unwrap()
            .unwrap_err();
        assert_eq!(reason, "fixture synonymous changes read as mutations");
    }

    #[test]
    fn unsourced_and_unsupported_probe_assays_give_a_reason_without_ksets() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let cohort = ["g1", "r", "m", "g2"];
        let reason = probe_set(&layout, &cohort, &UNSOURCED)
            .unwrap()
            .unwrap_err();
        assert!(
            reason.contains("katG has no verified wild-type sequence"),
            "{reason}"
        );
        let reason = probe_set(&layout, &cohort, &UNSUPPORTED)
            .unwrap()
            .unwrap_err();
        assert_eq!(reason, "fixture synonymous changes read as mutations");
    }

    #[test]
    fn cached_ksets_give_probe_calls_in_genome_order() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        for id in ["g1", "r", "g2"] {
            write_kset(&layout, id, WILD);
        }
        write_kset(&layout, "m", MUTANT);
        write_kset(&layout, "x", ABSENT);
        let cohort = ["g1", "r", "m", "x", "g2"];
        let set = probe_set(&layout, &cohort, &PROBED).unwrap().unwrap();
        assert_eq!(
            set.calls,
            [WildType, WildType, MutationDetected, NoCall, WildType]
        );
        assert!(probe_set(&layout, &cohort, &UNSOURCED).unwrap().is_err());
        assert!(probe_set(&layout, &cohort, &UNSUPPORTED).unwrap().is_err());
    }

    #[test]
    fn mutant_majority_cohorts_keep_wild_type_calls() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        for id in ["g1", "g2"] {
            write_kset(&layout, id, WILD);
        }
        for id in ["r", "m1", "m2", "m3"] {
            write_kset(&layout, id, MUTANT);
        }
        let alone = probe_set(&layout, &["g1", "m1"], &PROBED).unwrap().unwrap();
        assert_eq!(alone.calls, [WildType, MutationDetected]);
        let cohort = ["r", "m3", "g2", "m2", "m1", "g1"];
        let set = probe_set(&layout, &cohort, &PROBED).unwrap().unwrap();
        assert_eq!(
            set.calls,
            [
                MutationDetected,
                MutationDetected,
                WildType,
                MutationDetected,
                MutationDetected,
                WildType
            ]
        );
    }

    fn fixture_set() -> probes::ProbeSet {
        probes::ProbeSet {
            assay: PROBED.id.into(),
            regions: vec![probes::ResolvedRegion {
                gene: "gyrA".into(),
                record: "c1".into(),
                source: "fixture wild type".into(),
                start: 17,
                end: 22,
                strand: "+".into(),
                sequence: "CGTCTG".into(),
                probe_kmers: 12,
            }],
            calls: vec![
                MutationDetected,
                WildType,
                WildType,
                NoCall,
                MutationDetected,
                NoCall,
                MutationDetected,
            ],
        }
    }

    #[test]
    fn probe_panels_score_called_samples_and_count_no_calls_apart() {
        let truth = [true, true, true, true, true, false, false];
        let panel = probe_panel(&PROBED, &fixture_set(), &[6, 5, 4, 3, 2, 1, 0], &truth);
        let m = &panel.metrics;
        assert_eq!((m.n, m.tp, m.fn_, m.tn, m.fp), (5, 2, 1, 1, 1));
        assert_eq!(panel.detected, [("mutation detected".to_string(), 2, 1)]);
        assert_eq!(
            panel.no_call,
            Some(crate::learn::NoCall {
                resistant: 2,
                susceptible: 0
            })
        );
        assert_eq!(
            panel.targets,
            ["gyrA 17..22 (6 bp, 12 probe k-mers) on c1, fixture wild type"]
        );
    }

    #[test]
    fn unsupported_assays_are_listed_with_their_reason_instead_of_a_panel() {
        let reason = "fixture synonymous changes read as mutations";
        let cache: ProbeCache = [
            (PROBED.id, Ok(fixture_set())),
            (UNSUPPORTED.id, Err(reason.to_string())),
        ]
        .into_iter()
        .collect();
        let truth = [true, true, true, true, true, false, false];
        let (panels, unsupported) = probe_results(
            &[&PROBED, &UNSUPPORTED],
            &cache,
            &[6, 5, 4, 3, 2, 1, 0],
            &truth,
        );
        assert_eq!(panels.len(), 1);
        assert_eq!(panels[0].id, PROBED.id);
        assert_eq!(
            unsupported,
            [UnsupportedAssay {
                id: "fixture_qrdr".into(),
                name: "fixture unsupported probes".into(),
                mirrors: "fixture".into(),
                reason: reason.into(),
            }]
        );
        let json = serde_json::to_value(&panels[0]).unwrap();
        assert_eq!(
            json["no_call"],
            serde_json::json!({"resistant": 2, "susceptible": 0})
        );
    }

    fn hit(group: &str) -> FamilyHit {
        FamilyHit {
            family: group.into(),
            group: group.into(),
            allele: format!("{group}-1"),
            containment: 1.0,
            class: "BETA-LACTAM".into(),
            subclass: "CARBAPENEM".into(),
        }
    }

    #[test]
    fn gene_panels_score_the_drug_s_targets_and_list_uncovered_organisms() {
        let (ctx, kpc) = ([hit("blaCTX-M")], [hit("blaKPC")]);
        // Resistant: KPC, CTX-M; susceptible: CTX-M, none.
        let hits: [&[FamilyHit]; 4] = [&kpc, &ctx, &ctx, &[]];
        let truth = [true, true, false, false];
        let (scored, unsupported) =
            gene_panels("meropenem", "Klebsiella pneumoniae", &hits, &truth);
        assert!(unsupported.is_empty());
        let bcid = scored
            .iter()
            .find(|p| p.id == "gram_negative_bcid")
            .unwrap();
        let m = &bcid.metrics;
        // CTX-M carriers are not called: one true and no false positive.
        assert_eq!((m.tp, m.fn_, m.fp, m.tn), (1, 1, 0, 2));
        assert_eq!(bcid.detected, [("blaKPC".to_string(), 1, 0)]);
        assert!(!bcid.targets.contains(&"blaCTX-M".to_string()));
        let (_, ceph) = gene_panels("ceftriaxone", "Klebsiella pneumoniae", &hits, &truth);
        assert!(ceph.is_empty());

        let (scored, unsupported) = gene_panels("cefoxitin", "Escherichia coli", &hits, &truth);
        assert!(scored.is_empty());
        assert_eq!(
            unsupported,
            [UnsupportedAssay {
                id: "mec".into(),
                name: "mecA/mecC PCR".into(),
                mirrors: "MRSA molecular assays (Xpert MRSA, BCID2 mecA/C)".into(),
                reason: panels::Unsupported::Organism.reason().into(),
            }]
        );
        let (scored, unsupported) =
            gene_panels("colistin", "Pseudomonas aeruginosa", &hits, &truth);
        assert!(scored.is_empty());
        let reasons: Vec<(&str, &str)> = unsupported
            .iter()
            .map(|u| (u.id.as_str(), u.reason.as_str()))
            .collect();
        assert_eq!(
            reasons,
            [
                ("gram_negative_bcid", panels::Unsupported::Drug.reason()),
                ("mcr", panels::Unsupported::Organism.reason()),
            ]
        );
    }

    #[test]
    fn bcid2_and_ctx_m_rows_differ_on_a_kpc_carrier_without_ctx_m() {
        let (ctx, kpc, ndm) = ([hit("blaCTX-M")], [hit("blaKPC")], [hit("blaNDM")]);
        // Resistant: KPC, CTX-M, NDM; susceptible: CTX-M, none.
        let hits: [&[FamilyHit]; 5] = [&kpc, &ctx, &ndm, &ctx, &[]];
        let truth = [true, true, true, false, false];
        let row = |drug: &str, id: &str| {
            let (scored, unsupported) = gene_panels(drug, "Klebsiella pneumoniae", &hits, &truth);
            assert!(unsupported.is_empty(), "{drug}");
            let p = scored.into_iter().find(|p| p.id == id).unwrap();
            let m = &p.metrics;
            ((m.tp, m.fn_, m.fp, m.tn), p.detected)
        };
        let detected = |rows: &[(&str, usize, usize)]| -> Vec<(String, usize, usize)> {
            rows.iter().map(|&(g, tp, fp)| (g.into(), tp, fp)).collect()
        };
        assert_eq!(
            row("ceftriaxone", "gram_negative_bcid"),
            (
                (3, 0, 1, 1),
                detected(&[("blaCTX-M", 1, 1), ("blaKPC", 1, 0), ("blaNDM", 1, 0)])
            )
        );
        assert_eq!(
            row("ceftriaxone", "ctx_m"),
            ((1, 2, 1, 1), detected(&[("blaCTX-M", 1, 1)]))
        );
        // NDM spares aztreonam: its carrier is no aztreonam call.
        assert_eq!(
            row("aztreonam", "gram_negative_bcid"),
            (
                (2, 1, 1, 1),
                detected(&[("blaCTX-M", 1, 1), ("blaKPC", 1, 0)])
            )
        );
    }

    fn phenotype(genome: &str, antibiotic: &str, reported: Call, mic: Option<Mic>) -> Phenotype {
        Phenotype {
            genome_id: genome.into(),
            species: "Fixture species".into(),
            antibiotic: antibiotic.into(),
            reported: Some(reported),
            conflict: false,
            mic,
            mic_spread: 0,
            label: Some(reported),
            label_from_mic: false,
            methods: vec![],
            standards: vec![],
            n_records: 1,
            public_mic_call: None,
            public_mic_atu: None,
            public_mic_status: None,
        }
    }

    fn dataset(antibiotic: &str) -> DatasetSpec {
        DatasetSpec {
            id: format!("fixture__{antibiotic}"),
            species: "Fixture species".into(),
            species_slug: "fixture".into(),
            antibiotic: antibiotic.into(),
            drug_class: "fixture class".into(),
            n_resistant: 2,
            n_susceptible: 2,
            n_intermediate: 0,
            n_with_mic: 2,
            n_labels_from_mic: 0,
            breakpoint: Some(Breakpoint {
                r_above: 2,
                agreement: 0.97,
                n: 60,
            }),
            min_class: 25,
            selection: None,
        }
    }

    /// Six genomes. Meropenem evaluates g0 R, g1 S, g3 R, and g5 S, listed
    /// out of column order. It skips g2, whose label is marked as inferred
    /// from its MIC, and g4, whose records conflict.
    fn inputs() -> SpeciesInputs {
        let genomes: Vec<String> = (0..6).map(|i| format!("g{i}")).collect();
        let mic = |log2, censor| Some(Mic { log2, censor });
        let mut inferred = phenotype("g2", "meropenem", Call::R, mic(6, Censor::Exact));
        inferred.label_from_mic = true;
        let mut conflicted = phenotype("g4", "meropenem", Call::S, mic(0, Censor::Exact));
        conflicted.conflict = true;
        let kset_digests: Vec<String> = genomes.iter().map(|g| format!("kset of {g}")).collect();
        SpeciesInputs {
            matrix: FeatureMatrix {
                summary: MatrixSummary {
                    k: 7,
                    genomes: genomes.clone(),
                    min_support: 1,
                    n_patterns: 2,
                    kmers_distinct: 9,
                    kmers_kept: 3,
                    kmers_rare: 4,
                    kmers_core: 2,
                    kset_digests: kset_digests.clone(),
                },
                patterns: BitMatrix {
                    rows: 2,
                    cols: 6,
                    words: 1,
                    data: vec![0b001001, 0b010110],
                },
                support: vec![2, 3],
                kmer_offsets: vec![0, 2, 3],
                kmers: vec![0x11, 0x12, 0x13],
            },
            structure: Structure {
                genomes: genomes.clone(),
                k: 7,
                kset_digests,
                lineages: crate::cluster::Lineages {
                    threshold: 0.005,
                    labels: vec![0, 0, 1, 1, 2, 2],
                    n_clusters: 3,
                    largest_share: 1.0 / 3.0,
                },
                merges: vec![],
                leaf_order: vec![],
                coords: vec![],
                nearest: vec![],
                sketch_size: species::SKETCH,
            },
            hits: [
                ("g0", vec![hit("blaKPC")]),
                ("g3", vec![hit("blaKPC"), hit("blaOXA")]),
            ]
            .into_iter()
            .map(|(g, h)| (g.to_string(), h))
            .collect(),
            contigs: genomes.iter().map(|g| (g.clone(), 40)).collect(),
            phenotypes: vec![
                phenotype("g3", "meropenem", Call::R, mic(4, Censor::Above)),
                phenotype("g0", "meropenem", Call::R, mic(3, Censor::Exact)),
                phenotype("g5", "meropenem", Call::S, mic(-1, Censor::AtMost)),
                phenotype("g1", "meropenem", Call::S, None),
                inferred,
                conflicted,
                phenotype("g1", "ciprofloxacin", Call::R, None),
                phenotype("g2", "ciprofloxacin", Call::S, mic(-2, Censor::Exact)),
            ],
            genomes: genomes
                .iter()
                .map(|g| {
                    let record = GenomeRecord {
                        genome_id: g.clone(),
                        isolation_country: Some("Fixture".into()),
                        collection_year: Some("2020".into()),
                        ..Default::default()
                    };
                    (g.clone(), record)
                })
                .collect(),
            datasets: vec![dataset("meropenem"), dataset("ciprofloxacin")],
        }
    }

    /// The reuse key `analyze_species` computes for `spec` with the default
    /// evaluation settings.
    fn key(input: &SpeciesInputs, spec: &DatasetSpec, catalog: Option<&Catalog>) -> String {
        input_fingerprint(
            input,
            spec,
            catalog,
            &EvalConfig::default(),
            matrix_digest(&input.matrix),
        )
    }

    /// The same genomes, lineage numbers, and presence bits in reversed
    /// matrix columns.
    fn reverse_columns(x: &mut SpeciesInputs) {
        let n = x.matrix.summary.genomes.len() as u32;
        x.matrix.summary.genomes.reverse();
        x.matrix.summary.kset_digests.reverse();
        x.structure.genomes.reverse();
        x.structure.kset_digests.reverse();
        x.structure.lineages.labels.reverse();
        x.structure.coords.reverse();
        for w in &mut x.matrix.patterns.data {
            *w = w.reverse_bits() >> (64 - n);
        }
    }

    fn row<'a>(input: &'a mut SpeciesInputs, genome: &str, antibiotic: &str) -> &'a mut Phenotype {
        input
            .phenotypes
            .iter_mut()
            .find(|p| p.genome_id == genome && p.antibiotic == antibiotic)
            .unwrap()
    }

    type Edit = fn(&mut SpeciesInputs, &mut DatasetSpec);

    fn meropenem_key_after(edit: Edit) -> String {
        let (mut input, mut spec) = (inputs(), dataset("meropenem"));
        edit(&mut input, &mut spec);
        key(&input, &spec, None)
    }

    #[test]
    fn fingerprint_changes_with_every_input_the_evaluation_reads() {
        let base = key(&inputs(), &dataset("meropenem"), None);
        assert_eq!(meropenem_key_after(|_, _| ()), base);
        let changes: &[(&str, Edit)] = &[
            ("reported call", |x, _| {
                row(x, "g3", "meropenem").reported = Some(Call::S)
            }),
            ("MIC value", |x, _| {
                row(x, "g0", "meropenem").mic.as_mut().unwrap().log2 = 4
            }),
            ("MIC censoring", |x, _| {
                row(x, "g0", "meropenem").mic.as_mut().unwrap().censor = Censor::Above
            }),
            ("MIC added", |x, _| {
                row(x, "g1", "meropenem").mic = Some(Mic {
                    log2: 0,
                    censor: Censor::Exact,
                })
            }),
            ("genome dropped", |x, _| {
                x.phenotypes.retain(|p| p.genome_id != "g5")
            }),
            ("evaluated genome swapped", |x, _| {
                // g4 takes g5's call and MIC; both share a lineage and have no
                // gene calls, so only the genome, and its matrix column, change.
                let g5 = row(x, "g5", "meropenem").clone();
                *row(x, "g4", "meropenem") = Phenotype {
                    genome_id: "g4".into(),
                    ..g5
                };
                row(x, "g5", "meropenem").conflict = true;
            }),
            ("genome order", |x, _| reverse_columns(x)),
            ("lineage label", |x, _| {
                // g5 is evaluation row 3 and matrix column 5.
                x.structure.lineages.labels[5] = 0
            }),
            ("lineage threshold", |x, _| {
                x.structure.lineages.threshold = 0.0025
            }),
            ("breakpoint", |_, s| {
                s.breakpoint.as_mut().unwrap().r_above = 3
            }),
            ("breakpoint removed", |_, s| s.breakpoint = None),
            ("antibiotic", |x, s| {
                // The same rows under another drug name.
                s.antibiotic = "imipenem".into();
                for p in &mut x.phenotypes {
                    if p.antibiotic == "meropenem" {
                        p.antibiotic = "imipenem".into();
                    }
                }
            }),
            ("matrix bit", |x, _| x.matrix.patterns.data[1] ^= 1),
            ("pattern support", |x, _| x.matrix.support[0] = 3),
            ("k-mer offset", |x, _| x.matrix.kmer_offsets[1] = 1),
            ("k-mer", |x, _| x.matrix.kmers[2] ^= 1),
            ("k", |x, _| x.matrix.summary.k = 31),
            ("matrix min_support", |x, _| {
                x.matrix.summary.min_support = 2
            }),
            ("matrix counts", |x, _| x.matrix.summary.kmers_rare = 5),
            ("gene call", |x, _| {
                x.hits.get_mut("g3").unwrap()[1].allele = "blaOXA-2".into()
            }),
            ("gene containment", |x, _| {
                x.hits.get_mut("g0").unwrap()[0].containment = 0.9
            }),
            ("gene call added", |x, _| {
                x.hits.insert("g1".into(), vec![hit("blaNDM")]);
            }),
            ("characters moved between gene-call fields", |x, _| {
                let h = &mut x.hits.get_mut("g0").unwrap()[0];
                h.family = "blaKP".into();
                h.group = "CblaKPC".into();
            }),
            ("kset content", |x, _| {
                // A recount of g3, column 3, with as many k-mers as before
                // but other ones.
                x.matrix.summary.kset_digests[3] = "another kset of g3".into()
            }),
            ("kset of a genome no row evaluates", |x, _| {
                // g2 is in the species matrix, which every dataset projects.
                x.matrix.summary.kset_digests[2] = "another kset of g2".into()
            }),
        ];
        for (what, edit) in changes {
            assert_ne!(meropenem_key_after(*edit), base, "{what}");
        }

        let dir = tempfile::tempdir().unwrap();
        let mut catalog = write_catalog(&Layout::new(dir.path()), "2026-01-01.1");
        let with_catalog = key(&inputs(), &dataset("meropenem"), Some(&catalog));
        assert_ne!(with_catalog, base, "catalog loaded");
        catalog.version = "2026-02-01.1".into();
        assert_ne!(
            key(&inputs(), &dataset("meropenem"), Some(&catalog)),
            with_catalog,
            "catalog version"
        );
    }

    #[test]
    fn fingerprint_tracks_the_dataset_class_minimum() {
        let base = key(&inputs(), &dataset("meropenem"), None);
        assert_ne!(
            meropenem_key_after(|_, spec| spec.min_class = 24),
            base,
            "min_class 25 to 24"
        );
    }

    #[test]
    fn fingerprint_tracks_mic_inferred_labels_added_on_a_matrix_genome() {
        let mut input = inputs();
        let id = "g6".to_string();
        input.matrix.summary.genomes.push(id.clone());
        input
            .matrix
            .summary
            .kset_digests
            .push(format!("kset of {id}"));
        input.matrix.patterns.cols += 1;
        input.structure.genomes.push(id.clone());
        input.structure.kset_digests.push(format!("kset of {id}"));
        input.structure.lineages.labels.push(0);
        let before = key(&input, &dataset("meropenem"), None);
        input.phenotypes.push(inferred(&id, "meropenem", Call::R));
        assert_ne!(key(&input, &dataset("meropenem"), None), before);
    }

    #[test]
    fn fingerprint_tracks_every_evaluation_config_field() {
        fn changed(edit: fn(&mut EvalConfig)) -> String {
            let input = inputs();
            let spec = dataset("meropenem");
            let mut cfg = EvalConfig::default();
            edit(&mut cfg);
            input_fingerprint(&input, &spec, None, &cfg, matrix_digest(&input.matrix))
        }

        let base = changed(|_| {});
        type ConfigChange<'a> = (&'a str, fn(&mut EvalConfig));
        let changes: &[ConfigChange<'_>] = &[
            ("folds", |c| c.folds += 1),
            ("inner_folds", |c| c.inner_folds += 1),
            ("scm_max_rules", |c| c.scm_max_rules += 1),
            ("cart_max_depth", |c| c.cart_max_depth += 1),
            ("forest.n_trees", |c| c.forest.n_trees += 1),
            ("forest.subsample", |c| c.forest.subsample += 0.1),
            ("forest.max_depth", |c| c.forest.max_depth += 1),
            ("forest.min_leaf", |c| c.forest.min_leaf += 1),
            ("forest.seed", |c| c.forest.seed += 1),
            ("gbt.rounds", |c| c.gbt.rounds += 1),
            ("gbt.learning_rate", |c| c.gbt.learning_rate += 0.1),
            ("gbt.max_depth", |c| c.gbt.max_depth += 1),
            ("gbt.lambda", |c| c.gbt.lambda += 1.0),
            ("gbt.min_child_weight", |c| c.gbt.min_child_weight += 1.0),
            ("gbt.colsample", |c| c.gbt.colsample += 0.1),
            ("gbt.patience", |c| c.gbt.patience += 1),
            ("gbt.seed", |c| c.gbt.seed += 1),
            ("screened_features", |c| c.screened_features += 1),
            ("lasso_lambdas", |c| c.lasso_lambdas += 1),
            ("seed", |c| c.seed += 1),
            ("learner_seed", |c| c.learner_seed = Some(c.seed)),
            ("tie_rule", |c| c.tie_rule = TieRule::Exact),
        ];
        for (field, edit) in changes {
            assert_ne!(changed(*edit), base, "{field}");
        }
        // Each fit takes its tie rule from `tie_rule`; the learners' own
        // copies are not read.
        assert_eq!(
            changed(|c| {
                c.forest.tie = TieRule::Exact;
                c.gbt.tie = TieRule::Exact;
            }),
            base
        );
    }

    #[test]
    fn the_default_fingerprint_is_the_one_main_computes() {
        // Pinned from main at 852ebc9 on the same fixture, so a flag that is
        // off cannot move a production fingerprint. Rewrite the value only
        // with a change that moves the fingerprint on purpose.
        let input = inputs();
        let spec = dataset("meropenem");
        let cfg = EvalConfig::default();
        assert_eq!(
            input_fingerprint(&input, &spec, None, &cfg, matrix_digest(&input.matrix)),
            "4979e60d3c8b1d6a"
        );
    }

    #[test]
    fn fingerprint_ignores_rows_and_fields_the_evaluation_does_not_read() {
        let input = inputs();
        let meropenem = dataset("meropenem");
        let Cohort { rows, columns, .. } =
            cohort(&meropenem, &input.phenotypes, &input.matrix.summary.genomes);
        let ids: Vec<&str> = rows.iter().map(|p| p.genome_id.as_str()).collect();
        assert_eq!(
            (ids, columns),
            (vec!["g0", "g1", "g3", "g5"], vec![0, 1, 3, 5])
        );
        let base = key(&input, &meropenem, None);
        let ignored: &[(&str, Edit)] = &[
            ("phenotype file order", |x, _| x.phenotypes.reverse()),
            ("other antibiotic", |x, _| {
                // g1 is also a meropenem row.
                row(x, "g1", "ciprofloxacin").reported = Some(Call::S)
            }),
            ("MIC-inferred row", |x, _| {
                let p = row(x, "g2", "meropenem");
                p.reported = Some(Call::S);
                p.mic = None;
            }),
            ("conflict row", |x, _| x.phenotypes.retain(|p| !p.conflict)),
            ("genome metadata", |x, _| {
                x.genomes.get_mut("g0").unwrap().isolation_country = Some("Elsewhere".into())
            }),
            ("drug class", |_, s| s.drug_class = "carbapenem".into()),
            ("dataset counts", |_, s| {
                s.n_resistant = 30;
                s.n_susceptible = 40;
                s.n_with_mic = 0;
            }),
            ("contigs", |x, _| {
                x.contigs.insert("g0".into(), 900);
            }),
            ("genome map", |x, _| {
                x.structure.coords = vec![[0.5, -0.5]; 6]
            }),
            ("lineage of a genome no row evaluates", |x, _| {
                // Column 2 holds g2, while evaluation row 2 is g3.
                x.structure.lineages.labels[2] = 9
            }),
        ];
        for (what, edit) in ignored {
            assert_eq!(meropenem_key_after(*edit), base, "{what}");
        }
    }

    #[test]
    fn rows_follow_matrix_columns_rather_than_genome_ids() {
        let mut input = inputs();
        reverse_columns(&mut input);
        let Cohort { rows, columns, .. } = cohort(
            &dataset("meropenem"),
            &input.phenotypes,
            &input.matrix.summary.genomes,
        );
        let ids: Vec<&str> = rows.iter().map(|p| p.genome_id.as_str()).collect();
        assert_eq!(
            (ids, columns),
            (vec!["g5", "g3", "g1", "g0"], vec![0, 2, 4, 5])
        );
    }

    #[test]
    fn swapping_genomes_with_identical_columns_changes_the_matrix_digest() {
        let base = inputs();
        let mut swapped = inputs();
        // g1 and g2 carry the same patterns, so the swap moves no bit.
        swapped.matrix.summary.genomes.swap(1, 2);
        assert_eq!(swapped.matrix.patterns.data, base.matrix.patterns.data);
        assert_ne!(matrix_digest(&swapped.matrix), matrix_digest(&base.matrix));
    }

    #[test]
    fn renumbering_singleton_lineages_changes_the_key_and_not_the_matrix_digest() {
        let mut input = inputs();
        let meropenem = dataset("meropenem");
        // g3 and g5 are singleton lineages. Swapping their numbers keeps every
        // grouping, but `grouped_folds` orders lineages by number before its
        // seeded shuffle.
        input.structure.lineages.labels = vec![0, 0, 1, 7, 2, 9];
        let (digest, before) = (matrix_digest(&input.matrix), key(&input, &meropenem, None));
        input.structure.lineages.labels = vec![0, 0, 1, 9, 2, 7];
        assert_eq!(matrix_digest(&input.matrix), digest);
        assert_ne!(key(&input, &meropenem, None), before);
    }

    /// Writes `input` where `load_inputs` reads it, with gene calls recorded
    /// under `calls`: a `Catalog::calls_version`, or "" for none.
    fn write_inputs(layout: &Layout, input: &SpeciesInputs, calls: &str) {
        input.matrix.save(&layout.matrix_dir("fixture")).unwrap();
        let summary = &input.matrix.summary;
        let counted = species::CountSummary {
            k: summary.k,
            genomes: summary
                .genomes
                .iter()
                .zip(&summary.kset_digests)
                .map(|(g, digest)| species::Counted {
                    genome_id: g.clone(),
                    n_kmers: 0,
                    stats: crate::fasta::SeqStats {
                        contigs: input.contigs[g],
                        ..Default::default()
                    },
                    catalog_version: calls.into(),
                    kset_digest: Some(digest.clone()),
                    sketch: Some(vec![]),
                    genes: input.hits.get(g).cloned().unwrap_or_default(),
                })
                .collect(),
            missing_fasta: vec![],
            failed: vec![],
            pending: vec![],
        };
        let dir = layout.species_dir("fixture");
        std::fs::write(
            dir.join("counted.json"),
            serde_json::to_vec(&counted).unwrap(),
        )
        .unwrap();
        std::fs::write(
            dir.join("structure.json"),
            serde_json::to_vec(&input.structure).unwrap(),
        )
        .unwrap();
        std::fs::create_dir_all(layout.curated()).unwrap();
        std::fs::write(
            layout.curated().join("datasets.json"),
            serde_json::to_vec(&input.datasets).unwrap(),
        )
        .unwrap();
        let phenotypes: Vec<String> = input
            .phenotypes
            .iter()
            .map(|p| serde_json::to_string(p).unwrap())
            .collect();
        std::fs::write(
            layout.curated().join("phenotypes.jsonl"),
            phenotypes.join("\n"),
        )
        .unwrap();
        let genomes: Vec<String> = input
            .genomes
            .values()
            .map(|g| serde_json::to_string(g).unwrap())
            .collect();
        crate::layout::ensure_parent(&layout.genomes()).unwrap();
        std::fs::write(layout.genomes(), genomes.join("\n")).unwrap();
    }

    /// Applies `edit` to `file` in the fixture's species directory.
    fn edit_json(layout: &Layout, file: &str, edit: impl FnOnce(&mut serde_json::Value)) {
        let path = layout.species_dir("fixture").join(file);
        let mut value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        edit(&mut value);
        std::fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
    }

    /// Saves a stand-in report under the key `analyze_species` computes for
    /// `antibiotic`, and returns its path and bytes. Neither fixture dataset
    /// has 25 genomes per class, so a recompute returns None and removes the
    /// file: a file that survives unchanged was reused.
    fn save_report(
        layout: &Layout,
        input: &SpeciesInputs,
        catalog: Option<&Catalog>,
        antibiotic: &str,
    ) -> (std::path::PathBuf, Vec<u8>) {
        let results = layout.results_dir("fixture");
        std::fs::create_dir_all(&results).unwrap();
        let path = results.join(format!("fixture__{antibiotic}.json"));
        let saved = serde_json::to_vec(&serde_json::json!({
            "evaluation": {"revision": EVALUATION_REVISION, "valid": true},
            "input_fingerprint": key(input, &dataset(antibiotic), catalog),
        }))
        .unwrap();
        std::fs::write(&path, &saved).unwrap();
        (path, saved)
    }

    fn learn(layout: &Layout) -> Result<Vec<String>> {
        analyze_species(layout, "fixture", &[], false, &EvalConfig::default())
    }

    #[test]
    fn learn_keeps_matching_reports_and_removes_those_of_datasets_that_no_longer_qualify() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = inputs();
        write_inputs(&layout, &input, "");
        let (current, saved) = save_report(&layout, &input, None, "meropenem");
        let stale = layout
            .results_dir("fixture")
            .join("fixture__ciprofloxacin.json");
        std::fs::write(
            &stale,
            serde_json::to_vec(&serde_json::json!({
                "evaluation": {"revision": 7},
                "input_fingerprint": key(&input, &dataset("ciprofloxacin"), None),
            }))
            .unwrap(),
        )
        .unwrap();
        // No kset is on disk, as after `--drop-ksets`; the key reads the
        // digests matrix.json records.
        assert!(!layout.kset_dir("fixture").exists());
        assert!(learn(&layout).unwrap().is_empty());
        assert_eq!(std::fs::read(&current).unwrap(), saved);
        assert!(!stale.exists());

        // One flipped pattern bit is an input change, with matrix.json as it was.
        let patterns = layout.matrix_dir("fixture").join("patterns.bin");
        let mut bytes = std::fs::read(&patterns).unwrap();
        bytes[0] ^= 1;
        std::fs::write(&patterns, bytes).unwrap();
        learn(&layout).unwrap();
        assert!(!current.exists());
    }

    /// The release's seeds keep `results/`; any other evaluation seed or a
    /// learner seed gets a folder of its own under `draws/`.
    #[test]
    fn reports_of_another_draw_get_a_folder_outside_results() {
        let layout = Layout::new("root");
        let dir = |seed, learner_seed| {
            let cfg = EvalConfig {
                seed,
                learner_seed,
                ..Default::default()
            };
            reports_dir(&layout, "fixture", &cfg)
        };
        let species = layout.species_dir("fixture");
        assert_eq!(dir(42, None), layout.results_dir("fixture"));
        assert_eq!(dir(43, None), species.join("draws/seed-43"));
        assert_eq!(dir(42, Some(42)), species.join("draws/seed-42-learner-42"));
        assert_eq!(dir(43, Some(7)), species.join("draws/seed-43-learner-7"));
        // Settings other than the seeds do not move the folder.
        let budget = EvalConfig {
            screened_features: 16000,
            ..Default::default()
        };
        assert_eq!(
            reports_dir(&layout, "fixture", &budget),
            layout.results_dir("fixture")
        );
    }

    /// A run at another seed reads and writes its own folder: the report in
    /// `results/` keeps its bytes, and a stale report in the draw's folder is
    /// the one removed. (Neither fixture dataset has 25 genomes per class,
    /// so a recompute removes the file; see `save_report`.)
    #[test]
    fn a_run_at_another_seed_leaves_the_released_reports_alone() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = inputs();
        write_inputs(&layout, &input, "");
        let (released, saved) = save_report(&layout, &input, None, "meropenem");
        let draw = EvalConfig {
            seed: 43,
            ..Default::default()
        };
        // The release's key is not the draw's: at seed 43 the released
        // report would read as stale and be recomputed if it were looked at.
        let spec = dataset("meropenem");
        let digest = matrix_digest(&input.matrix);
        assert_ne!(
            input_fingerprint(&input, &spec, None, &draw, digest),
            key(&input, &spec, None)
        );
        let folder = reports_dir(&layout, "fixture", &draw);
        std::fs::create_dir_all(&folder).unwrap();
        let stale = folder.join("fixture__meropenem.json");
        std::fs::write(&stale, &saved).unwrap();
        analyze_species(&layout, "fixture", &[], false, &draw).unwrap();
        assert_eq!(std::fs::read(&released).unwrap(), saved);
        assert!(!stale.exists());
        // And the release's own run still finds its report current.
        assert!(learn(&layout).unwrap().is_empty());
        assert_eq!(std::fs::read(&released).unwrap(), saved);
    }

    #[test]
    fn learn_recomputes_a_current_report_whose_audit_is_invalid() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = inputs();
        write_inputs(&layout, &input, "");
        let (report, saved) = save_report(&layout, &input, None, "meropenem");
        let mut invalid: serde_json::Value = serde_json::from_slice(&saved).unwrap();
        invalid["evaluation"]["valid"] = false.into();
        invalid["evaluation"]["reasons"] =
            serde_json::json!(["random split outer fold 1 has an unconverged two-class lasso fit"]);
        std::fs::write(&report, serde_json::to_vec(&invalid).unwrap()).unwrap();
        // Same revision and fingerprint, so only the audit decides: the
        // report is recomputed, which for this fixture removes it.
        learn(&layout).unwrap();
        assert!(!report.exists());
    }

    /// 150 genomes in 30 lineages of five. Meropenem calls every third
    /// genome resistant; two features mark resistance and three are noise.
    fn scan_inputs() -> SpeciesInputs {
        scan_inputs_of(150, &[])
    }

    /// The scan fixture's rules over `n` genomes in lineages of five, with a
    /// sixth feature present in the genomes `rare` when it names any.
    fn scan_inputs_of(n: usize, rare: &[usize]) -> SpeciesInputs {
        let genomes: Vec<String> = (0..n).map(|i| format!("g{i}")).collect();
        let kset_digests: Vec<String> = genomes.iter().map(|g| format!("kset of {g}")).collect();
        let rules: [fn(usize) -> bool; 5] = [
            |i| (i % 3 == 0 && i % 10 != 0) || i % 20 == 1,
            |i| i % 3 == 0 && i % 7 != 0,
            |i| i % 5 == 0,
            |i| i % 7 == 1,
            |i| i % 4 < 2,
        ];
        let mut patterns = BitMatrix::with_cols(n);
        let mut support = Vec::new();
        for rule in rules {
            let row = Bits::from_indices(n, (0..n).filter(|&i| rule(i)));
            support.push(row.count());
            patterns.push_row(row.words());
        }
        if !rare.is_empty() {
            let row = Bits::from_indices(n, rare.iter().copied());
            support.push(row.count());
            patterns.push_row(row.words());
        }
        let rows = patterns.rows;
        SpeciesInputs {
            matrix: FeatureMatrix {
                summary: MatrixSummary {
                    k: 7,
                    genomes: genomes.clone(),
                    min_support: 1,
                    n_patterns: rows,
                    kmers_distinct: rows as u64,
                    kmers_kept: rows as u64,
                    kmers_rare: 0,
                    kmers_core: 0,
                    kset_digests: kset_digests.clone(),
                },
                patterns,
                support,
                kmer_offsets: (0..=rows as u64).collect(),
                kmers: (0x21..0x21 + rows as u64).collect(),
            },
            structure: Structure {
                genomes: genomes.clone(),
                k: 7,
                kset_digests,
                lineages: crate::cluster::Lineages {
                    threshold: 0.005,
                    labels: (0..n).map(|i| (i / 5) as u32).collect(),
                    n_clusters: n / 5,
                    largest_share: 5.0 / n as f64,
                },
                merges: vec![],
                leaf_order: vec![],
                coords: vec![],
                nearest: vec![],
                sketch_size: species::SKETCH,
            },
            hits: HashMap::new(),
            contigs: genomes.iter().map(|g| (g.clone(), 40)).collect(),
            phenotypes: genomes
                .iter()
                .enumerate()
                .map(|(i, g)| {
                    let call = if i % 3 == 0 { Call::R } else { Call::S };
                    phenotype(g, "meropenem", call, None)
                })
                .collect(),
            genomes: genomes
                .iter()
                .map(|g| {
                    let record = GenomeRecord {
                        genome_id: g.clone(),
                        ..Default::default()
                    };
                    (g.clone(), record)
                })
                .collect(),
            datasets: vec![dataset("meropenem")],
        }
    }

    /// The C4 floor arm (`learn::screen_arm`) fixes the drawn run's
    /// projection floor as it fixes the fits'; without it the floor is
    /// max(3, n/200). SYNTHETIC cohorts of 799, 800 and 1600 genomes.
    #[test]
    fn the_c4_floor_arm_fixes_the_drawn_projections_floor_on_both_sides_of_800() {
        use crate::learn::screen_arm::{self, Rule, Settings};
        let dir = tempfile::tempdir().unwrap();
        for (n, default) in [(799, 3), (800, 4), (1600, 8)] {
            let input = scan_inputs_of(n, &[]);
            let spec = &input.datasets[0];
            let plain = eval_inputs(&input, spec).unwrap().unwrap();
            assert_eq!((plain.cohort.rows.len(), plain.min_support), (n, default));
            let settings = Settings {
                rule: Rule::ChiSquare,
                floor: Some(3),
                out: dir.path().to_path_buf(),
            };
            let fixed = screen_arm::with_settings(settings, || {
                eval_inputs(&input, spec).unwrap().unwrap().min_support
            });
            assert_eq!(fixed, 3, "{n} genomes");
        }
    }

    /// Every file under `dir` with its size and modification time.
    fn tree(dir: &std::path::Path) -> Vec<(std::path::PathBuf, u64, std::time::SystemTime)> {
        let mut out = Vec::new();
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            let meta = std::fs::metadata(&path).unwrap();
            if meta.is_dir() {
                out.extend(tree(&path));
            } else {
                out.push((path, meta.len(), meta.modified().unwrap()));
            }
        }
        out.sort();
        out
    }

    /// The scan fixture's settings, small enough for a test.
    fn fold_file_config() -> EvalConfig {
        EvalConfig {
            forest: ForestParams {
                n_trees: 4,
                ..Default::default()
            },
            gbt: GbtParams {
                rounds: 5,
                ..Default::default()
            },
            lasso_lambdas: 10,
            ..Default::default()
        }
    }

    /// A fold file for the synthetic scan fixture's meropenem dataset, as the
    /// text a user would write: genomes by index into `g0..g149`.
    fn fold_file_text(test: &[Vec<usize>], train: &[usize], unused: &[usize]) -> String {
        let list = |ids: &[usize]| {
            let quoted: Vec<String> = ids.iter().map(|i| format!("\"g{i}\"")).collect();
            quoted.join(",")
        };
        let folds: Vec<String> = test.iter().map(|f| format!("[{}]", list(f))).collect();
        format!(
            "{{\"format\":\"grm-fold-file-v1\",\"dataset\":\"fixture__meropenem\",\"scheme\":\"first-public-past\",\"test\":[{}],\"train\":[{}],\"unused\":[{}]}}\n",
            folds.join(","),
            list(train),
            list(unused)
        )
    }

    /// A result's `split` without its fit timings.
    fn timeless_split(result: &serde_json::Value) -> serde_json::Value {
        let mut split = result["split"].clone();
        for learner in split["learners"].as_array_mut().unwrap() {
            learner.as_object_mut().unwrap().remove("seconds");
        }
        split
    }

    #[test]
    fn a_fold_file_is_scored_as_written_and_its_result_records_the_files_sha256() {
        // Synthetic: the scan fixture's 150 genomes. Every fifth is tested,
        // three in five train, and one in five is in no fold.
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = scan_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();
        let pick = |keep: fn(usize) -> bool| (0..150).filter(|&i| keep(i)).collect::<Vec<_>>();
        let (test, train, unused) = (
            pick(|i| i % 5 == 0),
            pick(|i| (1..4).contains(&(i % 5))),
            pick(|i| i % 5 == 4),
        );
        let file = dir.path().join("folds.json");
        let text = fold_file_text(std::slice::from_ref(&test), &train, &unused);
        std::fs::write(&file, &text).unwrap();
        let out = dir.path().join("out");
        let before = tree(&root);
        let run = |force: bool| evaluate_fold_file(&layout, "fixture", &file, &out, force, &cfg);
        let read = |path: &std::path::Path| -> serde_json::Value {
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
        };

        let path = run(false).unwrap();
        assert_eq!(path, out.join("fixture__meropenem.first-public-past.json"));
        // The data root is read and not written: no report, nothing changed.
        assert_eq!(tree(&root), before);
        assert!(!layout.results_dir("fixture").exists());
        let result = read(&path);
        // `sha256sum` of the same bytes, taken outside this code.
        assert_eq!(
            result["fold_file_sha256"],
            "5407b930b255a57cba6c13cdd0c3ba13dfd451bf75496474831c50e4a4f4e210"
        );
        assert_eq!(result["format"], FOLD_RESULT_FORMAT);
        assert_eq!(result["evaluation_revision"], EVALUATION_REVISION);
        let spec = dataset("meropenem");
        assert_eq!(
            result["input_fingerprint"],
            input_fingerprint(&input, &spec, None, &cfg, matrix_digest(&input.matrix))
        );
        assert_eq!(result["eval_config"], serde_json::to_value(&cfg).unwrap());
        assert_eq!(
            (
                &result["id"],
                &result["species_slug"],
                &result["antibiotic"]
            ),
            (
                &serde_json::json!("fixture__meropenem"),
                &serde_json::json!("fixture"),
                &serde_json::json!("meropenem")
            )
        );
        assert_eq!(result["scheme"], "first-public-past");
        assert_eq!(result["min_support"], 3);
        assert_eq!(
            result["counts"],
            serde_json::json!({
                "samples": 150, "resistant": 50, "tested": 30, "train": 90, "unused": 30
            })
        );
        let e = eval_inputs(&input, &spec).unwrap().unwrap();
        let role = |i: usize| match i % 5 {
            0 => eval::Role::Test(0),
            4 => eval::Role::Unused,
            _ => eval::Role::Train,
        };
        let roles: Vec<eval::Role> = e
            .cohort
            .rows
            .iter()
            .map(|p| role(p.genome_id[1..].parse().unwrap()))
            .collect();
        let direct = eval::evaluate_assigned(
            &spec.id,
            "first-public-past",
            &e.ds.x,
            &e.ds.y,
            &e.groups,
            &e.duplicates,
            &roles,
            1,
            &cfg,
        )
        .unwrap();
        assert_eq!(
            result["folds"],
            serde_json::json!([{
                "train": 90, "train_resistant": 30, "test": 30, "test_resistant": 10,
                "candidates": direct.folds[0].candidates,
            }])
        );
        let samples = result["samples"].as_array().unwrap();
        assert_eq!(samples.len(), 30);
        for (sample, &i) in samples.iter().zip(&test) {
            assert_eq!(
                *sample,
                serde_json::json!({"genome_id": format!("g{i}"), "resistant": i % 3 == 0, "fold": 0})
            );
        }
        // The file's partition reaches the evaluator as written.
        let mut expected = serde_json::json!({"split": direct.result});
        expected = timeless_split(&expected);
        assert_eq!(timeless_split(&result), expected);
        let learners = result["split"]["learners"].as_array().unwrap();
        assert_eq!(learners.len(), eval::LEARNERS.len());
        for learner in learners {
            assert_eq!(learner["scores"].as_array().unwrap().len(), 30);
            assert_eq!(learner["metrics"]["n"], 30);
        }

        // A result is replaced only on request, and the rerun is the same.
        let refused = format!("{:#}", run(false).unwrap_err());
        assert!(
            refused.ends_with("exists; pass --force to replace it"),
            "{refused}"
        );
        run(true).unwrap();
        assert_eq!(timeless_split(&read(&path)), timeless_split(&result));

        // One more byte in the file is another hash and the same partition.
        std::fs::write(&file, format!("{text}\n")).unwrap();
        run(true).unwrap();
        let respaced = read(&path);
        assert_eq!(
            respaced["fold_file_sha256"],
            "530cb135cbd9a8d8bee7d26fddb68c2c0966a822f3207c2f9bee38151bbc5d07"
        );
        assert_eq!(timeless_split(&respaced), timeless_split(&result));
        assert_eq!(tree(&root), before);
    }

    #[test]
    fn genomes_a_fold_file_leaves_unused_set_neither_the_support_floor_nor_the_tuning_groups() {
        // Synthetic: the scan fixture's 150 genomes with a sixth feature in
        // g1, g2 and g3, all three training. Every fifth genome is tested and
        // the rest train. The same file is then scored on a cohort of 800,
        // whose 650 more genomes, g150 to g799, are unused, and two of them,
        // g700 and g701 of one lineage, are k-mer-identical copies. A floor
        // from the whole cohort would be 4 (800 / 200) and drop the sixth
        // feature, whose training support is 3; a copy group among unused
        // genomes would move every fold onto grouped tuning draws.
        let rare = [1, 2, 3];
        let tested: Vec<usize> = (0..150).filter(|i| i % 5 == 0).collect();
        let train: Vec<usize> = (0..150).filter(|i| i % 5 != 0).collect();
        let cfg = fold_file_config();
        let run = |input: &SpeciesInputs, unused: &[usize]| -> serde_json::Value {
            let dir = tempfile::tempdir().unwrap();
            let layout = Layout::new(dir.path().join("data"));
            write_inputs(&layout, input, "");
            let file = dir.path().join("folds.json");
            let text = fold_file_text(std::slice::from_ref(&tested), &train, unused);
            std::fs::write(&file, text).unwrap();
            let out = dir.path().join("out");
            let path = evaluate_fold_file(&layout, "fixture", &file, &out, false, &cfg).unwrap();
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
        };
        let alone = run(&scan_inputs_of(150, &rare), &[]);
        let mut wide = scan_inputs_of(800, &rare);
        for digests in [
            &mut wide.matrix.summary.kset_digests,
            &mut wide.structure.kset_digests,
        ] {
            digests[701] = digests[700].clone();
        }
        let unused: Vec<usize> = (150..800).collect();
        let among = run(&wide, &unused);
        assert_eq!(among["counts"]["samples"], 800);
        assert_eq!(among["counts"]["unused"], 650);
        assert_eq!(
            (&alone["min_support"], &among["min_support"]),
            (&3.into(), &3.into())
        );
        // The sixth feature is a candidate at floor 3.
        let without = run(&scan_inputs_of(150, &[]), &[]);
        assert_eq!(
            alone["folds"][0]["candidates"].as_u64().unwrap(),
            without["folds"][0]["candidates"].as_u64().unwrap() + 1
        );
        assert_eq!(among["folds"], alone["folds"]);
        assert_eq!(among["split"]["n_groups"], 30);
        assert_eq!(timeless_split(&among), timeless_split(&alone));
    }

    #[test]
    fn a_fold_file_that_does_not_fit_its_dataset_writes_no_result() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        write_inputs(&layout, &scan_inputs(), "");
        let cfg = fold_file_config();
        let file = dir.path().join("folds.json");
        let out = dir.path().join("out");
        let refusal = |text: &str| {
            std::fs::write(&file, text).unwrap();
            let error = evaluate_fold_file(&layout, "fixture", &file, &out, false, &cfg)
                .expect_err("the fold file is refused");
            assert!(
                !out.exists(),
                "a refused file wrote under {}",
                out.display()
            );
            format!("{error:#}")
        };
        let all: Vec<usize> = (0..150).collect();
        let named = |words: &str| format!("fold file {}: {words}", file.display());

        // One genome short: g149 is under no role.
        assert_eq!(
            refusal(&fold_file_text(&[all[..30].to_vec()], &all[30..149], &[])),
            named(
                "the fold file leaves out 1 of the 150 samples of fixture__meropenem, first g149; list every sample under test, train or unused"
            )
        );
        // A genome the cohort does not hold.
        let mut foreign = all[30..].to_vec();
        foreign.push(150);
        assert_eq!(
            refusal(&fold_file_text(&[all[..30].to_vec()], &foreign, &[])),
            named("train names genome g150, which is not a sample of fixture__meropenem")
        );
        // Another dataset's file.
        let other = fold_file_text(&[all[..30].to_vec()], &all[30..], &[])
            .replace("fixture__meropenem", "fixture__colistin");
        assert_eq!(
            refusal(&other),
            named("\"fixture__colistin\" is not a dataset of fixture")
        );
        // A partition the evaluator refuses: g0, g3, ... g27 are the only
        // resistant test genomes, so a test fold of the rest lacks a class.
        let susceptible: Vec<usize> = (0..30).filter(|i| i % 3 != 0).collect();
        let rest: Vec<usize> = (0..150).filter(|i| !susceptible.contains(i)).collect();
        assert_eq!(
            refusal(&fold_file_text(&[susceptible], &rest, &[])),
            named("first-public-past outer fold 0's test samples lack one or both classes")
        );
        assert!(refusal("{").starts_with(&named("parse")));
    }

    #[test]
    fn a_fold_file_that_separates_a_genome_from_its_copy_is_refused_by_genome_id() {
        // Synthetic: the scan fixture with g0 and g1, of one lineage, given
        // one k-mer set digest, so they are k-mer-identical copies.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let mut input = scan_inputs();
        for digests in [
            &mut input.matrix.summary.kset_digests,
            &mut input.structure.kset_digests,
        ] {
            digests[1] = digests[0].clone();
        }
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();
        let file = dir.path().join("folds.json");
        let out = dir.path().join("out");
        let run = |test: &[Vec<usize>], train: &[usize], unused: &[usize]| {
            std::fs::write(&file, fold_file_text(test, train, unused)).unwrap();
            evaluate_fold_file(&layout, "fixture", &file, &out, true, &cfg)
        };
        let tested = |first: &[usize]| -> Vec<usize> {
            first.iter().copied().chain((2..30).step_by(3)).collect()
        };
        let training: Vec<usize> = (2..150).filter(|i| !tested(&[]).contains(i)).collect();
        // g0 tested, its copy g1 training.
        let mut with_copy = training.clone();
        with_copy.push(1);
        let apart = format!(
            "{:#}",
            run(&[tested(&[0])], &with_copy, &[]).expect_err("the copy trains")
        );
        assert_eq!(
            apart,
            format!(
                "fold file {}: test fold 0 tests genome g0 and trains on genome g1, its k-mer-identical copy; test both in one fold or list one under unused",
                file.display()
            )
        );
        assert!(!out.exists());
        // The copy in another test fold still trains fold 0.
        let folds = [tested(&[0]), vec![1, 30, 31, 32, 33, 34, 35]];
        let others: Vec<usize> = training
            .iter()
            .copied()
            .filter(|i| !(30..36).contains(i))
            .collect();
        let error = format!(
            "{:#}",
            run(&folds, &others, &[]).expect_err("the copy trains")
        );
        assert!(
            error.contains("test fold 0 tests genome g0 and trains on genome g1"),
            "{error}"
        );
        // Tested together, or one of them unused, the file is scored.
        run(&[tested(&[0, 1])], &training, &[]).unwrap();
        run(&[tested(&[0])], &training, &[1]).unwrap();
    }

    #[test]
    fn a_fold_file_that_repeats_the_random_split_gives_the_reports_random_rows() {
        // The scan fixture's random split, as `analyze_dataset` draws it,
        // written to a fold file and read back through `grm learn --fold-file`.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let input = scan_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();
        let spec = dataset("meropenem");
        let e = eval_inputs(&input, &spec).unwrap().unwrap();
        let drawn = eval::evaluate(
            &spec.id,
            &e.ds.x,
            &e.ds.y,
            &e.groups,
            &e.duplicates,
            e.min_support,
            None,
            &cfg,
        )
        .unwrap();
        let random = &drawn.splits[0];
        assert_eq!(random.scheme, "random");
        let mut test = vec![Vec::new(); cfg.folds];
        for (row, &fold) in e.cohort.rows.iter().zip(&random.test_fold) {
            test[fold].push(row.genome_id[1..].parse::<usize>().unwrap());
        }
        let file = dir.path().join("folds.json");
        std::fs::write(&file, fold_file_text(&test, &[], &[])).unwrap();
        let out = dir.path().join("out");
        let path = evaluate_fold_file(&layout, "fixture", &file, &out, false, &cfg).unwrap();
        let result: serde_json::Value =
            serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
        let mut expected = serde_json::json!({"split": random});
        expected["split"]["scheme"] = "first-public-past".into();
        assert_eq!(timeless_split(&result), timeless_split(&expected));
        assert_eq!(result["counts"]["tested"], 150);
    }

    #[test]
    fn the_lasso_scan_fits_the_report_inputs_as_the_evaluator_does() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = scan_inputs();
        write_inputs(&layout, &input, "");
        let before = tree(dir.path());
        let cfg = EvalConfig {
            forest: ForestParams {
                n_trees: 4,
                ..Default::default()
            },
            gbt: GbtParams {
                rounds: 5,
                ..Default::default()
            },
            lasso_lambdas: 10,
            ..Default::default()
        };
        let spec = dataset("meropenem");
        let ids = [spec.id.clone()];
        let mut events = Vec::new();
        let mut points = 0;
        lasso_scan(
            &layout,
            "fixture",
            &ids,
            &cfg,
            true,
            &mut |id, e| {
                assert_eq!(id, spec.id);
                events.push(e.clone());
                Ok(())
            },
            &mut |id, _| {
                assert_eq!(id, spec.id);
                points += 1;
            },
        )
        .unwrap();
        // The scan reads the data root and writes nothing to it.
        assert_eq!(tree(dir.path()), before);

        let LassoOnlyEvent::Inputs {
            samples,
            resistant,
            lineages,
            min_support,
            input_fingerprint: fingerprint,
            ..
        } = &events[0]
        else {
            panic!("{:?}", events[0]);
        };
        assert_eq!(
            (*samples, *resistant, *lineages, *min_support),
            (150, 50, 30, 3)
        );
        let digest = matrix_digest(&input.matrix);
        assert_eq!(
            *fingerprint,
            input_fingerprint(&input, &spec, None, &cfg, digest)
        );

        // Its fits are the evaluator's lasso fits on the report's inputs.
        let e = eval_inputs(&input, &spec).unwrap().unwrap();
        let out = eval::evaluate(
            &spec.id,
            &e.ds.x,
            &e.ds.y,
            &e.groups,
            &e.duplicates,
            e.min_support,
            None,
            &cfg,
        )
        .unwrap();
        let fits: Vec<&eval::LassoOnlyFit> = events
            .iter()
            .filter_map(|e| match e {
                LassoOnlyEvent::Fit(f) => Some(f),
                _ => None,
            })
            .collect();
        assert_eq!(fits.len(), 2 * cfg.folds + 1);
        let traced: usize = fits
            .iter()
            .map(|f| f.trace.path.len() + f.trace.refit.len())
            .sum();
        assert_eq!(points, traced);
        for split in &out.splits {
            assert!(split.unavailable_reason.is_none());
            let lasso = split
                .learners
                .iter()
                .find(|l| l.learner == "lasso")
                .unwrap();
            for (fold, audit) in lasso.lasso_fits.as_ref().unwrap().iter().enumerate() {
                let fit = fits
                    .iter()
                    .find(|f| f.scheme == split.scheme && f.outer_fold == Some(fold))
                    .unwrap();
                assert_eq!(fit.audit.as_ref(), Some(audit));
            }
        }
        let last = fits.last().unwrap();
        assert_eq!(last.audit, out.finals.lasso_fit);
        assert_eq!(
            last.model.as_ref().map(|m| &m.coef),
            out.finals.lasso.as_ref().map(|m| &m.coef)
        );

        // Without fits it reports the inputs alone, and it refuses a dataset
        // the curation does not list before fitting anything.
        let mut inputs_only = Vec::new();
        lasso_scan(
            &layout,
            "fixture",
            &ids,
            &cfg,
            false,
            &mut |_, e| {
                inputs_only.push(e.clone());
                Ok(())
            },
            &mut |_, _| unreachable!("nothing is fitted"),
        )
        .unwrap();
        assert!(matches!(&inputs_only[..], [LassoOnlyEvent::Inputs { .. }]));
        let missing = ["fixture__nothing".to_string()];
        let error = lasso_scan(
            &layout,
            "fixture",
            &missing,
            &cfg,
            true,
            &mut |_, _| unreachable!("nothing to report"),
            &mut |_, _| unreachable!("nothing is fitted"),
        )
        .unwrap_err();
        assert!(format!("{error:#}").contains("no curated dataset fixture__nothing"));
    }

    /// Writes `scan_inputs` as a data root, with a stand-in revision-7 report
    /// whose fingerprint matches, for the scan harness's end-to-end test
    /// (`scripts/lasso-scan/smoke.sh`).
    #[test]
    #[ignore = "writes the scan smoke root; set GRM_LASSO_SCAN_FIXTURE to a new directory"]
    fn write_lasso_scan_fixture_root() {
        let root = std::path::PathBuf::from(
            std::env::var("GRM_LASSO_SCAN_FIXTURE").expect("set GRM_LASSO_SCAN_FIXTURE"),
        );
        assert!(
            std::fs::read_dir(&root).map_or(true, |mut d| d.next().is_none()),
            "{} must be new or empty",
            root.display()
        );
        let layout = Layout::new(&root);
        let input = scan_inputs();
        write_inputs(&layout, &input, "");
        let spec = dataset("meropenem");
        let results = layout.results_dir("fixture");
        std::fs::create_dir_all(&results).unwrap();
        // The scan reads revision-7 lasso seconds from each split's lasso row:
        // far more than a debug build takes on this fixture, so a clean smoke
        // run is a go.
        let split = |scheme: &str| {
            serde_json::json!({
                "scheme": scheme,
                "folds": 5,
                "learners": [{"learner": "lasso", "seconds": 30.0}],
            })
        };
        let report = serde_json::json!({
            "evaluation": {"revision": 7, "valid": true},
            "id": spec.id,
            "species_slug": "fixture",
            "input_fingerprint": key(&input, &spec, None),
            "seconds": 3.0,
            "splits": [split("random"), split("lineage")],
        });
        std::fs::write(
            results.join(format!("{}.json", spec.id)),
            serde_json::to_vec(&report).unwrap(),
        )
        .unwrap();
    }

    #[test]
    fn a_rebuild_in_reversed_genome_order_recomputes_and_a_new_map_alone_does_not() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let mut input = inputs();
        input.structure.lineages.labels = vec![0, 0, 1, 7, 2, 9];
        input.structure.coords = (0..6).map(|i| [i as f32, 0.0]).collect();
        write_inputs(&layout, &input, "");
        let (report, saved) = save_report(&layout, &input, None, "meropenem");

        input.structure.coords = (0..6).map(|i| [0.0, i as f32]).collect();
        write_inputs(&layout, &input, "");
        learn(&layout).unwrap();
        assert_eq!(std::fs::read(&report).unwrap(), saved);

        // Structure and matrix rebuilt after a recount read the genome list
        // backwards: reversed columns, a new map, and the singleton lineages
        // of g3 and g5 numbered the other way round.
        reverse_columns(&mut input);
        input.structure.lineages.labels = vec![7, 2, 9, 1, 0, 0];
        input.structure.coords = (0..6).map(|i| [i as f32, i as f32]).collect();
        write_inputs(&layout, &input, "");
        learn(&layout).unwrap();
        assert!(!report.exists());
    }

    /// Why `grm learn` refuses the fixture after `edit`, which leaves the
    /// saved report as it was.
    fn refusal_after(edit: impl FnOnce(&Layout)) -> String {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = inputs();
        write_inputs(&layout, &input, "");
        let (report, saved) = save_report(&layout, &input, None, "meropenem");
        edit(&layout);
        let err = format!("{:#}", learn(&layout).unwrap_err());
        assert_eq!(std::fs::read(&report).unwrap(), saved);
        err
    }

    #[test]
    fn learn_refuses_counts_recorded_before_kset_digests() {
        let err = refusal_after(|layout| {
            edit_json(layout, "counted.json", |c| {
                for g in c["genomes"].as_array_mut().unwrap() {
                    g.as_object_mut().unwrap().remove("kset_digest");
                }
            })
        });
        assert_eq!(
            err,
            "counted.json records no kset digest for g0 (it predates them); rerun `grm count --species fixture`"
        );
    }

    #[test]
    fn learn_refuses_a_structure_or_matrix_not_built_from_the_counts() {
        // `grm count --k 21` after both were built at k = 7.
        let err = refusal_after(|l| edit_json(l, "counted.json", |c| c["k"] = 21.into()));
        assert_eq!(
            err,
            "structure.json was built at k = 7 and counted.json records k = 21; matrix.json was built at k = 7 and counted.json records k = 21; rerun `grm structure` and `grm matrix`"
        );
        let err = refusal_after(|l| {
            edit_json(l, "counted.json", |c| {
                c["genomes"].as_array_mut().unwrap().reverse()
            })
        });
        let other_order =
            "lists other genomes than counted.json, or the same genomes in another order";
        assert_eq!(
            err,
            format!(
                "structure.json {other_order}; matrix.json {other_order}; rerun `grm structure` and `grm matrix`"
            )
        );
        // Each file as `grm structure` or `grm matrix` wrote it before kset
        // digests, beside the other one current.
        let err = refusal_after(|l| {
            edit_json(l, "structure.json", |s| {
                let s = s.as_object_mut().unwrap();
                s.remove("k");
                s.remove("kset_digests");
            })
        });
        assert_eq!(
            err,
            "structure.json records no kset digests (it predates them); rerun `grm structure`"
        );
        let err = refusal_after(|l| {
            edit_json(l, "matrix/matrix.json", |m| {
                m.as_object_mut().unwrap().remove("kset_digests");
            })
        });
        assert_eq!(
            err,
            "matrix.json records no kset digests (it predates them); rerun `grm matrix`"
        );
        let err = refusal_after(|l| {
            edit_json(l, "matrix/matrix.json", |m| {
                m["kset_digests"][1] = "another kset of g1".into()
            })
        });
        assert_eq!(
            err,
            "matrix.json was built from other ksets than counted.json records; rerun `grm matrix`"
        );
    }

    /// Writes a catalog with one synthetic gene at `version` and loads it at the
    /// fixture's k.
    fn write_catalog(layout: &Layout, version: &str) -> Catalog {
        let dir = layout.catalog_dir();
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join("ReferenceGeneCatalog.txt"),
            "type\tclass\tsubclass\trefseq_protein_accession\tgenbank_protein_accession\tgene_family\tproduct_name\n\
             AMR\tfixture\tfixture\tREF\t\tfixture\tfixture\n",
        ).unwrap();
        std::fs::write(
            dir.join("AMR_CDS.fa"),
            format!(">REF\n{}\n", "ACGT".repeat(16)),
        )
        .unwrap();
        std::fs::write(dir.join("version.txt"), version).unwrap();
        Catalog::load(&dir, &KmerSpace::new(7)).unwrap()
    }

    #[test]
    fn learn_refuses_gene_calls_from_another_catalog_or_one_that_no_longer_loads() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let input = inputs();
        let v1 = write_catalog(&layout, "v1");
        write_inputs(&layout, &input, &v1.calls_version());
        let (report, saved) = save_report(&layout, &input, Some(&v1), "meropenem");
        learn(&layout).unwrap();
        assert_eq!(std::fs::read(&report).unwrap(), saved);

        write_catalog(&layout, "v2");
        let err = format!("{:#}", learn(&layout).unwrap_err());
        assert!(
            err.contains("g0 has gene calls from catalog v1|group-calls-v2, and"),
            "{err}"
        );
        assert!(
            err.contains("now holds catalog v2|group-calls-v2; rerun `grm count`"),
            "{err}"
        );
        assert_eq!(std::fs::read(&report).unwrap(), saved);

        std::fs::remove_dir_all(layout.catalog_dir()).unwrap();
        let err = format!("{:#}", learn(&layout).unwrap_err());
        assert!(
            err.contains("which no longer loads: run `grm fetch catalog` first"),
            "{err}"
        );
        assert_eq!(std::fs::read(&report).unwrap(), saved);
    }

    /// Synthetic: 51 genomes, 25 reported resistant and 25 reported
    /// susceptible to meropenem (the default minimum admits them) and one
    /// whose label comes from its MIC alone, in ten lineages, with each
    /// genome's reference assembly and cached features written under
    /// `layout`.
    fn reported_inputs(layout: &Layout) -> SpeciesInputs {
        let genomes: Vec<String> = (0..51).map(|i| format!("g{i}")).collect();
        for g in &genomes {
            // Annotation reads a reference assembly and its cached features.
            let fasta = crate::bvbrc::fasta_path(&layout.fasta_dir(), g);
            crate::layout::ensure_parent(&fasta).unwrap();
            std::fs::write(fasta, format!(">c\n{WILD}\n")).unwrap();
            let features = layout.features_dir().join(format!("{g}.json"));
            crate::layout::ensure_parent(&features).unwrap();
            std::fs::write(features, "[]").unwrap();
        }
        let mut phenotypes: Vec<Phenotype> = genomes[..50]
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let call = if i < 25 { Call::R } else { Call::S };
                phenotype(g, "meropenem", call, None)
            })
            .collect();
        phenotypes.push(inferred("g50", "meropenem", Call::R));
        SpeciesInputs {
            matrix: FeatureMatrix {
                summary: MatrixSummary {
                    k: 21,
                    genomes: genomes.clone(),
                    min_support: 3,
                    n_patterns: 2,
                    kmers_distinct: 2,
                    kmers_kept: 2,
                    kmers_rare: 0,
                    kmers_core: 0,
                    kset_digests: genomes.iter().map(|g| format!("kset of {g}")).collect(),
                },
                patterns: BitMatrix {
                    rows: 2,
                    cols: 51,
                    words: 1,
                    // The resistant genomes, and every other reported genome.
                    data: vec![(1 << 25) - 1, 0x5555_5555_5555_5555 >> 14],
                },
                support: vec![25, 25],
                kmer_offsets: vec![0, 1, 2],
                kmers: vec![0x21, 0x22],
            },
            structure: Structure {
                genomes: genomes.clone(),
                k: 21,
                kset_digests: genomes.iter().map(|g| format!("kset of {g}")).collect(),
                lineages: crate::cluster::Lineages {
                    threshold: 0.005,
                    labels: (0..51).map(|i| i % 10).collect(),
                    n_clusters: 10,
                    largest_share: 11.0 / 51.0,
                },
                merges: vec![],
                leaf_order: vec![],
                coords: vec![],
                nearest: vec![],
                sketch_size: species::SKETCH,
            },
            hits: HashMap::new(),
            contigs: HashMap::new(),
            phenotypes,
            genomes: HashMap::new(),
            datasets: vec![],
        }
    }

    fn reported_dataset() -> DatasetSpec {
        DatasetSpec {
            breakpoint: None,
            ..dataset("meropenem")
        }
    }

    #[test]
    fn reports_use_the_reported_cohort_and_record_its_counts_and_k() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        // One MIC-only matrix row stays out.
        let input = reported_inputs(&layout);
        let spec = reported_dataset();
        let report = analyze_dataset(
            &layout,
            &Client::new(),
            &input,
            &spec,
            None,
            &EvalConfig::default(),
            &mut HashMap::new(),
            "fixture key".into(),
        )
        .unwrap()
        .unwrap();
        assert_eq!(report.counts.k, 21);
        assert_eq!(report.counts.min_class, 25);
        assert_eq!(report.counts.samples, 50);
        assert_eq!(report.counts.resistant, 25);
        assert_eq!(report.counts.susceptible, 25);
        assert_eq!(report.counts.labels_from_mic, 0);
        assert_eq!(report.counts.labels_from_mic_excluded, 1);
        assert!(report.samples.iter().all(|s| s.id != "g50" && !s.from_mic));
        assert_eq!(report.input_fingerprint, "fixture key");
    }

    /// The release's input key does not move with the seed flags: the
    /// default key of both fixture datasets is the one `main` (852ebc9)
    /// computes, taken from a build of it. A key that hashed an unset
    /// learner seed, or any new field at its default, would move every
    /// released report's key and recompute it.
    #[test]
    fn the_default_input_key_is_the_one_main_computes() {
        let input = inputs();
        assert_eq!(key(&input, &dataset("meropenem"), None), "4979e60d3c8b1d6a");
        assert_eq!(
            key(&input, &dataset("ciprofloxacin"), None),
            "31fe6bb8b9591f63"
        );
    }

    /// A run at another seed on a dataset large enough to report writes the
    /// draw's report to `draws/seed-43/<id>.json`, and the released
    /// `results/<id>.json` keeps its bytes.
    #[test]
    fn a_draw_that_writes_a_report_writes_it_under_draws_and_not_results() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let mut input = reported_inputs(&layout);
        input.contigs = input
            .matrix
            .summary
            .genomes
            .iter()
            .map(|g| (g.clone(), 1))
            .collect();
        input.datasets = vec![reported_dataset()];
        write_inputs(&layout, &input, "");
        let id = "fixture__meropenem";
        assert_eq!(learn(&layout).unwrap(), [id]);
        let results = layout.results_dir("fixture");
        let released = results.join(format!("{id}.json"));
        let saved = std::fs::read(&released).unwrap();
        let draw = EvalConfig {
            seed: 43,
            ..Default::default()
        };
        assert_eq!(
            analyze_species(&layout, "fixture", &[], false, &draw).unwrap(),
            [id]
        );
        assert_eq!(std::fs::read(&released).unwrap(), saved);
        let names = |dir: &std::path::Path| {
            let mut names: Vec<String> = std::fs::read_dir(dir)
                .unwrap()
                .map(|e| e.unwrap().file_name().into_string().unwrap())
                .collect();
            names.sort();
            names
        };
        assert_eq!(names(&results), [format!("{id}.json")]);
        let folder = layout.species_dir("fixture").join("draws/seed-43");
        assert_eq!(names(&folder), [format!("{id}.json")]);
        let read = |path: &std::path::Path| {
            serde_json::from_slice::<serde_json::Value>(&std::fs::read(path).unwrap()).unwrap()
        };
        let (release, drawn) = (read(&released), read(&folder.join(format!("{id}.json"))));
        assert_eq!(release["eval_config"]["seed"], 42);
        assert_eq!(drawn["eval_config"]["seed"], 43);
        assert_ne!(drawn["input_fingerprint"], release["input_fingerprint"]);
        assert_eq!(drawn["samples"], release["samples"]);
        // Each run then finds its own report current.
        assert!(learn(&layout).unwrap().is_empty());
        assert!(
            analyze_species(&layout, "fixture", &[], false, &draw)
                .unwrap()
                .is_empty()
        );
        assert_eq!(std::fs::read(&released).unwrap(), saved);
    }

    /// A hit of a synthetic aminoglycoside-class group whose allele has
    /// `subclass`.
    fn aminoglycoside_hit(group: &str, subclass: &str) -> FamilyHit {
        FamilyHit {
            family: group.into(),
            group: group.into(),
            allele: format!("{group} ({subclass})"),
            containment: 1.0,
            class: "AMINOGLYCOSIDE".into(),
            subclass: subclass.into(),
        }
    }

    /// Synthetic: `scan_inputs` as a dataset of `antibiotic`, with gene
    /// calls of three made-up groups. Every fourth genome has fixA, whose
    /// alleles differ: genomes 0, 8, 16, ... have the one of subclass
    /// `first` and genomes 4, 12, 20, ... the one of subclass `second`.
    /// Every ninth genome has fixB, subclass AMINOGLYCOSIDE, and every
    /// fifth fixC, a carbapenem group. Genome 0 has all three.
    fn rule_inputs(antibiotic: &str, first: &str, second: &str) -> SpeciesInputs {
        let mut input = scan_inputs();
        for p in &mut input.phenotypes {
            p.antibiotic = antibiotic.into();
        }
        input.datasets = vec![dataset(antibiotic)];
        input.hits = (0..150)
            .map(|i| {
                let mut hits = Vec::new();
                if i % 4 == 0 {
                    let subclass = if i % 8 == 0 { first } else { second };
                    hits.push(aminoglycoside_hit("fixA", subclass));
                }
                if i % 9 == 0 {
                    hits.push(aminoglycoside_hit("fixB", "AMINOGLYCOSIDE"));
                }
                if i % 5 == 0 {
                    hits.push(hit("fixC"));
                }
                (format!("g{i}"), hits)
            })
            .collect();
        input
    }

    /// Settings small enough for a fixture report in a debug build.
    fn quick_config() -> EvalConfig {
        EvalConfig {
            forest: ForestParams {
                n_trees: 4,
                ..Default::default()
            },
            gbt: GbtParams {
                rounds: 5,
                ..Default::default()
            },
            lasso_lambdas: 10,
            ..Default::default()
        }
    }

    /// Annotation reads a reference assembly and its cached features: one
    /// of each per genome, so a report is computed without the network.
    fn write_reference_files(layout: &Layout, genomes: &[String]) {
        for g in genomes {
            let fasta = crate::bvbrc::fasta_path(&layout.fasta_dir(), g);
            crate::layout::ensure_parent(&fasta).unwrap();
            std::fs::write(fasta, format!(">c\n{WILD}\n")).unwrap();
            let features = layout.features_dir().join(format!("{g}.json"));
            crate::layout::ensure_parent(&features).unwrap();
            std::fs::write(features, "[]").unwrap();
        }
    }

    /// The report of `input`'s one dataset under `quick_config`.
    fn fixture_report(input: &SpeciesInputs) -> DatasetReport {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        write_reference_files(&layout, &input.matrix.summary.genomes);
        let catalog = write_catalog(&layout, "v1");
        analyze_dataset(
            &layout,
            &Client::new(),
            input,
            &input.datasets[0],
            Some(&catalog),
            &quick_config(),
            &mut HashMap::new(),
            "fixture key".into(),
        )
        .unwrap()
        .unwrap()
    }

    #[test]
    fn fold_patterns_cover_the_features_scm_cart_and_lasso_name_and_no_others() {
        let n = 70;
        let mut x = BitMatrix::with_cols(n);
        for step in [2, 3, 5, 7, 11] {
            x.push_row(Bits::from_indices(n, (0..n).step_by(step)).words());
        }
        let weighted = |feature: u32| eval::WeightedFeature {
            feature,
            weight: 1.0,
        };
        let split = |scheme: &str, rule: u32, cut: u32, weight: Option<u32>| FoldSplit {
            scheme: scheme.into(),
            scm: vec![eval::FoldScm {
                kind: crate::learn::scm::Kind::Conjunction,
                p: 1.0,
                rules: vec![crate::learn::scm::Rule {
                    feature: rule,
                    presence: true,
                }],
            }],
            cart: vec![crate::learn::tree::Tree {
                nodes: vec![crate::learn::tree::Node {
                    value: 0.5,
                    n: 70,
                    n_resistant: 35,
                    depth: 0,
                    split: Some(crate::learn::tree::Split {
                        feature: cut,
                        gain: 0.0,
                        absent: 0,
                        present: 0,
                    }),
                }],
            }],
            // Row 0 is in the two rankings alone.
            rf: vec![vec![weighted(0), weighted(rule)]],
            gbt: vec![vec![weighted(0)]],
            lasso: vec![weight.map(|feature| crate::learn::lasso::LassoModel {
                intercept: 0.0,
                coef: vec![(feature, 1.0)],
                lambda: 0.1,
            })],
        };
        // Each of the three learners names a row no other model names: the
        // lasso row 2, a tree row 3 and an scm row 4. Row 1 is named twice.
        let kept = fold_models(
            vec![split("random", 4, 1, Some(2)), split("lineage", 1, 3, None)],
            &x,
        );
        let schemes: Vec<&str> = kept.splits.iter().map(|s| s.scheme.as_str()).collect();
        assert_eq!(schemes, ["random", "lineage"]);
        let listed: Vec<(u32, &str)> = kept
            .features
            .iter()
            .map(|f| (f.feature, f.bits.as_str()))
            .collect();
        let expected: Vec<(u32, String)> = [1, 2, 3, 4]
            .into_iter()
            .map(|f| (f, base64(x.row(f as usize))))
            .collect();
        assert_eq!(
            listed,
            expected
                .iter()
                .map(|(f, b)| (*f, b.as_str()))
                .collect::<Vec<_>>()
        );
        // 70 samples are two words: the pattern is the whole row.
        assert_eq!(x.row(1).len(), 2);
    }

    #[test]
    fn reports_keep_each_available_splits_fold_models_and_their_patterns() {
        let input = rule_inputs("tobramycin", "GENTAMICIN", "GENTAMICIN/TOBRAMYCIN");
        let report = fixture_report(&input);
        let folds = quick_config().folds;
        let e = eval_inputs(&input, &input.datasets[0]).unwrap().unwrap();
        let ran: Vec<&str> = report
            .splits
            .iter()
            .filter(|s| s.unavailable_reason.is_none())
            .map(|s| s.scheme.as_str())
            .collect();
        assert_eq!(ran, ["random", "lineage"]);
        let kept = &report.fold_models;
        let schemes: Vec<&str> = kept.splits.iter().map(|s| s.scheme.as_str()).collect();
        assert_eq!(schemes, ran);
        let mut named = BTreeSet::new();
        for split in &kept.splits {
            let sizes = [
                split.scm.len(),
                split.cart.len(),
                split.rf.len(),
                split.gbt.len(),
                split.lasso.len(),
            ];
            assert_eq!(sizes, [folds; 5]);
            named.extend(split.pattern_features());
        }
        assert!(!named.is_empty());
        let listed: Vec<u32> = kept.features.iter().map(|f| f.feature).collect();
        assert_eq!(listed, named.into_iter().collect::<Vec<_>>());
        for f in &kept.features {
            assert_eq!(f.bits, base64(e.ds.x.row(f.feature as usize)));
        }
        // The field sits beside the final models, after `features` and
        // before `seconds`, in the text as written; `rule_groups` is a
        // sample's last key.
        let text = serde_json::to_string(&report).unwrap();
        let top = key_order(&text);
        assert_eq!(
            top[top.len() - 4..],
            ["models", "features", "fold_models", "seconds"]
        );
        let sample = key_order(&serde_json::to_string(&report.samples[0]).unwrap());
        assert_eq!(
            sample[sample.len() - 3..],
            ["groups", "catalog_resistant", "rule_groups"]
        );
        // And the splits' rows keep the keys they had.
        let json = serde_json::to_value(&report).unwrap();
        let keys = |v: &serde_json::Value| -> Vec<String> {
            v.as_object().unwrap().keys().cloned().collect()
        };
        assert_eq!(keys(&json["fold_models"]), ["features", "splits"]);
        assert_eq!(
            keys(&json["fold_models"]["splits"][0]),
            ["cart", "gbt", "lasso", "rf", "scheme", "scm"]
        );
        assert_eq!(
            keys(&json["splits"][0]),
            ["folds", "learners", "n_groups", "scheme", "test_fold"]
        );
        assert_eq!((json["schema"].as_u64(), REPORT_SCHEMA), (Some(2), 2));
        assert_eq!(json["evaluation"]["revision"], 14);
    }

    /// The keys of the JSON object `text`, in the order the text writes
    /// them. `serde_json::Value` sorts keys (no `preserve_order`), so it
    /// cannot show where a key sits.
    fn key_order(text: &str) -> Vec<String> {
        struct Keys(Vec<String>);
        struct Visit;
        impl<'de> serde::de::Visitor<'de> for Visit {
            type Value = Keys;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a JSON object")
            }
            fn visit_map<A: serde::de::MapAccess<'de>>(self, mut map: A) -> Result<Keys, A::Error> {
                let mut keys = Vec::new();
                while let Some(key) = map.next_key::<String>()? {
                    map.next_value::<serde::de::IgnoredAny>()?;
                    keys.push(key);
                }
                Ok(Keys(keys))
            }
        }
        impl<'de> serde::Deserialize<'de> for Keys {
            fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Keys, D::Error> {
                d.deserialize_map(Visit)
            }
        }
        serde_json::from_str::<Keys>(text).unwrap().0
    }

    /// What a report says of fixA under the tobramycin rule when the first
    /// genome's allele has subclass `first` and the others' `second`: the
    /// group row's subclass and flag, the genomes whose `rule_groups` name
    /// fixA, and the genomes a call rebuilt from the group flags gets wrong.
    fn fix_a_under_tobramycin(first: &str, second: &str) -> (String, bool, Vec<usize>, usize) {
        let report = fixture_report(&rule_inputs("tobramycin", first, second));
        assert_eq!(report.catalog_groups, ["fixA", "fixB", "fixC"]);
        let catalog = report.catalog.as_ref().unwrap();
        let rule: Vec<Vec<String>> = vec![vec!["S:TOBRAMYCIN".into(), "S:AMINOGLYCOSIDE".into()]];
        assert_eq!(catalog.rule, rule);
        let row = |group: &str| catalog.groups.iter().find(|g| g.group == group).unwrap();
        // fixB always counts and fixC never does, whatever fixA's alleles.
        assert!(row("fixB").counts_for_rule && !row("fixC").counts_for_rule);
        assert_eq!(row("fixA").n_resistant + row("fixA").n_susceptible, 38);
        let mut with_fix_a = Vec::new();
        let mut flags_wrong = 0;
        let mut calls = Vec::new();
        for (i, s) in report.samples.iter().enumerate() {
            assert_eq!(s.id, format!("g{i}"));
            let groups: Vec<u16> = [(4, 0), (9, 1), (5, 2)]
                .into_iter()
                .filter(|(every, _)| i % every == 0)
                .map(|(_, group)| group)
                .collect();
            assert_eq!(s.groups, groups);
            let counting = s.rule_groups.as_ref().expect("tobramycin has a rule");
            // A subset of the genome's groups, in their order.
            assert!(counting.iter().all(|g| s.groups.contains(g)));
            assert!(counting.windows(2).all(|w| w[0] < w[1]));
            assert_eq!(counting.contains(&1), i % 9 == 0);
            assert!(!counting.contains(&2));
            // One requirement: the call is whether any hit counts.
            assert_eq!(s.catalog_resistant, Some(!counting.is_empty()));
            if counting.contains(&0) {
                with_fix_a.push(i);
            }
            let by_flag = s
                .groups
                .iter()
                .any(|&g| row(&report.catalog_groups[g as usize]).counts_for_rule);
            flags_wrong += usize::from(Some(by_flag) != s.catalog_resistant);
            calls.push(s.catalog_resistant.unwrap());
        }
        // The published metrics are those of each genome's own call.
        let truth: Vec<bool> = report.samples.iter().map(|s| s.resistant).collect();
        let scores: Vec<f64> = calls.iter().map(|&c| c as u8 as f64).collect();
        assert_eq!(catalog.metrics, binary_metrics(&truth, &scores, 0.5, false));
        // A group row has the six keys it had: the outside-study replay
        // compares the rows whole (scripts/outside-study/score.py).
        let json = serde_json::to_value(&report).unwrap();
        let keys: Vec<&String> = json["catalog"]["groups"][0]
            .as_object()
            .unwrap()
            .keys()
            .collect();
        assert_eq!(
            keys,
            [
                "class",
                "counts_for_rule",
                "group",
                "n_resistant",
                "n_susceptible",
                "subclass"
            ]
        );
        assert!(json["samples"][0]["rule_groups"].is_array());
        (
            row("fixA").subclass.clone(),
            row("fixA").counts_for_rule,
            with_fix_a,
            flags_wrong,
        )
    }

    #[test]
    fn a_groups_flag_follows_its_first_genome_and_rule_groups_each_genomes_own_hit() {
        let odd_fours: Vec<usize> = (0..150).filter(|i| i % 8 == 4).collect();
        let even_fours: Vec<usize> = (0..150).filter(|i| i % 8 == 0).collect();
        // Genomes with fixA and no fixB: the ones a call rebuilt from the
        // group flags gets wrong when the flag is not their own answer.
        let alone = |with: &[usize]| with.iter().filter(|&&i| i % 9 != 0).count();

        // The first genome's allele is gentamicin-only: the row says the
        // group does not count, and 19 genomes' hits count all the same.
        let (subclass, flag, counting, flags_wrong) =
            fix_a_under_tobramycin("GENTAMICIN", "GENTAMICIN/TOBRAMYCIN");
        assert_eq!((subclass.as_str(), flag), ("GENTAMICIN", false));
        assert_eq!(counting, odd_fours);
        assert_eq!((counting.len(), flags_wrong), (19, alone(&odd_fours)));

        // The other way round: the row says the group counts, and the 19
        // genomes with the gentamicin-only allele are not called by it.
        let (subclass, flag, counting, flags_wrong) =
            fix_a_under_tobramycin("GENTAMICIN/TOBRAMYCIN", "GENTAMICIN");
        assert_eq!((subclass.as_str(), flag), ("GENTAMICIN/TOBRAMYCIN", true));
        assert_eq!(counting, even_fours);
        assert_eq!((counting.len(), flags_wrong), (19, alone(&odd_fours)));
        assert!(alone(&odd_fours) > 0);

        // One allele throughout: the flag is every genome's answer.
        let (_, flag, counting, flags_wrong) = fix_a_under_tobramycin("TOBRAMYCIN", "TOBRAMYCIN");
        assert!(flag);
        assert_eq!((counting.len(), flags_wrong), (38, 0));
    }

    #[test]
    fn a_genome_can_list_rule_groups_and_be_called_susceptible_under_two_requirements() {
        // Synthetic: `scan_inputs` as a sulfamethoxazole/trimethoprim
        // dataset. Every third genome has fixD, a trimethoprim group; every
        // fifth fixS, a sulfonamide group; every seventh fixC, a carbapenem
        // group. Genome 0 has all three.
        let drug = "sulfamethoxazole/trimethoprim";
        let mut input = scan_inputs();
        for p in &mut input.phenotypes {
            p.antibiotic = drug.into();
        }
        input.datasets = vec![dataset(drug)];
        let folate = |group: &str, class: &str| FamilyHit {
            class: class.into(),
            subclass: class.into(),
            ..hit(group)
        };
        input.hits = (0..150)
            .map(|i| {
                let mut hits = Vec::new();
                if i % 3 == 0 {
                    hits.push(folate("fixD", "TRIMETHOPRIM"));
                }
                if i % 5 == 0 {
                    hits.push(folate("fixS", "SULFONAMIDE"));
                }
                if i % 7 == 0 {
                    hits.push(hit("fixC"));
                }
                (format!("g{i}"), hits)
            })
            .collect();
        let report = fixture_report(&input);
        assert_eq!(report.catalog_groups, ["fixD", "fixS", "fixC"]);
        let catalog = report.catalog.as_ref().unwrap();
        let rule: Vec<Vec<String>> =
            vec![vec!["C:TRIMETHOPRIM".into()], vec!["C:SULFONAMIDE".into()]];
        assert_eq!(catalog.rule, rule);
        let counted = |s: &Sample| s.rule_groups.clone().expect("the drug has a rule");
        // A trimethoprim hit alone meets one requirement: the genome lists
        // its group and is called susceptible. So does a sulfonamide hit
        // alone. With both, it lists both and is called resistant.
        let s = &report.samples;
        assert_eq!(
            (counted(&s[3]), s[3].catalog_resistant),
            (vec![0], Some(false))
        );
        assert_eq!(
            (counted(&s[5]), s[5].catalog_resistant),
            (vec![1], Some(false))
        );
        assert_eq!(
            (counted(&s[15]), s[15].catalog_resistant),
            (vec![0, 1], Some(true))
        );
        assert_eq!(
            (counted(&s[7]), s[7].catalog_resistant),
            (vec![], Some(false))
        );
        assert_eq!(
            (counted(&s[0]), s[0].groups.clone()),
            (vec![0, 1], vec![0, 1, 2])
        );
        let mut listed_susceptible = 0;
        for (i, sample) in s.iter().enumerate() {
            let own: Vec<u16> = [(3, 0), (5, 1)]
                .into_iter()
                .filter(|(every, _)| i % every == 0)
                .map(|(_, group)| group)
                .collect();
            assert_eq!(counted(sample), own, "genome {i}");
            assert_eq!(sample.catalog_resistant, Some(own.len() == 2), "genome {i}");
            listed_susceptible +=
                usize::from(!counted(sample).is_empty() && sample.catalog_resistant == Some(false));
        }
        // 50 genomes have fixD and 30 fixS, 10 of them both.
        let resistant = s
            .iter()
            .filter(|s| s.catalog_resistant == Some(true))
            .count();
        assert_eq!((listed_susceptible, resistant), (60, 10));
    }

    #[test]
    fn a_drug_without_a_rule_records_no_rule_groups() {
        assert!(catalog::drug_rule("isoniazid").is_none());
        let report = fixture_report(&rule_inputs("isoniazid", "GENTAMICIN", "TOBRAMYCIN"));
        assert!(report.catalog.is_none());
        assert!(
            report
                .samples
                .iter()
                .all(|s| s.rule_groups.is_none() && s.catalog_resistant.is_none())
        );
        // The groups are still listed; only the rule's reading is absent.
        assert_eq!(report.samples[0].groups, [0, 1, 2]);
        let json = serde_json::to_value(&report).unwrap();
        let sample = json["samples"][0].as_object().unwrap();
        assert!(!sample.contains_key("rule_groups"));
        assert!(sample["catalog_resistant"].is_null());
    }

    /// Writes `rule_inputs` for tobramycin as a data root `grm learn` runs
    /// on without the network, so the report of two builds can be compared
    /// field by field (docs/report-rule-fields.md).
    #[test]
    #[ignore = "writes a synthetic data root; set GRM_REPORT_FIELDS_FIXTURE to a new directory"]
    fn write_report_fields_fixture_root() {
        let root = std::path::PathBuf::from(
            std::env::var("GRM_REPORT_FIELDS_FIXTURE").expect("set GRM_REPORT_FIELDS_FIXTURE"),
        );
        assert!(
            std::fs::read_dir(&root).map_or(true, |mut d| d.next().is_none()),
            "{} must be new or empty",
            root.display()
        );
        let layout = Layout::new(&root);
        let input = rule_inputs("tobramycin", "GENTAMICIN", "GENTAMICIN/TOBRAMYCIN");
        let catalog = write_catalog(&layout, "v1");
        write_inputs(&layout, &input, &catalog.calls_version());
        let genomes = &input.matrix.summary.genomes;
        write_reference_files(&layout, genomes);
        // `grm learn` checks the selection against the counts.
        let selection = layout.species_dir("fixture").join("genomes.txt");
        std::fs::write(selection, genomes.join("\n") + "\n").unwrap();
    }

    /// The scan fixture with an MIC for nine in ten genomes: resistant ones
    /// exact 2 or 3, or above 3; susceptible ones exact -1 or 0, or at most
    /// -2. Synthetic.
    fn mic_inputs() -> SpeciesInputs {
        let mut input = scan_inputs();
        for (i, p) in input.phenotypes.iter_mut().enumerate() {
            if i % 10 == 9 {
                continue;
            }
            let r = p.reported == Some(Call::R);
            p.mic = Some(match (r, i % 4) {
                (true, 0) => Mic {
                    log2: 3,
                    censor: Censor::Above,
                },
                (true, _) => Mic {
                    log2: 2 + (i % 2) as i32,
                    censor: Censor::Exact,
                },
                (false, 1) => Mic {
                    log2: -2,
                    censor: Censor::AtMost,
                },
                (false, _) => Mic {
                    log2: -((i % 2) as i32),
                    censor: Censor::Exact,
                },
            });
        }
        input
    }

    #[test]
    fn the_mic_experiment_writes_one_result_per_plan_and_nothing_else() {
        // Synthetic: the scan fixture's 150 genomes in 30 lineages, 135 with
        // an MIC.
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();
        let arms = [micplan::Arm::Ordered, micplan::Arm::Released];
        let out = dir.path().join("mic");
        let before = tree(&root);
        let read = |path: &std::path::Path| -> (serde_json::Value, String) {
            let bytes = std::fs::read(path).unwrap();
            (
                serde_json::from_slice(&bytes).unwrap(),
                String::from_utf8(bytes).unwrap(),
            )
        };
        let lineage = |force: bool, cfg: &EvalConfig| {
            mic_plan_species(&layout, "fixture", &[], force, cfg, &arms, &out)
        };

        let written = lineage(false, &cfg).unwrap();
        let path = out.join("fixture__meropenem.lineage-s42.mic.json");
        assert_eq!(written, vec![path.clone()]);
        // The data root is read and not written: no report, nothing changed.
        assert_eq!(tree(&root), before);
        assert!(!layout.results_dir("fixture").exists());
        let (result, text) = read(&path);
        assert_eq!(result["format"], micplan::FORMAT);
        assert_eq!(result["evaluation_revision"], EVALUATION_REVISION);
        assert_eq!(
            result["plan"],
            serde_json::json!({"kind": "lineage", "seed": 42})
        );
        assert_eq!(result["arms"], serde_json::json!(["released", "ordered"]));
        // The fingerprint the dataset's report records for these inputs.
        let fingerprint = dataset_fingerprint(
            &input,
            &input.datasets[0],
            None,
            &cfg,
            species_digest(&input),
        );
        assert_eq!(result["input_fingerprint"], fingerprint);
        assert_eq!(
            (result["n_mic"].clone(), result["n_groups"].clone()),
            (135.into(), 30.into())
        );
        for field in [
            "unavailable",
            "released_unavailable",
            "ordered_unavailable",
            "class_check",
        ] {
            assert!(result[field].is_null(), "{field}: {}", result[field]);
        }
        // Every MIC genome is tested once, each lineage in one fold, and no
        // genome id is written.
        let tested = result["tested"].as_array().unwrap();
        assert_eq!(tested.len(), 135);
        assert!(
            tested
                .iter()
                .all(|t| t["released"].is_f64() && t["ordered"].is_i64())
        );
        let roles = micplan::lineage_roles(
            &Bits::from_indices(150, (0..150).filter(|i| i % 3 == 0)),
            &input.structure.lineages.labels,
            &cfg,
        );
        let want: Vec<usize> = (0..150)
            .filter(|i| i % 10 != 9)
            .map(|i| match roles[i] {
                eval::Role::Test(f) => f,
                _ => unreachable!(),
            })
            .collect();
        let got: Vec<usize> = tested
            .iter()
            .map(|t| t["fold"].as_u64().unwrap() as usize)
            .collect();
        assert_eq!(got, want);
        assert!((0..150).all(|i| !text.contains(&format!("\"g{i}\""))));
        // An existing result is refused unless --force; another seed is
        // another file and another plan.
        assert!(format!("{:#}", lineage(false, &cfg).unwrap_err()).contains("pass --force"));
        assert_eq!(lineage(true, &cfg).unwrap(), vec![path.clone()]);
        let draw = EvalConfig {
            seed: 43,
            ..fold_file_config()
        };
        let path43 = out.join("fixture__meropenem.lineage-s43.mic.json");
        assert_eq!(lineage(false, &draw).unwrap(), vec![path43.clone()]);
        let (result43, _) = read(&path43);
        assert_eq!(result43["plan"]["seed"], 43);
        assert_ne!(result43["tested"], result["tested"]);

        // The fold file route: the plan is the file's, at the release's seeds.
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let file = dir.path().join("folds.json");
        std::fs::write(&file, fold_file_text(&folds, &[], &[])).unwrap();
        let run = |force| mic_plan_fold_file(&layout, "fixture", &file, &out, force, &cfg, &arms);
        let path = run(false).unwrap();
        assert_eq!(
            path,
            out.join("fixture__meropenem.first-public-past.mic.json")
        );
        assert_eq!(tree(&root), before);
        let (result, _) = read(&path);
        assert_eq!(result["plan"]["kind"], "fold-file");
        assert_eq!(result["plan"]["scheme"], "first-public-past");
        assert_eq!(
            result["plan"]["fold_file_sha256"],
            crate::learn::foldfile::load(&file).unwrap().sha256
        );
        assert_eq!(result["input_fingerprint"], fingerprint);
        let got: Vec<u64> = result["tested"]
            .as_array()
            .unwrap()
            .iter()
            .map(|t| t["fold"].as_u64().unwrap())
            .collect();
        let want: Vec<u64> = (0..150u64).filter(|i| i % 10 != 9).map(|i| i % 5).collect();
        assert_eq!(got, want);
        assert!(run(false).is_err());
        assert!(run(true).is_ok());
        assert!(!layout.results_dir("fixture").exists());
    }

    #[test]
    fn the_mic_lineage_plan_refuses_a_copy_in_another_lineage() {
        // Synthetic: genomes g0 (lineage 0) and g7 (lineage 1) given the same
        // k-mer set. `evaluate` stops on such inputs (`check_inputs`); the
        // MIC lineage route writes a result that fits nothing and says why.
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let mut input = mic_inputs();
        for digests in [
            &mut input.matrix.summary.kset_digests,
            &mut input.structure.kset_digests,
        ] {
            digests[7] = digests[0].clone();
        }
        write_inputs(&layout, &input, "");
        let out = dir.path().join("mic");
        let written = mic_plan_species(
            &layout,
            "fixture",
            &[],
            false,
            &fold_file_config(),
            &[micplan::Arm::Released],
            &out,
        )
        .unwrap();
        let result: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written[0]).unwrap()).unwrap();
        assert_eq!(
            result["unavailable"],
            "k-mer-identical samples 0 and 7 are in different lineages"
        );
        assert!(result["tested"].as_array().unwrap().is_empty());
    }

    #[test]
    fn the_mic_fold_file_route_refuses_a_copy_on_both_sides_of_a_fold() {
        // Synthetic: genomes g0 and g1, one lineage, given the same k-mer
        // set; the fold file tests g0 in fold 0 and g1 in fold 1.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let mut input = mic_inputs();
        for digests in [
            &mut input.matrix.summary.kset_digests,
            &mut input.structure.kset_digests,
        ] {
            digests[1] = digests[0].clone();
        }
        write_inputs(&layout, &input, "");
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let file = dir.path().join("folds.json");
        std::fs::write(&file, fold_file_text(&folds, &[], &[])).unwrap();
        let out = dir.path().join("mic");
        let error = mic_plan_fold_file(
            &layout,
            "fixture",
            &file,
            &out,
            false,
            &fold_file_config(),
            &[micplan::Arm::Released],
        )
        .unwrap_err();
        assert!(
            format!("{error:#}").contains("its k-mer-identical copy"),
            "{error:#}"
        );
        assert!(!out.exists());
    }

    #[test]
    fn the_mic_experiment_supports_grouped_censored_and_aft_arms_without_changing_legacy_json() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();

        // Legacy `released,ordered` JSON contains none of the new optional keys.
        let legacy_out = dir.path().join("legacy");
        let legacy_paths = mic_plan_species(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::Released, micplan::Arm::Ordered],
            &legacy_out,
        )
        .unwrap();
        let legacy_text = std::fs::read_to_string(&legacy_paths[0]).unwrap();
        for key in [
            "grouped_holdout",
            "censored_screen",
            "\"aft\"",
            "aft_unavailable",
        ] {
            assert!(!legacy_text.contains(key), "unexpected legacy key {key}");
        }

        // Lineage plan with the three new arms.
        let new_out = dir.path().join("new");
        let new_arms = [
            micplan::Arm::GroupedHoldout,
            micplan::Arm::CensoredScreen,
            micplan::Arm::Aft,
        ];
        let written =
            mic_plan_species(&layout, "fixture", &[], false, &cfg, &new_arms, &new_out).unwrap();
        let text = std::fs::read_to_string(&written[0]).unwrap();
        let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
        assert_eq!(
            doc["arms"],
            serde_json::json!(["grouped-holdout", "censored-screen", "aft"])
        );
        assert!((0..150).all(|i| !text.contains(&format!("\"g{i}\""))));
        for fold in doc["folds"].as_array().unwrap() {
            assert_eq!(fold["grouped_holdout"]["holdout"]["unit"], "lineage");
            assert!(fold["grouped_holdout"]["holdout"].get("fallback").is_none());
            assert_eq!(fold["censored_screen"]["holdout"]["unit"], "lineage");
            assert!(fold["aft"]["sigma"].is_f64());
            assert!(fold["aft"]["val_nll"].is_f64());
            assert!(fold["aft"]["test_nll"].is_f64());
        }
        for row in doc["tested"].as_array().unwrap() {
            assert!(row["grouped_holdout"].is_f64());
            assert!(row["censored_screen"].is_f64());
            assert!(row["aft"].is_f64());
        }

        // Study fold-file route: with explicit BioProject JSONL mapping vs without.
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let fpath = dir.path().join("folds.json");
        std::fs::write(&fpath, fold_file_text(&folds, &[], &[])).unwrap();

        let study_file = dir.path().join("studies.jsonl");
        let mut lines = String::new();
        for i in 0..150 {
            lines.push_str(&format!(
                "{{\"genome_id\":\"g{i}\",\"bioproject_accession\":\"PRJ{:02}\"}}\n",
                i % 15
            ));
        }
        std::fs::write(&study_file, lines).unwrap();
        let study_out = dir.path().join("study");
        let p_study = mic_plan_fold_file_with_groups(
            &layout,
            "fixture",
            &fpath,
            &study_out,
            false,
            &cfg,
            &new_arms,
            Some(&study_file),
        )
        .unwrap();
        let doc_study: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&p_study).unwrap()).unwrap();
        for fold in doc_study["folds"].as_array().unwrap() {
            assert_eq!(fold["aft"]["holdout"]["unit"], "study");
            assert!(fold["aft"]["holdout"].get("fallback").is_none());
        }

        // Without study metadata, multi-fold plans log outer-fold fallback explicitly.
        let no_study_out = dir.path().join("no_study");
        let p_no_study = mic_plan_fold_file_with_groups(
            &layout,
            "fixture",
            &fpath,
            &no_study_out,
            false,
            &cfg,
            &[micplan::Arm::Aft],
            None,
        )
        .unwrap();
        let doc_no_study: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&p_no_study).unwrap()).unwrap();
        for fold in doc_no_study["folds"].as_array().unwrap() {
            assert_eq!(fold["aft"]["holdout"]["unit"], "outer-fold");
            assert_eq!(
                fold["aft"]["holdout"]["fallback"],
                "no_study_groups_used_outer_folds"
            );
        }
    }

    #[test]
    fn load_study_groups_validates_formats_gzip_duplicates_and_cohort_overlap() {
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();

        // Multi-member .gz (concatenated gzip streams): both members must be read.
        let gz_path = dir.path().join("multi.jsonl.gz");
        let mut raw = Vec::new();
        for chunk in [
            "{\"genome_id\":\"g0\",\"bioproject_accession\":\"PRJ1\"}\n",
            "{\"genome_id\":\"g1\",\"bioproject_accession\":[\"PRJ2\",\"PRJ3\"]}\n",
        ] {
            let mut enc = GzEncoder::new(Vec::new(), Compression::default());
            enc.write_all(chunk.as_bytes()).unwrap();
            raw.extend_from_slice(&enc.finish().unwrap());
        }
        std::fs::write(&gz_path, &raw).unwrap();
        let gz_map = load_study_groups(&gz_path).unwrap();
        assert_eq!(gz_map.get("g0").map(String::as_str), Some("PRJ1"));
        assert_eq!(gz_map.get("g1").map(String::as_str), Some("PRJ2;PRJ3"));

        // 2-column TSV with leading blank lines, header on first non-empty line,
        // and idempotent duplicate row.
        let tsv_path = dir.path().join("studies.tsv");
        std::fs::write(
            &tsv_path,
            "\n  \ngenome_id\tstudy\ng0\tS1\ng0\tS1\ng1\tS2\n",
        )
        .unwrap();
        let tsv_map = load_study_groups(&tsv_path).unwrap();
        assert_eq!(tsv_map.len(), 2);
        assert_eq!(tsv_map.get("g0").map(String::as_str), Some("S1"));
        assert_eq!(tsv_map.get("g1").map(String::as_str), Some("S2"));

        // JSONL with string and array accessions plus idempotent duplicate.
        let jsonl_path = dir.path().join("studies.jsonl");
        std::fs::write(
            &jsonl_path,
            "{\"genome_id\":\"g0\",\"bioproject_accession\":\"PRJ1\"}\n\
             {\"genome_id\":\"g0\",\"bioproject_accession\":\"PRJ1\"}\n\
             {\"genome_id\":\"g1\",\"bioproject_accession\":[\"PRJ2\",\"PRJ3\"]}\n",
        )
        .unwrap();
        let jsonl_map = load_study_groups(&jsonl_path).unwrap();
        assert_eq!(jsonl_map.len(), 2);
        assert_eq!(jsonl_map.get("g1").map(String::as_str), Some("PRJ2;PRJ3"));

        // Malformed CSV, 3-col TSV, empty columns, conflicting duplicates, empty files -> Err.
        for (name, body, needle) in [
            ("csv.tsv", "g0,S1\n", "expected 2 tab-separated columns"),
            (
                "three_col.tsv",
                "g0\tS1\textra\n",
                "expected 2 tab-separated columns",
            ),
            (
                "three_hdr.tsv",
                "genome_id\tgroup\textra\n",
                "expected 2 tab-separated columns",
            ),
            ("empty_group.tsv", "g0\t\n", "empty genome_id or group"),
            ("empty_id.tsv", "\tS1\n", "empty genome_id or group"),
            ("dup_tsv.tsv", "g0\tS1\ng0\tS2\n", "conflicting group"),
            (
                "dup_jsonl.jsonl",
                "{\"genome_id\":\"g0\",\"study\":\"S1\"}\n{\"genome_id\":\"g0\",\"study\":\"S2\"}\n",
                "conflicting group",
            ),
            ("empty.tsv", "\n   \n", "no genome-to-study group entries"),
            (
                "null_only.jsonl",
                "{\"genome_id\":\"g0\",\"bioproject_accession\":null}\n",
                "line 1: empty group",
            ),
        ] {
            let p = dir.path().join(name);
            std::fs::write(&p, body).unwrap();
            let err = load_study_groups(&p).unwrap_err();
            assert!(
                format!("{err:#}").contains(needle),
                "{name}: expected {needle:?} in {err:#}"
            );
        }

        // Explicitly supplied --exp-mic-groups matching 0 cohort genomes must error
        // without silently falling back to sample-level singletons.
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let fpath = dir.path().join("folds.json");
        std::fs::write(&fpath, fold_file_text(&folds, &[], &[])).unwrap();
        let disjoint = dir.path().join("disjoint.tsv");
        std::fs::write(&disjoint, "genome_id\tstudy\nother_0\tS1\nother_1\tS2\n").unwrap();
        let out = dir.path().join("disjoint_out");
        let err = mic_plan_fold_file_with_groups(
            &layout,
            "fixture",
            &fpath,
            &out,
            false,
            &fold_file_config(),
            &[micplan::Arm::Aft],
            Some(&disjoint),
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("matches 0 of"), "{err:#}");
        assert!(!out.exists());
    }

    /// A JSONL row whose group is blank, null or missing stops with the file
    /// and the line, as an empty TSV cell does; one U+FEFF at the start of
    /// the file is taken off before the format check, in both forms. Ids and
    /// groups are made up.
    #[test]
    fn load_study_groups_stops_on_a_jsonl_row_with_no_group_and_takes_off_one_bom() {
        let dir = tempfile::tempdir().unwrap();
        for (name, second_row) in [
            ("blank.jsonl", r#"{"genome_id":"rvkg-0002","study":""}"#),
            ("spaces.jsonl", r#"{"genome_id":"rvkg-0002","group":"  "}"#),
            ("null.jsonl", r#"{"genome_id":"rvkg-0002","study":null}"#),
            ("missing.jsonl", r#"{"genome_id":"rvkg-0002"}"#),
        ] {
            let p = dir.path().join(name);
            std::fs::write(
                &p,
                format!("{{\"genome_id\":\"rvkg-0001\",\"study\":\"rvkst-1\"}}\n{second_row}\n"),
            )
            .unwrap();
            let err = format!("{:#}", load_study_groups(&p).unwrap_err());
            assert!(err.contains(name), "{name}: {err}");
            assert!(err.contains("line 2: empty group"), "{name}: {err}");
        }

        // TSV: the mark is taken off, so the first line is the header.
        let tsv = dir.path().join("bom.tsv");
        std::fs::write(
            &tsv,
            "\u{feff}genome_id\tgroup\nrvkg-0001\trvkst-1\nrvkg-0002\trvkst-2\n",
        )
        .unwrap();
        let map = load_study_groups(&tsv).unwrap();
        assert_eq!(map.len(), 2);
        assert_eq!(map.get("rvkg-0001").map(String::as_str), Some("rvkst-1"));

        // TSV: a mark that opens a later line is not the file's mark, so it
        // stays in that line's id.
        let late = dir.path().join("late_bom.tsv");
        std::fs::write(&late, "genome_id\tgroup\n\u{feff}rvkg-0001\trvkst-1\n").unwrap();
        let map = load_study_groups(&late).unwrap();
        assert_eq!(map.len(), 1);
        assert_eq!(
            map.get("\u{feff}rvkg-0001").map(String::as_str),
            Some("rvkst-1")
        );

        // JSONL: the mark is taken off, so the first line is read as JSONL.
        let jsonl = dir.path().join("bom.jsonl");
        std::fs::write(
            &jsonl,
            "\u{feff}{\"genome_id\":\"rvkg-0001\",\"study\":\"rvkst-1\"}\n",
        )
        .unwrap();
        let map = load_study_groups(&jsonl).unwrap();
        assert_eq!(map.get("rvkg-0001").map(String::as_str), Some("rvkst-1"));

        // One mark alone: a second one stays and fails the format check.
        let twice = dir.path().join("bom2.jsonl");
        std::fs::write(
            &twice,
            "\u{feff}\u{feff}{\"genome_id\":\"rvkg-0001\",\"study\":\"rvkst-1\"}\n",
        )
        .unwrap();
        let err = format!("{:#}", load_study_groups(&twice).unwrap_err());
        assert!(
            err.contains("line 1: expected 2 tab-separated columns"),
            "{err}"
        );
    }

    /// A genome with no study label is a group of its own: 2 unlabelled
    /// genomes get 2 ids, and neither shares one with a labelled genome.
    /// Ids and labels are made up.
    #[test]
    fn study_base_groups_give_each_unlabelled_genome_its_own_id() {
        let ids: Vec<String> = (1..=5).map(|i| format!("rvkg-000{i}")).collect();
        let by_id = HashMap::from([
            ("rvkg-0001".to_string(), "rvkst-1".to_string()),
            ("rvkg-0003".to_string(), "rvkst-1".to_string()),
            ("rvkg-0005".to_string(), "  ".to_string()),
        ]);
        assert_eq!(study_base_groups(&ids, &by_id), vec![0, 1, 0, 2, 3]);
    }

    /// The header is skipped on the first non-empty line alone; a later line
    /// whose id reads `genome_id` is an entry. Ids and groups are made up.
    #[test]
    fn load_study_groups_skips_a_header_on_the_first_line_alone() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("late_header.tsv");
        std::fs::write(&p, "rvkg-0001\trvkst-1\ngenome_id\trvkst-2\n").unwrap();
        let map = load_study_groups(&p).unwrap();
        assert_eq!(map.len(), 2);
        assert_eq!(map.get("genome_id").map(String::as_str), Some("rvkst-2"));
    }

    /// With no groups file, the fold-file route keeps the study groups that
    /// `bioproject_accession` in genomes.jsonl gives. Accessions are made up.
    #[test]
    fn the_mic_fold_file_route_reads_study_groups_from_genomes_jsonl() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let mut input = mic_inputs();
        for (id, g) in input.genomes.iter_mut() {
            let i: usize = id.trim_start_matches('g').parse().unwrap();
            g.bioproject_accession = Some(format!("rvkst-{:02}", i % 15));
        }
        write_inputs(&layout, &input, "");
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let fpath = dir.path().join("folds.json");
        std::fs::write(&fpath, fold_file_text(&folds, &[], &[])).unwrap();
        let path = mic_plan_fold_file_with_groups(
            &layout,
            "fixture",
            &fpath,
            &dir.path().join("out"),
            false,
            &fold_file_config(),
            &[micplan::Arm::Aft],
            None,
        )
        .unwrap();
        let doc: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        for fold in doc["folds"].as_array().unwrap() {
            assert_eq!(fold["aft"]["holdout"]["unit"], "study");
            assert!(fold["aft"]["holdout"].get("fallback").is_none());
        }
    }

    /// Writes made-up program tables `<id>.tsv` under `dir`: the 2 columns
    /// `input_arms::read_table` reads, then one row per `(name, type)`.
    fn write_program_tables(dir: &std::path::Path, tables: &[(&str, &[(&str, &str)])]) {
        std::fs::create_dir_all(dir).unwrap();
        for (id, rows) in tables {
            let mut body = String::from("Element symbol\tType\n");
            for (name, kind) in *rows {
                body.push_str(&format!("{name}\t{kind}\n"));
            }
            std::fs::write(dir.join(format!("{id}.tsv")), body).unwrap();
        }
    }

    fn program_config(dir: &std::path::Path) -> MicProgramConfig {
        MicProgramConfig {
            tables: dir.to_path_buf(),
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            catalog_version: None,
        }
    }

    /// The loader stops, naming the file, on a link and on a carriage return
    /// with no line feed after it. Windows line ends still read, and a
    /// header-only table reads as a genome with no call. Ids and names are
    /// made up.
    #[test]
    fn load_mic_program_block_stops_on_a_link_and_a_lone_cr_and_reads_a_header_only_table() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids: Vec<String> = (1..=3).map(|i| format!("rvkg-000{i}")).collect();
        write_program_tables(
            &tables,
            &[
                ("rvkg-0001", &[("xg-101", "AMR")]),
                ("rvkg-0002", &[("xg-101", "AMR"), ("xg-102", "AMR")]),
                ("rvkg-0003", &[("xg-102", "AMR")]),
            ],
        );
        let cfg = program_config(&tables);
        let (x, _) = load_mic_program_block(&cfg, &ids, 1).unwrap();
        let second = tables.join("rvkg-0002.tsv");
        let clean = std::fs::read_to_string(&second).unwrap();

        std::fs::write(&second, clean.replace('\n', "\r\n")).unwrap();
        let (x_crlf, _) = load_mic_program_block(&cfg, &ids, 1).unwrap();
        let rows = |m: &BitMatrix| (0..m.rows).map(|r| m.row(r).to_vec()).collect::<Vec<_>>();
        assert_eq!(x.rows, 2);
        assert_eq!(rows(&x_crlf), rows(&x));

        for (case, body) in [
            ("header only", "Element symbol\tType\n"),
            ("header, blank line", "Element symbol\tType\n\n"),
            ("header, no line end", "Element symbol\tType"),
            ("header, Windows line end", "Element symbol\tType\r\n"),
        ] {
            std::fs::write(&second, body).unwrap();
            let (x_none, _) =
                load_mic_program_block(&cfg, &ids, 1).unwrap_or_else(|e| panic!("{case}: {e:#}"));
            assert!(
                (0..x_none.rows).all(|r| !x_none.get(r, 1)),
                "{case}: the header-only genome carries no call"
            );
        }

        for (case, body, needle) in [
            (
                "lone CR",
                "Element symbol\tType\rxg-101\tAMR\rxg-102\tAMR\r",
                "carriage return with no line feed after it",
            ),
            (
                "one lone CR",
                "Element symbol\tType\r\nxg-101\tAMR\rxg-102\tAMR\r\n",
                "carriage return with no line feed after it",
            ),
            (
                "lone CR as the last byte",
                "Element symbol\tType\nxg-101\tAMR\r",
                "carriage return with no line feed after it",
            ),
        ] {
            std::fs::write(&second, body).unwrap();
            let err = format!("{:#}", load_mic_program_block(&cfg, &ids, 1).unwrap_err());
            assert!(err.contains("rvkg-0002.tsv"), "{case}: {err}");
            assert!(err.contains(needle), "{case}: {err}");
        }

        #[cfg(unix)]
        {
            let elsewhere = dir.path().join("elsewhere.tsv");
            std::fs::write(&elsewhere, &clean).unwrap();
            std::fs::remove_file(&second).unwrap();
            std::os::unix::fs::symlink(&elsewhere, &second).unwrap();
            let err = format!("{:#}", load_mic_program_block(&cfg, &ids, 1).unwrap_err());
            assert!(err.contains("rvkg-0002.tsv"), "{err}");
            assert!(err.contains("is a link"), "{err}");
        }
    }

    /// 4 made-up tables, one per genome `rvkg-0001` to `rvkg-0004`, whose
    /// counts all differ at min_support 1: names xg-101 and xg-102 share one
    /// pattern, xg-103 and xg-104 are on every genome, xg-105 is on one.
    fn four_program_tables(dir: &std::path::Path) -> Vec<String> {
        write_program_tables(
            dir,
            &[
                (
                    "rvkg-0001",
                    &[
                        ("xg-101", "AMR"),
                        ("xg-102", "AMR"),
                        ("xg-103", "AMR"),
                        ("xg-104", "AMR"),
                    ],
                ),
                (
                    "rvkg-0002",
                    &[
                        ("xg-101", "AMR"),
                        ("xg-102", "AMR"),
                        ("xg-103", "AMR"),
                        ("xg-104", "AMR"),
                    ],
                ),
                (
                    "rvkg-0003",
                    &[("xg-103", "AMR"), ("xg-104", "AMR"), ("xg-105", "AMR")],
                ),
                ("rvkg-0004", &[("xg-103", "AMR"), ("xg-104", "AMR")]),
            ],
        );
        (1..=4).map(|i| format!("rvkg-000{i}")).collect()
    }

    /// The table digest covers each genome id: the same tables under other
    /// ids, in the same order, give another digest. Ids are made up.
    #[test]
    fn the_program_digest_changes_when_ids_are_renamed_in_the_same_order() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let (_, before) = load_mic_program_block(&program_config(&tables), &ids, 1).unwrap();
        let renamed: Vec<String> = (1..=4).map(|i| format!("rvkh-000{i}")).collect();
        for (old, new) in ids.iter().zip(&renamed) {
            std::fs::rename(
                tables.join(format!("{old}.tsv")),
                tables.join(format!("{new}.tsv")),
            )
            .unwrap();
        }
        let (_, after) = load_mic_program_block(&program_config(&tables), &renamed, 1).unwrap();
        assert_ne!(after.tables_sha256, before.tables_sha256);
        assert_eq!(after.program_rows, before.program_rows);
    }

    /// The table digest is SHA-256 over the column name, the rows name, then
    /// each id in byte order and its raw table bytes, each field led by its
    /// length as 8 little-endian bytes. Without the lengths, bytes moved
    /// between an id and its table would leave the digest as it was.
    #[test]
    fn the_program_digest_leads_each_field_with_its_length() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let (_, inputs) = load_mic_program_block(&program_config(&tables), &ids, 1).unwrap();
        let mut ctx = ring::digest::Context::new(&ring::digest::SHA256);
        let mut field = |bytes: &[u8]| {
            ctx.update(&(bytes.len() as u64).to_le_bytes());
            ctx.update(bytes);
        };
        field(b"symbol");
        field(b"amr");
        for id in &ids {
            field(id.as_bytes());
            field(&std::fs::read(tables.join(format!("{id}.tsv"))).unwrap());
        }
        let want: String = ctx
            .finish()
            .as_ref()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(inputs.tables_sha256, want);
    }

    /// The table digest reads ids in byte order, so the order of the id list
    /// leaves it as it was. Ids are made up.
    #[test]
    fn the_program_digest_ignores_the_order_of_the_id_list() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let (_, sorted) = load_mic_program_block(&program_config(&tables), &ids, 1).unwrap();
        let shuffled: Vec<String> = [2, 0, 3, 1].iter().map(|&i| ids[i].clone()).collect();
        let (_, other) = load_mic_program_block(&program_config(&tables), &shuffled, 1).unwrap();
        assert_eq!(other.tables_sha256, sorted.tables_sha256);
    }

    /// Every count the loader writes, on made-up tables where the counts
    /// differ: 5 names seen, 2 outside the support range, 1 collapsed into
    /// an earlier name's pattern, 2 rows kept.
    #[test]
    fn the_program_counts_hold_on_tables_where_they_differ() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let (x, inputs) = load_mic_program_block(&program_config(&tables), &ids, 1).unwrap();
        assert_eq!(
            inputs,
            MicProgramInputs {
                column: "symbol".into(),
                rows: "amr".into(),
                tables_read: 4,
                tables_sha256: inputs.tables_sha256.clone(),
                program_names_seen: 5,
                program_names_out_of_range: 2,
                program_names_collapsed: 1,
                program_rows: 2,
                catalog_version_sha256: None,
            }
        );
        assert_eq!(x.rows, 2);
    }

    /// A table that is not UTF-8 stops the run with the file named; no byte
    /// is replaced. The table is made up.
    #[test]
    fn a_program_table_that_is_not_utf8_stops_the_run() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        std::fs::write(
            tables.join("rvkg-0003.tsv"),
            b"Element symbol\tType\nxg-10\xff\tAMR\n",
        )
        .unwrap();
        let err = format!(
            "{:#}",
            load_mic_program_block(&program_config(&tables), &ids, 1).unwrap_err()
        );
        assert!(err.contains("UTF-8"), "{err}");
        assert!(err.contains("rvkg-0003.tsv"), "{err}");
    }

    /// The version digest is the SHA-256, in lower-case hex, of the version
    /// text with its outer white space taken off. The digest below is of
    /// the made-up text `mk-0.0.1/2026-01-01.1`.
    #[test]
    fn the_program_version_digest_is_sha256_of_the_trimmed_text() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let cfg = MicProgramConfig {
            catalog_version: Some(" \tmk-0.0.1/2026-01-01.1  ".into()),
            ..program_config(&tables)
        };
        let (_, inputs) = load_mic_program_block(&cfg, &ids, 1).unwrap();
        assert_eq!(
            inputs.catalog_version_sha256.as_deref(),
            Some("4dd7e0a15b9a0b67b1cf03d20afbe944d57602a6b8cd8d53f5ad4cc4ae5f62cb")
        );
    }

    /// With no version typed, the program inputs a result writes hold no
    /// version key, not even a null one.
    #[test]
    fn no_program_version_writes_no_version_key() {
        let dir = tempfile::tempdir().unwrap();
        let tables = dir.path().join("tables");
        let ids = four_program_tables(&tables);
        let (_, inputs) = load_mic_program_block(&program_config(&tables), &ids, 1).unwrap();
        let text = serde_json::to_string(&inputs).unwrap();
        assert!(!text.contains("catalog_version"), "{text}");
        assert!(text.contains("\"program_rows\":2"), "{text}");
    }

    /// A run that stops while its inputs load makes no `--exp-mic-out`
    /// folder. The species slug is made up and has no inputs.
    #[test]
    fn a_mic_run_that_stops_while_loading_makes_no_out_folder() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        let tables = dir.path().join("tables");
        four_program_tables(&tables);
        let out = dir.path().join("mic-out");
        assert!(
            mic_plan_species_with_options(
                &layout,
                "rvk-no-such-species",
                &[],
                false,
                &fold_file_config(),
                &[micplan::Arm::AftAmr],
                &out,
                Some(&program_config(&tables)),
            )
            .is_err()
        );
        assert!(!out.exists());
    }

    #[test]
    fn mic_plan_program_arms_pin_provenance_fail_closed_and_preserve_legacy_json() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();

        // Path-traversal and colon/ADS genome ids are rejected before joining `<id>.tsv`.
        for bad in [
            "",
            ".",
            "..",
            "../secret",
            "a/b",
            "a\\b",
            "C:evil",
            "g0:ads",
            "g0\0x",
        ] {
            assert!(validate_program_genome_id(bad).is_err(), "accepted {bad:?}");
        }
        assert!(validate_program_genome_id("g0").is_ok());

        // Legacy 5-arm output carries none of the new optional keys.
        let legacy_out = dir.path().join("legacy5");
        let legacy_arms = [
            micplan::Arm::Released,
            micplan::Arm::Ordered,
            micplan::Arm::GroupedHoldout,
            micplan::Arm::CensoredScreen,
            micplan::Arm::Aft,
        ];
        let legacy_paths = mic_plan_species(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &legacy_arms,
            &legacy_out,
        )
        .unwrap();
        let legacy_text = std::fs::read_to_string(&legacy_paths[0]).unwrap();
        for key in [
            "aft_amr",
            "linear_aft_amr",
            "amr_plus_k31_resid",
            "program_inputs",
        ] {
            assert!(!legacy_text.contains(key), "unexpected legacy key {key}");
        }

        // Reject AMR arms without --exp-mic-program-tables.
        let no_prog_out = dir.path().join("no_prog");
        let err = mic_plan_species_with_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::AftAmr],
            &no_prog_out,
            None,
        )
        .unwrap_err();
        assert!(format!("{err:#}").contains("--exp-mic-program-tables"));
        assert!(!no_prog_out.exists());

        // Build AMRFinderPlus tables: header-only TSV for explicit absence,
        // Type AMR rows with synthetic symbols for carriers.
        let header = "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description";
        let amr_row = |sym: &str, kind: &str, class: &str, sub: &str| {
            format!(
                "NA\tcontig1\t1\t90\t+\t{sym}\tsynthetic\tcore\t{kind}\t{kind}\t{class}\t{sub}\tEXACTX\t30\t30\t100.00\t100.00\t30\tNA\tsynthetic\tNA\tNA"
            )
        };
        let tables_dir = dir.path().join("amr_tables");
        std::fs::create_dir_all(&tables_dir).unwrap();
        for i in 0..150 {
            let mut body = String::from(header);
            body.push('\n');
            if i % 3 == 0 {
                body.push_str(&amr_row("xg-001", "AMR", "BETA-LACTAM", "CARBAPENEM"));
                body.push('\n');
            }
            if i % 5 == 0 {
                body.push_str(&amr_row("xg-002_v1", "AMR", "BETA-LACTAM", "CARBAPENEM"));
                body.push('\n');
            }
            if i % 4 == 0 {
                body.push_str(&amr_row("xg-003", "VIRULENCE", "VIRULENCE", "VIRULENCE"));
                body.push('\n');
            }
            // Genomes not matching any branch get header-only TSV (explicit absence).
            std::fs::write(tables_dir.join(format!("g{i}.tsv")), body).unwrap();
        }

        // Missing a single cohort table must fail closed without writing output.
        std::fs::remove_file(tables_dir.join("g149.tsv")).unwrap();
        let prog_cfg = MicProgramConfig {
            tables: tables_dir.clone(),
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            catalog_version: Some("4.2.7/2026-08-07.1".into()),
        };
        let missing_out = dir.path().join("missing_out");
        let err = mic_plan_species_with_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::AftAmr],
            &missing_out,
            Some(&prog_cfg),
        )
        .unwrap_err();
        assert!(
            format!("{err:#}").contains("have no program table"),
            "{err:#}"
        );
        // The output directory is made before the loop, as without program
        // tables, so the refused run leaves it empty: no result is written.
        assert_eq!(std::fs::read_dir(&missing_out).unwrap().count(), 0);

        // Restore g149.tsv as header-only (explicit absence) and run all 3 AMR arms.
        std::fs::write(tables_dir.join("g149.tsv"), format!("{header}\n")).unwrap();
        let amr_arms = [
            micplan::Arm::Aft,
            micplan::Arm::AftAmr,
            micplan::Arm::LinearAftAmr,
            micplan::Arm::AmrPlusK31Resid,
        ];
        let out_a = dir.path().join("amr_a");
        let written_a = mic_plan_species_with_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &amr_arms,
            &out_a,
            Some(&prog_cfg),
        )
        .unwrap();
        let text_a = std::fs::read_to_string(&written_a[0]).unwrap();
        let doc_a: serde_json::Value = serde_json::from_str(&text_a).unwrap();
        assert_eq!(
            doc_a["arms"],
            serde_json::json!(["aft", "aft-amr", "linear-aft-amr", "amr-plus-k31-resid"])
        );
        // Zero genome IDs and zero gene/element symbols in output JSON.
        assert!((0..150).all(|i| !text_a.contains(&format!("\"g{i}\""))));
        // Made-up element names (`xg-` and 3 digits, `_v1` a made-up variant).
        for sym in ["xg-001", "xg-002_v1", "xg-003"] {
            assert!(!text_a.contains(sym), "leaked element symbol {sym}");
        }
        let pi = &doc_a["program_inputs"];
        assert_eq!(pi["column"], "symbol");
        assert_eq!(pi["rows"], "amr");
        assert_eq!(pi["tables_read"], 150);
        assert_eq!(pi["program_names_seen"], 2);
        assert_eq!(pi["program_rows"], 2);
        // The version text is written as its SHA-256 alone, never as typed.
        assert!(pi.get("catalog_version").is_none());
        let version_sha = pi["catalog_version_sha256"].as_str().unwrap();
        assert_eq!(version_sha.len(), 64);
        assert!(version_sha.bytes().all(|b| b.is_ascii_hexdigit()));
        assert!(
            !text_a.contains("4.2.7"),
            "the version text reached the result"
        );
        let sha_a = pi["tables_sha256"].as_str().unwrap().to_string();
        assert_eq!(sha_a.len(), 64);

        for fold in doc_a["folds"].as_array().unwrap() {
            assert!(fold["aft_amr"]["sigma"].is_f64());
            assert!(fold["aft_amr"]["val_nll"].is_f64());
            assert!(fold["linear_aft_amr"]["lambda"].is_f64());
            assert!(fold["linear_aft_amr"]["features_used"].is_u64());
            assert_eq!(fold["amr_plus_k31_resid"]["base_arm"], "aft-amr");
            assert!(fold["amr_plus_k31_resid"]["base_val_nll"].is_f64());
            assert!(fold["amr_plus_k31_resid"]["val_nll"].is_f64());
        }
        for row in doc_a["tested"].as_array().unwrap() {
            assert!(row["aft"].is_f64());
            assert!(row["aft_amr"].is_f64());
            assert!(row["linear_aft_amr"].is_f64());
            assert!(row["amr_plus_k31_resid"].is_f64());
        }

        // Changing a single raw byte in one table changes tables_sha256.
        std::fs::write(tables_dir.join("g149.tsv"), format!("{header}\n\n")).unwrap();
        let out_b = dir.path().join("amr_b");
        let written_b = mic_plan_species_with_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::AftAmr],
            &out_b,
            Some(&prog_cfg),
        )
        .unwrap();
        let doc_b: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written_b[0]).unwrap()).unwrap();
        let sha_b = doc_b["program_inputs"]["tables_sha256"].as_str().unwrap();
        assert_ne!(sha_a, sha_b);

        // Fold-file route also works with program tables and rejects empty catalog_version.
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let fpath = dir.path().join("folds.json");
        std::fs::write(&fpath, fold_file_text(&folds, &[], &[])).unwrap();
        let ff_out = dir.path().join("ff_amr");
        let ff_path = mic_plan_fold_file_with_options(
            &layout,
            "fixture",
            &fpath,
            &ff_out,
            false,
            &cfg,
            &amr_arms,
            None,
            Some(&prog_cfg),
        )
        .unwrap();
        let ff_doc: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&ff_path).unwrap()).unwrap();
        assert_eq!(ff_doc["program_inputs"]["tables_sha256"], sha_b);

        // Reject --exp-mic-program-tables when no AMR arm is requested.
        let non_amr_out = dir.path().join("non_amr_with_prog");
        let err = mic_plan_species_with_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::Released, micplan::Arm::Aft],
            &non_amr_out,
            Some(&prog_cfg),
        )
        .unwrap_err();
        assert!(
            format!("{err:#}").contains("requires at least one AMR arm"),
            "{err:#}"
        );
        assert!(!non_amr_out.exists());

        let bad_ver = MicProgramConfig {
            catalog_version: Some("   ".into()),
            ..prog_cfg
        };
        assert!(
            mic_plan_species_with_options(
                &layout,
                "fixture",
                &[],
                false,
                &cfg,
                &[micplan::Arm::AftAmr],
                &dir.path().join("bad_ver"),
                Some(&bad_ver),
            )
            .is_err()
        );
    }

    /// The files of `tests/mic_aft/writer/`, laid out as
    /// `scripts/mic-aft/score.py` reads them, written under `dir/files`.
    /// SYNTHETIC: `mic_inputs` as the made-up dataset `fixture__drug_a`, with
    /// made-up program tables (`xg-` symbols) and a made-up version text. The
    /// 3 results are what `grm learn --exp-mic` writes on this root, through
    /// the library calls it makes, at `fold_file_config`: the lineage plan at
    /// seeds 42 and 43, and the fold file `dir/folds.json`, whose last test
    /// fold holds 10 genomes, 9 with an MIC. The release report is
    /// `analyze_dataset`'s on the same inputs and settings, cut to `id` and
    /// the 3 keys the scorer reads. The data root, tables and fold file stay under `dir`.
    fn write_mic_writer_files(dir: &std::path::Path) -> std::path::PathBuf {
        let layout = Layout::new(dir.join("data"));
        let mut input = mic_inputs();
        for d in &mut input.datasets {
            d.id = "fixture__drug_a".into();
            d.antibiotic = "drug a".into();
        }
        for p in &mut input.phenotypes {
            p.antibiotic = "drug a".into();
        }
        write_inputs(&layout, &input, "");
        let header = "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description";
        let tables = dir.join("amr_tables");
        std::fs::create_dir_all(&tables).unwrap();
        for i in 0..150 {
            let mut body = format!("{header}\n");
            for (symbol, carried) in [("xg-001", i % 3 == 0), ("xg-002_v1", i % 5 == 0)] {
                if carried {
                    body.push_str(&format!(
                        "NA\tcontig1\t1\t90\t+\t{symbol}\tsynthetic\tcore\tAMR\tAMR\tSYNTHETIC\tSYNTHETIC\tEXACTX\t30\t30\t100.00\t100.00\t30\tNA\tsynthetic\tNA\tNA\n"
                    ));
                }
            }
            std::fs::write(tables.join(format!("g{i}.tsv")), body).unwrap();
        }
        let program = MicProgramConfig {
            tables,
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            catalog_version: Some("SYNTHETIC 0.0".into()),
        };
        let arms = [
            micplan::Arm::Released,
            micplan::Arm::Ordered,
            micplan::Arm::GroupedHoldout,
            micplan::Arm::CensoredScreen,
            micplan::Arm::Aft,
            micplan::Arm::AftAmr,
            micplan::Arm::LinearAftAmr,
            micplan::Arm::AmrPlusK31Resid,
        ];
        let files = dir.join("files");
        let cfg = fold_file_config();
        for seed in [42, 43] {
            let draw = EvalConfig {
                seed,
                ..fold_file_config()
            };
            let lineage = files.join("results").join("lineage");
            let written = mic_plan_species_with_options(
                &layout,
                "fixture",
                &[],
                false,
                &draw,
                &arms,
                &lineage,
                Some(&program),
            )
            .unwrap();
            assert_eq!(written.len(), 1);
        }
        // 4 test folds of 35 genomes, by index mod 4, and one of genomes 140
        // to 149.
        let folds: Vec<String> = (0..5)
            .map(|f| {
                let ids: Vec<String> = (0..150)
                    .filter(|&i| if i < 140 { i % 4 == f } else { f == 4 })
                    .map(|i| format!("\"g{i}\""))
                    .collect();
                format!("[{}]", ids.join(","))
            })
            .collect();
        let fold_file = dir.join("folds.json");
        std::fs::write(
            &fold_file,
            format!(
                "{{\"format\":\"grm-fold-file-v1\",\"dataset\":\"fixture__drug_a\",\"scheme\":\"study-whole\",\"test\":[{}],\"train\":[],\"unused\":[]}}\n",
                folds.join(",")
            ),
        )
        .unwrap();
        mic_plan_fold_file_with_options(
            &layout,
            "fixture",
            &fold_file,
            &files.join("results").join("study"),
            false,
            &cfg,
            &arms,
            None,
            Some(&program),
        )
        .unwrap();
        // The release report: the fingerprint the MIC results carry, and the
        // report's own settings and MIC count.
        let report_layout = Layout::new(dir.join("report"));
        write_reference_files(&report_layout, &input.matrix.summary.genomes);
        let spec = &input.datasets[0];
        let fingerprint = dataset_fingerprint(&input, spec, None, &cfg, species_digest(&input));
        let report = analyze_dataset(
            &report_layout,
            &Client::new(),
            &input,
            spec,
            None,
            &cfg,
            &mut HashMap::new(),
            fingerprint,
        )
        .unwrap()
        .unwrap();
        let mut report = serde_json::to_value(&report).unwrap();
        let fields = report.as_object_mut().unwrap();
        fields
            .retain(|k, _| ["id", "input_fingerprint", "eval_config", "mic"].contains(&k.as_str()));
        if let Some(mic) = fields.get_mut("mic").and_then(|m| m.as_object_mut()) {
            mic.retain(|k, _| k == "n");
        }
        let datasets = files.join("release").join("datasets");
        std::fs::create_dir_all(&datasets).unwrap();
        std::fs::write(
            datasets.join("fixture__drug_a.json"),
            serde_json::to_vec(&report).unwrap(),
        )
        .unwrap();
        let arm_list = "released,ordered,grouped-holdout,censored-screen,aft,aft-amr,linear-aft-amr,amr-plus-k31-resid";
        let mut expect =
            String::from("dataset\tspecies_slug\tantibiotic\tsplit\tplan\tseed\tarms\tfile\n");
        for (split, plan, seed) in [
            ("lineage", "lineage-s42", 42),
            ("lineage", "lineage-s43", 43),
            ("study", "study-whole", 42),
        ] {
            expect.push_str(&format!(
                "fixture__drug_a\tfixture\tdrug a\t{split}\t{plan}\t{seed}\t{arm_list}\t{split}/fixture__drug_a.{plan}.mic.json\n"
            ));
        }
        std::fs::write(files.join("expect.tsv"), expect).unwrap();
        files
    }

    /// Every file under `dir`, as paths relative to it, but `README.md`.
    fn relative_files(dir: &std::path::Path) -> BTreeSet<std::path::PathBuf> {
        tree(dir)
            .into_iter()
            .map(|(path, _, _)| path.strip_prefix(dir).unwrap().to_path_buf())
            .filter(|path| path != std::path::Path::new("README.md"))
            .collect()
    }

    /// Every key path of `value`, `a.b` for a key and `a[]` for the items of
    /// an array.
    fn key_paths(value: &serde_json::Value, at: &str, out: &mut BTreeSet<String>) {
        match value {
            serde_json::Value::Object(map) => {
                for (key, item) in map {
                    let path = if at.is_empty() {
                        key.clone()
                    } else {
                        format!("{at}.{key}")
                    };
                    key_paths(item, &path, out);
                    out.insert(path);
                }
            }
            serde_json::Value::Array(items) => {
                for item in items {
                    key_paths(item, &format!("{at}[]"), out);
                }
            }
            _ => {}
        }
    }

    #[test]
    fn the_committed_mic_writer_files_hold_every_key_path_the_writer_writes() {
        // SYNTHETIC: `write_mic_writer_files` again, in a temporary directory,
        // against the files tests/mic_aft/test_writer.py scores. A key the
        // writer adds, renames or drops in these files fails here until they
        // are written again (tests/mic_aft/writer/README.md). A key no
        // committed file holds fails nothing. The pinned counts fail a
        // `key_paths` that reads fewer paths than the files hold.
        let dir = tempfile::tempdir().unwrap();
        let written = write_mic_writer_files(dir.path());
        let committed =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/mic_aft/writer");
        let names = relative_files(&written);
        assert_eq!(names, relative_files(&committed));
        assert_eq!(names.len(), 5);
        let paths = |path: &std::path::Path| {
            let value: serde_json::Value =
                serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap();
            let mut out = BTreeSet::new();
            key_paths(&value, "", &mut out);
            out
        };
        for name in names
            .iter()
            .filter(|n| n.extension().is_some_and(|e| e == "json"))
        {
            let (now, then) = (paths(&written.join(name)), paths(&committed.join(name)));
            let want = [
                ("release/datasets/fixture__drug_a.json", 25),
                ("results/lineage/fixture__drug_a.lineage-s42.mic.json", 170),
                ("results/lineage/fixture__drug_a.lineage-s43.mic.json", 170),
                ("results/study/fixture__drug_a.study-whole.mic.json", 177),
            ]
            .iter()
            .find(|(n, _)| std::path::Path::new(n) == name.as_path())
            .map(|(_, count)| *count);
            assert_eq!(Some(then.len()), want, "{}: key paths read", name.display());
            let added: Vec<_> = now.difference(&then).collect();
            let gone: Vec<_> = then.difference(&now).collect();
            assert!(
                added.is_empty() && gone.is_empty(),
                "{}: the writer adds {added:?} and no longer writes {gone:?}",
                name.display()
            );
        }
        assert_eq!(
            std::fs::read_to_string(written.join("expect.tsv")).unwrap(),
            std::fs::read_to_string(committed.join("expect.tsv")).unwrap()
        );
    }

    /// Writes the made-up writer files again; tests/mic_aft/writer/README.md
    /// says how to put them in place.
    #[test]
    #[ignore = "writes the made-up MIC writer files; set GRM_MIC_WRITER_FILES to a new directory"]
    fn write_mic_writer_files_for_the_scorer_test() {
        let dir = std::path::PathBuf::from(
            std::env::var("GRM_MIC_WRITER_FILES").expect("set GRM_MIC_WRITER_FILES"),
        );
        assert!(
            std::fs::read_dir(&dir).map_or(true, |mut d| d.next().is_none()),
            "{} must be new or empty",
            dir.display()
        );
        write_mic_writer_files(&dir);
    }

    // --- Integrated v16 staged-resid tests ---
    /// SYNTHETIC cohort for staged-residual end-to-end wiring tests:
    /// 480 genomes across 4 studies (120/study) and 16 lineages (each lineage
    /// spanning all 4 studies). Writes AMRFinderPlus tables with 2 concepts
    /// (`blaSYN_A` causes baseline resistance; `blaSYN_B` is inert), plus a
    /// K31 matrix whose row 0 is a true multi-study within-lineage variant,
    /// row 1 is a single-study mirage confined to study 0, and rows 2..32 are
    /// noise.
    fn staged_resid_fixture(
        dir: &std::path::Path,
        include_bioprojects: bool,
    ) -> (Layout, std::path::PathBuf, std::path::PathBuf, Vec<String>) {
        use rand::{Rng, SeedableRng};
        use rand_chacha::ChaCha8Rng;

        let n = 480usize;
        let mut rng = ChaCha8Rng::seed_from_u64(9091);
        let genomes: Vec<String> = (0..n).map(|i| format!("syn_{i:04}")).collect();
        let kset_digests: Vec<String> = genomes.iter().map(|g| format!("kset_{g}")).collect();
        let studies: Vec<usize> = (0..n).map(|i| i / 120).collect();
        let lineages: Vec<u32> = (0..n).map(|i| (i % 16) as u32).collect();

        let concept_a: Vec<bool> = (0..n).map(|_| rng.random_bool(0.20)).collect();
        let concept_b: Vec<bool> = (0..n).map(|_| rng.random_bool(0.18)).collect();
        let true_var: Vec<bool> = (0..n).map(|_| rng.random_bool(0.25)).collect();
        let mirage: Vec<bool> = (0..n)
            .map(|i| studies[i] == 0 && rng.random_bool(0.55))
            .collect();
        let resistant: Vec<bool> = (0..n)
            .map(|i| (concept_a[i] || true_var[i] || mirage[i]) ^ rng.random_bool(0.02))
            .collect();

        let mut patterns = BitMatrix::with_cols(n);
        let mut support = Vec::new();
        let push_bools = |patterns: &mut BitMatrix, support: &mut Vec<u32>, v: &[bool]| {
            let row = Bits::from_indices(n, (0..n).filter(|&i| v[i]));
            support.push(row.count());
            patterns.push_row(row.words());
        };
        push_bools(&mut patterns, &mut support, &true_var);
        push_bools(&mut patterns, &mut support, &mirage);
        for _ in 0..30 {
            let noise: Vec<bool> = (0..n).map(|_| rng.random_bool(0.25)).collect();
            push_bools(&mut patterns, &mut support, &noise);
        }
        let rows = patterns.rows;
        let input = SpeciesInputs {
            matrix: FeatureMatrix {
                summary: MatrixSummary {
                    k: 31,
                    genomes: genomes.clone(),
                    min_support: 1,
                    n_patterns: rows,
                    kmers_distinct: rows as u64,
                    kmers_kept: rows as u64,
                    kmers_rare: 0,
                    kmers_core: 0,
                    kset_digests: kset_digests.clone(),
                },
                patterns,
                support,
                kmer_offsets: (0..=rows as u64).collect(),
                kmers: (0x100..0x100 + rows as u64).collect(),
            },
            structure: Structure {
                genomes: genomes.clone(),
                k: 31,
                kset_digests,
                lineages: crate::cluster::Lineages {
                    threshold: 0.005,
                    labels: lineages.clone(),
                    n_clusters: 16,
                    largest_share: 20.0 / n as f64,
                },
                merges: vec![],
                leaf_order: vec![],
                coords: vec![],
                nearest: vec![],
                sketch_size: species::SKETCH,
            },
            hits: HashMap::new(),
            contigs: genomes.iter().map(|g| (g.clone(), 40)).collect(),
            phenotypes: genomes
                .iter()
                .enumerate()
                .map(|(i, g)| {
                    phenotype(
                        g,
                        "meropenem",
                        if resistant[i] { Call::R } else { Call::S },
                        None,
                    )
                })
                .collect(),
            genomes: genomes
                .iter()
                .enumerate()
                .map(|(i, g)| {
                    let record = GenomeRecord {
                        genome_id: g.clone(),
                        bioproject_accession: include_bioprojects
                            .then(|| format!("PRJNA_SYN{}", studies[i])),
                        ..Default::default()
                    };
                    (g.clone(), record)
                })
                .collect(),
            datasets: vec![dataset("meropenem")],
        };

        let root = dir.join("data");
        let layout = Layout::new(&root);
        write_inputs(&layout, &input, "");

        // Write AMRFinderPlus per-genome program tables.
        let tables_dir = dir.join("program_tables");
        std::fs::create_dir_all(&tables_dir).unwrap();
        let header = "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description";
        let make_row = |sym: &str| {
            format!(
                "NA\tc1\t1\t90\t+\t{sym}\tsynthetic\tcore\tAMR\tAMR\tBETA-LACTAM\tCARBAPENEM\tEXACTX\t30\t30\t100.00\t100.00\t30\tNA\tsynthetic\tNA\tNA"
            )
        };
        for (i, id) in genomes.iter().enumerate() {
            let mut text = String::from(header);
            text.push('\n');
            if concept_a[i] {
                text.push_str(&make_row("blaSYN_A"));
                text.push('\n');
            }
            if concept_b[i] {
                text.push_str(&make_row("blaSYN_B"));
                text.push('\n');
            }
            std::fs::write(tables_dir.join(format!("{id}.tsv")), text).unwrap();
        }

        // Write a 2-fold lineage-grouped fold file (each fold keeps lineages whole
        // and spans all 4 studies).
        let mut test_folds = vec![Vec::new(), Vec::new()];
        for (i, id) in genomes.iter().enumerate() {
            let fold = usize::from(lineages[i] >= 8);
            test_folds[fold].push(id.clone());
        }
        let fold_file = dir.join("folds.json");
        let fold_doc = serde_json::json!({
            "format": "grm-fold-file-v1",
            "dataset": "fixture__meropenem",
            "scheme": "lineage-two",
            "test": test_folds,
            "train": [],
            "unused": [],
        });
        std::fs::write(&fold_file, serde_json::to_vec(&fold_doc).unwrap()).unwrap();
        (layout, tables_dir, fold_file, genomes)
    }

    #[test]
    fn evaluate_fold_file_with_studies_wires_k31_program_concepts_and_bioproject_studies() {
        let dir = tempfile::tempdir().unwrap();
        let (layout, tables_dir, fold_file, _genomes) = staged_resid_fixture(dir.path(), true);
        let out = dir.path().join("out");
        let settings_bytes = br#"{"format":"grm-c5-settings-1","seed":42,"tuning":"lineage","trials":[{"id":0,"learners":{"staged_resid":{"concept_rows":"auto","guardrail_policy":"zero_recall_regression","near_tie_threshold":0.8}}}]}"#;
        let loaded = crate::learn::settings::parse(settings_bytes).unwrap();
        let arm_cfg = crate::input_arms::Settings {
            arm: crate::input_arms::Arm::K31Program,
            tables: Some(tables_dir),
            matrix: None,
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            out: out.clone(),
        };

        let written = crate::input_arms::with_settings(arm_cfg, || {
            crate::learn::settings::with_trials(loaded, || {
                evaluate_fold_file_with_studies(
                    &layout,
                    "fixture",
                    &fold_file,
                    &out,
                    true,
                    &EvalConfig::default(),
                    None,
                )
            })
        })
        .unwrap();

        assert_eq!(written, out.join("fixture__meropenem.lineage-two.t0.json"));
        let inputs_json: serde_json::Value = serde_json::from_slice(
            &std::fs::read(out.join("fixture__meropenem.lineage-two.inputs.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(inputs_json["arm"], "k31-program");
        assert_eq!(inputs_json["program_rows"], 2);
        // No C3 screen.json should be written on a settings trial run.
        assert!(
            !out.join("fixture__meropenem.lineage-two-s42.screen.json")
                .exists()
        );

        let trial: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written).unwrap()).unwrap();
        let arm = &trial["learners"][0];
        assert_eq!(arm["learner"], "staged_resid");
        assert_eq!(arm["status"], "ok", "{arm}");
        let reports = arm["staged_resid"].as_array().unwrap();
        assert_eq!(reports.len(), 2);
        for r in reports {
            // Stage 1 fitted non-null model on the 2 program concept rows (0..2).
            assert!(r["stage1_complexity"].as_u64().unwrap() > 0, "{r}");
            let known = r["known_concept"].as_array().unwrap();
            assert!(!known.is_empty(), "{r}");
            assert!(
                known.iter().all(|k| k["feature_id"].as_u64().unwrap() < 2),
                "known_concept must name program concept rows < 2: {known:?}"
            );
            // Residual rows were offset by concept_rows = 2:
            // row 2 is true_var (multi-study) -> passes into candidate_bundle;
            // row 3 is mirage (study 0 only) -> quarantined as single_study_mirage.
            let bundles = r["candidate_bundle"].as_array().unwrap();
            assert!(
                bundles.iter().any(|b| b["members"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|m| m["feature_id"] == 2)
                    && b["gate_audit"]["carrier_studies"].as_u64().unwrap() >= 2),
                "true multi-study variant (row 2) must pass: {bundles:?}"
            );
            assert!(
                bundles.iter().all(|b| !b["members"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|m| m["feature_id"] == 3)),
                "single-study mirage (row 3) must not enter candidate_bundle: {bundles:?}"
            );
            let quarantined = r["quarantined"].as_array().unwrap();
            assert!(
                quarantined.iter().any(|q| q["representative"] == 3
                    && q["gate_audit"]["quarantine_reasons"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|reason| reason == "single_study_mirage")),
                "single-study mirage (row 3) must be quarantined: {quarantined:?}"
            );
        }
    }

    #[test]
    fn evaluate_fold_file_with_studies_uses_external_study_file_and_rejects_zero_overlap() {
        let dir = tempfile::tempdir().unwrap();
        // genomes.jsonl carries NO bioproject_accession.
        let (layout, tables_dir, fold_file, genomes) = staged_resid_fixture(dir.path(), false);
        let study_tsv = dir.path().join("studies.tsv");
        let mut tsv = String::from("genome_id\tstudy\n");
        for (i, id) in genomes.iter().enumerate() {
            tsv.push_str(&format!("{id}\tEXT_STUDY_{}\n", i / 120));
        }
        std::fs::write(&study_tsv, tsv).unwrap();

        let settings_bytes = br#"{"format":"grm-c5-settings-1","seed":42,"tuning":"lineage","trials":[{"id":0,"learners":{"staged_resid":{"concept_rows":"auto","guardrail_policy":"zero_recall_regression","near_tie_threshold":0.8}}}]}"#;
        let loaded = crate::learn::settings::parse(settings_bytes).unwrap();

        // With external study TSV: mirage (row 3) is quarantined as single_study_mirage.
        let out_with = dir.path().join("out_with");
        let arm_with = crate::input_arms::Settings {
            arm: crate::input_arms::Arm::K31Program,
            tables: Some(tables_dir.clone()),
            matrix: None,
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            out: out_with.clone(),
        };
        let written = crate::input_arms::with_settings(arm_with, || {
            crate::learn::settings::with_trials(loaded.clone(), || {
                evaluate_fold_file_with_studies(
                    &layout,
                    "fixture",
                    &fold_file,
                    &out_with,
                    true,
                    &EvalConfig::default(),
                    Some(&study_tsv),
                )
            })
        })
        .unwrap();
        let trial: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written).unwrap()).unwrap();
        for r in trial["learners"][0]["staged_resid"].as_array().unwrap() {
            assert!(
                r["quarantined"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|q| q["representative"] == 3
                        && q["gate_audit"]["quarantine_reasons"]
                            .as_array()
                            .unwrap()
                            .iter()
                            .any(|reason| reason == "single_study_mirage")),
                "row 3 must be quarantined when --exp-study-file supplies 4 studies: {r}"
            );
        }

        // Planted-fault control: with NO bioproject_accession and NO study file,
        // single-study fallback does not trigger single_study_mirage on row 3.
        let out_none = dir.path().join("out_none");
        let arm_none = crate::input_arms::Settings {
            arm: crate::input_arms::Arm::K31Program,
            tables: Some(tables_dir.clone()),
            matrix: None,
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            out: out_none.clone(),
        };
        let written_none = crate::input_arms::with_settings(arm_none, || {
            crate::learn::settings::with_trials(loaded.clone(), || {
                evaluate_fold_file_with_studies(
                    &layout,
                    "fixture",
                    &fold_file,
                    &out_none,
                    true,
                    &EvalConfig::default(),
                    None,
                )
            })
        })
        .unwrap();
        let trial_none: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written_none).unwrap()).unwrap();
        for r in trial_none["learners"][0]["staged_resid"]
            .as_array()
            .unwrap()
        {
            assert!(
                !r["quarantined"].as_array().unwrap().iter().any(|q| {
                    q["gate_audit"]["quarantine_reasons"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|reason| reason == "single_study_mirage")
                }),
                "single-study fallback must not emit single_study_mirage: {r}"
            );
        }

        // Non-overlapping external study file is refused with a clear error.
        let bad_study = dir.path().join("wrong_studies.tsv");
        std::fs::write(&bad_study, "genome_id\tstudy\nother_genome_1\tS0\n").unwrap();
        let out_bad = dir.path().join("out_bad");
        let arm_bad = crate::input_arms::Settings {
            arm: crate::input_arms::Arm::K31Program,
            tables: Some(tables_dir),
            matrix: None,
            column: crate::input_arms::Column::Symbol,
            rows: crate::input_arms::Rows::Amr,
            out: out_bad.clone(),
        };
        let err = crate::input_arms::with_settings(arm_bad, || {
            crate::learn::settings::with_trials(loaded, || {
                evaluate_fold_file_with_studies(
                    &layout,
                    "fixture",
                    &fold_file,
                    &out_bad,
                    true,
                    &EvalConfig::default(),
                    Some(&bad_study),
                )
            })
        })
        .unwrap_err();
        assert!(format!("{err:#}").contains("matches 0 of"), "{err:#}");
    }

    // --- Integrated v16 burden-neighborhood tests ---
    /// `--exp-burden` preserves `EVALUATION_REVISION == 14` and leaves rev14
    /// `DatasetReport` and `FoldFileResult` outputs byte-for-byte unchanged
    /// (seconds stripped), while emitting zero-ID companion burden JSON files
    /// in both fallback mode and `--exp-burden-units` mode.
    #[test]
    fn exp_burden_preserves_rev14_report_and_writes_zero_id_outputs() {
        use crate::learn::burden_neighborhood::{
            BurdenUnitsFile, CONTRACT, EXP_FORMAT, NamedGenomeFeature, UnitDefinition, capture_exp,
            exp_file_name,
        };
        use crate::learn::selective::strip_seconds_sha256;

        assert_eq!(EVALUATION_REVISION, 14);
        let input = rule_inputs("tobramycin", "GENTAMICIN", "GENTAMICIN/TOBRAMYCIN");
        let cfg = quick_config();
        let baseline = fixture_report(&input);
        let baseline_val: serde_json::Value =
            serde_json::from_slice(&serde_json::to_vec(&baseline).unwrap()).unwrap();
        let baseline_sha = strip_seconds_sha256(&baseline_val);

        // 1. Fallback mode (no --exp-burden-units): deterministic train-only partition.
        let (with_fallback, fallback_files) = capture_exp(None, 0.05, || fixture_report(&input));
        let fallback_val: serde_json::Value =
            serde_json::from_slice(&serde_json::to_vec(&with_fallback).unwrap()).unwrap();
        assert_eq!(
            strip_seconds_sha256(&fallback_val),
            baseline_sha,
            "--exp-burden fallback must not alter rev14 DatasetReport"
        );
        assert_eq!(fallback_files.len(), 2);
        let ds_id = &input.datasets[0].id;
        let expected_names = [
            exp_file_name(ds_id, "random", cfg.seed),
            exp_file_name(ds_id, "lineage", cfg.seed),
        ];
        for ((name, text), expected) in fallback_files.iter().zip(&expected_names) {
            assert_eq!(name, expected);
            for gid in &input.matrix.summary.genomes {
                assert!(
                    !text.contains(&format!("\"{gid}\"")),
                    "{name} leaked genome ID {gid}"
                );
            }
            let doc: serde_json::Value = serde_json::from_str(text).unwrap();
            assert_eq!(doc["format"], EXP_FORMAT);
            assert_eq!(doc["contract"], CONTRACT);
            assert_eq!(doc["evaluation_revision"], 14);
            assert_eq!(doc["mode"], "fallback");
            assert_eq!(doc["alpha"], 0.05);
            assert_eq!(doc["companion_report_sha256"], baseline_sha);
            assert_eq!(doc["folds"].as_array().unwrap().len(), cfg.folds);
            assert!(doc["pooled_all_metrics"]["balanced_accuracy"].is_f64());
            let abs_rate = doc["abstention_rate"].as_f64().unwrap();
            assert!((0.0..=1.0).contains(&abs_rate));
        }

        // 2. Units mode (--exp-burden-units supplied).
        let resistant_ids: Vec<String> = input
            .phenotypes
            .iter()
            .filter(|p| p.antibiotic == "tobramycin" && p.reported == Some(Call::R))
            .map(|p| p.genome_id.clone())
            .collect();
        let mut sites: Vec<Vec<String>> = Vec::new();
        for chunk in resistant_ids.chunks(2).take(12) {
            sites.push(chunk.to_vec());
        }
        let mut fam_map = BTreeMap::new();
        for gid in &resistant_ids {
            fam_map.insert(gid.clone(), 1.0);
        }
        let units = BurdenUnitsFile {
            dataset: Some(ds_id.clone()),
            units: vec![
                UnitDefinition {
                    name: "syn_target".into(),
                    sites,
                    family: Some(0),
                },
                UnitDefinition {
                    name: "syn_null".into(),
                    sites: vec![vec!["g0".into(), "g1".into(), "g2".into()]],
                    family: Some(1),
                },
            ],
            aa_states: Vec::new(),
            copy_number: Vec::new(),
            familiar_features: vec![NamedGenomeFeature {
                name: "syn_catalog".into(),
                values: fam_map,
                family: Some(2),
            }],
            familiar_matrix_rows: vec![0],
            max_site_frequency: 0.5,
            guard: None,
            silencing: None,
        };
        let (with_units, unit_files) =
            capture_exp(Some(units.clone()), 0.05, || fixture_report(&input));
        let units_val: serde_json::Value =
            serde_json::from_slice(&serde_json::to_vec(&with_units).unwrap()).unwrap();
        assert_eq!(
            strip_seconds_sha256(&units_val),
            baseline_sha,
            "--exp-burden with units must not alter rev14 DatasetReport"
        );
        assert_eq!(unit_files.len(), 2);
        for (name, text) in &unit_files {
            for gid in &input.matrix.summary.genomes {
                assert!(
                    !text.contains(&format!("\"{gid}\"")),
                    "{name} leaked genome ID {gid}"
                );
            }
            let doc: serde_json::Value = serde_json::from_str(text).unwrap();
            assert_eq!(doc["mode"], "units");
            assert!(doc["units_sha256"].is_string());
            assert_eq!(doc["companion_report_sha256"], baseline_sha);
            assert!(doc["folds"][0]["burden_scan"].is_object());
        }

        // 3. Fold-file mode (`evaluate_fold_file`) leaves FoldFileResult unchanged
        // and emits `<dataset>.<scheme>-s<seed>.burden.json`.
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path().join("data"));
        write_inputs(&layout, &input, "");
        let folds: Vec<Vec<usize>> = (0..5)
            .map(|f| (0..150).filter(|i| i % 5 == f).collect())
            .collect();
        let fpath = dir.path().join("folds.json");
        let fold_json = serde_json::json!({
            "format": "grm-fold-file-v1",
            "dataset": ds_id,
            "scheme": "study-burden",
            "test": folds.iter().map(|fold| fold.iter().map(|i| format!("g{i}")).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "train": [],
            "unused": [],
        });
        std::fs::write(&fpath, serde_json::to_vec(&fold_json).unwrap()).unwrap();
        let out_plain = dir.path().join("ff_plain");
        let out_burden = dir.path().join("ff_burden");
        let plain_path =
            evaluate_fold_file(&layout, "fixture", &fpath, &out_plain, false, &cfg).unwrap();
        let (burden_path, ff_files) = capture_exp(Some(units), 0.05, || {
            evaluate_fold_file(&layout, "fixture", &fpath, &out_burden, false, &cfg).unwrap()
        });
        let plain_val: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&plain_path).unwrap()).unwrap();
        let burden_val: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&burden_path).unwrap()).unwrap();
        let ff_sha = strip_seconds_sha256(&plain_val);
        assert_eq!(
            strip_seconds_sha256(&burden_val),
            ff_sha,
            "--exp-burden must not alter FoldFileResult"
        );
        assert_eq!(ff_files.len(), 1);
        assert_eq!(
            ff_files[0].0,
            exp_file_name(ds_id, "study-burden", cfg.seed)
        );
        let ff_doc: serde_json::Value = serde_json::from_str(&ff_files[0].1).unwrap();
        assert_eq!(ff_doc["companion_report_sha256"], ff_sha);
        assert!(ff_doc["fold_file_sha256"].is_string());
    }

    // --- Integrated v16 delta-mic-sister tests ---
    #[test]
    fn the_delta_mic_experiment_writes_one_result_per_dataset_and_preserves_rev14() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();
        let before = tree(&root);
        let out = dir.path().join("delta_mic");

        // 1. Default auto-UPGMA (no --exp-tree, no --exp-lab-file).
        let written =
            delta_mic_species(&layout, "fixture", &[], false, &cfg, &out, None, None).unwrap();
        let path = delta_mic_path(&out, "fixture__meropenem");
        assert_eq!(written, vec![path.clone()]);
        assert_eq!(tree(&root), before);
        assert!(!layout.results_dir("fixture").exists());

        let text = std::fs::read_to_string(&path).unwrap();
        let json: serde_json::Value = serde_json::from_str(&text).unwrap();
        assert_eq!(json["contract"], crate::learn::delta_mic_sister::CONTRACT);
        assert_eq!(json["evaluation_revision"], EVALUATION_REVISION);
        assert_eq!(EVALUATION_REVISION, 14);
        assert_eq!(json["samples_cohort"], 150);
        assert_eq!(json["samples_with_mic"], 135);
        assert_eq!(json["tree_source"], "upgma-jaccard");
        assert!(json["unavailable"].is_null());
        assert_eq!(
            json["report"]["contract"],
            crate::learn::delta_mic_sister::CONTRACT
        );
        // No genome IDs leak into the output file.
        assert!((0..150).all(|i| !text.contains(&format!("\"g{i}\""))));

        // Existing output is refused without --force.
        let err =
            delta_mic_species(&layout, "fixture", &[], false, &cfg, &out, None, None).unwrap_err();
        assert!(format!("{err:#}").contains("pass --force"));

        // 2. With external Newick tree (--exp-tree) + lab/rep2 TSV (--exp-lab-file).
        let mut nwk = String::new();
        for _ in 0..149 {
            nwk.push('(');
        }
        nwk.push_str("g0");
        for i in 1..150 {
            nwk.push_str(&format!(",g{i})"));
        }
        nwk.push(';');
        let tree_path = dir.path().join("species.nwk");
        std::fs::write(&tree_path, &nwk).unwrap();

        let lab_path = dir.path().join("labs.tsv");
        let mut lab_rows = String::from("genome_id\tlab_id\trep2\n");
        for i in 0..150 {
            let lab = if i % 2 == 0 { "LabA" } else { "LabB" };
            let rep2 = if i % 3 == 0 { "2:Exact" } else { "-1:Exact" };
            lab_rows.push_str(&format!("g{i}\t{lab}\t{rep2}\n"));
        }
        std::fs::write(&lab_path, lab_rows).unwrap();

        let written_nwk = delta_mic_species(
            &layout,
            "fixture",
            &[],
            true,
            &cfg,
            &out,
            Some(&tree_path),
            Some(&lab_path),
        )
        .unwrap();
        assert_eq!(written_nwk, vec![path.clone()]);
        assert_eq!(tree(&root), before);
        let json_nwk: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!(json_nwk["tree_source"], "newick");
        assert_eq!(json_nwk["n_tips"], 135);
        assert_eq!(json_nwk["lab_id_map"]["0"], "LabA");
        assert_eq!(json_nwk["lab_id_map"]["1"], "LabB");
        assert!(json_nwk["unavailable"].is_null());

        // 3. Dataset with zero curated MICs records `unavailable` cleanly.
        let mut no_mic_input = scan_inputs();
        for p in &mut no_mic_input.phenotypes {
            p.mic = None;
        }
        let dir2 = tempfile::tempdir().unwrap();
        let layout2 = Layout::new(dir2.path().join("data"));
        write_inputs(&layout2, &no_mic_input, "");
        let out2 = dir2.path().join("delta_mic");
        let written2 =
            delta_mic_species(&layout2, "fixture", &[], false, &cfg, &out2, None, None).unwrap();
        assert_eq!(written2.len(), 1);
        let json2: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written2[0]).unwrap()).unwrap();
        assert_eq!(json2["samples_with_mic"], 0);
        assert!(
            json2["unavailable"]
                .as_str()
                .unwrap()
                .contains("fewer than 2")
        );
        assert!(json2["report"].is_null());
    }

    // --- Integrated v16 tobit-mic tests ---
    #[test]
    fn tobit_plan_species_reads_site_and_quality_files_and_writes_report() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("data");
        let layout = Layout::new(&root);
        let input = mic_inputs();
        write_inputs(&layout, &input, "");
        let cfg = fold_file_config();

        let site_tsv = dir.path().join("sites.tsv");
        let qual_jsonl = dir.path().join("qual.jsonl");
        let mut site_lines = String::from("genome_id\tsite\n");
        let mut qual_lines = String::new();
        for (idx, gid) in input.matrix.summary.genomes.iter().enumerate() {
            site_lines.push_str(&format!("{gid}\tsite_{}\n", idx % 5));
            qual_lines.push_str(&format!(
                "{{\"genome_id\":\"{gid}\",\"quality\":{}}}\n",
                idx % 2
            ));
        }
        std::fs::write(&site_tsv, site_lines).unwrap();
        std::fs::write(&qual_jsonl, qual_lines).unwrap();

        let re_cfg = MicTobitReConfig {
            site_file: Some(site_tsv),
            quality_file: Some(qual_jsonl),
        };
        let out = dir.path().join("tobit-out");
        let written = mic_plan_species_with_tobit_options(
            &layout,
            "fixture",
            &[],
            false,
            &cfg,
            &[micplan::Arm::Tobit, micplan::Arm::TobitRe],
            &out,
            None,
            Some(&re_cfg),
        )
        .unwrap();
        assert_eq!(written.len(), 1);
        let val: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&written[0]).unwrap()).unwrap();
        assert_eq!(val["evaluation_revision"], EVALUATION_REVISION);
        assert!(val["tobit_unavailable"].is_null());
        assert!(val["tobit_re_unavailable"].is_null());
        let folds = val["folds"].as_array().unwrap();
        assert!(!folds.is_empty());
        for fold in folds {
            assert!(fold["tobit"]["sigma"].as_f64().unwrap() > 0.0);
            assert!(fold["tobit_re"]["sigma"].as_f64().unwrap() > 0.0);
            assert!(fold["tobit_re"]["n_sites_fit"].as_u64().unwrap() >= 2);
            assert_eq!(fold["tobit_re"]["sigma_resid"].as_array().unwrap().len(), 2);
        }
    }
}
