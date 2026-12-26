//! Dashboard data: aggregates curated records, species structure, and
//! per-dataset reports into the files the web app reads.
//!
//!   index.json              manifest: sources, funnel, species, dataset catalog,
//!                           cross-dataset panel summary, Kover benchmark
//!   corpus.json             record-level distributions, drug-name resolution,
//!                           inferred breakpoints
//!   species/\<slug>.json    genome map, dendrogram, resistance strings per
//!                           genome, cross-resistance pairs
//!   datasets/\<id>.json     the per-dataset report as `grm learn` wrote it
//!
//! A report of the tie rule experiment (`grm learn --exp-tie-rule exact`,
//! which records `eval_config.tie_rule`) stops the build: see
//! `refuse_experiment_report`.

use crate::bvbrc::{self, AmrRecord, GenomeRecord};
use crate::curate::{Breakpoint, Call, DatasetSpec, Funnel, Phenotype};
use crate::drugs;
use crate::layout::Layout;
use crate::learn::NoCall;
use crate::species::{self, Structure};
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

/// Schema 2 lets a catalog row have no best learner and a learner row have
/// null rates when it called no isolate. A schema-1 reader stops at its
/// version check instead of reading either as a number.
pub const SCHEMA: u32 = 2;

/// The wording of the index's `scm_rules`, written as `rule_text_version`. A
/// count of rule terms by kind that is taken from these strings moves with
/// the wording alone, so text that gives one names the version it read.
///
/// - 1: a term names one catalog family, the first in byte order. Releases
///   through evaluation revision 12; their index has no version field.
/// - 2: a term names every catalog family its feature matches, after their
///   count (commit `3dde728`). Release rev14-274-20261112; no version field.
/// - 3: a term also says how far its k-mers sit from the protein-coding
///   gene it is named after when they sit outside it, which of a named
///   family's gene groups GRM's known-gene rule for this drug uses, and how
///   many features tie it. Not yet in a release.
pub const RULE_TEXT_VERSION: u32 = 3;

/// Replace a complete file so a dashboard request cannot read partial JSON.
pub(crate) fn publish(path: &Path, bytes: &[u8]) -> Result<()> {
    use std::io::Write;
    check_target(path)?;
    let pending = path.with_extension(format!("json.{}.tmp", std::process::id()));
    let mut file = std::fs::File::create_new(&pending)?;
    let written = file.write_all(bytes);
    drop(file);
    if let Err(e) = written.and_then(|_| std::fs::rename(&pending, path)) {
        let _ = std::fs::remove_file(&pending);
        return Err(e.into());
    }
    Ok(())
}

fn check_target(path: &Path) -> Result<()> {
    match path.symlink_metadata() {
        Ok(m) => anyhow::ensure!(m.is_file(), "expected file {}", path.display()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
        Err(e) => return Err(e).with_context(|| format!("check {}", path.display())),
    }
    Ok(())
}

fn report_lock(dir: &Path) -> Result<std::fs::File> {
    anyhow::ensure!(
        dir.symlink_metadata()?.is_dir(),
        "expected directory {}",
        dir.display()
    );
    #[cfg(not(windows))]
    let lock = std::fs::File::open(dir)?;
    // Windows cannot take a byte-range lock on a directory. Keep a stable
    // file across builds so waiting writers always lock the same object.
    #[cfg(windows)]
    let lock = {
        let path = dir.join(".report.lock");
        check_target(&path)?;
        std::fs::File::options()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(path)?
    };
    lock.lock()?;
    Ok(lock)
}

// Apply the same component rules before reading a source or staging a copy.
// Reject drive prefixes, alternate streams and Windows device aliases too.
fn valid_output_name(name: &str) -> bool {
    let stem = name
        .split('.')
        .next()
        .unwrap_or_default()
        .trim_end()
        .to_ascii_uppercase();
    let device = matches!(
        stem.as_str(),
        "CON" | "PRN" | "AUX" | "NUL" | "CONIN$" | "CONOUT$"
    ) || ["COM", "LPT"].iter().any(|prefix| {
        stem.strip_prefix(prefix)
            .is_some_and(|n| n.chars().count() == 1 && "0123456789¹²³".contains(n))
    });
    !device
        && !name.contains(['/', '\\', ':', '<', '>', '"', '|', '?', '*'])
        && !name.chars().any(char::is_control)
        && !name.ends_with([' ', '.'])
        && Path::new(name).file_name() == Some(name.as_ref())
}

/// One private directory per destination keeps every rename on its own filesystem.
/// Retain only file names and lengths, never a batch of report bodies.
struct StagedDir {
    dest: std::path::PathBuf,
    pending: std::path::PathBuf,
    // None marks a completed rename. Keep the name for pruning, but
    // relinquish ownership of its old path immediately.
    files: BTreeMap<String, std::cell::Cell<Option<u64>>>,
}

impl StagedDir {
    fn new(dest: &Path) -> Result<Self> {
        std::fs::create_dir_all(dest)?;
        anyhow::ensure!(
            dest.symlink_metadata()?.is_dir(),
            "expected directory {}",
            dest.display()
        );
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        // Never reuse or remove a directory left by a crashed process.
        for n in 0u64.. {
            let pending = dest.join(format!(".report-{}-{n}", std::process::id()));
            match builder.create(&pending) {
                Ok(()) => {
                    return Ok(Self {
                        dest: dest.into(),
                        pending,
                        files: BTreeMap::new(),
                    });
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e).with_context(|| format!("stage in {}", dest.display())),
            }
        }
        unreachable!()
    }

    fn stage(&mut self, name: String, bytes: &[u8]) -> Result<()> {
        use std::io::Write;
        anyhow::ensure!(valid_output_name(&name), "invalid output name {name}");
        let mut file = std::fs::File::create_new(self.pending.join(&name))
            .with_context(|| format!("stage {name}"))?;
        self.files
            .insert(name, std::cell::Cell::new(Some(bytes.len() as u64)));
        file.write_all(bytes)?;
        Ok(())
    }

    fn check(&self) -> Result<()> {
        for path in [&self.dest, &self.pending] {
            anyhow::ensure!(
                path.symlink_metadata()?.is_dir(),
                "expected directory {}",
                path.display()
            );
        }
        for (name, len) in &self.files {
            let src = self.pending.join(name);
            let meta = src
                .symlink_metadata()
                .with_context(|| format!("check {}", src.display()))?;
            anyhow::ensure!(
                meta.is_file() && Some(meta.len()) == len.get(),
                "invalid staged file {}",
                src.display()
            );
            check_target(&self.dest.join(name))?;
        }
        Ok(())
    }

    fn install(&self, name: &str) -> Result<()> {
        let staged = self.files.get(name).context("missing staged output")?;
        anyhow::ensure!(staged.get().is_some(), "already installed");
        let target = self.dest.join(name);
        std::fs::rename(self.pending.join(name), &target)
            .with_context(|| format!("publish {}", target.display()))?;
        staged.set(None);
        Ok(())
    }
}

impl Drop for StagedDir {
    fn drop(&mut self) {
        if self.pending.symlink_metadata().is_ok_and(|m| m.is_dir()) {
            for (name, staged) in &self.files {
                if staged.get().is_some() {
                    let _ = std::fs::remove_file(self.pending.join(name));
                }
            }
            let _ = std::fs::remove_dir(&self.pending);
        }
    }
}

/// Summary rates. Unavailable panel rates serialize as null; a learner
/// row's are None when it called no isolate, so an empty call set is written
/// as null rather than 0% error.
#[derive(Serialize, Deserialize, Clone, Copy, Default)]
pub struct Lite {
    pub balanced_accuracy: Option<f64>,
    pub sensitivity: Option<f64>,
    pub specificity: Option<f64>,
    pub vme: Option<f64>,
    pub me: Option<f64>,
    pub auroc: Option<f64>,
    /// A learner row's samples in null-fit folds. Before revision 14 the
    /// rates above cover the rest; see `null_fits_scored`. Absent on panel
    /// metrics and on rows written before no-calls.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub no_call: Option<NoCall>,
    /// True on a revision-14 learner row with a null-fit fold: its `no_call`
    /// samples are scored at their fold's training prevalence and counted in
    /// the rates above. Absent (false) on every other row.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub null_fits_scored: bool,
}

fn panel_lite(m: &Value) -> Lite {
    let rate = |key: &str| m.get(key)?.as_f64().filter(|x| (0.0..=1.0).contains(x));
    Lite {
        balanced_accuracy: rate("balanced_accuracy"),
        sensitivity: rate("sensitivity"),
        specificity: rate("specificity"),
        vme: rate("vme"),
        me: rate("me"),
        auroc: rate("auroc"),
        ..Lite::default()
    }
}

struct CatalogCounts {
    samples: usize,
    k: Option<usize>,
    resistant: usize,
    labels_from_mic: Option<usize>,
    labels_from_mic_excluded: Option<usize>,
    min_class: Option<usize>,
    features: Option<usize>,
    lineages: Option<usize>,
}

// JavaScript's Number.MAX_SAFE_INTEGER, before conversion to the host width.
const MAX_SAFE_COUNT: u64 = (1 << 53) - 1;

fn safe_count(v: &Value) -> Option<u64> {
    v.as_u64().filter(|&n| n <= MAX_SAFE_COUNT)
}

fn display_count(v: &Value) -> Option<usize> {
    usize::try_from(safe_count(v)?).ok()
}

fn catalog_counts(c: &Value) -> Result<CatalogCounts> {
    anyhow::ensure!(c.is_object(), "counts");
    let count = |key: &str| {
        c.get(key)
            .map(|v| display_count(v).with_context(|| format!("counts.{key}")))
            .transpose()
    };
    let samples = count("samples")?.context("counts.samples")?;
    let resistant = count("resistant")?.context("counts.resistant")?;
    anyhow::ensure!(resistant <= samples, "counts.resistant");
    anyhow::ensure!(
        count("susceptible")?.is_none_or(|n| n == samples - resistant),
        "counts.susceptible"
    );
    let labels_from_mic = count("labels_from_mic")?;
    anyhow::ensure!(
        labels_from_mic.is_none_or(|n| n <= samples),
        "counts.labels_from_mic"
    );
    // These counts travel only in the copied detail report.
    for key in ["patterns", "kmers", "min_support"] {
        if let Some(v) = c.get(key) {
            anyhow::ensure!(safe_count(v).is_some(), "counts.{key}");
        }
    }
    Ok(CatalogCounts {
        samples,
        resistant,
        labels_from_mic,
        k: count("k")?,
        labels_from_mic_excluded: count("labels_from_mic_excluded")?,
        min_class: count("min_class")?,
        features: count("features")?,
        lineages: count("lineages")?,
    })
}

// Check before optional deserialization can discard an overflowing row.
fn check_learner_counts(splits: &Value) -> Result<()> {
    for split in splits.as_array().into_iter().flatten() {
        for row in split["learners"].as_array().into_iter().flatten() {
            for key in ["resistant", "susceptible"] {
                if let Some(v) = row["no_call"].get(key) {
                    anyhow::ensure!(display_count(v).is_some(), "splits.learners.no_call.{key}");
                }
            }
            for group in ["metrics", "called_metrics"] {
                for key in ["n", "tp", "tn", "fp", "fn"] {
                    if let Some(v) = row[group].get(key) {
                        anyhow::ensure!(
                            if group == "metrics" {
                                display_count(v).is_some()
                            } else {
                                safe_count(v).is_some()
                            },
                            "splits.learners.{group}.{key}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

struct PanelDisplay {
    metrics: Lite,
    counts: Option<Confusion>,
    no_call: Option<NoCall>,
}

fn panel_display(p: &Value, totals: &CatalogCounts) -> Result<PanelDisplay> {
    anyhow::ensure!(p.is_object(), "panels");
    anyhow::ensure!(
        p.get("metrics").is_none_or(Value::is_object),
        "panels.metrics"
    );
    for annotation in p["detected"].as_array().into_iter().flatten() {
        anyhow::ensure!(
            safe_count(&annotation[1]).is_some() && safe_count(&annotation[2]).is_some(),
            "panels.detected"
        );
    }
    let m = &p["metrics"];
    let no_call = match p.get("no_call") {
        None | Some(Value::Null) => None,
        Some(v) if !v.is_object() => anyhow::bail!("panels.no_call"),
        Some(v) => Some(NoCall::deserialize(v).map_err(|_| anyhow::anyhow!("panels.no_call"))?),
    };
    let (r, s) = no_call.map_or((0, 0), |x| (x.resistant, x.susceptible));
    anyhow::ensure!(
        r <= totals.resistant && s <= totals.samples - totals.resistant,
        "panels.no_call"
    );
    let counts = if ["n", "tp", "tn", "fp", "fn"]
        .iter()
        .any(|k| m.get(*k).is_some())
    {
        let c = Confusion::deserialize(m).map_err(|_| anyhow::anyhow!("panels.metrics.counts"))?;
        // Panel metrics cover exactly the samples left after deferrals.
        let called = [c.tp, c.tn, c.fp, c.fn_]
            .into_iter()
            .try_fold(0usize, usize::checked_add)
            .context("panels.metrics.counts")?;
        anyhow::ensure!(
            called == c.n
                && c.tp.checked_add(c.fn_) == Some(totals.resistant - r)
                && c.tn.checked_add(c.fp) == Some(totals.samples - totals.resistant - s),
            "panels.metrics.counts"
        );
        Some(c)
    } else {
        None
    };
    Ok(PanelDisplay {
        metrics: panel_lite(m),
        counts,
        no_call,
    })
}

fn lite(m: &Value) -> Lite {
    let f = |k: &str| Some(m.get(k).and_then(Value::as_f64).unwrap_or(0.0));
    Lite {
        balanced_accuracy: f("balanced_accuracy"),
        sensitivity: f("sensitivity"),
        specificity: f("specificity"),
        vme: f("vme"),
        me: f("me"),
        auroc: m.get("auroc").and_then(Value::as_f64),
        no_call: None,
        null_fits_scored: false,
    }
}

/// A learner row's rates and no-calls. Null metrics mean a row written
/// before revision 14 called no isolate, so its rates stay None. A row that
/// carries `called_metrics` (revision 14) scored its null-fit samples.
fn learner_lite(l: &Value) -> Lite {
    let no_call = NoCall::deserialize(&l["no_call"]).ok();
    let null_fits_scored = l.get("called_metrics").is_some();
    match &l["metrics"] {
        Value::Null => Lite {
            no_call,
            null_fits_scored,
            ..Lite::default()
        },
        m => Lite {
            no_call,
            null_fits_scored,
            ..lite(m)
        },
    }
}

/// Whether a learner row's rates cover every isolate. A revision-14 row
/// always does: a null-fit fold is scored at its training prevalence. A row
/// of revisions 7 to 13 does only when it left no isolate uncalled. Rows
/// written before no-calls scored every isolate, so they pass.
fn scored_on_every_isolate(m: &Lite) -> bool {
    m.balanced_accuracy.is_some()
        && (m.null_fits_scored || m.no_call.is_none_or(|x| x.resistant + x.susceptible == 0))
}

/// Every learner's rates on both splits of one report's `splits`, in
/// pipeline order.
pub(crate) fn learner_rows(splits: &Value) -> Vec<LearnerRow> {
    let scheme = |name: &str| splits.as_array()?.iter().find(|s| s["scheme"] == name);
    let lineage = scheme("lineage");
    let lineage_ran = lineage.is_some_and(|s| s["unavailable_reason"].is_null());
    crate::learn::eval::LEARNERS
        .iter()
        .map(|&l| LearnerRow {
            learner: l.into(),
            random: learner_row(scheme("random"), l).map(learner_lite),
            lineage: learner_row(lineage, l).map(learner_lite),
            lineage_ran,
        })
        .collect()
}

/// The best learner and its random-split balanced accuracy: the highest
/// score among learners whose rates cover every isolate on every split that
/// ran. From revision 14 every learner's do, so all five compete; in an
/// older report a learner that left isolates uncalled is passed over. None
/// when no learner qualifies. A tie goes to the later learner.
pub(crate) fn best_learner(rows: &[LearnerRow]) -> Option<(&LearnerRow, f64)> {
    best_learner_candidates(rows).max_by(|a, b| a.1.total_cmp(&b.1))
}

/// The learners `best_learner` chooses among, each with its random-split
/// balanced accuracy, in pipeline order.
fn best_learner_candidates(rows: &[LearnerRow]) -> impl Iterator<Item = (&LearnerRow, f64)> {
    rows.iter()
        .filter(|l| !l.lineage_ran || l.lineage.as_ref().is_some_and(scored_on_every_isolate))
        .filter_map(|l| {
            let random = l.random.filter(scored_on_every_isolate)?;
            Some((l, random.balanced_accuracy?))
        })
}

/// The served learner as the release picks it from one run's `splits`
/// (`best_learner`), its random-split balanced accuracy, and every learner
/// that ties it there, in pipeline order. Read by the C9 experiment
/// (`learn::inner_pick`); None when no learner qualifies.
pub(crate) fn release_pick(splits: &Value) -> Option<(String, f64, Vec<String>)> {
    let rows = learner_rows(splits);
    let (best, ba) = best_learner(&rows)?;
    let tied = best_learner_candidates(&rows)
        .filter(|(_, b)| b.total_cmp(&ba).is_eq())
        .map(|(l, _)| l.learner.clone())
        .collect();
    Some((best.learner.clone(), ba, tied))
}

/// Where the C9 inner pick sends a tie (`learn::inner_pick`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PickTie {
    /// The later learner in pipeline order, as `best_learner` does.
    Later,
    /// The earlier learner in pipeline order.
    Earlier,
}

impl PickTie {
    pub fn name(self) -> &'static str {
        match self {
            PickTie::Later => "later",
            PickTie::Earlier => "earlier",
        }
    }
}

/// The C9 inner pick over one outer fold: the learner, by index into
/// `scores` (pipeline order), with the highest inner balanced accuracy, and
/// every learner tied with it. Each score is compared rounded to 12
/// decimals, as the result files write it; a learner with no score (its
/// inner fit failed) does not compete. A tie goes where `tie` says. None
/// when no learner has a score.
pub(crate) fn inner_pick(scores: &[Option<f64>], tie: PickTie) -> Option<(usize, Vec<usize>)> {
    let rounded: Vec<Option<f64>> = scores
        .iter()
        .map(|s| s.filter(|v| v.is_finite()).map(round12))
        .collect();
    let best = rounded
        .iter()
        .flatten()
        .copied()
        .max_by(|a, b| a.total_cmp(b))?;
    let tied: Vec<usize> = rounded
        .iter()
        .enumerate()
        .filter(|(_, s)| s.is_some_and(|v| v.total_cmp(&best).is_eq()))
        .map(|(i, _)| i)
        .collect();
    let pick = match tie {
        PickTie::Later => *tied.last()?,
        PickTie::Earlier => *tied.first()?,
    };
    Some((pick, tied))
}

/// `x` rounded to 12 decimals, the precision the C9 files compare at.
pub(crate) fn round12(x: f64) -> f64 {
    (x * 1e12).round() / 1e12
}

#[derive(Serialize, Deserialize, Clone, Copy)]
pub struct Confusion {
    pub n: usize,
    pub tp: usize,
    pub fp: usize,
    pub tn: usize,
    #[serde(rename = "fn")]
    pub fn_: usize,
}

fn learner_row<'a>(split: Option<&'a Value>, learner: &str) -> Option<&'a Value> {
    split?["learners"]
        .as_array()?
        .iter()
        .find(|l| l["learner"] == learner)
}

#[derive(Serialize)]
pub struct LearnerRow {
    pub learner: String,
    pub random: Option<Lite>,
    pub lineage: Option<Lite>,
    /// Whether the lineage split ran. A missing learner row then means the
    /// learner did not cover that split, rather than that the split was absent.
    #[serde(skip)]
    lineage_ran: bool,
}

#[derive(Clone, Serialize)]
pub struct KoverRow {
    pub sensitivity: f64,
    pub specificity: f64,
    pub balanced_accuracy: f64,
    pub n_rules: f64,
    pub n_examples: f64,
}

#[derive(Serialize)]
pub struct CatalogRow {
    pub id: String,
    pub species: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub drug_class: String,
    pub evaluation: Value,
    pub n: usize,
    pub n_resistant: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub labels_from_mic: Option<usize>,
    /// The report's `counts.labels_from_mic_excluded`; absent for reports
    /// that do not record it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub labels_from_mic_excluded: Option<usize>,
    /// The report's `counts.min_class`; 25 for a report that does not record
    /// it, the gate `grm learn` applied before reports recorded one.
    pub min_class: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub features: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lineages: Option<usize>,
    pub best_learner: Option<String>,
    pub best_random: Option<f64>,
    pub best_lineage: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lineage_unavailable_reason: Option<String>,
    pub learners: Vec<LearnerRow>,
    pub catalog: Option<Lite>,
    pub mic_essential_agreement: Option<f64>,
    pub scm_rules: Vec<String>,
    pub panels: Vec<(String, Lite)>,
    pub kover: Option<KoverRow>,
}

#[derive(Serialize)]
pub struct SpeciesRow {
    pub species: String,
    pub slug: String,
    pub datasets_curated: usize,
    pub datasets_reported: usize,
    pub genomes_labeled: usize,
    pub genomes_analyzed: usize,
    pub lineages: Option<usize>,
    pub lineage_threshold: Option<f32>,
}

#[derive(Serialize)]
pub struct PanelSummaryRow {
    pub panel: String,
    pub name: String,
    pub dataset: String,
    pub species: String,
    pub antibiotic: String,
    pub metrics: Lite,
    pub best_model: Lite,
    pub best_learner: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub counts: Option<Confusion>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub best_model_counts: Option<Confusion>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub no_call: Option<NoCall>,
}

#[derive(Serialize)]
pub struct UnsupportedPanelRow {
    pub panel: String,
    pub name: String,
    pub dataset: String,
    pub species: String,
    pub antibiotic: String,
    pub reason: String,
}

#[derive(Serialize)]
pub struct Manifest {
    pub schema: u32,
    pub generated_at: String,
    pub evaluation_revision: u32,
    /// `RULE_TEXT_VERSION`: which wording the datasets' `scm_rules` use.
    pub rule_text_version: u32,
    /// The `counts.k` every published dataset report records, or None when
    /// two reports differ, one predates the field, or none is published.
    pub k: Option<usize>,
    pub amr_records: usize,
    /// The version of the AMRFinderPlus reference gene database the catalog
    /// was fetched from (its `version.txt`), for example 2026-08-07.1. It is
    /// not a version of the AMRFinderPlus program, which GRM does not run:
    /// `catalog.rs` reads the database's sequences itself.
    pub amrfinder_version: String,
    pub name_vocabulary: Option<String>,
    pub funnel: Funnel,
    pub species: Vec<SpeciesRow>,
    pub datasets: Vec<CatalogRow>,
    pub panels: Vec<PanelSummaryRow>,
    pub unsupported_panels: Vec<UnsupportedPanelRow>,
}

/// A count with a comma between thousands, as the web app's `int` writes it.
fn grouped(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// The words a rule term's feature goes by: its catalog families, else the
/// annotated gene or product its k-mers lie in, else its number. GRM reads
/// the reference genome's protein-coding genes only (`bvbrc::fetch_features`
/// asks for CDS features), so "gene" here never means an rRNA, tRNA or other
/// RNA gene. When the k-mers lie in no annotated protein-coding gene of the
/// reference contig, the locus names the nearest one (`Locus::nearest`), and
/// the words say so with the distance, so the term does not read like one
/// inside that gene, or like one that lies in no gene of any kind. The web
/// app builds the same words in `termLabel`.
fn term_label(card: Option<&Value>, id: u64) -> String {
    card.and_then(|f| {
        let families: Vec<&str> = f["catalog_families"]
            .as_array()
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        crate::annotate::family_label(&families).or_else(|| {
            let locus = &f["locus"];
            let name = locus["gene"]
                .as_str()
                .or_else(|| locus["product"].as_str())?;
            Some(match locus["nearest"][1].as_i64() {
                Some(d) if locus["codons"].is_null() => format!(
                    "k-mers {} bp from the nearest annotated protein-coding gene, {name}",
                    grouped(d.unsigned_abs())
                ),
                _ => name.to_string(),
            })
        })
    })
    .unwrap_or_else(|| format!("feature {id}"))
}

/// What a rule term's ties add to its words, or None when nothing ties it.
/// `n_equivalent` counts the other rules with the same covered and lost
/// counts at the term's greedy step (`learn::scm::Step`), so the term is one
/// of that many and one more. A later term's step counts only the isolates
/// the earlier terms left undecided. The web app builds the same words in
/// `tieWords`.
fn tie_words(n_equivalent: u64, position: usize) -> Option<String> {
    (n_equivalent > 0).then(|| {
        format!(
            "one of {} features that separate {} equally well",
            grouped(n_equivalent + 1),
            if position == 0 {
                "these isolates"
            } else {
                "the isolates the earlier rules left undecided"
            }
        )
    })
}

/// "a", "a and b", "a, b and c", with `last` before the final item ("and",
/// or "or" after a negative).
fn list_words<S: AsRef<str>>(items: &[S], last: &str) -> String {
    match items {
        [] => String::new(),
        [one] => one.as_ref().to_string(),
        [most @ .., end] => format!(
            "{} {last} {}",
            most.iter()
                .map(AsRef::as_ref)
                .collect::<Vec<_>>()
                .join(", "),
            end.as_ref()
        ),
    }
}

/// What GRM's known-gene rule for this drug does with a term's catalog
/// families, read from the report's own gene-group rows, or None when they
/// say nothing. A row exists for a gene group that GRM's catalog reader
/// called in at least one genome of the dataset, and holds whether the rule
/// uses that group (`analysis::GroupRow::counts_for_rule`).
///
/// GRM's rule is the subject of the clause, and the group is its object:
/// "GRM's known-gene rule for this drug does not use armA". The rule reads
/// the catalog's class and subclass for the group, so the clause describes
/// GRM's rule; it is no statement about what the gene does.
///
/// A named family with no row is left out: the report does not hold its
/// class, so nothing is said of it. The groups are named, since one family
/// can have a group the rule uses and one it does not. When a family has a
/// group with a subfamily and one without, the second carries the family's
/// bare name, and is written "the group named X alone" so that one name does
/// not stand on both sides of the clause. The names are sorted, so the words
/// do not depend on the order of the report's rows. A report without a
/// catalog block says nothing: it has one neither when the drug has no rule
/// nor when its genomes have no gene calls, and the report does not tell the
/// two apart. The web app builds the same words in `familyRuleWords`.
fn family_rule_words(families: &[&str], catalog: &Value) -> Option<String> {
    let (mut uses, mut not): (Vec<&str>, Vec<&str>) = (Vec::new(), Vec::new());
    for g in catalog["groups"].as_array()? {
        let (Some(group), Some(for_rule)) = (g["group"].as_str(), g["counts_for_rule"].as_bool())
        else {
            continue;
        };
        if families.contains(&crate::catalog::family_of_group(group)) {
            if for_rule { &mut uses } else { &mut not }.push(group);
        }
    }
    uses.sort_unstable();
    not.sort_unstable();
    // The families that have a group with a subfamily among these rows.
    let with_subfamily: Vec<&str> = uses
        .iter()
        .chain(&not)
        .map(|group| (*group, crate::catalog::family_of_group(group)))
        .filter(|(group, family)| group != family)
        .map(|(_, family)| family)
        .collect();
    let named = |groups: &[&str]| -> Vec<String> {
        groups
            .iter()
            .map(|group| {
                if with_subfamily.contains(group) {
                    format!("the group named {group} alone")
                } else {
                    group.to_string()
                }
            })
            .collect()
    };
    let (uses, not) = (named(&uses), named(&not));
    const RULE: &str = "GRM's known-gene rule for this drug";
    match (uses.is_empty(), not.is_empty()) {
        (true, true) => None,
        (false, true) => Some(format!("{RULE} uses {}", list_words(&uses, "and"))),
        (true, false) => Some(format!("{RULE} does not use {}", list_words(&not, "or"))),
        (false, false) => Some(format!(
            "{RULE} uses {} but not {}",
            list_words(&uses, "and"),
            list_words(&not, "or")
        )),
    }
}

/// Each SCM rule term of a report in words, for the index's `scm_rules`. A
/// term names a marker: k-mers whose presence or absence goes with the lab
/// calls in these isolates. The words say where the k-mers sit when that is
/// outside the protein-coding gene they are named after, which gene groups
/// of a named catalog family GRM's known-gene rule for this drug uses, and
/// how many features tie the term. `RULE_TEXT_VERSION` numbers this wording.
fn rule_text(report: &Value) -> Vec<String> {
    let feats: HashMap<u64, &Value> = report["features"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|f| f["feature"].as_u64().map(|id| (id, f)))
                .collect()
        })
        .unwrap_or_default();
    let steps = &report["models"]["scm"]["steps"];
    report["models"]["scm"]["rules"]
        .as_array()
        .map(|rules| {
            rules
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    let id = r["feature"].as_u64().unwrap_or(0);
                    let presence = r["presence"].as_bool().unwrap_or(true);
                    let card = feats.get(&id).copied();
                    let families: Vec<&str> = card
                        .and_then(|f| f["catalog_families"].as_array())
                        .map(|a| a.iter().filter_map(Value::as_str).collect())
                        .unwrap_or_default();
                    let ties = steps[i]["n_equivalent"].as_u64().unwrap_or(0);
                    let mut words = format!(
                        "{} {}",
                        if presence {
                            "presence of"
                        } else {
                            "absence of"
                        },
                        term_label(card, id)
                    );
                    for clause in [
                        family_rule_words(&families, &report["catalog"]),
                        tie_words(ties, i),
                    ]
                    .into_iter()
                    .flatten()
                    {
                        words.push_str("; ");
                        words.push_str(&clause);
                    }
                    words
                })
                .collect()
        })
        .unwrap_or_default()
}

/// What a missing Kover file tells `grm report`'s user, who can pass `--kover`.
pub const REPORT_KOVER_REMEDY: &str = "run grm from the source folder, which holds \
     reference/kover-summary.json, or give `grm report --kover` the file's path";

/// What it tells `grm pipeline`'s, which reads only the default path.
pub const PIPELINE_KOVER_REMEDY: &str = "run `grm pipeline` from the source folder, which holds \
     reference/kover-summary.json; pipeline reads the Kover file only from there";

/// The historical Kover rows `index.json` shows beside each dataset, keyed by
/// species and canonical antibiotic. A file that is missing or doesn't parse
/// is an error: the default path is relative to the working folder, and
/// reading nothing would drop every dataset's `kover` field without a word.
/// `remedy` is what a missing file tells the user to do.
pub fn kover_benchmark(path: &Path, remedy: &str) -> Result<HashMap<(String, String), KoverRow>> {
    let shown = match std::path::absolute(path) {
        Ok(abs) if abs != path => format!("{} ({})", path.display(), abs.display()),
        _ => path.display().to_string(),
    };
    let bytes = std::fs::read(path)
        .with_context(|| format!("read the Kover comparison {shown}: {remedy}"))?;
    let rows: Vec<Value> = serde_json::from_slice(&bytes)
        .with_context(|| format!("parse the Kover comparison {shown}"))?;
    let vocab = drugs::Vocabulary::default();
    Ok(rows
        .iter()
        .filter_map(|r| {
            let species = r["species"].as_str()?.to_string();
            let drug = drugs::resolve(r["antibiotic"].as_str()?, &vocab);
            (drug.kind == drugs::NameKind::Drug).then(|| {
                let (se, sp) = (
                    r["sensitivity"].as_f64().unwrap_or(0.0),
                    r["specificity"].as_f64().unwrap_or(0.0),
                );
                (
                    (species, drug.canonical),
                    KoverRow {
                        sensitivity: se,
                        specificity: sp,
                        balanced_accuracy: (se + sp) / 2.0,
                        n_rules: r["n_rules"].as_f64().unwrap_or(0.0),
                        n_examples: r["ds_n_examples"].as_f64().unwrap_or(0.0),
                    },
                )
            })
        })
        .collect())
}

#[derive(Serialize)]
struct GenomeRow<'a> {
    id: &'a str,
    lineage: u32,
    x: f32,
    y: f32,
    nearest: f32,
    country: Option<&'a str>,
    year: Option<&'a str>,
    host: Option<&'a str>,
    mlst: Option<&'a str>,
    length: u64,
    contigs: u32,
    n50: u64,
    groups: Vec<u16>,
    /// One character per drug in `drugs`: R, S, I, or '.' (untested).
    profile: String,
}

#[derive(Serialize)]
struct CrossPair {
    a: String,
    b: String,
    n: usize,
    rr: usize,
    rs: usize,
    sr: usize,
    ss: usize,
    phi: f64,
}

fn species_file(
    layout: &Layout,
    files: &mut StagedDir,
    slug: &str,
    species: &str,
    datasets: &[&DatasetSpec],
    phenotypes: &[&Phenotype],
    genomes: &HashMap<&str, &GenomeRecord>,
) -> Result<Option<(usize, usize, f32)>> {
    let path = layout.species_dir(slug).join("structure.json");
    let structure_bytes = match std::fs::read(&path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e).with_context(|| format!("read {}", path.display())),
    };
    let structure: Structure = serde_json::from_slice(&structure_bytes)?;
    let counted = species::load_counted(layout, slug)?;
    let drugs: Vec<String> = datasets.iter().map(|d| d.antibiotic.clone()).collect();
    let drug_index: HashMap<&str, usize> = drugs
        .iter()
        .enumerate()
        .map(|(i, d)| (d.as_str(), i))
        .collect();
    let mut profiles: HashMap<&str, Vec<u8>> = HashMap::new();
    for p in phenotypes {
        if let (Some(&j), Some(call)) = (drug_index.get(p.antibiotic.as_str()), p.label) {
            let row = profiles
                .entry(p.genome_id.as_str())
                .or_insert_with(|| vec![b'.'; drugs.len()]);
            row[j] = match call {
                Call::R => b'R',
                Call::S => b'S',
                Call::I => b'I',
            };
        }
    }
    let mut dict: BTreeMap<String, u16> = BTreeMap::new();
    for g in &counted.genomes {
        for h in &g.genes {
            let next = dict.len() as u16;
            dict.entry(h.group.clone()).or_insert(next);
        }
    }
    let counted_by: HashMap<&str, &species::Counted> = counted
        .genomes
        .iter()
        .map(|g| (g.genome_id.as_str(), g))
        .collect();
    let rows: Vec<GenomeRow> = structure
        .genomes
        .iter()
        .enumerate()
        .map(|(i, id)| {
            let meta = genomes.get(id.as_str());
            let c = counted_by.get(id.as_str());
            GenomeRow {
                id,
                lineage: structure.lineages.labels[i],
                x: structure.coords[i][0],
                y: structure.coords[i][1],
                nearest: structure.nearest[i],
                country: meta.and_then(|m| m.isolation_country.as_deref()),
                year: meta.and_then(|m| m.collection_year.as_deref()),
                host: meta.and_then(|m| m.host_name.as_deref()),
                mlst: meta.and_then(|m| m.mlst.as_deref()),
                length: c.map_or(0, |c| c.stats.length),
                contigs: c.map_or(0, |c| c.stats.contigs),
                n50: c.map_or(0, |c| c.stats.n50),
                groups: c.map_or(vec![], |c| c.genes.iter().map(|h| dict[&h.group]).collect()),
                profile: String::from_utf8(
                    profiles
                        .get(id.as_str())
                        .cloned()
                        .unwrap_or_else(|| vec![b'.'; drugs.len()]),
                )
                .unwrap(),
            }
        })
        .collect();
    let mut cross = Vec::new();
    for a in 0..drugs.len() {
        for b in a + 1..drugs.len() {
            let (mut rr, mut rs, mut sr, mut ss) = (0, 0, 0, 0);
            for row in &rows {
                let p = row.profile.as_bytes();
                match (p[a], p[b]) {
                    (b'R', b'R') => rr += 1,
                    (b'R', b'S') => rs += 1,
                    (b'S', b'R') => sr += 1,
                    (b'S', b'S') => ss += 1,
                    _ => {}
                }
            }
            let n = rr + rs + sr + ss;
            if n < 30 {
                continue;
            }
            let (rr_f, rs_f, sr_f, ss_f) = (rr as f64, rs as f64, sr as f64, ss as f64);
            let denom = ((rr_f + rs_f) * (sr_f + ss_f) * (rr_f + sr_f) * (rs_f + ss_f)).sqrt();
            let phi = if denom == 0.0 {
                0.0
            } else {
                (rr_f * ss_f - rs_f * sr_f) / denom
            };
            cross.push(CrossPair {
                a: drugs[a].clone(),
                b: drugs[b].clone(),
                n,
                rr,
                rs,
                sr,
                ss,
                phi,
            });
        }
    }
    let mut catalog_groups = vec![String::new(); dict.len()];
    for (g, i) in dict {
        catalog_groups[i as usize] = g;
    }
    let out = serde_json::json!({
        "schema": SCHEMA,
        "species": species,
        "slug": slug,
        "drugs": drugs,
        "drug_classes": datasets.iter().map(|d| d.drug_class.clone()).collect::<Vec<_>>(),
        "catalog_groups": catalog_groups,
        "lineage_threshold": structure.lineages.threshold,
        "n_lineages": structure.lineages.n_clusters,
        "leaf_order": structure.leaf_order,
        "merges": structure.merges,
        "genomes": rows,
        "cross": cross,
    });
    files.stage(format!("{slug}.json"), &serde_json::to_vec(&out)?)?;
    Ok(Some((
        structure.genomes.len(),
        structure.lineages.n_clusters,
        structure.lineages.threshold,
    )))
}

fn top_counts<'a>(items: impl Iterator<Item = &'a str>, k: usize) -> Vec<(String, usize)> {
    let mut c: HashMap<&str, usize> = HashMap::new();
    for i in items {
        *c.entry(i).or_default() += 1;
    }
    let mut v: Vec<(String, usize)> = c.into_iter().map(|(a, b)| (a.to_string(), b)).collect();
    v.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    v.truncate(k);
    v
}

/// A report whose `eval_config.tie_rule` is present and is not production's
/// rule was fitted under the tie rule experiment. Neither the site nor the
/// index reads that field, so the build stops at the report, before
/// publishing it or writing `index.json`, and names its file. Production
/// reports leave the field out.
fn refuse_experiment_report(report: &Value, src: &Path) -> Result<()> {
    let production = serde_json::to_value(crate::learn::tie::TieRule::Float)?;
    match report.get("eval_config").and_then(|c| c.get("tie_rule")) {
        Some(rule) if *rule != production => anyhow::bail!(
            "{}: eval_config.tie_rule is {rule}, not production's {production}; a report of the tie rule experiment (grm learn --exp-tie-rule) is never indexed, so move it out of {}",
            src.display(),
            src.parent().unwrap_or(src).display()
        ),
        _ => Ok(()),
    }
}

/// Builds every dashboard file under `<data>/report/` and returns its path.
pub fn build(layout: &Layout, legacy_kover: &Path) -> Result<std::path::PathBuf> {
    let kover = kover_benchmark(legacy_kover, REPORT_KOVER_REMEDY)?;
    let out_dir = layout.root.join("report");
    std::fs::create_dir_all(&out_dir)?;
    // `prune` removes every file this build did not publish, including one a
    // concurrent build has just published, so builds take turns: each holds
    // an exclusive lock on the report directory until it returns.
    let _lock = report_lock(&out_dir).with_context(|| format!("lock {}", out_dir.display()))?;
    let datasets: Vec<DatasetSpec> = serde_json::from_slice(
        &std::fs::read(layout.curated().join("datasets.json")).context("run `grm curate` first")?,
    )?;
    let funnel: Funnel =
        serde_json::from_slice(&std::fs::read(layout.curated().join("funnel.json"))?)?;
    let phenotypes: Vec<Phenotype> = bvbrc::read_jsonl(&layout.curated().join("phenotypes.jsonl"))?;
    let genome_records: Vec<GenomeRecord> = bvbrc::read_jsonl(&layout.genomes())?;
    let genomes: HashMap<&str, &GenomeRecord> = genome_records
        .iter()
        .map(|g| (g.genome_id.as_str(), g))
        .collect();
    let records: Vec<AmrRecord> = bvbrc::read_jsonl(&layout.amr())?;
    let amrfinder_version = std::fs::read_to_string(layout.catalog_dir().join("version.txt"))
        .unwrap_or_default()
        .trim()
        .to_string();

    let mut species_names: BTreeMap<&str, Vec<&DatasetSpec>> = BTreeMap::new();
    for d in &datasets {
        species_names.entry(&d.species).or_default().push(d);
    }
    let mut by_species_pheno: HashMap<&str, Vec<&Phenotype>> = HashMap::new();
    for p in &phenotypes {
        by_species_pheno.entry(&p.species).or_default().push(p);
    }

    let mut catalog_rows = Vec::new();
    let mut species_rows = Vec::new();
    let mut panel_rows = Vec::new();
    let mut unsupported_rows = Vec::new();
    let mut report_ks: BTreeSet<Option<usize>> = BTreeSet::new();
    let mut root = StagedDir::new(&out_dir)?;
    let mut dataset_files = StagedDir::new(&out_dir.join("datasets"))?;
    let mut species_files = StagedDir::new(&out_dir.join("species"))?;
    for (species, specs) in &species_names {
        let slug = crate::curate::slug(species);
        anyhow::ensure!(
            valid_output_name(&format!("{slug}.json")),
            "invalid species name"
        );
        let phen = by_species_pheno
            .get(species)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let structure = species_file(
            layout,
            &mut species_files,
            &slug,
            species,
            specs,
            phen,
            &genomes,
        )?;
        let mut reported = 0;
        for spec in specs {
            let file = format!("{}.json", spec.id);
            anyhow::ensure!(valid_output_name(&file), "invalid dataset name");
            let src = layout.results_dir(&slug).join(&file);
            let bytes = match std::fs::read(&src) {
                Ok(bytes) => bytes,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e).with_context(|| format!("read {}", src.display())),
            };
            let report: Value = serde_json::from_slice(&bytes)
                .with_context(|| format!("parse {}", src.display()))?;
            refuse_experiment_report(&report, &src)?;
            anyhow::ensure!(report.is_object(), "report");
            let counts = &report["counts"];
            let totals = catalog_counts(counts)?;
            let panels = match report.get("panels") {
                None => &[][..],
                Some(Value::Array(rows)) => rows.as_slice(),
                Some(_) => anyhow::bail!("panels"),
            };
            let displays = panels
                .iter()
                .map(|p| Ok((p, panel_display(p, &totals)?)))
                .collect::<Result<Vec<_>>>()?;
            check_learner_counts(&report["splits"])?;
            let benchmark = kover.get(&(spec.species.clone(), spec.antibiotic.clone()));
            if let Some(row) = benchmark {
                anyhow::ensure!(row.n_rules <= MAX_SAFE_COUNT as f64, "kover.n_rules");
                anyhow::ensure!(row.n_examples <= MAX_SAFE_COUNT as f64, "kover.n_examples");
            }
            dataset_files.stage(file, &bytes)?;
            reported += 1;
            let splits = report["splits"].as_array().cloned().unwrap_or_default();
            let scheme = |name: &str| splits.iter().find(|s| s["scheme"] == name);
            let learners = learner_rows(&report["splits"]);
            let best = best_learner(&learners);
            report_ks.insert(totals.k);
            let panels = displays
                .iter()
                .map(|(p, display)| (p["id"].as_str().unwrap_or("").to_string(), display.metrics))
                .collect();
            if let Some((b, _)) = best {
                let best_model_counts = learner_row(scheme("random"), &b.learner)
                    .and_then(|l| Confusion::deserialize(&l["metrics"]).ok());
                for (p, display) in displays {
                    panel_rows.push(PanelSummaryRow {
                        panel: p["id"].as_str().unwrap_or("").into(),
                        name: p["name"].as_str().unwrap_or("").into(),
                        dataset: spec.id.clone(),
                        species: spec.species.clone(),
                        antibiotic: spec.antibiotic.clone(),
                        metrics: display.metrics,
                        best_model: b.random.unwrap(),
                        best_learner: b.learner.clone(),
                        counts: display.counts,
                        best_model_counts,
                        no_call: display.no_call,
                    });
                }
            }
            for u in report["unsupported_assays"]
                .as_array()
                .into_iter()
                .flatten()
            {
                unsupported_rows.push(UnsupportedPanelRow {
                    panel: u["id"].as_str().unwrap_or("").into(),
                    name: u["name"].as_str().unwrap_or("").into(),
                    dataset: spec.id.clone(),
                    species: spec.species.clone(),
                    antibiotic: spec.antibiotic.clone(),
                    reason: u["reason"].as_str().unwrap_or("").into(),
                });
            }
            catalog_rows.push(CatalogRow {
                id: spec.id.clone(),
                species: spec.species.clone(),
                species_slug: slug.clone(),
                antibiotic: spec.antibiotic.clone(),
                drug_class: spec.drug_class.clone(),
                n: totals.samples,
                n_resistant: totals.resistant,
                labels_from_mic: totals.labels_from_mic,
                labels_from_mic_excluded: totals.labels_from_mic_excluded,
                min_class: totals.min_class.unwrap_or_else(crate::curate::unrecorded_min_class),
                evaluation: report.get("evaluation").cloned().unwrap_or_else(|| {
                    serde_json::json!({
                        "revision": 0,
                        "valid": false,
                        "reasons": ["This report predates the evaluation audit; its metrics are provisional and must be recomputed."]
                    })
                }),
                features: totals.features,
                lineages: totals.lineages,
                best_learner: best.map(|(b, _)| b.learner.clone()),
                best_random: best.map(|(_, ba)| ba),
                best_lineage: best
                    .and_then(|(b, _)| b.lineage)
                    .and_then(|m| m.balanced_accuracy),
                lineage_unavailable_reason: scheme("lineage")
                    .and_then(|s| s["unavailable_reason"].as_str())
                    .map(String::from),
                catalog: report["catalog"].get("metrics").map(lite),
                mic_essential_agreement: report["mic"]
                    .get("essential_agreement")
                    .and_then(Value::as_f64),
                scm_rules: rule_text(&report),
                panels,
                kover: benchmark.cloned(),
                learners,
            });
        }
        let labeled: BTreeSet<&str> = phen
            .iter()
            .filter(|p| p.label.is_some())
            .map(|p| p.genome_id.as_str())
            .collect();
        species_rows.push(SpeciesRow {
            species: species.to_string(),
            slug,
            datasets_curated: specs.len(),
            datasets_reported: reported,
            genomes_labeled: labeled.len(),
            genomes_analyzed: structure.map_or(0, |s| s.0),
            lineages: structure.map(|s| s.1),
            lineage_threshold: structure.map(|s| s.2),
        });
    }
    species_rows.sort_by_key(|a| std::cmp::Reverse(a.genomes_labeled));

    let drug_names: Value = serde_json::from_slice(
        &std::fs::read(layout.curated().join("drug_names.json")).unwrap_or_default(),
    )
    .unwrap_or(Value::Null);
    let manifest = Manifest {
        schema: SCHEMA,
        generated_at: now_iso(),
        evaluation_revision: crate::analysis::EVALUATION_REVISION,
        rule_text_version: RULE_TEXT_VERSION,
        k: match report_ks.len() {
            1 => report_ks.pop_first().flatten(),
            _ => None,
        },
        amr_records: records.len(),
        amrfinder_version,
        name_vocabulary: drug_names["vocabulary"]
            .as_str()
            .map(|_| "SigDrug reviewed drug vocabulary".to_string()),
        funnel,
        species: species_rows,
        datasets: catalog_rows,
        panels: panel_rows,
        unsupported_panels: unsupported_rows,
    };

    // Corpus-level distributions.
    let by_species: Vec<Value> = species_names
        .keys()
        .map(|sp| {
            let phen = by_species_pheno.get(sp).map(Vec::as_slice).unwrap_or(&[]);
            let r = phen.iter().filter(|p| p.label == Some(Call::R)).count();
            let s = phen.iter().filter(|p| p.label == Some(Call::S)).count();
            let g: BTreeSet<&str> = phen.iter().map(|p| p.genome_id.as_str()).collect();
            serde_json::json!({"species": sp, "pairs_resistant": r, "pairs_susceptible": s, "genomes": g.len()})
        })
        .collect();
    let labeled_genomes: BTreeSet<&str> = phenotypes
        .iter()
        .filter(|p| p.label.is_some())
        .map(|p| p.genome_id.as_str())
        .collect();
    let years = top_counts(
        labeled_genomes
            .iter()
            .filter_map(|g| genomes.get(g).and_then(|m| m.collection_year.as_deref())),
        200,
    );
    let countries = top_counts(
        labeled_genomes
            .iter()
            .filter_map(|g| genomes.get(g).and_then(|m| m.isolation_country.as_deref())),
        80,
    );
    let methods = top_counts(
        records
            .iter()
            .filter_map(|r| r.laboratory_typing_method.as_deref()),
        20,
    );
    let standards = top_counts(
        records.iter().filter_map(|r| r.testing_standard.as_deref()),
        20,
    );
    let breakpoints: Vec<Value> = datasets
        .iter()
        .filter_map(|d| {
            let b: Breakpoint = d.breakpoint?;
            Some(serde_json::json!({
                "species": d.species, "antibiotic": d.antibiotic, "r_above_log2": b.r_above,
                "r_above_mg_l": 2f64.powi(b.r_above), "agreement": b.agreement, "n": b.n,
                "labels_from_mic": d.n_labels_from_mic,
            }))
        })
        .collect();
    let corpus = serde_json::json!({
        "schema": SCHEMA,
        "by_species": by_species,
        "years": years,
        "countries": countries,
        "methods": methods,
        "standards": standards,
        "breakpoints": breakpoints,
        "drug_names": drug_names["names"],
    });
    root.stage("corpus.json".into(), &serde_json::to_vec(&corpus)?)?;
    root.stage("index.json".into(), &serde_json::to_vec(&manifest)?)?;
    publish_batch(&dataset_files, &species_files, &root)?;
    Ok(out_dir)
}

/// Preflight the entire batch under the build lock. Each rename is atomic,
/// but a crash or I/O failure during installation can still split a batch.
fn publish_batch(datasets: &StagedDir, species: &StagedDir, root: &StagedDir) -> Result<()> {
    for required in ["index.json", "corpus.json"] {
        anyhow::ensure!(root.files.contains_key(required), "missing {required}");
    }
    for dir in [datasets, species, root] {
        dir.check()?;
    }
    for dir in [datasets, species] {
        prune(dir, false)?;
    }
    for dir in [datasets, species] {
        for name in dir.files.keys() {
            dir.install(name)?;
        }
    }
    root.install("corpus.json")?;
    for dir in [datasets, species] {
        prune(dir, true)?;
    }
    root.install("index.json")
}

/// Scan twice to check stale targets before publishing without retaining a
/// potentially unbounded list of stale names. Ignore pending and non-JSON files.
fn prune(dir: &StagedDir, remove: bool) -> Result<()> {
    for entry in std::fs::read_dir(&dir.dest)? {
        let entry = entry?;
        let name = entry.file_name();
        if name.as_encoded_bytes().ends_with(b".json")
            && !name.to_str().is_some_and(|n| dir.files.contains_key(n))
        {
            // A different spelling may still resolve to a file in the batch
            // on a case-insensitive filesystem. Refuse before any rename.
            if !remove {
                anyhow::ensure!(
                    !dir.pending.join(&name).try_exists()?,
                    "ambiguous output {}",
                    entry.path().display()
                );
            }
            anyhow::ensure!(
                entry.file_type()?.is_file(),
                "cannot prune non-file {}",
                entry.path().display()
            );
            if remove {
                std::fs::remove_file(entry.path())
                    .with_context(|| format!("remove {}", entry.path().display()))?;
            }
        }
    }
    Ok(())
}

pub(crate) fn now_iso() -> String {
    iso_from_secs(
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_secs()) as i64,
    )
}

fn iso_from_secs(secs: i64) -> String {
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // Civil-from-days (Howard Hinnant), UTC.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + (month <= 2) as i64;
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn publishing_replaces_the_file_without_truncating_existing_readers() {
        use std::io::Read;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("index.json");
        publish(&path, br#"{"datasets":[]}"#).unwrap();
        let mut reader = std::fs::File::open(&path).unwrap();
        publish(&path, br#"{"datasets":["new"]}"#).unwrap();

        let mut previous = String::new();
        reader.read_to_string(&mut previous).unwrap();
        assert_eq!(previous, r#"{"datasets":[]}"#);
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            r#"{"datasets":["new"]}"#
        );
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 1);
    }

    #[test]
    fn iso_dates_match_known_days() {
        // 2026-10-23 is day 20749 since the epoch; 2024-02-29 is day 19782.
        assert_eq!(
            iso_from_secs(20_749 * 86_400 + 3_661),
            "2026-10-23T01:01:01Z"
        );
        assert_eq!(iso_from_secs(19_782 * 86_400), "2024-02-29T00:00:00Z");
        assert_eq!(iso_from_secs(0), "1970-01-01T00:00:00Z");
    }

    fn built_index(reports: &[(&str, Value)]) -> Value {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        write_reports(&layout, reports);
        let out = build(&layout, &dir.path().join("kover.json")).unwrap();
        serde_json::from_slice(&std::fs::read(out.join("index.json")).unwrap()).unwrap()
    }

    /// Curated E. coli datasets for `reports`' antibiotics, each with its
    /// report saved, empty record files, and a Kover comparison with no rows
    /// at `<root>/kover.json`.
    fn write_reports(layout: &Layout, reports: &[(&str, Value)]) {
        std::fs::create_dir_all(&layout.root).unwrap();
        std::fs::write(layout.root.join("kover.json"), b"[]").unwrap();
        let species = "Escherichia coli";
        let slug = crate::curate::slug(species);
        let specs: Vec<DatasetSpec> = reports
            .iter()
            .map(|(antibiotic, _)| DatasetSpec {
                id: format!("{slug}__{antibiotic}"),
                species: species.into(),
                species_slug: slug.clone(),
                antibiotic: antibiotic.to_string(),
                drug_class: "carbapenem".into(),
                n_resistant: 3,
                n_susceptible: 4,
                n_intermediate: 0,
                n_with_mic: 0,
                n_labels_from_mic: 0,
                breakpoint: None,
                min_class: 3,
                selection: None,
            })
            .collect();
        std::fs::create_dir_all(layout.curated()).unwrap();
        std::fs::create_dir_all(layout.results_dir(&slug)).unwrap();
        std::fs::create_dir_all(layout.root.join("bvbrc")).unwrap();
        std::fs::write(
            layout.curated().join("datasets.json"),
            serde_json::to_vec(&specs).unwrap(),
        )
        .unwrap();
        std::fs::write(
            layout.curated().join("funnel.json"),
            serde_json::to_vec(&Funnel::default()).unwrap(),
        )
        .unwrap();
        for path in [
            layout.curated().join("phenotypes.jsonl"),
            layout.genomes(),
            layout.amr(),
        ] {
            std::fs::write(path, b"").unwrap();
        }
        for (spec, (_, report)) in specs.iter().zip(reports) {
            std::fs::write(
                layout.results_dir(&slug).join(format!("{}.json", spec.id)),
                serde_json::to_vec(report).unwrap(),
            )
            .unwrap();
        }
    }

    #[test]
    fn index_rows_carry_the_kover_row_for_their_species_and_antibiotic() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = || serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report()), ("imipenem", report())]);
        let kover = dir.path().join("kover.json");
        std::fs::write(
            &kover,
            br#"[{"species":"Escherichia coli","antibiotic":"Meropenem","sensitivity":0.8,
                 "specificity":0.6,"n_rules":2.0,"ds_n_examples":40.0}]"#,
        )
        .unwrap();
        let out = build(&layout, &kover).unwrap();
        let index: Value =
            serde_json::from_slice(&std::fs::read(out.join("index.json")).unwrap()).unwrap();
        let row = |id: &str| {
            index["datasets"]
                .as_array()
                .unwrap()
                .iter()
                .find(|d| d["id"] == id)
                .unwrap()
                .clone()
        };
        let meropenem = row("escherichia_coli__meropenem");
        assert_eq!(meropenem["kover"]["sensitivity"], 0.8);
        assert_eq!(meropenem["kover"]["balanced_accuracy"], 0.7);
        assert_eq!(meropenem["kover"]["n_examples"], 40.0);
        assert!(row("escherichia_coli__imipenem")["kover"].is_null());
    }

    #[test]
    fn a_missing_or_malformed_kover_comparison_refuses_before_writing() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report)]);
        let kover = dir.path().join("kover.json");
        std::fs::remove_file(&kover).unwrap();
        // Run from a folder without reference/, the default path is missing:
        // the build names the path it expected and leaves no report behind.
        let err = format!("{:#}", build(&layout, &kover).unwrap_err());
        assert!(err.contains(kover.to_str().unwrap()), "{err}");
        assert!(err.contains("reference/kover-summary.json"), "{err}");
        assert!(err.contains("--kover"), "{err}");
        assert!(!layout.root.join("report").exists());

        std::fs::write(&kover, b"{not json").unwrap();
        let err = format!("{:#}", build(&layout, &kover).unwrap_err());
        assert!(err.contains("parse the Kover comparison"), "{err}");
        assert!(err.contains(kover.to_str().unwrap()), "{err}");
        assert!(!layout.root.join("report").exists());

        // A relative path is shown as given and resolved against the
        // working folder.
        let relative = Path::new("no-such-folder-grm-test/kover-summary.json");
        let err = format!("{:#}", build(&layout, relative).unwrap_err());
        let abs = std::path::absolute(relative).unwrap();
        assert!(
            err.contains(&format!("{} ({})", relative.display(), abs.display())),
            "{err}"
        );
    }

    #[test]
    fn a_rebuild_removes_files_for_datasets_and_species_it_no_longer_publishes() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = || serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report()), ("imipenem", report())]);
        let kover = dir.path().join("kover.json");
        let out = build(&layout, &kover).unwrap();
        let copy =
            |antibiotic: &str| out.join(format!("datasets/escherichia_coli__{antibiotic}.json"));
        assert!(copy("meropenem").exists() && copy("imipenem").exists());
        // `grm learn` removed imipenem's result, as it does when a cohort
        // falls below its class minimum. An earlier build published a
        // species that is no longer curated, and a concurrent build's write
        // is pending.
        let results = layout.results_dir("escherichia_coli");
        std::fs::remove_file(results.join("escherichia_coli__imipenem.json")).unwrap();
        let old_species = out.join("species/vibrio_cholerae.json");
        crate::layout::ensure_parent(&old_species).unwrap();
        std::fs::write(&old_species, "{}").unwrap();
        let pending = out.join("datasets/escherichia_coli__imipenem.json.4242.tmp");
        std::fs::write(&pending, "{}").unwrap();
        build(&layout, &kover).unwrap();
        assert!(copy("meropenem").exists());
        assert!(!copy("imipenem").exists());
        assert!(!old_species.exists());
        assert!(pending.exists());
        let index: Value =
            serde_json::from_slice(&std::fs::read(out.join("index.json")).unwrap()).unwrap();
        assert_eq!(index["datasets"].as_array().unwrap().len(), 1);
    }

    /// A report of the tie rule experiment stops the build by name, before
    /// it is published or any index is written; production reports, with no
    /// `tie_rule` or with production's, build as before.
    #[test]
    fn an_experiment_report_stops_the_index_and_names_its_file() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let kover = dir.path().join("kover.json");
        let report = |eval_config: Value| serde_json::json!({"counts": {"samples": 7, "resistant": 3}, "eval_config": eval_config});
        let exact = report(serde_json::json!({"seed": 42, "tie_rule": "exact"}));
        write_reports(
            &layout,
            &[
                ("meropenem", report(serde_json::json!({"seed": 42}))),
                ("imipenem", exact.clone()),
            ],
        );
        let err = format!("{:#}", build(&layout, &kover).unwrap_err());
        let file = layout
            .results_dir("escherichia_coli")
            .join("escherichia_coli__imipenem.json");
        assert!(err.starts_with(&format!("{}: ", file.display())), "{err}");
        assert!(err.contains("eval_config.tie_rule is \"exact\""), "{err}");
        let out = layout.root.join("report");
        assert!(!out.join("index.json").exists());
        assert!(
            !out.join("datasets/escherichia_coli__imipenem.json")
                .exists()
        );
        // Any value other than production's stops it, a malformed one too.
        for rule in [serde_json::json!("Exact"), serde_json::json!(null)] {
            let r = report(serde_json::json!({"tie_rule": rule}));
            std::fs::write(&file, serde_json::to_vec(&r).unwrap()).unwrap();
            assert!(build(&layout, &kover).is_err(), "{rule}");
        }
        // Production's rule, written or left out, builds.
        let float = report(serde_json::json!({"seed": 42, "tie_rule": "float"}));
        std::fs::write(&file, serde_json::to_vec(&float).unwrap()).unwrap();
        build(&layout, &kover).unwrap();
        let index: Value =
            serde_json::from_slice(&std::fs::read(out.join("index.json")).unwrap()).unwrap();
        assert_eq!(index["datasets"].as_array().unwrap().len(), 2);
    }

    #[test]
    fn staging_rejects_aliases_and_keeps_unowned_files() {
        let tmp = tempfile::tempdir().unwrap();
        let stale = tmp.path().join(format!(".report-{}-0", std::process::id()));
        std::fs::create_dir(&stale).unwrap();
        let mut stage = StagedDir::new(tmp.path()).unwrap();
        for bad in [
            "../x.json",
            r"..\x.json",
            "C:x.json",
            "x:stream.json",
            "nul.json",
            "CoM1.json",
            "a.json.",
        ] {
            assert!(stage.stage(bad.into(), b"x").is_err());
        }
        let other = stage.pending.join("other.json");
        std::fs::write(&other, b"keep").unwrap();
        assert!(stage.stage("other.json".into(), b"x").is_err());
        stage.stage("a.json".into(), b"one").unwrap();
        assert!(stage.stage("a.json".into(), b"two").is_err());
        stage.stage("done.json".into(), b"one").unwrap();
        stage.install("done.json").unwrap();
        let reused = stage.pending.join("done.json");
        std::fs::write(&reused, b"keep").unwrap();
        let mine = stage.pending.join("a.json");
        drop(stage);
        assert!(stale.is_dir());
        assert!(!mine.exists());
        assert_eq!(std::fs::read(reused).unwrap(), b"keep");
        assert_eq!(std::fs::read(other).unwrap(), b"keep");
    }

    #[test]
    fn publication_leaves_existing_temporary_files_alone() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("a.json");
        let pending = path.with_extension(format!("json.{}.tmp", std::process::id()));
        std::fs::write(&pending, b"keep").unwrap();
        assert!(publish(&path, b"new").is_err());
        assert_eq!(std::fs::read(pending).unwrap(), b"keep");
        assert!(!path.exists());
    }

    #[cfg(unix)]
    #[test]
    fn publication_refuses_linked_targets_and_stale_links() {
        use std::os::unix::fs::symlink;
        let tmp = tempfile::tempdir().unwrap();
        let layout = Layout::new(tmp.path());
        let k = tmp.path().join("kover.json");
        let row = |n| serde_json::json!({"counts":{"samples":7,"resistant":n}});
        write_reports(&layout, &[("a", row(1))]);
        let out = build(&layout, &k).unwrap();
        let first = out.join("datasets/escherichia_coli__a.json");
        let old = std::fs::read(&first).unwrap();
        write_reports(&layout, &[("a", row(2))]);
        let target = tmp.path().join("keep");
        std::fs::write(&target, b"keep").unwrap();
        for link in [out.join("species/stale.json"), out.join("index.json")] {
            if link.exists() {
                std::fs::remove_file(&link).unwrap();
            }
            symlink(&target, &link).unwrap();
            assert!(publish(&link, b"bad").is_err());
            assert!(build(&layout, &k).is_err());
            assert!(link.is_symlink());
            assert_eq!(std::fs::read(&target).unwrap(), b"keep");
            assert_eq!(std::fs::read(&first).unwrap(), old);
            std::fs::remove_file(link).unwrap();
        }
    }

    #[test]
    fn rejected_second_report_preserves_the_whole_publication() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let kover = dir.path().join("kover.json");
        let row = |n| serde_json::json!({"counts":{"samples":7,"resistant":n}});
        write_reports(&layout, &[("a", row(1)), ("b", row(2))]);
        let out = build(&layout, &kover).unwrap();
        let paths = [
            "datasets/escherichia_coli__a.json",
            "datasets/escherichia_coli__b.json",
            "index.json",
            "corpus.json",
            "species/old.json",
            "datasets/old.json",
        ];
        for path in &paths[3..] {
            std::fs::write(out.join(path), b"{}").unwrap();
        }
        let snapshot = || paths.map(|p| std::fs::read(out.join(p)).unwrap());
        let old = snapshot();
        let mut bad = row(4);
        bad["panels"] = serde_json::json!([{"metrics":{"n":2}}]);
        write_reports(&layout, &[("a", row(3)), ("b", bad)]);
        assert!(build(&layout, &kover).is_err());
        assert_eq!(snapshot(), old);
        write_reports(&layout, &[("a", row(3)), ("b", row(4))]);
        build(&layout, &kover).unwrap();
        for (path, n) in paths.iter().zip([3, 4]) {
            assert_eq!(
                std::fs::read(out.join(path)).unwrap(),
                serde_json::to_vec(&row(n)).unwrap()
            );
        }
        for i in [2, 3] {
            assert_ne!(std::fs::read(out.join(paths[i])).unwrap(), old[i]);
        }
        for path in &paths[4..] {
            assert!(!out.join(path).exists());
        }
    }

    #[test]
    fn batch_checks_late_targets_and_staged_files_before_installing() {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path();
        let index = out.join("index.json");
        let first = out.join("datasets/a.json");
        let second = out.join("species/b.json");
        {
            let mut datasets = StagedDir::new(&out.join("datasets")).unwrap();
            let mut species = StagedDir::new(&out.join("species")).unwrap();
            let mut root = StagedDir::new(out).unwrap();
            for path in [&first, &second] {
                std::fs::write(path, b"old").unwrap();
            }
            datasets.stage("a.json".into(), b"new").unwrap();
            species.stage("b.json".into(), b"new").unwrap();
            root.stage("corpus.json".into(), b"new").unwrap();
            assert!(publish_batch(&datasets, &species, &root).is_err());
            assert_eq!(std::fs::read(&first).unwrap(), b"old");
            root.stage("index.json".into(), b"new").unwrap();
            let rejected = || {
                assert!(publish_batch(&datasets, &species, &root).is_err());
                for path in [&first, &second] {
                    assert_eq!(std::fs::read(path).unwrap(), b"old");
                }
                assert!(!out.join("corpus.json").exists());
            };
            std::fs::create_dir(&index).unwrap();
            rejected();
            std::fs::remove_dir(&index).unwrap();
            std::fs::write(&index, b"old").unwrap();
            let staged = root.pending.join("index.json");
            std::fs::write(&staged, b"").unwrap();
            rejected();
            std::fs::remove_file(staged).unwrap();
            rejected();
            assert_eq!(std::fs::read(index).unwrap(), b"old");
        }
        for path in [out.to_owned(), out.join("datasets"), out.join("species")] {
            assert!(std::fs::read_dir(path).unwrap().all(|e| {
                !e.unwrap()
                    .file_name()
                    .to_string_lossy()
                    .starts_with(".report-")
            }));
        }
    }

    #[test]
    fn unreadable_result_preserves_the_published_file_and_manifest() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report)]);
        let kover = dir.path().join("kover.json");
        let out = build(&layout, &kover).unwrap();
        let file = "escherichia_coli__meropenem.json";
        let published = out.join("datasets").join(file);
        let previous = std::fs::read(&published).unwrap();
        let manifest = std::fs::read(out.join("index.json")).unwrap();
        let index: Value = serde_json::from_slice(&manifest).unwrap();
        assert_eq!(index["datasets"][0]["id"], "escherichia_coli__meropenem");

        let source = layout.results_dir("escherichia_coli").join(file);
        std::fs::remove_file(&source).unwrap();
        // A directory fails even when the test runs as root.
        std::fs::create_dir(&source).unwrap();
        let kind = std::fs::read(&source).unwrap_err().kind();
        assert_ne!(kind, std::io::ErrorKind::NotFound);
        let err = build(&layout, &kover).unwrap_err();
        assert_eq!(err.downcast_ref::<std::io::Error>().unwrap().kind(), kind);
        assert!(
            err.to_string().contains(source.to_str().unwrap()),
            "{err:#}"
        );
        assert!(source.is_dir());
        assert_eq!(std::fs::read(&published).unwrap(), previous);
        assert_eq!(std::fs::read(out.join("index.json")).unwrap(), manifest);
    }

    #[test]
    fn unreadable_structure_preserves_the_published_file_and_manifest() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report)]);
        let species = layout.species_dir("escherichia_coli");
        let source = species.join("structure.json");
        std::fs::write(
            &source,
            serde_json::to_vec(&serde_json::json!({
                "genomes": [], "coords": [], "nearest": [], "merges": [],
                "leaf_order": [], "sketch_size": 1000,
                "lineages": {"threshold": 0.01, "labels": [], "n_clusters": 0, "largest_share": 0.0}
            }))
            .unwrap(),
        )
        .unwrap();
        std::fs::write(
            species.join("counted.json"),
            br#"{"k":31,"genomes":[],"missing_fasta":[],"failed":[]}"#,
        )
        .unwrap();
        let kover = dir.path().join("kover.json");
        let out = build(&layout, &kover).unwrap();
        let published = out.join("species/escherichia_coli.json");
        let previous = std::fs::read(&published).unwrap();
        let manifest = std::fs::read(out.join("index.json")).unwrap();

        std::fs::remove_file(&source).unwrap();
        std::fs::create_dir(&source).unwrap();
        let kind = std::fs::read(&source).unwrap_err().kind();
        assert_ne!(kind, std::io::ErrorKind::NotFound);
        let err = build(&layout, &kover).unwrap_err();
        assert_eq!(err.downcast_ref::<std::io::Error>().unwrap().kind(), kind);
        assert!(
            err.to_string().contains(source.to_str().unwrap()),
            "{err:#}"
        );
        assert!(source.is_dir());
        assert_eq!(std::fs::read(&published).unwrap(), previous);
        assert_eq!(std::fs::read(out.join("index.json")).unwrap(), manifest);
    }

    #[test]
    fn a_build_waits_until_the_running_build_finishes() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report)]);
        let out = layout.root.join("report");
        std::fs::create_dir_all(&out).unwrap();
        // The lock a running build holds on the report directory.
        let running = report_lock(&out).unwrap();
        let (done, finished) = std::sync::mpsc::channel();
        let kover = dir.path().join("kover.json");
        let waiting = std::thread::spawn({
            let layout = layout.clone();
            move || done.send(build(&layout, &kover).map(|_| ())).unwrap()
        });
        let wait = std::time::Duration::from_millis(500);
        assert!(
            finished.recv_timeout(wait).is_err(),
            "built during another build"
        );
        assert!(!out.join("index.json").exists());
        drop(running);
        finished.recv().unwrap().unwrap();
        waiting.join().unwrap();
        assert!(out.join("index.json").exists());
    }

    #[test]
    fn manifest_rows_carry_report_panel_counts_and_lineage_reason() {
        use crate::analysis::PanelResult;
        use crate::learn::binary_metrics;
        use crate::learn::eval::{LearnerResult, SplitResult};

        let truth = [true, true, true, false, false, false, false];
        let learner = |name: &str, scores: &[f64]| LearnerResult {
            learner: name.into(),
            metrics: Some(binary_metrics(&truth, scores, 0.5, false)),
            called_metrics: None,
            fold_balanced_accuracy: vec![],
            roc: vec![],
            scores: scores.to_vec(),
            conformal: vec![],
            fold_complexity: vec![],
            seconds: 0.0,
            no_call: None,
            lasso_fits: None,
        };
        let reason = "fewer than twice as many lineages as requested folds";
        let random = SplitResult {
            scheme: "random".into(),
            folds: 5,
            n_groups: 4,
            test_fold: vec![],
            learners: vec![
                learner("scm", &[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
                learner("rf", &[0.9, 0.8, 0.7, 0.6, 0.1, 0.2, 0.3]),
            ],
            unavailable_reason: None,
        };
        let lineage = SplitResult {
            scheme: "lineage".into(),
            folds: 5,
            n_groups: 4,
            test_fold: vec![],
            learners: vec![],
            unavailable_reason: Some(reason.into()),
        };
        let panel = PanelResult {
            id: "carbapenemase".into(),
            name: "Carbapenemase PCR".into(),
            mirrors: String::new(),
            targets: vec![],
            metrics: binary_metrics(&truth, &[1.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0], 0.5, false),
            detected: vec![],
            no_call: None,
        };
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [random, lineage],
            "panels": [panel],
        });

        let index = built_index(&[("meropenem", report)]);
        let (row, panel) = (&index["datasets"][0], &index["panels"][0]);
        assert_eq!(row["best_learner"], "rf");
        assert_eq!(row["best_lineage"], Value::Null);
        assert_eq!(row["lineage_unavailable_reason"], reason);
        assert_eq!(
            panel["counts"],
            serde_json::json!({"n": 7, "tp": 2, "fp": 1, "tn": 3, "fn": 1})
        );
        assert_eq!(
            panel["best_model_counts"],
            serde_json::json!({"n": 7, "tp": 3, "fp": 1, "tn": 3, "fn": 0})
        );
        let count = |k: &str| panel["counts"][k].as_u64().unwrap();
        assert_eq!(count("n"), row["n"].as_u64().unwrap());
        assert_eq!(
            count("tp") + count("fn"),
            row["n_resistant"].as_u64().unwrap()
        );
        assert_eq!(
            panel["metrics"]["sensitivity"].as_f64().unwrap(),
            count("tp") as f64 / (count("tp") + count("fn")) as f64
        );
    }

    #[test]
    fn panel_rates_preserve_zero_and_boundaries() {
        let m = panel_lite(&serde_json::json!({
            "sensitivity": 1, "specificity": 0.25, "vme": null, "me": 0, "auroc": 1.01
        }));
        assert_eq!(m.sensitivity, Some(1.0));
        assert_eq!(m.specificity, Some(0.25));
        assert_eq!(m.me, Some(0.0));
        assert_eq!(m.vme, None);
        assert_eq!(m.balanced_accuracy, None);
        assert_eq!(m.auroc, None);
        for bad in serde_json::json!([null, false, "0", -0.01, 1.01, f64::INFINITY, f64::NAN])
            .as_array()
            .unwrap()
        {
            assert_eq!(panel_lite(&serde_json::json!({"me": bad})).me, None);
        }
    }

    #[test]
    fn catalog_counts_distinguish_omissions_and_invalid_values() {
        let mut c = serde_json::json!({"samples": 0, "resistant": 0, "features": 0});
        let t = catalog_counts(&c).unwrap();
        assert_eq!(t.features, Some(0));
        let mut edge = c.clone();
        let limit = (1u64 << 53) - 1;
        for key in ["kmers", "patterns", "min_support"] {
            let mut detail = c.clone();
            for n in [4_294_967_296u64, limit] {
                detail[key] = n.into();
                assert_eq!(safe_count(&detail[key]), Some(n));
                catalog_counts(&detail).unwrap();
            }
            detail[key] = (limit + 1).into();
            assert_eq!(
                catalog_counts(&detail).err().unwrap().to_string(),
                format!("counts.{key}")
            );
        }
        edge["features"] = limit.into();
        if let Ok(expected) = usize::try_from(limit) {
            assert_eq!(catalog_counts(&edge).unwrap().features, Some(expected));
        } else {
            assert_eq!(
                catalog_counts(&edge).err().unwrap().to_string(),
                "counts.features"
            );
        }
        for n in [limit + 1, limit + 2, u64::MAX] {
            edge["features"] = n.into();
            assert_eq!(
                catalog_counts(&edge).err().unwrap().to_string(),
                "counts.features"
            );
        }
        assert_eq!(t.lineages, None);
        for key in [
            "features",
            "labels_from_mic",
            "labels_from_mic_excluded",
            "lineages",
            "min_class",
            "k",
            "samples",
            "resistant",
        ] {
            let mut bad = c.clone();
            bad[key] = "private".into();
            assert_eq!(
                catalog_counts(&bad).err().unwrap().to_string(),
                format!("counts.{key}")
            );
        }
        c["resistant"] = 1.into();
        assert!(catalog_counts(&c).is_err());
        c["resistant"] = (-1).into();
        assert!(catalog_counts(&c).is_err());
    }

    #[test]
    fn catalog_checks_recorded_susceptible() {
        use serde_json::json;
        for s in [json!(99), json!(1), json!("hidden"), Value::Null] {
            let counts = json!({"samples":7,"resistant":5,"susceptible":s});
            assert_eq!(
                catalog_counts(&counts).err().unwrap().to_string(),
                "counts.susceptible"
            );
        }
        assert!(
            catalog_counts(
                &json!({"samples":7,"resistant":5,"susceptible":2,"labels_from_mic_excluded":9})
            )
            .is_ok()
        );
    }

    #[test]
    fn complete_panel_cells_account_for_each_class() {
        use serde_json::json;
        let totals = catalog_counts(&json!({"samples":7,"resistant":5})).unwrap();
        let mut p = json!({"no_call":{"resistant":2,"susceptible":0}});
        for (n, tp, tn) in [(7, 2, 1), (5, 1, 1), (4, 1, 1), (4, 2, 0), (5, 1, 2)] {
            p["metrics"] = json!({"n":n,"tp":tp,"fn":1,"tn":tn,"fp":1});
            assert_eq!(
                panel_display(&p, &totals).err().unwrap().to_string(),
                "panels.metrics.counts"
            );
        }
        p["metrics"] = json!({"n":0,"tp":0,"fn":0,"tn":0,"fp":0});
        p["no_call"] = json!({"resistant":5,"susceptible":2});
        assert_eq!(panel_display(&p, &totals).unwrap().counts.unwrap().n, 0);
        p.as_object_mut().unwrap().remove("no_call");
        assert!(panel_display(&p, &totals).is_err());
        p["metrics"] = json!({"n":7,"tp":4,"fn":1,"tn":1,"fp":1});
        assert!(panel_display(&p, &totals).is_ok());
    }

    #[test]
    fn malformed_display_containers_report_only_fields() {
        use serde_json::json;
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let kover = dir.path().join("kover.json");
        let counts = json!({"samples":7,"resistant":5});
        for (report, field) in [
            (json!([]), "report"),
            (json!({"counts":[]}), "counts"),
            (json!({"counts":counts,"panels":{"hidden":1}}), "panels"),
            (json!({"counts":counts,"panels":null}), "panels"),
            (json!({"counts":counts,"panels":[null]}), "panels"),
            (
                json!({"counts":counts,"panels":[{"id":"hidden","metrics":[1,2]}]}),
                "panels.metrics",
            ),
            (
                json!({"counts":counts,"panels":[{"metrics":null}]}),
                "panels.metrics",
            ),
            (
                json!({"counts":counts,"panels":[{"no_call":[1,2]}]}),
                "panels.no_call",
            ),
            (
                json!({"counts":counts,"panels":[{"no_call":{"resistant":1}}]}),
                "panels.no_call",
            ),
            (
                json!({"counts":counts,"panels":[{"metrics":{"n":"hidden"}}]}),
                "panels.metrics.counts",
            ),
        ] {
            write_reports(&layout, &[("fixture", report)]);
            assert_eq!(format!("{:#}", build(&layout, &kover).unwrap_err()), field);
        }
    }

    #[test]
    fn panel_counts_allow_deferrals_and_reject_invalid_groups() {
        let totals = catalog_counts(&serde_json::json!({"samples": 3, "resistant": 2})).unwrap();
        let mut p = serde_json::json!({"metrics": {}, "no_call": null});
        assert!(panel_display(&p, &totals).unwrap().counts.is_none());
        p["no_call"] = serde_json::json!({"resistant": 1, "susceptible": 0});
        p["metrics"] = serde_json::json!({"n": 2, "tp": 1, "tn": 1, "fp": 0, "fn": 0});
        assert_eq!(panel_display(&p, &totals).unwrap().counts.unwrap().n, 2);
        for bad in [
            serde_json::json!({"n": 3, "tp": 1, "tn": 1, "fp": 0, "fn": 0}),
            serde_json::json!({"n": 1}),
            serde_json::json!({"n": 1, "tp": 1, "tn": 1, "fp": 0, "fn": 0}),
            serde_json::json!({"n": 2, "tp": usize::MAX, "tn": 1, "fp": 0, "fn": 0}),
        ] {
            p["metrics"] = bad;
            assert!(panel_display(&p, &totals).is_err());
        }
        p["metrics"] = serde_json::json!({});
        p["no_call"] = serde_json::json!({"resistant": "private"});
        assert_eq!(
            panel_display(&p, &totals).err().unwrap().to_string(),
            "panels.no_call"
        );
    }

    #[test]
    fn both_panel_views_keep_unavailable_rates_and_legacy_omissions() {
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [{"scheme": "random", "learners": [{"learner": "rf", "metrics": {"balanced_accuracy": 0.75}}]}],
            "panels": [{"id": "test", "metrics": {"vme": null, "me": 0, "sensitivity": "bad", "specificity": -1}}]
        });
        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        let m = &row["panels"][0][1];
        assert_eq!(m, &index["panels"][0]["metrics"]);
        assert_eq!(
            m,
            &serde_json::json!({"vme": null, "me": 0.0, "balanced_accuracy": null,
            "sensitivity": null, "specificity": null, "auroc": null})
        );
        for key in ["features", "lineages", "labels_from_mic"] {
            assert!(row.get(key).is_none());
        }
    }

    #[test]
    fn invalid_counts_preserve_previous_publication() {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        let kover = dir.path().join("kover.json");
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        write_reports(&layout, &[("meropenem", report)]);
        let out = build(&layout, &kover).unwrap();
        let file = "escherichia_coli__meropenem.json";
        let published = out.join("datasets").join(file);
        let previous = std::fs::read(&published).unwrap();
        let manifest = std::fs::read(out.join("index.json")).unwrap();
        let source = layout.results_dir("escherichia_coli").join(file);
        std::fs::write(source, br#"{"counts":{"samples":1,"resistant":2}}"#).unwrap();
        assert_eq!(
            build(&layout, &kover).unwrap_err().to_string(),
            "counts.resistant"
        );
        assert_eq!(std::fs::read(published).unwrap(), previous);
        assert_eq!(std::fs::read(out.join("index.json")).unwrap(), manifest);
    }

    #[test]
    fn manifest_rows_omit_counts_and_reasons_their_reports_lack() {
        let rates = serde_json::json!({
            "balanced_accuracy": 0.75, "sensitivity": 0.5, "specificity": 1.0,
            "vme": 0.5, "me": 0.0, "auroc": null
        });
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [{"learner": "rf", "metrics": rates}]},
                {"scheme": "lineage", "learners": [{"learner": "rf", "metrics": rates}]},
            ],
            "panels": [{"id": "carbapenemase", "name": "Carbapenemase PCR", "metrics": rates}],
        });

        let index = built_index(&[("meropenem", report)]);
        let (row, panel) = (&index["datasets"][0], &index["panels"][0]);
        assert_eq!(row["best_lineage"], 0.75);
        assert_eq!(panel["metrics"]["sensitivity"], 0.5);
        for (object, key) in [
            (row, "lineage_unavailable_reason"),
            (row, "labels_from_mic_excluded"),
            (panel, "counts"),
            (panel, "best_model_counts"),
            (panel, "no_call"),
        ] {
            assert!(object.get(key).is_none(), "{key}");
        }
        assert_eq!(index["unsupported_panels"], serde_json::json!([]));
    }

    #[test]
    fn manifest_rows_carry_the_class_minimum_and_excluded_mic_labels() {
        let report = serde_json::json!({
            "counts": {
                "samples": 7, "resistant": 3, "labels_from_mic": 0,
                "labels_from_mic_excluded": 4, "min_class": 3
            },
        });
        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        assert_eq!(row["labels_from_mic"], 0);
        assert_eq!(row["labels_from_mic_excluded"], 4);
        assert_eq!(row["min_class"], 3);
    }

    #[test]
    fn manifest_rows_read_a_report_without_min_class_as_the_old_learn_gate_of_25() {
        let report = serde_json::json!({"counts": {"samples": 7, "resistant": 3}});
        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        assert_eq!(row["min_class"], 25);
        assert!(row.get("labels_from_mic_excluded").is_none());
    }

    #[test]
    fn manifest_rows_carry_probe_no_calls_and_unsupported_assays() {
        let rates = serde_json::json!({
            "n": 5, "tp": 2, "fp": 1, "tn": 1, "fn": 1,
            "balanced_accuracy": 0.58, "sensitivity": 0.67, "specificity": 0.5,
            "vme": 0.33, "me": 0.5, "auroc": null
        });
        let reason = "synonymous base changes read as mutations";
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 5},
            "splits": [{"scheme": "random", "learners": [{"learner": "rf", "metrics": rates}]}],
            "panels": [{
                "id": "gc_gyra", "name": "gyrA codons 91-95 probes", "metrics": rates,
                "no_call": {"resistant": 2, "susceptible": 0}
            }],
            "unsupported_assays": [{
                "id": "ecoli_qrdr", "name": "gyrA and parC QRDR probes",
                "mirrors": "QRDR", "reason": reason
            }],
        });

        let index = built_index(&[("ciprofloxacin", report)]);
        assert_eq!(
            index["panels"][0]["no_call"],
            serde_json::json!({"resistant": 2, "susceptible": 0})
        );
        let unsupported = &index["unsupported_panels"][0];
        assert_eq!(unsupported["panel"], "ecoli_qrdr");
        assert_eq!(unsupported["name"], "gyrA and parC QRDR probes");
        assert_eq!(unsupported["antibiotic"], "ciprofloxacin");
        assert_eq!(unsupported["reason"], reason);
        assert_eq!(index["unsupported_panels"].as_array().unwrap().len(), 1);
    }

    #[test]
    fn manifest_k_is_the_one_k_every_report_records() {
        let at = |k: Option<u64>| {
            let mut counts = serde_json::json!({"samples": 7, "resistant": 3});
            if let Some(k) = k {
                counts["k"] = k.into();
            }
            serde_json::json!({ "counts": counts })
        };
        let k_of = |a, b| built_index(&[("meropenem", at(a)), ("imipenem", at(b))])["k"].clone();
        assert_eq!(k_of(Some(21), Some(21)), 21);
        assert_eq!(k_of(Some(21), Some(31)), Value::Null);
        assert_eq!(k_of(Some(21), None), Value::Null);
        assert_eq!(k_of(None, None), Value::Null);
    }

    #[test]
    fn the_best_learner_calls_every_random_split_sample() {
        // Lasso has the highest balanced accuracy, but only over the samples
        // it called; the random forest called all of them.
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        let row = |learner: &str, ba: f64, uncalled: usize| {
            serde_json::json!({
                "learner": learner, "metrics": rates(ba),
                "no_call": {"resistant": uncalled, "susceptible": 0}
            })
        };
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [row("rf", 0.8, 0), row("lasso", 0.9, 2)]},
                {"scheme": "lineage", "learners": [row("rf", 0.7, 0), row("lasso", 0.6, 3)]},
            ],
            "panels": [{"id": "carbapenemase", "name": "Carbapenemase PCR", "metrics": rates(0.5)}],
        });

        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        assert_eq!(row["best_learner"], "rf");
        assert_eq!(row["best_random"], 0.8);
        assert_eq!(index["panels"][0]["best_learner"], "rf");
        let lasso = row["learners"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["learner"] == "lasso")
            .unwrap();
        assert_eq!(
            lasso["lineage"]["no_call"],
            serde_json::json!({"resistant": 3, "susceptible": 0})
        );
    }

    #[test]
    fn the_best_learner_needs_full_coverage_on_every_available_split() {
        // The forest and boosting score above the lasso on random splits and
        // call every isolate there. With lineages held out the forest leaves
        // 2 isolates uncalled and boosting calls none, as every lineage fold
        // of E. coli amikacin kept no tree in revision 5.
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        let row = |learner: &str, ba: f64, uncalled: usize| {
            serde_json::json!({
                "learner": learner, "metrics": rates(ba),
                "no_call": {"resistant": uncalled, "susceptible": 0}
            })
        };
        let uncalled = serde_json::json!({
            "learner": "gbt", "metrics": null, "no_call": {"resistant": 3, "susceptible": 4}
        });
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [row("rf", 0.9, 0), row("gbt", 0.95, 0), row("lasso", 0.8, 0)]},
                {"scheme": "lineage", "learners": [row("rf", 0.7, 2), uncalled, row("lasso", 0.6, 0)]},
            ],
            "panels": [{"id": "carbapenemase", "name": "Carbapenemase PCR", "metrics": rates(0.5)}],
        });
        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        assert_eq!(row["best_learner"], "lasso");
        assert_eq!(row["best_random"], 0.8);
        assert_eq!(row["best_lineage"], 0.6);
        assert_eq!(index["panels"][0]["best_learner"], "lasso");
    }

    #[test]
    fn revision_14_rows_with_null_fits_compete_for_best_learner() {
        // Boosting had null-fit folds on both splits. In a revision-14 row
        // those isolates are scored at their fold's training prevalence and
        // the row keeps the older figure in `called_metrics`, so its rates
        // cover every isolate and it can be best. The same counts on a row
        // without `called_metrics` (revisions 7 to 13) cover only the called
        // isolates, and that row is passed over.
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        let row = |learner: &str, ba: f64, in_null: usize, scored: bool| {
            let mut r = serde_json::json!({
                "learner": learner, "metrics": rates(ba),
                "no_call": {"resistant": in_null, "susceptible": 0}
            });
            if scored && in_null > 0 {
                r["called_metrics"] = rates(ba + 0.05);
            }
            r
        };
        let report = |scored: bool| {
            serde_json::json!({
                "counts": {"samples": 7, "resistant": 3},
                "splits": [
                    {"scheme": "random", "learners": [row("rf", 0.8, 0, scored), row("gbt", 0.85, 2, scored)]},
                    {"scheme": "lineage", "learners": [row("rf", 0.7, 0, scored), row("gbt", 0.6, 3, scored)]},
                ],
                "panels": [],
            })
        };
        let index = built_index(&[("meropenem", report(true))]);
        let row = &index["datasets"][0];
        assert_eq!(row["best_learner"], "gbt");
        assert_eq!(row["best_random"], 0.85);
        assert_eq!(row["best_lineage"], 0.6);
        let gbt = row["learners"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["learner"] == "gbt")
            .unwrap();
        assert_eq!(gbt["random"]["null_fits_scored"], true);
        assert_eq!(gbt["random"]["no_call"]["resistant"], 2);
        let rf = row["learners"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["learner"] == "rf")
            .unwrap();
        assert!(rf["random"].get("null_fits_scored").is_none());
        let index = built_index(&[("meropenem", report(false))]);
        assert_eq!(index["datasets"][0]["best_learner"], "rf");
        assert!(
            index["datasets"][0]["learners"]
                .as_array()
                .unwrap()
                .iter()
                .all(|l| l["random"].get("null_fits_scored").is_none())
        );
    }

    #[test]
    fn a_missing_lineage_learner_row_is_not_full_coverage() {
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        let row = |learner: &str, ba: f64| {
            serde_json::json!({
                "learner": learner, "metrics": rates(ba),
                "no_call": {"resistant": 0, "susceptible": 0}
            })
        };
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [row("rf", 0.9), row("lasso", 0.8)]},
                {"scheme": "lineage", "learners": [row("lasso", 0.6)]},
            ],
            "panels": [],
        });
        let index = built_index(&[("meropenem", report)]);
        let row = &index["datasets"][0];
        assert_eq!(row["best_learner"], "lasso");
        assert_eq!(row["best_random"], 0.8);
        assert_eq!(row["best_lineage"], 0.6);
    }

    #[test]
    fn a_learner_that_called_no_isolate_has_null_rates_in_the_index() {
        // Revision 5 scored E. coli amikacin's lineage boosting folds 0.5 and
        // reported 0% VME; with no call there is no rate to report.
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": 0.9
            })
        };
        let all = serde_json::json!({"resistant": 0, "susceptible": 0});
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [
                    {"learner": "rf", "metrics": rates(0.8), "no_call": all},
                    {"learner": "gbt", "metrics": rates(0.6), "no_call": all},
                ]},
                {"scheme": "lineage", "learners": [
                    {"learner": "rf", "metrics": rates(0.7), "no_call": all},
                    {"learner": "gbt", "metrics": null, "no_call": {"resistant": 3, "susceptible": 4}},
                ]},
            ],
            "panels": [],
        });
        let index = built_index(&[("amikacin", report)]);
        let gbt = index["datasets"][0]["learners"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["learner"] == "gbt")
            .unwrap();
        assert_eq!(
            gbt["lineage"],
            serde_json::json!({
                "balanced_accuracy": null, "sensitivity": null, "specificity": null,
                "vme": null, "me": null, "auroc": null,
                "no_call": {"resistant": 3, "susceptible": 4}
            })
        );
        assert_eq!(gbt["random"]["vme"], 0.0);
        assert_eq!(index["datasets"][0]["best_learner"], "rf");
    }

    #[test]
    fn the_index_is_schema_2_and_reads_schema_1_reports_beside_schema_2_ones() {
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        // A revision-6 report: schema 1, every learner scored every isolate.
        let old = serde_json::json!({
            "schema": 1,
            "counts": {"samples": 7, "resistant": 3},
            "splits": [{"scheme": "random", "learners": [
                {"learner": "rf", "metrics": rates(0.8)},
                {"learner": "lasso", "metrics": rates(0.9)},
            ]}],
            "panels": [],
        });
        // Schema 2: the lasso leaves one isolate uncalled.
        let new = serde_json::json!({
            "schema": 2,
            "counts": {"samples": 7, "resistant": 3},
            "splits": [{"scheme": "random", "learners": [
                {"learner": "rf", "metrics": rates(0.8), "no_call": {"resistant": 0, "susceptible": 0}},
                {"learner": "lasso", "metrics": rates(0.9), "no_call": {"resistant": 1, "susceptible": 0}},
            ]}],
            "panels": [],
        });
        let index = built_index(&[("imipenem", old), ("meropenem", new)]);
        assert_eq!(index["schema"], 2);
        let (old, new) = (&index["datasets"][0], &index["datasets"][1]);
        assert_eq!(old["antibiotic"], "imipenem");
        assert_eq!(old["best_learner"], "lasso");
        assert_eq!(new["antibiotic"], "meropenem");
        assert_eq!(new["best_learner"], "rf");
        let lasso = old["learners"]
            .as_array()
            .unwrap()
            .iter()
            .find(|l| l["learner"] == "lasso")
            .unwrap();
        assert_eq!(lasso["random"]["balanced_accuracy"], 0.9);
        assert!(lasso["random"].get("no_call").is_none());
    }

    #[test]
    fn no_full_coverage_learner_means_no_headline_winner() {
        let rates = |ba: f64| {
            serde_json::json!({
                "n": 7, "tp": 3, "fp": 0, "tn": 4, "fn": 0, "balanced_accuracy": ba,
                "sensitivity": 1.0, "specificity": 1.0, "vme": 0.0, "me": 0.0, "auroc": null
            })
        };
        let report = serde_json::json!({
            "counts": {"samples": 7, "resistant": 3},
            "splits": [
                {"scheme": "random", "learners": [
                    {"learner": "rf", "metrics": rates(0.8), "no_call": {"resistant": 1, "susceptible": 0}}
                ]},
                {"scheme": "lineage", "learners": [
                    {"learner": "rf", "metrics": rates(0.7), "no_call": {"resistant": 1, "susceptible": 0}}
                ]}
            ],
            "panels": [{"id": "carbapenemase", "name": "Carbapenemase PCR", "metrics": rates(0.5)}],
        });
        let index = built_index(&[("meropenem", report)]);
        assert_eq!(
            index["datasets"][0]["best_learner"],
            serde_json::Value::Null
        );
        assert_eq!(index["datasets"][0]["best_random"], serde_json::Value::Null);
        assert_eq!(
            index["datasets"][0]["best_lineage"],
            serde_json::Value::Null
        );
        assert_eq!(index["panels"].as_array().unwrap().len(), 0);
    }

    #[test]
    fn manifest_states_the_current_revision_beside_each_report_audit() {
        use crate::analysis::EVALUATION_REVISION;

        let audited = |revision: u32| {
            serde_json::json!({
                "counts": {"samples": 7, "resistant": 3},
                "evaluation": {"revision": revision, "valid": true, "reasons": [], "scope": "internal"},
            })
        };
        let index = built_index(&[
            ("meropenem", audited(EVALUATION_REVISION)),
            ("imipenem", audited(EVALUATION_REVISION - 1)),
            (
                "ertapenem",
                serde_json::json!({"counts": {"samples": 7, "resistant": 3}}),
            ),
        ]);
        assert_eq!(index["evaluation_revision"], EVALUATION_REVISION);
        let audits: Vec<(u64, bool)> = index["datasets"]
            .as_array()
            .unwrap()
            .iter()
            .map(|d| {
                let a = &d["evaluation"];
                (
                    a["revision"].as_u64().unwrap(),
                    a["valid"].as_bool().unwrap(),
                )
            })
            .collect();
        let current = EVALUATION_REVISION as u64;
        assert_eq!(
            audits,
            vec![(current, true), (current - 1, true), (0, false)]
        );
    }

    #[test]
    fn a_rule_term_names_every_catalog_family_its_feature_matches() {
        let report = serde_json::json!({
            "features": [
                {"feature": 1, "catalog_families": ["blaKPC"], "locus": {"gene": "kpc"}},
                {"feature": 2, "catalog_families": ["blaNDM", "ble", "blaAFM"], "locus": null},
                {"feature": 3, "catalog_families": [], "locus": {"gene": null, "product": "porin"}},
                {"feature": 4, "catalog_families": [], "locus": null},
            ],
            "models": {"scm": {"rules": [
                {"feature": 1, "presence": true},
                {"feature": 2, "presence": true},
                {"feature": 2, "presence": false},
                {"feature": 3, "presence": false},
                {"feature": 4, "presence": true},
                {"feature": 5, "presence": true},
            ]}},
        });
        assert_eq!(
            rule_text(&report),
            [
                "presence of blaKPC",
                "presence of k-mers matching 3 catalog families (blaAFM, blaNDM, ble)",
                "absence of k-mers matching 3 catalog families (blaAFM, blaNDM, ble)",
                "absence of porin",
                "presence of feature 4",
                "presence of feature 5",
            ]
        );
    }

    /// A synthetic case of `tests/data/rule-text-cases.json`: a report cut
    /// down to the fields the rule words read, and the words its terms must
    /// take. The web app's suite reads the same file
    /// (`web/src/data/derive/dataset.test.ts`), so the index and the app's
    /// copy of its wording cannot drift apart.
    fn rule_text_case(name: &str) -> (Value, Vec<String>) {
        let file: Value =
            serde_json::from_str(include_str!("../tests/data/rule-text-cases.json")).unwrap();
        let case = &file["cases"][name];
        let words = case["scm_rules"]
            .as_array()
            .unwrap_or_else(|| panic!("no case {name}"))
            .iter()
            .map(|w| w.as_str().unwrap().to_string())
            .collect();
        (case["report"].clone(), words)
    }

    #[test]
    fn a_rule_term_outside_the_named_gene_says_how_far_from_it() {
        let (report, words) = rule_text_case("outside_the_named_gene");
        assert_eq!(rule_text(&report), words);
        // The case holds a term inside its gene, two outside one, a term
        // with no name and a catalog term that sits outside a gene.
        assert_eq!(words[0], "presence of mgrB");
        assert_eq!(
            words[1],
            "presence of k-mers 46 bp from the nearest annotated protein-coding gene, mgrB"
        );
        assert_eq!(
            words[2],
            "absence of k-mers 2,502 bp from the nearest annotated protein-coding gene, hypothetical protein"
        );
        assert_eq!(words[3..], ["presence of feature 4", "presence of blaKPC"]);
        assert_eq!(grouped(0), "0");
        assert_eq!(grouped(999), "999");
        assert_eq!(grouped(1000), "1,000");
        assert_eq!(grouped(1234567), "1,234,567");
    }

    #[test]
    fn a_tied_rule_term_says_how_many_features_separate_the_isolates_equally_well() {
        let (report, words) = rule_text_case("ties");
        assert_eq!(rule_text(&report), words);
        // `n_equivalent` counts the other rules: 3 of them make 4 features.
        assert_eq!(report["models"]["scm"]["steps"][0]["n_equivalent"], 3);
        assert_eq!(
            words[0],
            "presence of blaKPC; one of 4 features that separate these isolates equally well"
        );
        assert!(words[2].ends_with(
            "; one of 21,524 features that separate the isolates the earlier rules left undecided equally well"
        ));
        assert_eq!(words[3..], ["presence of gyrA", "absence of gyrA"]);
        assert_eq!(tie_words(0, 0), None);
        // A report whose model holds no steps says nothing of ties.
        let mut stepless = report.clone();
        stepless["models"]["scm"]
            .as_object_mut()
            .unwrap()
            .remove("steps");
        assert_eq!(rule_text(&stepless)[0], "presence of blaKPC");
    }

    #[test]
    fn a_rule_term_says_which_named_gene_groups_count_for_the_drugs_rule() {
        let (report, words) = rule_text_case("counts_for_the_drugs_rule");
        assert_eq!(rule_text(&report), words);
        assert_eq!(
            words[3],
            "presence of k-mers matching 3 catalog families (blaAFM, blaNDM, ble); GRM's known-gene rule for this drug uses blaNDM but not ble"
        );
        // tet(A) has no gene-group row, so its term says nothing of the rule.
        assert_eq!(words[4], "presence of tet(A)");
        // Without a catalog block the report cannot say, so the terms keep
        // their names and their ties alone.
        let (bare, bare_words) = rule_text_case("no_catalog_block");
        assert!(bare["catalog"].is_null());
        assert_eq!(rule_text(&bare), bare_words);
        assert!(bare_words.iter().all(|w| !w.contains("known-gene rule")));
        // A row that does not say whether it counts is read as no row.
        let mut silent = report.clone();
        silent["catalog"]["groups"][1]
            .as_object_mut()
            .unwrap()
            .remove("counts_for_rule");
        assert_eq!(rule_text(&silent)[0], "presence of blaKPC");
        // GRM's rule is the subject of every clause, and no clause says a
        // gene "counts". A group that carries its family's bare name beside
        // one with a subfamily is written apart from it.
        let (alone, alone_words) = rule_text_case("a_group_named_alone");
        assert_eq!(rule_text(&alone), alone_words);
        assert_eq!(
            alone_words[0],
            "presence of aac(6')-Ib; GRM's known-gene rule for this drug uses aac(6')-Ib (AAC(6')-Ib family) but not the group named aac(6')-Ib alone"
        );
        assert_eq!(
            alone_words[2..],
            [
                "presence of armA; GRM's known-gene rule for this drug does not use armA",
                "presence of k-mers matching 2 catalog families (armA, rmtB); GRM's known-gene rule for this drug does not use armA or rmtB"
            ]
        );
        for clause in words
            .iter()
            .chain(&alone_words)
            .filter_map(|w| w.split_once("; "))
            .map(|(_, rest)| rest)
            .filter(|rest| rest.contains("known-gene rule"))
        {
            assert!(
                clause.starts_with("GRM's known-gene rule for this drug "),
                "{clause}"
            );
            assert!(!clause.contains("count"), "{clause}");
        }
        assert_eq!(list_words::<&str>(&[], "and"), "");
        assert_eq!(list_words(&["a"], "or"), "a");
        assert_eq!(list_words(&["a", "b"], "or"), "a or b");
        assert_eq!(list_words(&["a", "b", "c"], "and"), "a, b and c");
    }

    #[test]
    fn a_rule_term_names_its_gene_groups_in_one_order_whatever_the_order_of_the_rows() {
        // The shared case lists its gene-group rows out of name order on both
        // sides of the clause. The app's copy sorts the names
        // (`familyRuleWords`), so a writer here that kept the rows' order
        // would put other words into the index than the app expects.
        let (report, words) = rule_text_case("gene_groups_out_of_order");
        let rows: Vec<&str> = report["catalog"]["groups"]
            .as_array()
            .unwrap()
            .iter()
            .map(|g| g["group"].as_str().unwrap())
            .collect();
        let mut sorted = rows.clone();
        sorted.sort_unstable();
        assert_ne!(rows, sorted, "the case must hold its rows out of order");
        assert_eq!(rule_text(&report), words);
        assert_eq!(
            words[0],
            "presence of blaOXA; GRM's known-gene rule for this drug uses blaOXA (OXA-23 family) and blaOXA (OXA-51 family)"
        );
        assert!(words[1].ends_with("uses blaKPC and blaNDM but not qacE or sul1"));
        assert!(words[2].ends_with("does not use qacE or sul1"));
        // The rows in any other order give the same words.
        let mut reversed = report.clone();
        reversed["catalog"]["groups"]
            .as_array_mut()
            .unwrap()
            .reverse();
        assert_eq!(rule_text(&reversed), words);
        // A row that does not say whether the rule uses its group is read as
        // no row, and never as a group the rule does not use.
        let (silent, silent_words) = rule_text_case("a_row_without_the_flag");
        assert!(silent["catalog"]["groups"][0]["counts_for_rule"].is_null());
        assert_eq!(rule_text(&silent), silent_words);
        assert_eq!(silent_words[0], "presence of blaKPC");
        assert!(silent_words[1].ends_with("; GRM's known-gene rule for this drug uses blaNDM"));
    }

    #[test]
    fn the_index_numbers_the_wording_of_its_rule_text() {
        // The wording changed twice before the index held a number for it;
        // a change to `rule_text`'s words takes a new number.
        assert_eq!(RULE_TEXT_VERSION, 3);
        // The case file holds the words of one version, and says which.
        let cases: Value =
            serde_json::from_str(include_str!("../tests/data/rule-text-cases.json")).unwrap();
        assert_eq!(cases["rule_text_version"], RULE_TEXT_VERSION);
        let index = built_index(&[(
            "meropenem",
            serde_json::json!({"counts": {"samples": 7, "resistant": 3}}),
        )]);
        assert_eq!(index["rule_text_version"], RULE_TEXT_VERSION);
    }

    /// Every rule term of the reports in `GRM_REPORT_DIR/datasets`, in the
    /// words the next index would hold, one line per term on stdout as
    /// `dataset<TAB>position<TAB>words`. With `GRM_RULE_WORDS_OUT` set, the
    /// same lines are written to that file, which the web app's
    /// `realrules.test.ts` reads as `GRM_RULE_WORDS_RUST` and compares with
    /// its own words for the same reports, term by term. It reads published
    /// reports, which CI does not hold, so it is ignored there.
    #[test]
    #[ignore = "needs published dataset reports in GRM_REPORT_DIR"]
    fn the_rule_words_of_published_reports() {
        let dir = std::env::var("GRM_REPORT_DIR").expect("GRM_REPORT_DIR");
        let mut paths: Vec<_> = std::fs::read_dir(Path::new(&dir).join("datasets"))
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| p.extension().is_some_and(|x| x == "json"))
            .collect();
        paths.sort();
        assert!(!paths.is_empty(), "no report in {dir}/datasets");
        let mut lines = String::new();
        for path in paths {
            let report: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
            let id = report["id"].as_str().unwrap();
            for (i, words) in rule_text(&report).iter().enumerate() {
                lines.push_str(&format!("{id}\t{}\t{words}\n", i + 1));
            }
        }
        print!("{lines}");
        if let Ok(out) = std::env::var("GRM_RULE_WORDS_OUT") {
            std::fs::write(&out, &lines).unwrap_or_else(|e| panic!("{out}: {e}"));
        }
    }
}
