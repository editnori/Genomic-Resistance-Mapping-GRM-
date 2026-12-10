//! `grm learn --save-models DIR`, off by default: a dataset's final forest,
//! boosted model and lasso, whole, in one file beside its report, so that
//! `grm predict --models` can apply them to a genome outside the cohort
//! (docs/prediction-contract.md, Saved models).
//!
//! A report keeps the forest's and boosting's top importances and the
//! lasso's weights, and lists a k-mer for some features only. The file keeps
//! the models `eval::final_models` fitted for that report, from the
//! same calls, seeds and draws, so keeping them fits nothing again. For
//! every feature the three models use it keeps one k-mer and the count of
//! k-mers the feature's row covers: the report's own for a feature the
//! report lists, and for the rest the k-mer `annotate` would list, by
//! `annotate::feature_kmers_as_listed`.
//!
//! The file names its dataset, the evaluation revision, the seeds and the
//! report's input fingerprint. It holds no genome id, no row per genome and
//! no presence pattern over the cohort.

use crate::learn::eval::{EvalConfig, KeptModels, TOP_WEIGHTED, WeightedFeature, top_weighted};
use crate::learn::gbt::Gbt;
use crate::learn::lasso::LassoModel;
use crate::learn::tree::{Forest, Tree};
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// Names this file's layout in its `format` field.
pub const FORMAT: &str = "grm-models-1";

/// One feature a saved model uses.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SavedFeature {
    /// The row of the report's dataset matrix.
    pub feature: u32,
    /// The k-mer whose presence, on either strand, is the feature's value
    /// on a genome outside the cohort.
    pub kmer: String,
    /// How many k-mers the row covers.
    pub n_kmers: usize,
}

/// A dataset's final forest, boosted model and lasso, whole.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SavedModels {
    /// `FORMAT`.
    pub format: String,
    /// The report's `id`.
    pub dataset: String,
    pub evaluation_revision: u32,
    /// The report's `eval_config.seed` and `eval_config.learner_seed`.
    pub seed: u64,
    pub learner_seed: Option<u64>,
    pub input_fingerprint: String,
    pub k: usize,
    /// The final forest's trees, each split naming a dataset row. A score
    /// is the mean of the trees' leaf values (`Forest::predict`).
    pub forest: Vec<Tree>,
    /// The final boosted model, its splits naming dataset rows. With no
    /// tree it is the null fit, which calls none.
    pub gbt: Gbt,
    /// The final lasso: intercept, lambda and every nonzero weight. None
    /// when its tuning path was empty; with no weight it is the null fit.
    pub lasso: Option<LassoModel>,
    /// Every feature the three models use, ascending.
    pub features: Vec<SavedFeature>,
}

/// The file of `dataset` in `dir`.
pub fn path(dir: &Path, dataset: &str) -> PathBuf {
    dir.join(format!("{dataset}.models.json"))
}

static DIR: OnceLock<PathBuf> = OnceLock::new();

#[cfg(test)]
thread_local! {
    static TEST_DIR: std::cell::RefCell<Option<PathBuf>> = const { std::cell::RefCell::new(None) };
}

/// Turns the writer on for this process; `dir` is created if missing. A
/// second call fails.
pub fn enable(dir: &Path) -> Result<()> {
    std::fs::create_dir_all(dir).with_context(|| format!("create {}", dir.display()))?;
    DIR.set(dir.to_path_buf())
        .map_err(|_| anyhow::anyhow!("the saved models folder is already set"))
}

/// The folder `enable` set, or in a unit test the one `with_dir` set on
/// this thread.
pub fn dir() -> Option<PathBuf> {
    #[cfg(test)]
    if let Some(d) = TEST_DIR.with(|d| d.borrow().clone()) {
        return Some(d);
    }
    DIR.get().cloned()
}

/// Runs `f` with the writer on, into `dir`, on this thread alone.
#[cfg(test)]
pub(crate) fn with_dir<R>(dir: &Path, f: impl FnOnce() -> R) -> R {
    TEST_DIR.with(|d| *d.borrow_mut() = Some(dir.to_path_buf()));
    let out = f();
    TEST_DIR.with(|d| *d.borrow_mut() = None);
    out
}

/// The features the forest, the boosted model and the lasso use.
pub fn used(forest: &[Tree], gbt: &Gbt, lasso: Option<&LassoModel>) -> BTreeSet<u32> {
    let mut out: BTreeSet<u32> = forest_features(forest).into_iter().collect();
    out.extend(gbt_features(gbt));
    out.extend(lasso.iter().flat_map(|l| l.coef.iter().map(|c| c.0)));
    out
}

/// The forest's split features in tree and node order, each once.
pub fn forest_features(forest: &[Tree]) -> Vec<u32> {
    first_seen(
        forest
            .iter()
            .flat_map(|t| t.nodes.iter().filter_map(|n| n.split.as_ref()))
            .map(|s| s.feature),
    )
}

/// The boosted model's split features in tree and node order, each once.
pub fn gbt_features(gbt: &Gbt) -> Vec<u32> {
    first_seen(
        gbt.trees
            .iter()
            .flat_map(|t| t.nodes.iter().filter_map(|n| n.feature)),
    )
}

fn first_seen(ids: impl Iterator<Item = u32>) -> Vec<u32> {
    let mut seen = BTreeSet::new();
    ids.filter(|f| seen.insert(*f)).collect()
}

impl SavedModels {
    /// The file for a dataset's report: `kept` and `lasso` from the run that
    /// wrote it, and `kmers` the k-mer and k-mer count of every feature in
    /// `used`.
    pub fn new(
        dataset: &str,
        cfg: &EvalConfig,
        input_fingerprint: &str,
        k: usize,
        kept: &KeptModels,
        lasso: Option<&LassoModel>,
        kmers: &BTreeMap<u32, (usize, String)>,
    ) -> Result<SavedModels> {
        let features = used(&kept.forest, &kept.gbt, lasso)
            .into_iter()
            .map(|feature| {
                let (n_kmers, kmer) = kmers
                    .get(&feature)
                    .with_context(|| format!("{dataset}: a saved model's feature has no k-mer"))?;
                Ok(SavedFeature {
                    feature,
                    kmer: kmer.clone(),
                    n_kmers: *n_kmers,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(SavedModels {
            format: FORMAT.to_string(),
            dataset: dataset.to_string(),
            evaluation_revision: crate::analysis::EVALUATION_REVISION,
            seed: cfg.seed,
            learner_seed: cfg.learner_seed,
            input_fingerprint: input_fingerprint.to_string(),
            k,
            forest: kept.forest.clone(),
            gbt: kept.gbt.clone(),
            lasso: lasso.cloned(),
            features,
        })
    }

    /// The forest's top importances, as `final_models` lists them in a
    /// report's `rf_importance`: the same sums in the same order.
    pub fn forest_importance(&self) -> Vec<WeightedFeature> {
        let forest = Forest {
            trees: self.forest.clone(),
        };
        top_weighted(forest.importance(), TOP_WEIGHTED)
    }

    /// The boosted model's top importances, as a report's `gbt_importance`.
    pub fn gbt_importance(&self) -> Vec<WeightedFeature> {
        top_weighted(self.gbt.importance(), TOP_WEIGHTED)
    }

    /// Writes the file to `dir`, replacing any earlier one whole.
    pub fn write(&self, dir: &Path) -> Result<PathBuf> {
        std::fs::create_dir_all(dir).with_context(|| format!("create {}", dir.display()))?;
        let path = path(dir, &self.dataset);
        let tmp = path.with_extension("json.tmp");
        std::fs::write(&tmp, serde_json::to_vec(self)?)
            .with_context(|| format!("write {}", tmp.display()))?;
        std::fs::rename(&tmp, &path).with_context(|| format!("replace {}", path.display()))?;
        Ok(path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis;
    use crate::bits::BitMatrix;
    use crate::layout::Layout;
    use crate::learn::eval::{self, LEARNERS};
    use crate::learn::{gbt, tree};
    use crate::predict::{Learner, Model};
    use crate::species::{self, KmerInputFormat};
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;
    use serde_json::{Value, json};

    const SLUG: &str = "madeup_species";
    const ID: &str = "madeup_species__madeupmycin";
    const K: usize = 15;
    const SAVED: [Learner; 3] = [Learner::Rf, Learner::Gbt, Learner::Lasso];

    fn random(rng: &mut ChaCha8Rng, n: usize) -> String {
        (0..n)
            .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
            .collect()
    }

    fn mutate(rng: &mut ChaCha8Rng, seq: &str, share: f64) -> String {
        seq.chars()
            .map(|c| {
                if rng.random::<f64>() < share {
                    b"ACGT"[rng.random_range(0..4)] as char
                } else {
                    c
                }
            })
            .collect()
    }

    fn reverse_complement(seq: &str) -> String {
        seq.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'A',
            })
            .collect()
    }

    fn write_fasta(path: &Path, contigs: &[String]) {
        let text: String = contigs
            .iter()
            .enumerate()
            .map(|(i, s)| format!(">c{i}\n{s}\n"))
            .collect();
        std::fs::write(path, text).unwrap();
    }

    /// A made-up species of 40 genomes in 4 lineages, 16 resistant. A
    /// 120-base label block is carried by 19 in 20 resistant and 1 in 20
    /// susceptible genomes, every other carrier on the reverse strand; 60
    /// noise blocks of 40 bases are each carried at random, and 2 lineage
    /// blocks follow the lineages. Counted, structured and matrixed at k 15.
    struct Species {
        _dir: tempfile::TempDir,
        layout: Layout,
        core: String,
        label: String,
        noise: Vec<String>,
    }

    fn species() -> Species {
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let core = random(&mut rng, 1500);
        let lineages: Vec<String> = (0..4).map(|_| mutate(&mut rng, &core, 0.02)).collect();
        let label = random(&mut rng, 120);
        let noise: Vec<String> = (0..60).map(|_| random(&mut rng, 40)).collect();
        let lineage_blocks: Vec<String> = (0..2).map(|_| random(&mut rng, 80)).collect();
        let mut carriers = 0;
        let genomes: Vec<(Vec<String>, bool)> = (0..40)
            .map(|i| {
                let resistant = i % 5 < 2;
                let mut contigs = vec![lineages[i % 4].clone()];
                if rng.random::<f64>() < if resistant { 0.95 } else { 0.05 } {
                    carriers += 1;
                    contigs.push(if carriers % 2 == 0 {
                        reverse_complement(&label)
                    } else {
                        label.clone()
                    });
                }
                contigs.extend(noise.iter().filter(|_| rng.random::<f64>() < 0.5).cloned());
                contigs.push(lineage_blocks[i % 4 / 2].clone());
                (contigs, resistant)
            })
            .collect();
        written(core, label, noise, &genomes)
    }

    /// A made-up species of 160 genomes in 4 lineages whose label follows
    /// 100 marker blocks of 40 bases at once: each genome carries each block
    /// at random, half the time, and is resistant when it carries more than
    /// 50. Learned with `wide`'s 50 screened features, its final lasso keeps
    /// more than 30 weights, so the report lists it in part, and some of
    /// them are on features that no forest or boosted tree uses.
    fn wide_species() -> Species {
        let mut rng = ChaCha8Rng::seed_from_u64(47);
        let core = random(&mut rng, 1500);
        let lineages: Vec<String> = (0..4).map(|_| mutate(&mut rng, &core, 0.02)).collect();
        let markers: Vec<String> = (0..100).map(|_| random(&mut rng, 40)).collect();
        let genomes: Vec<(Vec<String>, bool)> = (0..160)
            .map(|i| {
                let carried: Vec<String> = markers
                    .iter()
                    .filter(|_| rng.random::<f64>() < 0.5)
                    .cloned()
                    .collect();
                let resistant = carried.len() > 50;
                let mut contigs = vec![lineages[i % 4].clone()];
                contigs.extend(carried);
                (contigs, resistant)
            })
            .collect();
        written(core, markers[0].clone(), markers, &genomes)
    }

    /// The settings `wide_species` is learned with.
    fn wide() -> EvalConfig {
        EvalConfig {
            screened_features: 50,
            ..EvalConfig::default()
        }
    }

    /// `genomes`, each its contigs and whether it is resistant, written as
    /// genomes `mk000`, `mk001`, ... of one made-up dataset, then counted,
    /// structured and matrixed at k 15.
    fn written(
        core: String,
        label: String,
        noise: Vec<String>,
        genomes: &[(Vec<String>, bool)],
    ) -> Species {
        let dir = tempfile::tempdir().unwrap();
        let layout = Layout::new(dir.path());
        for d in [layout.fasta_dir(), layout.features_dir(), layout.curated()] {
            std::fs::create_dir_all(d).unwrap();
        }
        std::fs::create_dir_all(layout.species_dir(SLUG)).unwrap();
        let (mut ids, mut records, mut phenotypes) = (vec![], String::new(), String::new());
        for (i, (contigs, resistant)) in genomes.iter().enumerate() {
            let id = format!("mk{i:03}");
            write_fasta(&crate::bvbrc::fasta_path(&layout.fasta_dir(), &id), contigs);
            std::fs::write(layout.features_dir().join(format!("{id}.json")), "[]").unwrap();
            let call = if *resistant { "R" } else { "S" };
            records += &format!(
                "{}\n",
                json!({"genome_id": id, "species": "Madeup species"})
            );
            phenotypes += &format!(
                "{}\n",
                json!({
                    "genome_id": id, "species": "Madeup species", "antibiotic": "madeupmycin",
                    "reported": call, "conflict": false, "mic": null, "mic_spread": 0,
                    "label": call, "label_from_mic": false, "methods": [], "standards": [],
                    "n_records": 1,
                })
            );
            ids.push(id);
        }
        let n_resistant = genomes.iter().filter(|g| g.1).count();
        std::fs::write(layout.genomes(), records).unwrap();
        std::fs::write(layout.curated().join("phenotypes.jsonl"), phenotypes).unwrap();
        let spec = json!([{
            "id": ID, "species": "Madeup species", "species_slug": SLUG,
            "antibiotic": "madeupmycin", "drug_class": "made-up class",
            "n_resistant": n_resistant, "n_susceptible": genomes.len() - n_resistant,
            "n_intermediate": 0, "n_with_mic": 0,
            "n_labels_from_mic": 0, "breakpoint": null, "min_class": 10,
        }]);
        std::fs::write(layout.curated().join("datasets.json"), spec.to_string()).unwrap();
        std::fs::write(
            layout.species_dir(SLUG).join("genomes.txt"),
            ids.join("\n") + "\n",
        )
        .unwrap();
        species::count(&layout, SLUG, K, None).unwrap();
        species::structure_with_format(&layout, SLUG, KmerInputFormat::Kset).unwrap();
        species::build_matrix_with_format(&layout, SLUG, 2, None, KmerInputFormat::Kset).unwrap();
        Species {
            _dir: dir,
            layout,
            core,
            label,
            noise,
        }
    }

    impl Species {
        fn report(&self) -> PathBuf {
            self.layout.results_dir(SLUG).join(format!("{ID}.json"))
        }

        fn saved_dir(&self) -> PathBuf {
            self.layout.root.join("saved")
        }

        /// `grm learn --species SLUG --force`, with `--save-models` when
        /// `save`: the report with its timers removed, and the forest and
        /// boosted fits this thread ran.
        fn learn(&self, save: bool) -> (Value, [usize; 2]) {
            self.learn_with(save, &EvalConfig::default())
        }

        /// `learn`, with the settings `cfg`.
        fn learn_with(&self, save: bool, cfg: &EvalConfig) -> (Value, [usize; 2]) {
            let fits = || {
                [
                    tree::FOREST_FITS.with(|n| n.get()),
                    gbt::GBT_FITS.with(|n| n.get()),
                ]
            };
            let before = fits();
            let run = || analysis::analyze_species(&self.layout, SLUG, &[], true, cfg);
            let done = if save {
                with_dir(&self.saved_dir(), run)
            } else {
                run()
            };
            assert_eq!(done.unwrap(), [ID]);
            let after = fits();
            let mut report: Value =
                serde_json::from_slice(&std::fs::read(self.report()).unwrap()).unwrap();
            strip_seconds(&mut report);
            (report, [after[0] - before[0], after[1] - before[1]])
        }

        fn model(&self) -> Model {
            let mut model = Model::load(&self.report()).unwrap();
            model.attach_saved(&path(&self.saved_dir(), ID)).unwrap();
            model
        }

        /// The report and its saved models file, as JSON.
        fn files(&self) -> (Value, Value) {
            let read = |p: &Path| serde_json::from_slice(&std::fs::read(p).unwrap()).unwrap();
            (read(&self.report()), read(&path(&self.saved_dir(), ID)))
        }

        /// `report` and `saved`, written apart and read as `grm predict
        /// --models` reads them, or why the file is refused.
        fn attach(&self, report: &Value, saved: &Value) -> std::result::Result<Model, String> {
            let dir = self.layout.root.join("edited");
            std::fs::create_dir_all(&dir).unwrap();
            let (r, s) = (dir.join("report.json"), dir.join("saved.models.json"));
            std::fs::write(&r, report.to_string()).unwrap();
            std::fs::write(&s, saved.to_string()).unwrap();
            let mut model = Model::load(&r).unwrap();
            model
                .attach_saved(&s)
                .map(|_| model)
                .map_err(|e| format!("{e:#}"))
        }
    }

    /// `saved` with `edit` made and its feature list cut to the features
    /// its models still use.
    fn trimmed(saved: &Value, edit: impl FnOnce(&mut SavedModels)) -> Value {
        let mut file: SavedModels = serde_json::from_value(saved.clone()).unwrap();
        edit(&mut file);
        let used = used(&file.forest, &file.gbt, file.lasso.as_ref());
        file.features.retain(|f| used.contains(&f.feature));
        serde_json::to_value(file).unwrap()
    }

    fn strip_seconds(value: &mut Value) {
        match value {
            Value::Object(map) => {
                map.remove("seconds");
                map.values_mut().for_each(strip_seconds);
            }
            Value::Array(items) => items.iter_mut().for_each(strip_seconds),
            _ => {}
        }
    }

    /// The scores of `learner` in `final_scores`' output.
    fn of(scores: &eval::LearnerScores, learner: Learner) -> Option<&Vec<f64>> {
        let at = LEARNERS.iter().position(|l| *l == learner.name()).unwrap();
        scores[at].as_ref()
    }

    /// What `grm learn` evaluated for dataset `id` of species `slug`.
    fn inputs(layout: &Layout, slug: &str, id: &str) -> analysis::ArmInputs {
        let (input, _) = analysis::load_inputs(layout, slug).unwrap();
        let spec = input.datasets.iter().find(|s| s.id == id).unwrap();
        analysis::arm_inputs(&input, spec).unwrap().unwrap()
    }

    /// `final_scores` on the dataset `grm learn` evaluated, for the columns
    /// of `scored`, or of the dataset matrix itself.
    fn final_scores(
        a: &analysis::ArmInputs,
        id: &str,
        cfg: &EvalConfig,
        scored: Option<&BitMatrix>,
    ) -> eval::LearnerScores {
        let scored = scored.unwrap_or(&a.x);
        eval::final_scores(
            id,
            &a.x,
            &a.y,
            &a.lineage,
            &a.duplicates,
            a.min_support,
            cfg,
            scored,
        )
        .unwrap()
        .1
    }

    /// Per saved learner, how many cohort genomes, each read from its FASTA,
    /// get from `model` the score `final_scores` gives its matrix column,
    /// bit for bit, of how many.
    fn replay(
        layout: &Layout,
        slug: &str,
        id: &str,
        cfg: &EvalConfig,
        model: &Model,
    ) -> Vec<(Learner, usize, usize)> {
        let a = inputs(layout, slug, id);
        let scores = final_scores(&a, id, cfg, None);
        let genomes: Vec<_> = a
            .sample_ids
            .iter()
            .map(|g| {
                let fasta = crate::bvbrc::fasta_path(&layout.fasta_dir(), g);
                let genome = model.genome_from_fasta(&fasta).unwrap();
                assert_eq!(&genome.name, g);
                genome
            })
            .collect();
        SAVED
            .into_iter()
            .map(|learner| {
                let Some(want) = of(&scores, learner) else {
                    // A null fit: `grm predict` gives no score, or leaves
                    // the learner out when the report has no final model.
                    let none = if model.learners(&[learner]).is_err() {
                        genomes.len()
                    } else {
                        genomes
                            .iter()
                            .filter(|g| model.predict(g, &[learner])[0].score.is_none())
                            .count()
                    };
                    eprintln!(
                        "replay {}: null fit, {none} of {} genomes get no score",
                        learner.name(),
                        genomes.len()
                    );
                    return (learner, none, genomes.len());
                };
                let equal = genomes
                    .iter()
                    .zip(want)
                    .filter(|(g, w)| {
                        let row = &model.predict(g, &[learner])[0];
                        row.score.map(f64::to_bits) == Some(w.to_bits())
                    })
                    .count();
                eprintln!(
                    "replay {}: {equal} of {} genomes equal",
                    learner.name(),
                    genomes.len()
                );
                (learner, equal, genomes.len())
            })
            .collect()
    }

    /// The report stays as it was, and nothing is fitted again; the saved
    /// forest, boosted model and lasso then give every cohort genome, read
    /// from its FASTA, the score `final_scores` gives its matrix column, bit
    /// for bit; and genomes outside the cohort, with the label block on
    /// either strand, in part or not at all, the score `final_scores` gives a
    /// column of their k-mers' presence, found here by text search.
    #[test]
    fn the_saved_models_score_genomes_as_the_final_models_do() {
        let sp = species();
        let (plain, plain_fits) = sp.learn(false);
        assert!(!sp.saved_dir().exists());
        let (saved, saved_fits) = sp.learn(true);
        assert_eq!(saved.to_string(), plain.to_string());
        assert_eq!(saved_fits, plain_fits);
        assert!(saved_fits[0] >= 1 && saved_fits[1] >= 1, "{saved_fits:?}");

        let model = sp.model();
        assert_eq!(model.learners(&[]).unwrap(), Learner::ALL);
        let cfg = EvalConfig::default();
        for (learner, equal, n) in replay(&sp.layout, SLUG, ID, &cfg, &model) {
            assert_eq!((equal, n), (40, 40), "{}", learner.name());
        }

        let mut rng = ChaCha8Rng::seed_from_u64(29);
        let core = mutate(&mut rng, &sp.core, 0.02);
        let forward = vec![core.clone(), sp.label.clone(), sp.noise[0].clone()];
        let outside = [
            ("forward", forward.clone()),
            (
                "reverse",
                forward.iter().map(|s| reverse_complement(s)).collect(),
            ),
            ("part", vec![core.clone(), sp.label[..60].to_string()]),
            ("none", vec![core]),
        ];
        let bytes = std::fs::read(path(&sp.saved_dir(), ID)).unwrap();
        let sha = crate::research::sha256(&bytes);
        let file: SavedModels = serde_json::from_slice(&bytes).unwrap();
        let mut scored = BitMatrix::with_cols(outside.len());
        let a = inputs(&sp.layout, SLUG, ID);
        for r in 0..a.x.rows {
            let kmer = file.features.iter().find(|f| f.feature as usize == r);
            let mut word = 0u64;
            for (c, (_, contigs)) in outside.iter().enumerate() {
                let found = kmer.is_some_and(|f| {
                    contigs
                        .iter()
                        .any(|s| s.contains(&f.kmer) || s.contains(&reverse_complement(&f.kmer)))
                });
                word |= (found as u64) << c;
            }
            scored.push_row(&[word]);
        }
        let want = final_scores(&a, ID, &cfg, Some(&scored));
        for (c, (name, contigs)) in outside.iter().enumerate() {
            let fasta = sp.layout.root.join(format!("{name}.fna"));
            write_fasta(&fasta, contigs);
            let genome = model.genome_from_fasta(&fasta).unwrap();
            for row in model.predict(&genome, &SAVED) {
                let w = of(&want, row.learner).unwrap()[c];
                assert_eq!(
                    row.score.map(f64::to_bits),
                    Some(w.to_bits()),
                    "{name} {}",
                    row.learner.name()
                );
                let call = if w >= 0.5 { "resistant" } else { "susceptible" };
                assert_eq!(row.call, Some(call), "{name}");
                assert_eq!(row.contract, crate::predict::CONTRACT_SAVED);
                assert_eq!(row.models_sha256.as_deref(), Some(sha.as_str()));
                eprintln!("outside {name} {}: score {w}, {call}", row.learner.name());
            }
        }
    }

    /// Every saved k-mer is one of its row's, with the row's k-mer count; a
    /// listed feature's is the report's, and an unlisted one's is the k-mer
    /// `annotate` gives it when asked for the unlisted features.
    #[test]
    fn every_saved_kmer_is_its_rows_and_an_unlisted_one_is_annotates() {
        let sp = species();
        sp.learn(true);
        let (report, saved) = sp.files();
        let file: SavedModels = serde_json::from_value(saved).unwrap();
        let (input, _) = analysis::load_inputs(&sp.layout, SLUG).unwrap();
        let a = inputs(&sp.layout, SLUG, ID);
        let resistant: Vec<bool> = (0..a.y.len()).map(|i| a.y.contains(i)).collect();
        let ds =
            crate::matrix::Dataset::project(&input.matrix, a.columns, &resistant, a.min_support);
        assert!((0..a.x.rows).all(|r| ds.x.row(r) == a.x.row(r)));
        let space = crate::dna::KmerSpace::new(K);
        for f in &file.features {
            let row: Vec<u64> = ds
                .patterns_of(f.feature as usize)
                .iter()
                .flat_map(|&p| input.matrix.kmers_of(p as usize).iter().copied())
                .collect();
            assert_eq!(row.len(), f.n_kmers);
            assert!(row.contains(&space.mix(space.canonical(&f.kmer).unwrap())));
        }
        let listed: BTreeMap<u64, &Value> = report["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| (f["feature"].as_u64().unwrap(), f))
            .collect();
        let unlisted: BTreeSet<u32> = file
            .features
            .iter()
            .filter(|f| !listed.contains_key(&u64::from(f.feature)))
            .map(|f| f.feature)
            .collect();
        assert!(!unlisted.is_empty() && unlisted.len() < file.features.len());
        let client = crate::bvbrc::Client::new();
        let notes = crate::annotate::annotate(
            &sp.layout,
            &client,
            &input.matrix,
            &ds,
            &unlisted,
            None,
            &input.contigs,
        )
        .unwrap();
        let kmer: BTreeMap<u32, &str> = file
            .features
            .iter()
            .map(|f| (f.feature, f.kmer.as_str()))
            .collect();
        assert_eq!(notes.len(), unlisted.len());
        for note in &notes {
            assert_eq!(kmer[&note.feature], note.kmer);
        }
        for f in &file.features {
            if let Some(l) = listed.get(&u64::from(f.feature)) {
                assert_eq!(
                    (l["kmer"].as_str(), l["n_kmers"].as_u64()),
                    (Some(f.kmer.as_str()), Some(f.n_kmers as u64))
                );
            }
        }
    }

    /// A saved file that is not the report's own is refused before anything
    /// is scored, naming the learner and a count and no k-mer.
    #[test]
    fn a_saved_file_that_is_not_the_reports_own_is_refused() {
        let sp = species();
        sp.learn(true);
        let (report, saved) = sp.files();
        assert!(sp.attach(&report, &saved).is_ok());
        let kmers: Vec<&str> = saved["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f["kmer"].as_str().unwrap())
            .collect();
        let listed: Vec<u64> = report["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f["feature"].as_u64().unwrap())
            .collect();
        let at_listed = saved["features"]
            .as_array()
            .unwrap()
            .iter()
            .position(|f| listed.contains(&f["feature"].as_u64().unwrap()))
            .unwrap();
        let refused = |edit_saved: &dyn Fn(&mut Value), edit_report: &dyn Fn(&mut Value)| {
            let (mut r, mut s) = (report.clone(), saved.clone());
            edit_saved(&mut s);
            edit_report(&mut r);
            let err = sp.attach(&r, &s).err().expect("refused");
            assert!(
                err.contains("the saved models are refused for the report of"),
                "{err}"
            );
            for kmer in &kmers {
                assert!(!err.contains(kmer), "{err}");
            }
            err
        };
        let file = |edit: &dyn Fn(&mut Value)| refused(edit, &|_| {});
        let weights = saved["lasso"]["coef"].as_array().unwrap().len();
        let outside_lasso = saved["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f["feature"].as_u64().unwrap())
            .find(|f| {
                !saved["lasso"]["coef"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|c| c[0].as_u64() == Some(*f))
            })
            .unwrap();
        let (n_forest, n_gbt) = (
            saved["forest"].as_array().unwrap().len(),
            saved["gbt"]["trees"].as_array().unwrap().len(),
        );
        let lasso_weights = format!(
            "lasso: the saved model differs in 1 of the report's {weights} weights and in 0 of its intercept and lambda"
        );
        let (broken_forest, broken_gbt) = (
            format!("rf: 1 of its {n_forest} trees are not trees"),
            format!("gbt: 1 of its {n_gbt} trees are not trees"),
        );
        for (edit, want) in [
            (
                &(|s: &mut Value| s["format"] = json!("grm-models-0")) as &dyn Fn(&mut Value),
                "its format is not grm-models-1",
            ),
            (
                &|s| s["dataset"] = json!("madeup_species__othermycin"),
                "another dataset than the report",
            ),
            (
                &|s| s["evaluation_revision"] = json!(13),
                "another evaluation revision",
            ),
            (&|s| s["seed"] = json!(43), "another seed"),
            (&|s| s["learner_seed"] = json!(5), "another learner seed"),
            (
                &|s| s["input_fingerprint"] = json!("0000000000000000"),
                "another input fingerprint",
            ),
            (&|s| s["k"] = json!(K + 2), "another k than"),
            (
                &|s| {
                    let g = &mut s["forest"][0]["nodes"][0]["split"]["gain"];
                    *g = json!(g.as_f64().unwrap() * 2.0);
                },
                "rf: the saved model gives ",
            ),
            (
                &|s| {
                    let g = &mut s["gbt"]["trees"][0]["nodes"][0]["gain"];
                    *g = json!(g.as_f64().unwrap() * 2.0);
                },
                "gbt: the saved model gives ",
            ),
            (
                &|s| {
                    let i = &mut s["lasso"]["intercept"];
                    *i = json!(i.as_f64().unwrap() + 1.0);
                },
                "differs in 0 of the report's",
            ),
            (
                &|s| s["lasso"]["lambda"] = json!(12.5),
                "and in 1 of its intercept and lambda",
            ),
            (
                &|s| {
                    let w = &mut s["lasso"]["coef"][0][1];
                    *w = json!(w.as_f64().unwrap() * 2.0);
                },
                "lasso: the saved model differs in 1 of the report's",
            ),
            (
                &|s| s["lasso"] = Value::Null,
                "lasso: the saved file holds 0 final lasso, the report 1",
            ),
            // A weight more or fewer at the end of the list.
            (
                &|s| {
                    s["lasso"]["coef"].as_array_mut().unwrap().pop();
                },
                lasso_weights.as_str(),
            ),
            (
                &|s| {
                    let coef = s["lasso"]["coef"].as_array_mut().unwrap();
                    coef.push(json!([outside_lasso, 0.25]));
                },
                lasso_weights.as_str(),
            ),
            // Tree links that loop back to the root or leave the tree.
            (
                &|s| s["forest"][0]["nodes"][0]["split"]["present"] = json!(0),
                broken_forest.as_str(),
            ),
            (
                &|s| s["forest"][0]["nodes"][0]["split"]["absent"] = json!(1_000_000),
                broken_forest.as_str(),
            ),
            (
                &|s| s["gbt"]["trees"][0]["nodes"][0]["present"] = json!(0),
                broken_gbt.as_str(),
            ),
            (
                &|s| s["gbt"]["trees"][0]["nodes"][0]["absent"] = json!(1_000_000),
                broken_gbt.as_str(),
            ),
            (
                &|s| {
                    s["features"].as_array_mut().unwrap().remove(0);
                },
                "1 have no saved k-mer",
            ),
            (
                &|s| {
                    let first = s["features"][0].clone();
                    s["features"].as_array_mut().unwrap().push(first);
                },
                "1 are listed twice and 0 are used by no saved model",
            ),
            (
                &|s| {
                    let mut extra = s["features"][0].clone();
                    extra["feature"] = json!(1_000_000);
                    s["features"].as_array_mut().unwrap().push(extra);
                },
                "0 are listed twice and 1 are used by no saved model",
            ),
            (
                &|s| s["features"][0]["kmer"] = json!("ACGTNACGTACGTAC"),
                "1 a saved k-mer that is not 15 ACGT letters",
            ),
            (
                &|s| {
                    s["features"][at_listed]["kmer"] =
                        s["features"][(at_listed + 1) % kmers.len()]["kmer"].clone()
                },
                "and 1 another k-mer or k-mer count than the report lists",
            ),
            (
                &|s| {
                    let n = &mut s["features"][at_listed]["n_kmers"];
                    *n = json!(n.as_u64().unwrap() + 1);
                },
                "and 1 another k-mer or k-mer count than the report lists",
            ),
        ] {
            let err = file(edit);
            assert!(err.contains(want), "{want}: {err}");
        }
        let err = refused(&|_| {}, &|r| {
            r.as_object_mut().unwrap().remove("eval_config");
        });
        assert!(err.contains("the report records no eval_config"), "{err}");
        let err = refused(&|_| {}, &|r| {
            r["models"]["rf_importance"][0]["weight"] = json!(0.5)
        });
        let n = report["models"]["rf_importance"].as_array().unwrap().len();
        let want = format!("rf: the saved model gives 1 of the report's {n} importances otherwise");
        assert!(err.contains(&want), "{err}");
    }

    /// A boosted model with no tree and a lasso with no weight call nothing
    /// and score nothing; a forest score of exactly CALL_CUTOFF is a
    /// resistant call, and the score just below it a susceptible one.
    #[test]
    fn null_saved_models_call_nothing_and_a_cutoff_score_calls_resistant() {
        let sp = species();
        sp.learn(true);
        let (report, saved) = sp.files();
        let fasta = crate::bvbrc::fasta_path(&sp.layout.fasta_dir(), "mk000");
        let rows = |report: &Value, saved: &Value| {
            let model = sp.attach(report, saved).unwrap();
            model.predict(&model.genome_from_fasta(&fasta).unwrap(), &SAVED)
        };
        let file: SavedModels = serde_json::from_value(saved.clone()).unwrap();
        assert!(file.lasso.as_ref().unwrap().intercept != 0.0);

        // The logistic objective's base is 0 under balanced weights, and a
        // report holds no base: a file's base of 0.75 is added to the trees'
        // sum as `gbt_scores` adds it, for this genome's matrix column.
        assert_eq!(file.gbt.base, 0.0);
        let a = inputs(&sp.layout, SLUG, ID);
        let at = a.sample_ids.iter().position(|g| g == "mk000").unwrap();
        let mut column = BitMatrix::with_cols(1);
        for r in 0..a.x.rows {
            column.push_row(&[a.x.get(r, at) as u64]);
        }
        let mut s = saved.clone();
        s["gbt"]["base"] = json!(0.75);
        let mut g = file.gbt.clone();
        g.base = 0.75;
        let want = eval::gbt_scores(&g, &column).unwrap()[0];
        let plain = eval::gbt_scores(&file.gbt, &column).unwrap()[0];
        assert!(want != plain);
        assert_eq!(
            rows(&report, &s)[1].score.map(f64::to_bits),
            Some(want.to_bits())
        );

        let mut r = report.clone();
        r["models"]["gbt_importance"] = json!([]);
        r["models"]["lasso"]["coef"] = json!([]);
        let s = trimmed(&saved, |f| {
            f.gbt.trees.clear();
            f.lasso.as_mut().unwrap().coef.clear();
        });
        let out = rows(&r, &s);
        assert!(out[0].score.is_some() && out[0].call.is_some());
        for row in &out[1..] {
            assert_eq!(
                (row.call, row.score),
                (None, None),
                "{}",
                row.learner.name()
            );
            assert!(row.features.is_empty());
        }

        for (value, call) in [
            (crate::predict::CALL_CUTOFF, "resistant"),
            (
                f64::from_bits(crate::predict::CALL_CUTOFF.to_bits() - 1),
                "susceptible",
            ),
        ] {
            let mut r = report.clone();
            r["models"]["rf_importance"] = json!([]);
            let leaf =
                json!({"value": value, "n": 40, "n_resistant": 16, "depth": 0, "split": null});
            let s = trimmed(&saved, |f| {
                f.forest = vec![serde_json::from_value(json!({"nodes": [leaf]})).unwrap()]
            });
            let out = rows(&r, &s);
            assert_eq!((out[0].score, out[0].call), (Some(value), Some(call)));
            assert!(out[0].features.is_empty());
        }
    }

    /// A dataset that falls short of its class minimum loses its saved
    /// file, as it loses its report.
    #[test]
    fn a_dataset_left_with_too_few_labels_loses_its_saved_file() {
        let sp = species();
        sp.learn(true);
        let saved = path(&sp.saved_dir(), ID);
        assert!(saved.exists() && sp.report().exists());
        let specs = sp.layout.curated().join("datasets.json");
        let mut spec: Value = serde_json::from_slice(&std::fs::read(&specs).unwrap()).unwrap();
        spec[0]["min_class"] = json!(100);
        std::fs::write(&specs, spec.to_string()).unwrap();
        let run = || {
            analysis::analyze_species(&sp.layout, SLUG, &[], true, &EvalConfig::default()).unwrap()
        };
        assert!(with_dir(&sp.saved_dir(), run).is_empty());
        assert!(!saved.exists() && !sp.report().exists());
    }

    /// The case the file is for: a lasso of more than 30 weights, which the
    /// report lists in part, so that from the report alone `grm predict`
    /// leaves it out. With the file, the lasso, including weights on
    /// features no tree uses, is applied and gives every cohort genome the
    /// final lasso's score bit for bit, as the forest and boosted model do.
    #[test]
    fn a_lasso_the_report_lists_in_part_is_applied_from_the_file() {
        let sp = wide_species();
        let cfg = wide();
        sp.learn_with(true, &cfg);
        let (report, saved) = sp.files();
        let file: SavedModels = serde_json::from_value(saved).unwrap();
        let coef = &file.lasso.as_ref().unwrap().coef;
        let listed: BTreeSet<u64> = report["features"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f["feature"].as_u64().unwrap())
            .collect();
        let unlisted = coef
            .iter()
            .filter(|c| !listed.contains(&u64::from(c.0)))
            .count();
        let in_trees: BTreeSet<u32> = forest_features(&file.forest)
            .into_iter()
            .chain(gbt_features(&file.gbt))
            .collect();
        let lasso_alone = coef.iter().filter(|c| !in_trees.contains(&c.0)).count();
        eprintln!(
            "lasso: {} weights, {unlisted} on unlisted features, {lasso_alone} on features no tree uses",
            coef.len()
        );
        assert!(coef.len() > 30 && unlisted > 0 && lasso_alone > 0);

        let plain = Model::load(&sp.report()).unwrap();
        assert_eq!(plain.learners(&[]).unwrap(), [Learner::Scm, Learner::Cart]);
        assert!(plain.learners(&[Learner::Lasso]).is_err());
        let model = sp.model();
        assert_eq!(model.learners(&[]).unwrap(), Learner::ALL);
        for (learner, equal, n) in replay(&sp.layout, SLUG, ID, &cfg, &model) {
            assert_eq!((equal, n), (160, 160), "{}", learner.name());
        }
    }

    /// The forest's trees are summed in the file's order: 3 one-leaf trees
    /// whose values add to other bits in the reverse order give the mean
    /// `Forest::predict` gives them in file order.
    #[test]
    fn the_forest_is_read_in_the_files_tree_order() {
        let sp = species();
        sp.learn(true);
        let (report, saved) = sp.files();
        let mut r = report.clone();
        r["models"]["rf_importance"] = json!([]);
        let trees: Vec<Tree> = [0.1, 0.2, 0.3]
            .iter()
            .map(|v| {
                let leaf =
                    json!({"value": v, "n": 40, "n_resistant": 16, "depth": 0, "split": null});
                serde_json::from_value(json!({ "nodes": [leaf] })).unwrap()
            })
            .collect();
        let column = BitMatrix::with_cols(1);
        let mean = |trees: Vec<Tree>| Forest { trees }.predict(&column)[0];
        let want = mean(trees.clone());
        let reversed = mean(trees.iter().rev().cloned().collect());
        assert_ne!(want.to_bits(), reversed.to_bits());
        let s = trimmed(&saved, |f| f.forest = trees);
        let model = sp.attach(&r, &s).unwrap();
        let fasta = crate::bvbrc::fasta_path(&sp.layout.fasta_dir(), "mk000");
        let genome = model.genome_from_fasta(&fasta).unwrap();
        let row = &model.predict(&genome, &[Learner::Rf])[0];
        assert_eq!(row.score.map(f64::to_bits), Some(want.to_bits()));
    }

    /// `replay` on a data root `grm learn --save-models` has run on, named
    /// by GRM_SAVED_REPLAY as "<data root> <species> <dataset> <saved models
    /// dir>". Run it on made-up roots alone.
    #[test]
    #[ignore = "GRM_SAVED_REPLAY=\"<root> <species> <dataset> <dir>\" cargo test --release --lib saved_models::tests::replay_a_learned_data_root -- --ignored --nocapture"]
    fn replay_a_learned_data_root() {
        let named = std::env::var("GRM_SAVED_REPLAY").expect("set GRM_SAVED_REPLAY");
        let [root, slug, id, dir] = named.split(' ').collect::<Vec<_>>()[..] else {
            panic!("GRM_SAVED_REPLAY names a root, a species, a dataset and a folder")
        };
        let layout = Layout::new(root);
        let report = layout.results_dir(slug).join(format!("{id}.json"));
        let mut model = Model::load(&report).unwrap();
        model.attach_saved(&path(Path::new(dir), id)).unwrap();
        let published: Value = serde_json::from_slice(&std::fs::read(&report).unwrap()).unwrap();
        let c = &published["eval_config"];
        let cfg = EvalConfig {
            screened_features: c["screened_features"].as_u64().unwrap() as usize,
            seed: c["seed"].as_u64().unwrap(),
            learner_seed: c["learner_seed"].as_u64(),
            ..EvalConfig::default()
        };
        assert_eq!(
            &serde_json::to_value(&cfg).unwrap(),
            c,
            "a plain run's settings"
        );
        for (learner, equal, n) in replay(&layout, slug, id, &cfg, &model) {
            assert_eq!(equal, n, "{}", learner.name());
        }
    }
}
