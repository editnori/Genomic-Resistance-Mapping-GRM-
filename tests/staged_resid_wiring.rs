//! End-to-end CLI integration and planted-fault tests for `grm learn`
//! `--exp-settings` + `--exp-inputs` + `--exp-study-file` / `genomes.jsonl`
//! study plumbing into `staged_resid`.
//!
//! All cohorts, k-mer matrices, AMRFinderPlus tables, and BioProject labels
//! here are SYNTHETIC.

use grm::bits::{BitMatrix, Bits};
use grm::bvbrc::GenomeRecord;
use grm::cluster::Lineages;
use grm::curate::{Call, DatasetSpec, Phenotype};
use grm::fasta::SeqStats;
use grm::layout::{Layout, ensure_parent};
use grm::matrix::{FeatureMatrix, MatrixSummary};
use grm::species::{self, CountSummary, Counted, Structure};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::path::{Path, PathBuf};
use std::process::Command;

const SLUG: &str = "fixture";
const DATASET: &str = "fixture__meropenem";
const PROGRAM_HEADER: &str = "Protein id\tContig id\tStart\tStop\tStrand\tElement symbol\tElement name\tScope\tType\tSubtype\tClass\tSubclass\tMethod\tTarget length\tReference sequence length\t% Coverage of reference\t% Identity to reference\tAlignment length\tClosest reference accession\tClosest reference name\tHMM accession\tHMM description";

struct SyntheticCliFixture {
    data_root: PathBuf,
    tables_dir: PathBuf,
    fold_file: PathBuf,
    genomes: Vec<String>,
}

/// Builds a synthetic species data root on disk with 640 genomes across 4
/// studies (160 genomes/study) and 16 lineages (each lineage spanning all 4
/// studies):
/// - AMRFinderPlus tables carry 2 concepts (`blaSYN_A` causes baseline
///   resistance; `blaSYN_B` is inert), so `k31-program` puts them at rows 0..2.
/// - K31 matrix row 0 (combined row 2) is a true multi-study within-lineage
///   variant replicated across all 4 studies.
/// - K31 matrix row 1 (combined row 3) is a single-study mirage confined to
///   study 0 (present across multiple lineages inside study 0).
/// - K31 matrix rows 2..32 (combined rows 4..34) are random noise.
fn build_cli_fixture(dir: &Path, include_bioprojects: bool) -> SyntheticCliFixture {
    let n = 640usize;
    let mut rng = ChaCha8Rng::seed_from_u64(20261213);
    let genomes: Vec<String> = (0..n).map(|i| format!("syncli_{i:04}")).collect();
    let kset_digests: Vec<String> = genomes.iter().map(|g| format!("kset_{g}")).collect();
    let studies: Vec<usize> = (0..n).map(|i| i / 160).collect();
    let lineages: Vec<u32> = (0..n).map(|i| (i % 16) as u32).collect();

    let concept_a: Vec<bool> = (0..n).map(|_| rng.random_bool(0.28)).collect();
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

    let data_root = dir.join("data");
    let layout = Layout::new(&data_root);
    let matrix = FeatureMatrix {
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
        kmers: (0x200..0x200 + rows as u64).collect(),
    };
    matrix.save(&layout.matrix_dir(SLUG)).unwrap();

    let sp_dir = layout.species_dir(SLUG);
    std::fs::create_dir_all(&sp_dir).unwrap();
    std::fs::write(sp_dir.join("genomes.txt"), genomes.join("\n") + "\n").unwrap();
    let fasta_dir = layout.fasta_dir();
    std::fs::create_dir_all(&fasta_dir).unwrap();
    for g in &genomes {
        std::fs::write(fasta_dir.join(format!("{g}.fna.gz")), b"").unwrap();
    }

    let counted = CountSummary {
        k: 31,
        genomes: genomes
            .iter()
            .zip(&kset_digests)
            .map(|(g, digest)| Counted {
                genome_id: g.clone(),
                n_kmers: 0,
                stats: SeqStats {
                    contigs: 40,
                    ..Default::default()
                },
                catalog_version: String::new(),
                kset_digest: Some(digest.clone()),
                sketch: Some(vec![]),
                genes: vec![],
            })
            .collect(),
        missing_fasta: vec![],
        failed: vec![],
        pending: vec![],
    };
    std::fs::write(
        sp_dir.join("counted.json"),
        serde_json::to_vec(&counted).unwrap(),
    )
    .unwrap();

    let structure = Structure {
        genomes: genomes.clone(),
        k: 31,
        kset_digests,
        lineages: Lineages {
            threshold: 0.005,
            labels: lineages.clone(),
            n_clusters: 16,
            largest_share: 40.0 / n as f64,
        },
        merges: vec![],
        leaf_order: vec![],
        coords: vec![],
        nearest: vec![],
        sketch_size: species::SKETCH,
    };
    std::fs::write(
        sp_dir.join("structure.json"),
        serde_json::to_vec(&structure).unwrap(),
    )
    .unwrap();

    std::fs::create_dir_all(layout.curated()).unwrap();
    let spec = DatasetSpec {
        id: DATASET.into(),
        species: "Fixture species".into(),
        species_slug: SLUG.into(),
        antibiotic: "meropenem".into(),
        drug_class: "carbapenem".into(),
        breakpoint: None,
        n_resistant: resistant.iter().filter(|&&r| r).count(),
        n_susceptible: resistant.iter().filter(|&&r| !r).count(),
        n_intermediate: 0,
        n_with_mic: 0,
        n_labels_from_mic: 0,
        min_class: 25,
        selection: None,
    };
    std::fs::write(
        layout.curated().join("datasets.json"),
        serde_json::to_vec(&vec![spec]).unwrap(),
    )
    .unwrap();

    let pheno_lines: Vec<String> = genomes
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let call = if resistant[i] { Call::R } else { Call::S };
            let p = Phenotype {
                genome_id: g.clone(),
                species: "Fixture species".into(),
                antibiotic: "meropenem".into(),
                reported: Some(call),
                conflict: false,
                label: Some(call),
                label_from_mic: false,
                mic: None,
                mic_spread: 0,
                methods: Vec::new(),
                standards: Vec::new(),
                n_records: 1,
                public_mic_call: None,
                public_mic_atu: None,
                public_mic_status: None,
            };
            serde_json::to_string(&p).unwrap()
        })
        .collect();
    std::fs::write(
        layout.curated().join("phenotypes.jsonl"),
        pheno_lines.join("\n") + "\n",
    )
    .unwrap();

    let genome_lines: Vec<String> = genomes
        .iter()
        .enumerate()
        .map(|(i, g)| {
            let rec = GenomeRecord {
                genome_id: g.clone(),
                bioproject_accession: include_bioprojects
                    .then(|| format!("PRJNA_CLI_{}", studies[i])),
                ..Default::default()
            };
            serde_json::to_string(&rec).unwrap()
        })
        .collect();
    ensure_parent(&layout.genomes()).unwrap();
    std::fs::write(layout.genomes(), genome_lines.join("\n") + "\n").unwrap();

    let tables_dir = dir.join("program_tables");
    std::fs::create_dir_all(&tables_dir).unwrap();
    let make_row = |sym: &str| {
        format!(
            "NA\tc1\t1\t90\t+\t{sym}\tsynthetic\tcore\tAMR\tAMR\tBETA-LACTAM\tCARBAPENEM\tEXACTX\t30\t30\t100.00\t100.00\t30\tNA\tsynthetic\tNA\tNA"
        )
    };
    for (i, id) in genomes.iter().enumerate() {
        let mut text = String::from(PROGRAM_HEADER);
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

    let mut test_folds = vec![Vec::new(), Vec::new()];
    for (i, id) in genomes.iter().enumerate() {
        test_folds[usize::from(lineages[i] >= 8)].push(id.clone());
    }
    let fold_file = dir.join("folds.json");
    let fold_doc = serde_json::json!({
        "format": "grm-fold-file-v1",
        "dataset": DATASET,
        "scheme": "lineage-two",
        "test": test_folds,
        "train": [],
        "unused": [],
    });
    std::fs::write(&fold_file, serde_json::to_vec(&fold_doc).unwrap()).unwrap();

    SyntheticCliFixture {
        data_root,
        tables_dir,
        fold_file,
        genomes,
    }
}

fn write_auto_settings(path: &Path) {
    let doc = serde_json::json!({
        "format": "grm-c5-settings-1",
        "seed": 42,
        "tuning": "lineage",
        "trials": [{
            "id": 0,
            "learners": {
                "staged_resid": {
                    "concept_rows": "auto",
                    "guardrail_policy": "zero_recall_regression",
                    "near_tie_threshold": 0.8
                }
            }
        }]
    });
    std::fs::write(path, serde_json::to_vec(&doc).unwrap()).unwrap();
}

fn run_grm(data_root: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_grm"))
        .arg("--data")
        .arg(data_root)
        .args(args)
        .output()
        .expect("run grm binary")
}

#[test]
fn cli_exp_settings_with_k31_program_and_bioprojects_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let fx = build_cli_fixture(dir.path(), true);
    let settings = dir.path().join("settings.json");
    write_auto_settings(&settings);
    let out = dir.path().join("out");

    let output = run_grm(
        &fx.data_root,
        &[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fx.fold_file.to_str().unwrap(),
            "--fold-out",
            out.to_str().unwrap(),
            "--force",
            "--exp-settings",
            settings.to_str().unwrap(),
            "--exp-inputs",
            "k31-program",
            "--exp-program-tables",
            fx.tables_dir.to_str().unwrap(),
        ],
    );
    assert!(
        output.status.success(),
        "grm learn failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );

    let inputs_path = out.join(format!("{DATASET}.lineage-two.inputs.json"));
    let inputs_raw = std::fs::read_to_string(&inputs_path).unwrap();
    assert!(
        !inputs_raw.contains("syncli_"),
        "inputs.json leaked a genome id"
    );
    let inputs: serde_json::Value = serde_json::from_str(&inputs_raw).unwrap();
    assert_eq!(inputs["arm"], "k31-program");
    assert_eq!(inputs["program_rows"], 2);
    assert_eq!(inputs["arm_rows"], 34);

    let trial_path = out.join(format!("{DATASET}.lineage-two.t0.json"));
    let trial_raw = std::fs::read_to_string(&trial_path).unwrap();
    assert!(
        !trial_raw.contains("syncli_"),
        "trial result leaked a genome id"
    );
    let trial: serde_json::Value = serde_json::from_str(&trial_raw).unwrap();
    assert_eq!(trial["evaluation_revision"], 14);
    let arm = &trial["learners"][0];
    assert_eq!(arm["learner"], "staged_resid");
    assert_eq!(arm["status"], "ok", "{arm}");
    let reports = arm["staged_resid"].as_array().unwrap();
    assert_eq!(reports.len(), 2);
    for r in reports {
        assert!(r["stage1_complexity"].as_u64().unwrap() > 0, "{r}");
        let known = r["known_concept"].as_array().unwrap();
        assert!(!known.is_empty(), "Stage 1 must report known concepts: {r}");
        assert!(
            known.iter().all(|k| k["feature_id"].as_u64().unwrap() < 2),
            "known concepts must come from program rows 0..2: {known:?}"
        );

        let bundles = r["candidate_bundle"].as_array().unwrap();
        assert!(
            bundles.iter().any(|b| b["members"]
                .as_array()
                .unwrap()
                .iter()
                .any(|m| m["feature_id"] == 2)
                && b["gate_audit"]["carrier_studies"].as_u64().unwrap() >= 2
                && b["gate_audit"]["concordant_studies"].as_u64().unwrap() >= 2),
            "true multi-study variant (row 2) must pass all gates: {bundles:?}"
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
fn cli_exp_study_file_quarantines_mirage_and_single_study_fallback_control() {
    let dir = tempfile::tempdir().unwrap();
    // genomes.jsonl has NO bioproject_accession.
    let fx = build_cli_fixture(dir.path(), false);
    let settings = dir.path().join("settings.json");
    write_auto_settings(&settings);

    // 1. Control without --exp-study-file: single-study fallback does not emit single_study_mirage.
    let out_none = dir.path().join("out_none");
    let res_none = run_grm(
        &fx.data_root,
        &[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fx.fold_file.to_str().unwrap(),
            "--fold-out",
            out_none.to_str().unwrap(),
            "--force",
            "--exp-settings",
            settings.to_str().unwrap(),
            "--exp-inputs",
            "k31-program",
            "--exp-program-tables",
            fx.tables_dir.to_str().unwrap(),
        ],
    );
    assert!(
        res_none.status.success(),
        "control failed: {}",
        String::from_utf8_lossy(&res_none.stderr)
    );
    let trial_none: serde_json::Value = serde_json::from_slice(
        &std::fs::read(out_none.join(format!("{DATASET}.lineage-two.t0.json"))).unwrap(),
    )
    .unwrap();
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
            "without study IDs, single_study_mirage must not fire: {r}"
        );
    }

    // 2. External TSV --exp-study-file: mirage (row 3) is quarantined and true variant (row 2) passes.
    let study_tsv = dir.path().join("studies.tsv");
    let mut tsv = String::from("genome_id\tstudy\n");
    for (i, id) in fx.genomes.iter().enumerate() {
        tsv.push_str(&format!("{id}\tTSV_STUDY_{}\n", i / 160));
    }
    std::fs::write(&study_tsv, tsv).unwrap();

    // 3. External JSONL --exp-study-file: same behavior.
    let study_jsonl = dir.path().join("studies.jsonl");
    let jsonl_lines: Vec<String> = fx
        .genomes
        .iter()
        .enumerate()
        .map(|(i, id)| {
            serde_json::json!({
                "genome_id": id,
                "bioproject_accession": format!("JSONL_STUDY_{}", i / 160)
            })
            .to_string()
        })
        .collect();
    std::fs::write(&study_jsonl, jsonl_lines.join("\n") + "\n").unwrap();

    for (tag, study_path) in [("tsv", &study_tsv), ("jsonl", &study_jsonl)] {
        let out = dir.path().join(format!("out_{tag}"));
        let res = run_grm(
            &fx.data_root,
            &[
                "learn",
                "--species",
                SLUG,
                "--fold-file",
                fx.fold_file.to_str().unwrap(),
                "--fold-out",
                out.to_str().unwrap(),
                "--force",
                "--exp-settings",
                settings.to_str().unwrap(),
                "--exp-inputs",
                "k31-program",
                "--exp-program-tables",
                fx.tables_dir.to_str().unwrap(),
                "--exp-study-file",
                study_path.to_str().unwrap(),
            ],
        );
        assert!(
            res.status.success(),
            "{tag} run failed: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        let trial: serde_json::Value = serde_json::from_slice(
            &std::fs::read(out.join(format!("{DATASET}.lineage-two.t0.json"))).unwrap(),
        )
        .unwrap();
        for r in trial["learners"][0]["staged_resid"].as_array().unwrap() {
            assert!(
                r["candidate_bundle"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|b| b["members"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|m| m["feature_id"] == 2)),
                "{tag}: true multi-study variant (row 2) must pass: {r}"
            );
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
                "{tag}: single-study mirage (row 3) must be quarantined: {r}"
            );
        }
    }

    // 4. Non-overlapping --exp-study-file exits non-zero naming the overlap failure.
    let bad_study = dir.path().join("bad_studies.tsv");
    std::fs::write(&bad_study, "genome_id\tstudy\nunknown_genome\tS0\n").unwrap();
    let out_bad = dir.path().join("out_bad");
    let res_bad = run_grm(
        &fx.data_root,
        &[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fx.fold_file.to_str().unwrap(),
            "--fold-out",
            out_bad.to_str().unwrap(),
            "--force",
            "--exp-settings",
            settings.to_str().unwrap(),
            "--exp-study-file",
            bad_study.to_str().unwrap(),
        ],
    );
    assert!(!res_bad.status.success());
    let stderr = String::from_utf8_lossy(&res_bad.stderr);
    assert!(
        stderr.contains("matches 0 of"),
        "unexpected stderr: {stderr}"
    );
}

#[test]
fn cli_exp_settings_with_program_only_and_plain_k31_auto_concept_rows() {
    let dir = tempfile::tempdir().unwrap();
    let fx = build_cli_fixture(dir.path(), true);
    let settings = dir.path().join("settings.json");
    write_auto_settings(&settings);

    // 1. `--exp-inputs program` + `"concept_rows": "auto"`: all rows go to Stage 1,
    // Stage 2 has 0 residual rows.
    let out_prog = dir.path().join("out_program");
    let res_prog = run_grm(
        &fx.data_root,
        &[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fx.fold_file.to_str().unwrap(),
            "--fold-out",
            out_prog.to_str().unwrap(),
            "--force",
            "--exp-settings",
            settings.to_str().unwrap(),
            "--exp-inputs",
            "program",
            "--exp-program-tables",
            fx.tables_dir.to_str().unwrap(),
        ],
    );
    assert!(
        res_prog.status.success(),
        "program arm failed: {}",
        String::from_utf8_lossy(&res_prog.stderr)
    );
    let trial_prog: serde_json::Value = serde_json::from_slice(
        &std::fs::read(out_prog.join(format!("{DATASET}.lineage-two.t0.json"))).unwrap(),
    )
    .unwrap();
    for r in trial_prog["learners"][0]["staged_resid"]
        .as_array()
        .unwrap()
    {
        assert!(r["stage1_complexity"].as_u64().unwrap() > 0, "{r}");
        assert!(!r["known_concept"].as_array().unwrap().is_empty(), "{r}");
        assert_eq!(r["stage2_trees"], 0, "{r}");
        assert!(r["candidate_bundle"].as_array().unwrap().is_empty(), "{r}");
    }

    // 2. Plain K31 (no `--exp-inputs`) + `"concept_rows": "auto"`: resolves to 0,
    // so Stage 1 is empty and Stage 2 runs on K31 rows alone.
    let out_k31 = dir.path().join("out_k31");
    let res_k31 = run_grm(
        &fx.data_root,
        &[
            "learn",
            "--species",
            SLUG,
            "--fold-file",
            fx.fold_file.to_str().unwrap(),
            "--fold-out",
            out_k31.to_str().unwrap(),
            "--force",
            "--exp-settings",
            settings.to_str().unwrap(),
        ],
    );
    assert!(
        res_k31.status.success(),
        "plain K31 arm failed: {}",
        String::from_utf8_lossy(&res_k31.stderr)
    );
    let trial_k31: serde_json::Value = serde_json::from_slice(
        &std::fs::read(out_k31.join(format!("{DATASET}.lineage-two.t0.json"))).unwrap(),
    )
    .unwrap();
    for r in trial_k31["learners"][0]["staged_resid"].as_array().unwrap() {
        assert_eq!(r["stage1_complexity"], 0, "{r}");
        assert!(r["known_concept"].as_array().unwrap().is_empty(), "{r}");
        // True multi-study K31 variant (row 0 with concept_rows = 0) passes,
        // single-study mirage (row 1) is quarantined by genomes.jsonl bioprojects.
        assert!(
            r["quarantined"]
                .as_array()
                .unwrap()
                .iter()
                .any(|q| q["representative"] == 1
                    && q["gate_audit"]["quarantine_reasons"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|reason| reason == "single_study_mirage")),
            "plain K31 with genomes.jsonl bioprojects must still quarantine row 1: {r}"
        );
    }
}
