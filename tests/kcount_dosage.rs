// All inputs in this file are made up (synthetic); none comes from a real genome or sample.
//! Integration and CLI tests for modality-verified core-panel dosage
//! extraction (`grm kcount dosage`), training-fold core-panel construction
//! (`grm kcount build-core-panel`), and dosage matrix export
//! (`grm kcount matrix-export --mode dosage`).

use grm::dna::KmerSpace;
use grm::kcount::dosage::{
    CorePanel, CorePanelBuildConfig, DosageConfig, DosageQcVector, DosageStatus, InputType,
    TargetPanel, build_training_fold_core_panel, compute_panel_sha256, extract_sample_dosage,
    load_qc_metrics,
};
use grm::kcount::format::{DEFAULT_SAMPLE_NAME, InputModality, write_gr_kset, write_ktab};
use grm::kcount::key::{KmerSpace64, KmerSpace128};
use grm::kcount::ops::{MatrixExportConfig, MatrixLayout, MatrixMode, export_matrix};
use grm::kset;
use grm::matrix::REVIEWED_COLUMNS;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn gen_distinct_kmers_u64(seed: u64, k: usize, n: usize) -> Vec<String> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sp = KmerSpace64::new(k);
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let s: String = (0..k)
            .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
            .collect();
        let c = sp.canonical(&s).unwrap();
        if seen.insert(c) {
            out.push(sp.decode(c));
        }
    }
    out
}

fn gen_distinct_kmers_u128(seed: u64, k: usize, n: usize) -> Vec<String> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let sp = KmerSpace128::new(k);
    let mut seen = HashSet::new();
    let mut out = Vec::with_capacity(n);
    while out.len() < n {
        let s: String = (0..k)
            .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
            .collect();
        let c = sp.canonical(&s).unwrap();
        if seen.insert(c) {
            out.push(sp.decode(c));
        }
    }
    out
}

fn write_ktab_u64(
    path: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    items: &[(String, u32)],
) {
    let sp = KmerSpace64::new(k);
    let mut entries: Vec<(u64, u32)> = items
        .iter()
        .map(|(s, c)| (sp.mix(sp.canonical(s).unwrap()), *c))
        .collect();
    entries.sort_unstable_by_key(|&(key, _)| key);
    write_ktab(path, name, k, modality, 1, 0, &entries).unwrap();
}

fn write_ktab_u128(
    path: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    items: &[(String, u32)],
) {
    let sp = KmerSpace128::new(k);
    let mut entries: Vec<(u128, u32)> = items
        .iter()
        .map(|(s, c)| (sp.mix(sp.canonical(s).unwrap()), *c))
        .collect();
    entries.sort_unstable_by_key(|&(key, _)| key);
    write_ktab(path, name, k, modality, 1, 0, &entries).unwrap();
}

#[test]
fn modality_sha256_fold_id_and_k_mismatch_guardrails() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let kmers = gen_distinct_kmers_u64(7001, k, 12);
    let core_kmers = kmers[0..8].to_vec();
    let target_kmers = kmers[8..12].to_vec();

    let panel_reads = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-3".to_string()),
        core_kmers.clone(),
    )
    .unwrap();
    let panel_asm = CorePanel::new(
        k,
        InputType::Assembly,
        Some("fold-3".to_string()),
        core_kmers.clone(),
    )
    .unwrap();

    let items: Vec<(String, u32)> = core_kmers.iter().map(|s| (s.clone(), 20)).collect();
    let reads_tab = dir.path().join("sample_reads.ktab");
    let asm_tab = dir.path().join("sample_asm.ktab");
    let unk_tab = dir.path().join("sample_unk.ktab");
    write_ktab_u64(&reads_tab, "r", k, InputModality::Reads, &items);
    write_ktab_u64(&asm_tab, "a", k, InputModality::Assembly, &items);
    write_ktab_u64(&unk_tab, "u", k, InputModality::Unknown, &items);

    // 1) Reads .ktab MUST be rejected against Assembly panel EVEN WHEN
    //    expected_input_type == Some(InputType::Assembly) agrees with panel!
    let err = extract_sample_dosage(
        &reads_tab,
        &panel_asm,
        None,
        None,
        &DosageConfig {
            expected_input_type: Some(InputType::Assembly),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err:#}").contains("modality mismatch"),
        "expected stored table modality mismatch error, got: {err:#}"
    );

    // 2) Assembly .ktab rejected against Reads panel even when flag agrees with panel.
    let err = extract_sample_dosage(
        &asm_tab,
        &panel_reads,
        None,
        None,
        &DosageConfig {
            expected_input_type: Some(InputType::Reads),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{err:#}").contains("modality mismatch"));

    // 3) Unknown modality .ktab rejected against both Reads and Assembly panels.
    for panel in [&panel_reads, &panel_asm] {
        let err = extract_sample_dosage(&unk_tab, panel, None, None, &DosageConfig::default())
            .unwrap_err();
        assert!(
            format!("{err:#}").contains("unknown input modality"),
            "expected unknown modality rejection, got: {err:#}"
        );
    }

    // 4) Matching table modality with mismatched CLI flag rejected.
    let err = extract_sample_dosage(
        &reads_tab,
        &panel_reads,
        None,
        None,
        &DosageConfig {
            expected_input_type: Some(InputType::Assembly),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{err:#}").contains("input_type flag mismatch"));

    // 5) expected_fold_id match succeeds; mismatch or missing fold_id fails.
    let ok = extract_sample_dosage(
        &reads_tab,
        &panel_reads,
        None,
        None,
        &DosageConfig {
            expected_fold_id: Some("fold-3".to_string()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(ok.dosage_status, DosageStatus::Ok);
    assert_eq!(ok.fold_id.as_deref(), Some("fold-3"));
    assert_eq!(ok.table_modality, InputModality::Reads);

    let err_fold = extract_sample_dosage(
        &reads_tab,
        &panel_reads,
        None,
        None,
        &DosageConfig {
            expected_fold_id: Some("fold-9".to_string()),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{err_fold:#}").contains("fold_id mismatch"));

    let panel_no_fold = CorePanel::new(k, InputType::Reads, None, core_kmers.clone()).unwrap();
    assert!(
        extract_sample_dosage(
            &reads_tab,
            &panel_no_fold,
            None,
            None,
            &DosageConfig {
                expected_fold_id: Some("fold-3".to_string()),
                ..Default::default()
            },
        )
        .is_err()
    );

    // 6) Missing/empty/mismatched panel_sha256 rejected unconditionally.
    let mut bad_sha_panel = panel_reads.clone();
    bad_sha_panel.panel_sha256 = "f".repeat(64);
    let err_sha = extract_sample_dosage(
        &reads_tab,
        &bad_sha_panel,
        None,
        None,
        &DosageConfig::default(),
    )
    .unwrap_err();
    assert!(format!("{err_sha:#}").contains("sha256 mismatch"));

    // 7) Table k mismatch rejected with explicit "k mismatch".
    let wrong_k_panel = CorePanel::new(
        31,
        InputType::Reads,
        None,
        gen_distinct_kmers_u64(7002, 31, 4),
    )
    .unwrap();
    let err_k = extract_sample_dosage(
        &reads_tab,
        &wrong_k_panel,
        None,
        None,
        &DosageConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_k:#}").contains("k mismatch"),
        "expected k mismatch error, got: {err_k:#}"
    );

    // 8) Target panel k mismatch rejected EVEN WITH EMPTY targets map (kills tp.k check!).
    let empty_wrong_k_target = TargetPanel {
        k: 31,
        targets: BTreeMap::new(),
    };
    let err_tk = extract_sample_dosage(
        &reads_tab,
        &panel_reads,
        Some(&empty_wrong_k_target),
        None,
        &DosageConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_tk:#}").contains("k mismatch"),
        "expected target panel k mismatch error, got: {err_tk:#}"
    );

    // Non-empty target panel with matching k succeeds.
    let mut tm = BTreeMap::new();
    tm.insert("t0".to_string(), target_kmers);
    let ok_tp = TargetPanel { k, targets: tm };
    assert!(
        extract_sample_dosage(
            &reads_tab,
            &panel_reads,
            Some(&ok_tp),
            None,
            &DosageConfig::default(),
        )
        .is_ok()
    );
}

#[test]
fn cutoffs_even_median_partial_core_target_math_and_null_qc() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let kmers = gen_distinct_kmers_u64(8008, k, 15);
    let core_kmers = kmers[0..10].to_vec();
    let target_kmers = kmers[10..15].to_vec();
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-0".to_string()),
        core_kmers.clone(),
    )
    .unwrap();

    // Exact even-length median + partial core presence + min_count cutoff test:
    // Core k-mers 0..4 have counts [10, 20, 30, 40] -> detected median = 25.0!
    // Core k-mer 4 has count 4 (below min_count=5, so NOT detected!).
    // Core k-mers 5..10 are ABSENT (missing -> count 0, exercises unwrap_or(&0)!).
    // Let's also build an 8-of-10 breadth boundary sample.
    let mut even_items: Vec<(String, u32)> = vec![
        (core_kmers[0].clone(), 10),
        (core_kmers[1].clone(), 20),
        (core_kmers[2].clone(), 30),
        (core_kmers[3].clone(), 40),
        (core_kmers[4].clone(), 4), // below min_count=5!
        // Target k-mers: [0, 0, 50, 100, 200] ->
        //   median_raw_count = 50.0, mean_raw_count = 70.0,
        //   detected_median = 100.0,
        //   normalized_dosage = 50.0 / 25.0 = 2.0,
        //   detected_normalized_dosage = 100.0 / 25.0 = 4.0!
        (target_kmers[2].clone(), 50),
        (target_kmers[3].clone(), 100),
        (target_kmers[4].clone(), 200),
    ];
    let tab_even = dir.path().join("even_median.ktab");
    write_ktab_u64(
        &tab_even,
        "unused_name",
        k,
        InputModality::Reads,
        &even_items,
    );

    let mut targets_map = BTreeMap::new();
    targets_map.insert("plasmid_mixed".to_string(), target_kmers.clone());
    let tp = TargetPanel {
        k,
        targets: targets_map,
    };

    // With min_count = 5 and min_core_breadth = 0.40:
    // 4 of 10 core k-mers have count >= 5 -> breadth = 0.40 (exact boundary!), d_core = 25.0!
    let rep = extract_sample_dosage(
        &tab_even,
        &panel,
        Some(&tp),
        None,
        &DosageConfig {
            min_count: 5,
            min_core_depth: 25.0,
            min_core_breadth: 0.40,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(rep.sample, DEFAULT_SAMPLE_NAME);
    assert_eq!(rep.dosage_status, DosageStatus::Ok);
    assert_eq!(rep.core_detected, 4);
    assert!((rep.core_breadth - 0.40).abs() < 1e-12);
    assert!(
        (rep.d_core - 25.0).abs() < 1e-12,
        "even-length median [10,20,30,40] must be 25.0, got {}",
        rep.d_core
    );
    // All 10 core counts sorted: [0, 0, 0, 0, 0, 4, 10, 20, 30, 40] -> median = (0 + 4) / 2 = 2.0.
    assert!((rep.d_core_all_median - 2.0).abs() < 1e-12);

    // Verify target math distinguishes normalized_dosage (2.0), detected_normalized_dosage (4.0), and mean (70.0).
    let t = &rep.targets[0];
    assert_eq!(t.n_kmers, 5);
    assert_eq!(t.detected_kmers, 3);
    assert!((t.breadth - 0.60).abs() < 1e-12);
    assert!((t.median_raw_count - 50.0).abs() < 1e-12);
    assert!((t.mean_raw_count - 70.0).abs() < 1e-12);
    assert!((t.normalized_dosage.unwrap() - 2.0).abs() < 1e-12);
    assert!((t.detected_normalized_dosage.unwrap() - 4.0).abs() < 1e-12);
    assert!((t.kmers[0].dosage.unwrap() - 0.0).abs() < 1e-12);
    assert!((t.kmers[2].dosage.unwrap() - 2.0).abs() < 1e-12);
    assert!((t.kmers[4].dosage.unwrap() - 8.0).abs() < 1e-12);

    // Omitted QC: EVERY field in JSON `qc` MUST be null (ZERO 0 / 0.0 fields!).
    let rep_json = serde_json::to_value(&rep).unwrap();
    let qc_obj = rep_json["qc"].as_object().unwrap();
    assert!(!qc_obj.is_empty());
    for (field, val) in qc_obj {
        assert!(
            val.is_null(),
            "omitted --qc-json produced non-null {field}={val}"
        );
    }

    // Just above depth threshold (min_core_depth = 25.01 > 25.0) -> InsufficientCoreCoverage, all dosages null!
    let rep_low_depth = extract_sample_dosage(
        &tab_even,
        &panel,
        Some(&tp),
        None,
        &DosageConfig {
            min_count: 5,
            min_core_depth: 25.01,
            min_core_breadth: 0.40,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        rep_low_depth.dosage_status,
        DosageStatus::InsufficientCoreCoverage
    );
    assert!(rep_low_depth.targets[0].normalized_dosage.is_none());
    assert!(
        rep_low_depth.targets[0]
            .detected_normalized_dosage
            .is_none()
    );
    assert!(
        rep_low_depth.targets[0]
            .kmers
            .iter()
            .all(|e| e.dosage.is_none())
    );
    let low_json = serde_json::to_value(&rep_low_depth).unwrap();
    assert!(low_json["targets"][0]["normalized_dosage"].is_null());
    assert!(low_json["targets"][0]["detected_normalized_dosage"].is_null());
    for entry in low_json["targets"][0]["kmers"].as_array().unwrap() {
        assert!(entry["dosage"].is_null());
    }

    // Just above breadth threshold (min_core_breadth = 0.41 > 0.40) -> InsufficientCoreCoverage!
    // Also prove min_count=4 vs min_count=5 changes core_detected from 4 to 5 (breadth 0.50 -> Ok)!
    let rep_low_breadth = extract_sample_dosage(
        &tab_even,
        &panel,
        Some(&tp),
        None,
        &DosageConfig {
            min_count: 5,
            min_core_depth: 10.0,
            min_core_breadth: 0.41,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        rep_low_breadth.dosage_status,
        DosageStatus::InsufficientCoreCoverage
    );

    let rep_mc4 = extract_sample_dosage(
        &tab_even,
        &panel,
        Some(&tp),
        None,
        &DosageConfig {
            min_count: 4,
            min_core_depth: 10.0,
            min_core_breadth: 0.50,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(rep_mc4.core_detected, 5);
    assert_eq!(rep_mc4.dosage_status, DosageStatus::Ok);
    assert!((rep_mc4.d_core - 20.0).abs() < 1e-12); // median of [4, 10, 20, 30, 40]

    // Populated QC JSON: present values emitted, absent values stay null.
    let qc_file = dir.path().join("qc.json");
    fs::write(
        &qc_file,
        r#"{"qc": {"total_reads": 12345, "gc_fraction": 0.51, "singleton_fraction": 0.08}}"#,
    )
    .unwrap();
    let qc: DosageQcVector = load_qc_metrics(&qc_file).unwrap();
    let rep_with_qc = extract_sample_dosage(
        &tab_even,
        &panel,
        None,
        Some(&qc),
        &DosageConfig {
            min_count: 5,
            min_core_depth: 10.0,
            min_core_breadth: 0.40,
            ..Default::default()
        },
    )
    .unwrap();
    let jqc = serde_json::to_value(&rep_with_qc).unwrap();
    assert_eq!(jqc["qc"]["total_reads"], 12_345);
    assert_eq!(jqc["qc"]["gc_fraction"], 0.51);
    assert_eq!(jqc["qc"]["singleton_fraction"], 0.08);
    assert!(jqc["qc"]["usable_read_len_median"].is_null());
    assert!(jqc["qc"]["n50"].is_null());

    // Keep even_items referenced to test 8-of-10 default breadth cutoff cleanly.
    even_items.push((core_kmers[5].clone(), 25));
    even_items.push((core_kmers[6].clone(), 25));
    even_items.push((core_kmers[7].clone(), 25));
    let tab_8of10 = dir.path().join("b80.ktab");
    write_ktab_u64(&tab_8of10, "b80", k, InputModality::Reads, &even_items);
    let rep_80 =
        extract_sample_dosage(&tab_8of10, &panel, None, None, &DosageConfig::default()).unwrap();
    assert_eq!(rep_80.core_detected, 8);
    assert_eq!(rep_80.dosage_status, DosageStatus::Ok);
}

#[test]
fn build_core_panel_excludes_multicopy_plasmids_and_supports_u64_and_u128() {
    let dir = tempfile::tempdir().unwrap();

    // --- k = 21 (u64): 3 training tables ---
    // 10 single-copy core k-mers at count ~30 (all 3 tables)
    // 2 high-copy plasmid k-mers at count 180 in all 3 tables (6x median -> excluded!)
    // 1 plasmid k-mer high-copy (90 = 3x) in ONLY training table 2 (still excluded!)
    // 2 rare k-mers present in only 1 of 3 tables (prevalence 0.33 < 0.90 -> excluded!)
    let k = 21;
    let pool = gen_distinct_kmers_u64(9001, k, 15);
    let core = &pool[0..10];
    let plasmid_all = &pool[10..12];
    let plasmid_one = &pool[12];
    let rare = &pool[13..15];

    let mut train_paths = Vec::new();
    for t_idx in 0..3 {
        let mut items: Vec<(String, u32)> = core
            .iter()
            .enumerate()
            .map(|(j, s)| (s.clone(), 28 + ((j + t_idx) % 5) as u32))
            .collect();
        for p in plasmid_all {
            items.push((p.clone(), 180));
        }
        items.push((plasmid_one.clone(), if t_idx == 2 { 90 } else { 30 }));
        if t_idx == 0 {
            items.push((rare[0].clone(), 30));
        } else if t_idx == 1 {
            items.push((rare[1].clone(), 30));
        }
        let path = dir.path().join(format!("train_{t_idx}.ktab"));
        write_ktab_u64(&path, "sample", k, InputModality::Reads, &items);
        train_paths.push(path);
    }

    let panel = build_training_fold_core_panel(
        &train_paths,
        &CorePanelBuildConfig {
            k,
            input_type: InputType::Reads,
            min_prevalence: 0.90,
            max_copy_factor: 1.5,
            max_kmers: 100,
            fold_id: Some("train-fold-1".to_string()),
        },
    )
    .unwrap();
    panel.validate().unwrap();
    assert_eq!(panel.k, k);
    assert_eq!(panel.input_type, InputType::Reads);
    assert_eq!(panel.fold_id.as_deref(), Some("train-fold-1"));
    assert_eq!(panel.panel_sha256.len(), 64);

    // Exact 10 single-copy core k-mers retained; all 3 plasmid k-mers and both rare k-mers excluded!
    let mut want_core = core.to_vec();
    want_core.sort();
    assert_eq!(panel.kmers, want_core);
    for p in plasmid_all {
        assert!(!panel.kmers.contains(p));
    }
    assert!(!panel.kmers.contains(plasmid_one));
    for r in rare {
        assert!(!panel.kmers.contains(r));
    }

    // max_kmers cap respected deterministically.
    let capped = build_training_fold_core_panel(
        &train_paths,
        &CorePanelBuildConfig {
            k,
            input_type: InputType::Reads,
            min_prevalence: 0.90,
            max_copy_factor: 1.5,
            max_kmers: 4,
            fold_id: None,
        },
    )
    .unwrap();
    assert_eq!(capped.kmers.len(), 4);
    capped.validate().unwrap();

    // Cross-modality rejection in build_training_fold_core_panel.
    assert!(
        build_training_fold_core_panel(
            &train_paths,
            &CorePanelBuildConfig {
                k,
                input_type: InputType::Assembly,
                min_prevalence: 0.90,
                max_copy_factor: 1.5,
                max_kmers: 100,
                fold_id: None,
            },
        )
        .is_err()
    );

    // REVIEWED_COLUMNS + 1 rejected before opening files.
    let too_many: Vec<PathBuf> = (0..=REVIEWED_COLUMNS)
        .map(|i| dir.path().join(format!("nonexistent_{i}.ktab")))
        .collect();
    let err_cap = build_training_fold_core_panel(
        &too_many,
        &CorePanelBuildConfig {
            k,
            input_type: InputType::Reads,
            min_prevalence: 0.90,
            max_copy_factor: 1.5,
            max_kmers: 100,
            fold_id: None,
        },
    )
    .unwrap_err();
    assert!(format!("{err_cap:#}").contains("4096"));

    // --- k = 45 (u128) round trip through build_training_fold_core_panel + extract_sample_dosage ---
    let k45 = 45;
    let pool45 = gen_distinct_kmers_u128(9045, k45, 8);
    let core45 = &pool45[0..6];
    let plasmid45 = &pool45[6..8];
    let w1 = dir.path().join("w1.ktab");
    let w2 = dir.path().join("w2.ktab");
    let mut items_w1: Vec<(String, u32)> = core45.iter().map(|s| (s.clone(), 40)).collect();
    items_w1.push((plasmid45[0].clone(), 200)); // 5x -> excluded
    items_w1.push((plasmid45[1].clone(), 400)); // 10x -> excluded
    write_ktab_u128(&w1, "sample", k45, InputModality::Reads, &items_w1);
    write_ktab_u128(&w2, "sample", k45, InputModality::Reads, &items_w1);

    let panel45 = build_training_fold_core_panel(
        &[w1.clone(), w2],
        &CorePanelBuildConfig {
            k: k45,
            input_type: InputType::Reads,
            min_prevalence: 1.0,
            max_copy_factor: 1.5,
            max_kmers: 50,
            fold_id: Some("k45-fold".to_string()),
        },
    )
    .unwrap();
    assert_eq!(panel45.kmers.len(), 6);
    let mut tp45_map = BTreeMap::new();
    tp45_map.insert("p45".to_string(), vec![plasmid45[1].clone()]);
    let tp45 = TargetPanel {
        k: k45,
        targets: tp45_map,
    };
    let rep45 =
        extract_sample_dosage(&w1, &panel45, Some(&tp45), None, &DosageConfig::default()).unwrap();
    assert_eq!(rep45.dosage_status, DosageStatus::Ok);
    assert!((rep45.d_core - 40.0).abs() < 1e-12);
    assert!((rep45.targets[0].normalized_dosage.unwrap() - 10.0).abs() < 1e-12);
}

#[test]
fn matrix_export_dosage_dense_and_sparse_without_na_bloat() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(4444, k, 12);
    let core = pool[0..10].to_vec();
    let plasmid = pool[10].clone();
    let accessory = pool[11].clone();

    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-2".to_string()),
        core.clone(),
    )
    .unwrap();

    // Sample 0: high core depth (d_core = 20.0, breadth = 1.0), plasmid = 100 (5.0x), accessory = 40 (2.0x)
    let mut s0_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    s0_items.push((plasmid.clone(), 100));
    s0_items.push((accessory.clone(), 40));
    let s0 = dir.path().join("sensitive_name_0.ktab");
    write_ktab_u64(&s0, "sensitive_hdr_0", k, InputModality::Reads, &s0_items);

    // Sample 1: low core depth (d_core = 3.0 < 10.0), plasmid = 150 -> InsufficientCoreCoverage!
    let mut s1_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 3)).collect();
    s1_items.push((plasmid.clone(), 150));
    let s1 = dir.path().join("sensitive_name_1.ktab");
    write_ktab_u64(&s1, "sensitive_hdr_1", k, InputModality::Reads, &s1_items);

    // 1) Dense dosage layout: column 1 has explicit "NA" in every feature row!
    let dense_dir = dir.path().join("dosage_dense");
    let man_d = export_matrix(
        &[s0.clone(), s1.clone()],
        &dense_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Dense,
            core_panel: Some(panel.clone()),
            dosage: DosageConfig {
                expected_fold_id: Some("fold-2".to_string()),
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(man_d.n_samples, 2);
    assert_eq!(man_d.n_features, 12);
    assert_eq!(man_d.n_missing_samples, 1);
    assert!(!man_d.samples[0].missing_core_coverage);
    assert!(man_d.samples[1].missing_core_coverage);
    assert_eq!(man_d.samples[0].dosage_status, Some(DosageStatus::Ok));
    assert_eq!(
        man_d.samples[1].dosage_status,
        Some(DosageStatus::InsufficientCoreCoverage)
    );

    let dense_mat = fs::read_to_string(dense_dir.join("matrix.tsv")).unwrap();
    let dense_lines: Vec<&str> = dense_mat.lines().collect();
    assert_eq!(dense_lines[0], "feature_idx\ts000001\ts000002");
    assert_eq!(dense_lines.len(), 13);
    for row in &dense_lines[1..] {
        let cols: Vec<&str> = row.split('\t').collect();
        assert_eq!(cols.len(), 3);
        assert_eq!(cols[2], "NA", "dense missing column must write explicit NA");
    }
    // Check plasmid dosage 100 / 20 = 5.000000 in sample 0!
    let feat_text = fs::read_to_string(dense_dir.join("features.tsv")).unwrap();
    let plasmid_row_idx: usize = feat_text
        .lines()
        .skip(1)
        .find_map(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            (cols[2] == plasmid).then(|| cols[0].parse().unwrap())
        })
        .unwrap();
    let plasmid_cols: Vec<&str> = dense_lines[plasmid_row_idx + 1].split('\t').collect();
    assert_eq!(plasmid_cols[1], "5.000000");
    assert_eq!(plasmid_cols[2], "NA");

    // 2) Sparse dosage layout: ZERO "NA" rows in matrix.tsv, ZERO rows for sample_idx=1,
    //    and missing sample cleanly recorded in missing_mask.tsv + manifest.json!
    let sparse_dir = dir.path().join("dosage_sparse");
    let man_s = export_matrix(
        &[s0.clone(), s1.clone()],
        &sparse_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Sparse,
            core_panel: Some(panel.clone()),
            dosage: DosageConfig::default(),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(man_s.n_features, 12);
    assert_eq!(man_s.n_missing_samples, 1);

    let sparse_mat = fs::read_to_string(sparse_dir.join("matrix.tsv")).unwrap();
    assert!(
        !sparse_mat.contains("NA"),
        "sparse dosage matrix.tsv must not emit NA bloat rows"
    );
    let mut sparse_rows = sparse_mat.lines();
    assert_eq!(
        sparse_rows.next().unwrap(),
        "feature_idx\tsample_idx\tvalue"
    );
    let mut count_rows = 0usize;
    let mut saw_plasmid_5x = false;
    for line in sparse_rows {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 3);
        assert_eq!(
            cols[1], "0",
            "sparse dosage matrix.tsv must omit missing sample_idx=1"
        );
        if cols[0].parse::<usize>().unwrap() == plasmid_row_idx {
            assert_eq!(cols[2], "5.000000");
            saw_plasmid_5x = true;
        }
        count_rows += 1;
    }
    assert_eq!(count_rows, 12); // Only the 12 valid entries of sample 0!
    assert!(saw_plasmid_5x);

    let mask_text = fs::read_to_string(sparse_dir.join("missing_mask.tsv")).unwrap();
    let mask_lines: Vec<&str> = mask_text.lines().collect();
    assert_eq!(
        mask_lines[0],
        "sample_idx\tsample\tmissing_core_coverage\tdosage_status\td_core\tcore_breadth"
    );
    assert!(mask_lines[1].starts_with("0\ts000001\t0\tok\t20.000000\t1.000000"));
    assert!(
        mask_lines[2].starts_with("1\ts000002\t1\tinsufficient_core_coverage\t3.000000\t1.000000")
    );

    // 3) Rejects .kset v1, .grk, wrong modality .ktab, and REVIEWED_COLUMNS + 1 in dosage mode.
    let sp = KmerSpace::new(k);
    let mut v1_keys: Vec<u64> = core
        .iter()
        .map(|s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    v1_keys.sort_unstable();
    let v1_path = dir.path().join("bad.kset");
    kset::write(&v1_path, "v1", &sp, &v1_keys).unwrap();
    let gr_path = dir.path().join("bad.grk");
    write_gr_kset(&gr_path, "gr", k, InputModality::Reads, &v1_keys).unwrap();
    let asm_path = dir.path().join("bad_asm.ktab");
    write_ktab_u64(&asm_path, "asm", k, InputModality::Assembly, &s0_items);

    for bad_in in [v1_path, gr_path, asm_path] {
        assert!(
            export_matrix(
                &[bad_in],
                &dir.path().join("bad_dosage_out"),
                &MatrixExportConfig {
                    mode: MatrixMode::Dosage,
                    layout: MatrixLayout::Sparse,
                    core_panel: Some(panel.clone()),
                    dosage: DosageConfig::default(),
                    ..Default::default()
                },
            )
            .is_err()
        );
    }

    let too_many: Vec<PathBuf> = (0..=REVIEWED_COLUMNS)
        .map(|i| dir.path().join(format!("no_file_{i}.ktab")))
        .collect();
    let err_cap = export_matrix(
        &too_many,
        &dir.path().join("never_created"),
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Sparse,
            core_panel: Some(panel),
            dosage: DosageConfig::default(),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{err_cap:#}").contains("4096"));
    assert!(!dir.path().join("never_created").exists());
}

#[test]
fn cli_build_core_panel_dosage_and_matrix_export_dosage_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(5555, k, 12);
    let core = &pool[0..10];
    let plasmid = &pool[10];
    let rare = &pool[11];

    let secret_train = "hidden_train_genome_777";
    let secret_eval = "hidden_eval_isolate_888";
    let secret_low = "hidden_lowcov_isolate_999";

    let mut tr1_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 30)).collect();
    tr1_items.push((plasmid.clone(), 150)); // 5x -> excluded by max_copy_factor=1.5
    tr1_items.push((rare.clone(), 30)); // only in 1 of 2 -> excluded by min_prevalence=0.95
    let tr1 = dir.path().join(format!("{secret_train}_1.ktab"));
    write_ktab_u64(&tr1, secret_train, k, InputModality::Reads, &tr1_items);

    let mut tr2_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 30)).collect();
    tr2_items.push((plasmid.clone(), 150));
    let tr2 = dir.path().join(format!("{secret_train}_2.ktab"));
    write_ktab_u64(&tr2, secret_train, k, InputModality::Reads, &tr2_items);

    let eval_hi = dir.path().join(format!("{secret_eval}.ktab"));
    let mut hi_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    hi_items.push((plasmid.clone(), 200)); // 10.0x
    write_ktab_u64(&eval_hi, secret_eval, k, InputModality::Reads, &hi_items);

    let eval_lo = dir.path().join(format!("{secret_low}.ktab"));
    let mut lo_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 2)).collect();
    lo_items.push((plasmid.clone(), 200));
    write_ktab_u64(&eval_lo, secret_low, k, InputModality::Reads, &lo_items);

    let asm_wrong = dir.path().join("wrong_mod.ktab");
    write_ktab_u64(&asm_wrong, "asm", k, InputModality::Assembly, &hi_items);

    // 1) CLI build-core-panel
    let panel_path = dir.path().join("core_panel.json");
    let res = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tr1.to_str().unwrap(),
            "--input",
            tr2.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "0.95",
            "--max-copy-factor",
            "1.5",
            "--fold-id",
            "cli-fold-0",
            "--out",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "build-core-panel failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let panel_text = fs::read_to_string(&panel_path).unwrap();
    assert!(!panel_text.contains(secret_train));
    let loaded_panel = CorePanel::load(&panel_path).unwrap();
    assert_eq!(loaded_panel.kmers.len(), 10);
    assert!(!loaded_panel.kmers.contains(plasmid));
    assert!(!loaded_panel.kmers.contains(rare));

    // Write targets JSON.
    let targets_path = dir.path().join("targets.json");
    let mut tmap = BTreeMap::new();
    tmap.insert("plasmid_10x".to_string(), vec![plasmid.clone()]);
    fs::write(
        &targets_path,
        serde_json::to_vec_pretty(&TargetPanel { k, targets: tmap }).unwrap(),
    )
    .unwrap();

    // 2) CLI dosage without --qc-json and without --name -> default "sample", ALL qc fields null, 0 leaks.
    let dosage_out = dir.path().join("dosage.json");
    let res_d = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            eval_hi.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--targets",
            targets_path.to_str().unwrap(),
            "--expected-fold-id",
            "cli-fold-0",
            "--out",
            dosage_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_d.status.success(),
        "cli dosage failed: {}",
        String::from_utf8_lossy(&res_d.stderr)
    );
    let dosage_text = fs::read_to_string(&dosage_out).unwrap();
    assert!(!dosage_text.contains(secret_eval));
    let dj: serde_json::Value = serde_json::from_str(&dosage_text).unwrap();
    assert_eq!(dj["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(dj["dosage_status"], "ok");
    assert_eq!(dj["table_modality"], "reads");
    assert!((dj["d_core"].as_f64().unwrap() - 20.0).abs() < 1e-12);
    assert!((dj["targets"][0]["normalized_dosage"].as_f64().unwrap() - 10.0).abs() < 1e-12);
    for (field, val) in dj["qc"].as_object().unwrap() {
        assert!(val.is_null(), "CLI omitted --qc-json set {field}={val}");
    }

    // 3) CLI dosage rejects Assembly table against Reads panel EVEN WHEN `--input-type reads` is passed!
    let res_bad_mod = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            asm_wrong.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--input-type",
            "reads",
        ])
        .output()
        .unwrap();
    assert!(!res_bad_mod.status.success());
    assert!(String::from_utf8_lossy(&res_bad_mod.stderr).contains("modality mismatch"));

    // 4) CLI matrix-export --mode dosage --layout sparse (0 NA bloat rows, 0 leaks, default s000001/s000002).
    let mat_dir = dir.path().join("cli_dosage_sparse");
    let res_m = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            eval_hi.to_str().unwrap(),
            "--input",
            eval_lo.to_str().unwrap(),
            "--out-dir",
            mat_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--layout",
            "sparse",
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--expected-fold-id",
            "cli-fold-0",
        ])
        .output()
        .unwrap();
    assert!(
        res_m.status.success(),
        "cli matrix-export dosage failed: {}",
        String::from_utf8_lossy(&res_m.stderr)
    );
    let m_stdout = String::from_utf8(res_m.stdout).unwrap();
    assert!(!m_stdout.contains(secret_eval));
    assert!(!m_stdout.contains(secret_low));
    let mj: serde_json::Value = serde_json::from_str(&m_stdout).unwrap();
    assert_eq!(mj["n_missing_samples"], 1);
    assert_eq!(mj["samples"][0]["sample"], "s000001");
    assert_eq!(mj["samples"][1]["sample"], "s000002");
    assert_eq!(mj["samples"][1]["missing_core_coverage"], true);

    for fname in [
        "features.tsv",
        "matrix.tsv",
        "missing_mask.tsv",
        "manifest.json",
    ] {
        let text = fs::read_to_string(mat_dir.join(fname)).unwrap();
        assert!(!text.contains(secret_eval), "{fname} leaked {secret_eval}");
        assert!(!text.contains(secret_low), "{fname} leaked {secret_low}");
    }
    let sp_mat = fs::read_to_string(mat_dir.join("matrix.tsv")).unwrap();
    assert!(!sp_mat.contains("NA"));
    assert!(sp_mat.contains("10.000000"));
}

#[test]
fn build_core_panel_reads_noisy_singletons_solid_median_and_presence_only_refusal() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;

    // Realistic reads .ktab composition:
    // - 75% (150 k-mers) sequencing-error singletons at count == 1
    // - 20% (40 k-mers) single-copy chromosome core k-mers at count == 20
    // - 5%  (10 k-mers) multicopy plasmid k-mers at count == 200
    // Total = 200 k-mers per table (solid median = 20.0, all-kmer median would collapse to 1.0!).
    let pool = gen_distinct_kmers_u64(22101, k, 320);
    let core: Vec<String> = pool[0..40].to_vec();
    let plasmid: Vec<String> = pool[40..50].to_vec();
    let shared_singletons: Vec<String> = pool[50..80].to_vec();
    let unique_singletons_a: Vec<String> = pool[80..200].to_vec();
    let unique_singletons_b: Vec<String> = pool[200..320].to_vec();

    let mut items_a: Vec<(String, u32)> = Vec::with_capacity(200);
    let mut items_b: Vec<(String, u32)> = Vec::with_capacity(200);
    for s in &core {
        items_a.push((s.clone(), 20));
        items_b.push((s.clone(), 20));
    }
    for s in &plasmid {
        items_a.push((s.clone(), 200));
        items_b.push((s.clone(), 200));
    }
    for s in &shared_singletons {
        items_a.push((s.clone(), 1));
        items_b.push((s.clone(), 1));
    }
    for s in &unique_singletons_a {
        items_a.push((s.clone(), 1));
    }
    for s in &unique_singletons_b {
        items_b.push((s.clone(), 1));
    }
    assert_eq!(items_a.len(), 200);
    assert_eq!(items_b.len(), 200);

    let tab_a = dir.path().join("noisy_reads_a.ktab");
    let tab_b = dir.path().join("noisy_reads_b.ktab");
    write_ktab_u64(&tab_a, "sample", k, InputModality::Reads, &items_a);
    write_ktab_u64(&tab_b, "sample", k, InputModality::Reads, &items_b);

    let mut want_core = core.clone();
    want_core.sort();

    // 1) CLI build-core-panel --input-type reads on 2 noisy tables (including 30 shared count==1 singletons):
    //    must retain all 40 count==20 core k-mers and exclude all 150 singletons and all 10 count==200 plasmids.
    let panel_two_path = dir.path().join("reads_noisy_two.json");
    let res = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tab_a.to_str().unwrap(),
            "--input",
            tab_b.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "0.95",
            "--max-copy-factor",
            "1.5",
            "--fold-id",
            "noisy-reads-fold",
            "--out",
            panel_two_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI build-core-panel failed on noisy min_count=1 reads: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let panel_two = CorePanel::load(&panel_two_path).unwrap();
    assert_eq!(panel_two.kmers, want_core);
    for s in shared_singletons
        .iter()
        .chain(unique_singletons_a.iter())
        .chain(unique_singletons_b.iter())
        .chain(plasmid.iter())
    {
        assert!(!panel_two.kmers.contains(s));
    }

    // 2) Single-table CLI build-core-panel --input-type reads on 75% singleton / 20% core / 5% plasmid:
    //    still excludes every count==1 singleton and every count==200 plasmid, keeping exact 40 core k-mers.
    let panel_one_path = dir.path().join("reads_noisy_one.json");
    let res_one = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tab_a.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "0.95",
            "--max-copy-factor",
            "1.5",
            "--out",
            panel_one_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_one.status.success(),
        "single-table CLI build-core-panel failed on noisy reads: {}",
        String::from_utf8_lossy(&res_one.stderr)
    );
    let panel_one = CorePanel::load(&panel_one_path).unwrap();
    assert_eq!(panel_one.kmers, want_core);

    // 3) F221-F3: Reads-tagged .grk and presence-only .ktab MUST be refused for --input-type reads.
    let sp = KmerSpace64::new(k);
    let mut keys: Vec<u64> = core
        .iter()
        .map(|s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    keys.sort_unstable();
    let reads_grk = dir.path().join("reads_only.grk");
    write_gr_kset(&reads_grk, "sample", k, InputModality::Reads, &keys).unwrap();
    let reads_po_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 1)).collect();
    let reads_po_ktab = dir.path().join("reads_po.ktab");
    write_ktab_u64(
        &reads_po_ktab,
        "sample",
        k,
        InputModality::Reads,
        &reads_po_items,
    );

    let reads_cfg = CorePanelBuildConfig {
        k,
        input_type: InputType::Reads,
        min_prevalence: 0.95,
        max_copy_factor: 1.5,
        max_kmers: 100,
        fold_id: None,
    };
    let err_grk = build_training_fold_core_panel(&[reads_grk], &reads_cfg).unwrap_err();
    assert!(
        format!("{err_grk:#}").contains("counted .ktab"),
        "expected counted .ktab error for reads .grk, got: {err_grk:#}"
    );
    let err_po = build_training_fold_core_panel(&[reads_po_ktab], &reads_cfg).unwrap_err();
    assert!(
        format!("{err_po:#}").contains("presence-only"),
        "expected presence-only refusal for reads .ktab, got: {err_po:#}"
    );

    // 4) InputType::Assembly keeps count >= 1 (both .grk and counted assembly .ktab with repeats).
    let asm_grk = dir.path().join("asm_only.grk");
    write_gr_kset(&asm_grk, "sample", k, InputModality::Assembly, &keys).unwrap();
    let asm_cfg = CorePanelBuildConfig {
        k,
        input_type: InputType::Assembly,
        min_prevalence: 0.95,
        max_copy_factor: 1.5,
        max_kmers: 100,
        fold_id: Some("asm-fold".to_string()),
    };
    let asm_panel = build_training_fold_core_panel(&[asm_grk], &asm_cfg).unwrap();
    assert_eq!(asm_panel.kmers, want_core);

    let mut asm_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 1)).collect();
    for p in &plasmid {
        asm_items.push((p.clone(), 3)); // 3x > 1.5x assembly median (1.0) -> excluded
    }
    let asm_ktab = dir.path().join("asm_counted.ktab");
    write_ktab_u64(&asm_ktab, "sample", k, InputModality::Assembly, &asm_items);
    let asm_counted_panel = build_training_fold_core_panel(&[asm_ktab], &asm_cfg).unwrap();
    assert_eq!(asm_counted_panel.kmers, want_core);
}

#[test]
fn fold_id_tampering_rejected_by_panel_load_and_cli_dosage() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22102, k, 10);
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-A".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_path = dir.path().join("panel_fold_a.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let tab_items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("sample.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &tab_items);

    // Baseline valid panel succeeds in CorePanel::load() and CLI dosage --expected-fold-id fold-A.
    CorePanel::load(&panel_path).unwrap();
    let ok_res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--expected-fold-id",
            "fold-A",
        ])
        .output()
        .unwrap();
    assert!(
        ok_res.status.success(),
        "baseline CLI dosage failed: {}",
        String::from_utf8_lossy(&ok_res.stderr)
    );

    // Tamper "fold_id": "fold-A" -> "fold-TAMPERED" WITHOUT updating panel_sha256.
    let tampered_path = dir.path().join("panel_fold_tampered.json");
    let raw_json = fs::read_to_string(&panel_path).unwrap();
    assert!(raw_json.contains("\"fold-A\""));
    fs::write(
        &tampered_path,
        raw_json.replace("\"fold-A\"", "\"fold-TAMPERED\""),
    )
    .unwrap();

    let err_load = CorePanel::load(&tampered_path).unwrap_err();
    assert!(
        format!("{err_load:#}").contains("sha256 mismatch"),
        "CorePanel::load did not reject tampered fold_id: {err_load:#}"
    );

    let bad_cli = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            tampered_path.to_str().unwrap(),
            "--expected-fold-id",
            "fold-TAMPERED",
        ])
        .output()
        .unwrap();
    assert!(!bad_cli.status.success());
    assert!(
        String::from_utf8_lossy(&bad_cli.stderr).contains("sha256 mismatch"),
        "CLI dosage did not reject tampered fold_id: {}",
        String::from_utf8_lossy(&bad_cli.stderr)
    );

    // Also verify null vs "" distinction in panel_sha256.
    let stripped_path = dir.path().join("panel_fold_null.json");
    fs::write(&stripped_path, raw_json.replace("\"fold-A\"", "null")).unwrap();
    assert!(
        format!("{:#}", CorePanel::load(&stripped_path).unwrap_err()).contains("sha256 mismatch")
    );

    let panel_none = CorePanel::new(k, InputType::Reads, None, core).unwrap();
    let none_json = serde_json::to_string_pretty(&panel_none).unwrap();
    let empty_fold_path = dir.path().join("panel_fold_empty.json");
    fs::write(
        &empty_fold_path,
        none_json.replace("\"fold_id\": null", "\"fold_id\": \"\""),
    )
    .unwrap();
    assert!(
        format!("{:#}", CorePanel::load(&empty_fold_path).unwrap_err()).contains("sha256 mismatch")
    );
}

#[test]
fn rehashed_ktab_forged_saturated_counts_rejected_by_dosage_and_panel_build() {
    use grm::kcount::format::MAX_COUNT;
    use ring::digest::{Context as Sha256Context, SHA256};

    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let core = gen_distinct_kmers_u64(22103, k, 6);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();

    // Build a valid .ktab with 1 saturated count at u32::MAX and 5 normal counts at 20.
    let mut entries: Vec<(u64, u32)> = core
        .iter()
        .enumerate()
        .map(|(i, s)| {
            (
                sp.mix(sp.canonical(s).unwrap()),
                if i == 0 { MAX_COUNT } else { 20 },
            )
        })
        .collect();
    entries.sort_unstable_by_key(|&(key, _)| key);
    let forged_path = dir.path().join("forged_sat_dosage.ktab");
    write_ktab(
        &forged_path,
        "sample",
        k,
        InputModality::Reads,
        1,
        1,
        &entries,
    )
    .unwrap();

    // Forge header saturated_counts [32..40] from 1 -> 2 (> counts_at_cap=1) and recompute SHA-256 [48..80].
    let mut raw = fs::read(&forged_path).unwrap();
    raw[32..40].copy_from_slice(&2u64.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw[0..48]);
    sha.update(&raw[80..]);
    raw[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_path, &raw).unwrap();

    let err_dosage =
        extract_sample_dosage(&forged_path, &panel, None, None, &DosageConfig::default())
            .unwrap_err();
    assert!(
        format!("{err_dosage:#}").contains("saturated_counts"),
        "extract_sample_dosage did not reject forged saturated_counts: {err_dosage:#}"
    );

    let err_build = build_training_fold_core_panel(
        &[forged_path],
        &CorePanelBuildConfig {
            k,
            input_type: InputType::Reads,
            min_prevalence: 0.95,
            max_copy_factor: 1.5,
            max_kmers: 100,
            fold_id: None,
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_build:#}").contains("saturated_counts"),
        "build_training_fold_core_panel did not reject forged saturated_counts: {err_build:#}"
    );
}

#[test]
fn rehashed_ktab_forged_max_count_zero_sat_rejected_by_dosage_and_matrix_export() {
    use ring::digest::{Context as Sha256Context, SHA256};

    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22104, k, 6);
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-m3".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_path = dir.path().join("panel_m3.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    // Build a valid .ktab with saturated_counts == 0 and all counts == 20.
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let forged_path = dir.path().join("forged_max_zero_sat.ktab");
    write_ktab_u64(&forged_path, "sample", k, InputModality::Reads, &items);

    // Patch max_count_observed [20..24] from 20 -> 99_999 while saturated_counts stays 0, then rehash [48..80].
    let mut raw = fs::read(&forged_path).unwrap();
    assert_eq!(u64::from_le_bytes(raw[32..40].try_into().unwrap()), 0);
    raw[20..24].copy_from_slice(&99_999u32.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw[0..48]);
    sha.update(&raw[80..]);
    raw[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_path, &raw).unwrap();

    // 1) API and CLI `grm kcount dosage` reject forged max_count_observed even when saturated_counts == 0.
    let err_api = extract_sample_dosage(&forged_path, &panel, None, None, &DosageConfig::default())
        .unwrap_err();
    assert!(
        format!("{err_api:#}").contains("max_count_observed"),
        "extract_sample_dosage did not reject forged max_count_observed: {err_api:#}"
    );

    let dosage_out = dir.path().join("dosage_never.json");
    let res_cli_dosage = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            forged_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--out",
            dosage_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res_cli_dosage.status.success());
    assert!(
        String::from_utf8_lossy(&res_cli_dosage.stderr).contains("max_count_observed"),
        "CLI dosage unexpected stderr: {}",
        String::from_utf8_lossy(&res_cli_dosage.stderr)
    );
    assert!(!dosage_out.exists());

    // 2) API and CLI `grm kcount matrix-export --mode dosage` reject forged max_count_observed.
    let mat_api_dir = dir.path().join("mat_api_forged_max");
    let err_mat = export_matrix(
        std::slice::from_ref(&forged_path),
        &mat_api_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Sparse,
            core_panel: Some(panel.clone()),
            dosage: DosageConfig::default(),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_mat:#}").contains("max_count_observed"),
        "export_matrix --mode dosage did not reject forged max_count_observed: {err_mat:#}"
    );
    assert!(!mat_api_dir.exists());

    let mat_cli_dir = dir.path().join("mat_cli_forged_max");
    let res_cli_mat = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            forged_path.to_str().unwrap(),
            "--out-dir",
            mat_cli_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--core-panel",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res_cli_mat.status.success());
    assert!(
        String::from_utf8_lossy(&res_cli_mat.stderr).contains("max_count_observed"),
        "CLI matrix-export dosage unexpected stderr: {}",
        String::from_utf8_lossy(&res_cli_mat.stderr)
    );
    assert!(!mat_cli_dir.exists());

    // 3) Rehashed .ktab with forged min_count > decoded minimum count (min_count=25, counts=[20, 30..])
    //    is also rejected by both extract_sample_dosage and export_matrix --mode dosage.
    let items_min: Vec<(String, u32)> = core
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), if i == 0 { 20 } else { 30 }))
        .collect();
    let forged_min_path = dir.path().join("forged_min_dosage.ktab");
    write_ktab_u64(
        &forged_min_path,
        "sample",
        k,
        InputModality::Reads,
        &items_min,
    );
    let mut raw_min = fs::read(&forged_min_path).unwrap();
    raw_min[16..20].copy_from_slice(&25u32.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw_min[0..48]);
    sha.update(&raw_min[80..]);
    raw_min[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_min_path, &raw_min).unwrap();

    let err_min_d = extract_sample_dosage(
        &forged_min_path,
        &panel,
        None,
        None,
        &DosageConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_min_d:#}").contains("min_count"),
        "extract_sample_dosage did not reject forged min_count: {err_min_d:#}"
    );
    let err_min_m = export_matrix(
        &[forged_min_path],
        &dir.path().join("mat_forged_min"),
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Sparse,
            core_panel: Some(panel),
            dosage: DosageConfig::default(),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_min_m:#}").contains("min_count"),
        "export_matrix --mode dosage did not reject forged min_count: {err_min_m:#}"
    );
}

#[test]
fn presence_only_reads_ktab_rejected_by_dosage_and_matrix_export() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22105, k, 8);
    let panel_reads = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-m4".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_reads_path = dir.path().join("panel_reads_m4.json");
    fs::write(
        &panel_reads_path,
        serde_json::to_vec_pretty(&panel_reads).unwrap(),
    )
    .unwrap();

    // All counts == 1 produces a presence-only .ktab (presence_only == true) tagged Reads.
    let ones: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 1)).collect();
    let reads_po = dir.path().join("reads_presence_only.ktab");
    write_ktab_u64(&reads_po, "sample", k, InputModality::Reads, &ones);
    assert!(
        grm::kcount::format::KtabReader::open_verified(&reads_po)
            .unwrap()
            .presence_only
    );

    // 1) API and CLI `grm kcount dosage` reject presence-only Reads .ktab.
    let err_api = extract_sample_dosage(
        &reads_po,
        &panel_reads,
        None,
        None,
        &DosageConfig {
            min_core_depth: 1.0,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_api:#}").contains("non-presence-only"),
        "extract_sample_dosage did not reject presence-only reads .ktab: {err_api:#}"
    );

    let res_cli_d = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            reads_po.to_str().unwrap(),
            "--core-panel",
            panel_reads_path.to_str().unwrap(),
            "--min-core-depth",
            "1.0",
        ])
        .output()
        .unwrap();
    assert!(!res_cli_d.status.success());
    assert!(
        String::from_utf8_lossy(&res_cli_d.stderr).contains("non-presence-only"),
        "CLI dosage unexpected stderr: {}",
        String::from_utf8_lossy(&res_cli_d.stderr)
    );

    // 2) API and CLI `grm kcount matrix-export --mode dosage` reject presence-only Reads .ktab.
    let err_mat = export_matrix(
        std::slice::from_ref(&reads_po),
        &dir.path().join("mat_reads_po_api"),
        &MatrixExportConfig {
            mode: MatrixMode::Dosage,
            layout: MatrixLayout::Sparse,
            core_panel: Some(panel_reads),
            dosage: DosageConfig {
                min_core_depth: 1.0,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_mat:#}").contains("non-presence-only"),
        "export_matrix --mode dosage did not reject presence-only reads .ktab: {err_mat:#}"
    );

    let mat_cli_dir = dir.path().join("mat_reads_po_cli");
    let res_cli_m = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            reads_po.to_str().unwrap(),
            "--out-dir",
            mat_cli_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--core-panel",
            panel_reads_path.to_str().unwrap(),
            "--min-core-depth",
            "1.0",
        ])
        .output()
        .unwrap();
    assert!(!res_cli_m.status.success());
    assert!(
        String::from_utf8_lossy(&res_cli_m.stderr).contains("non-presence-only"),
        "CLI matrix-export dosage unexpected stderr: {}",
        String::from_utf8_lossy(&res_cli_m.stderr)
    );
    assert!(!mat_cli_dir.exists());

    // 3) Assembly presence-only .ktab remains accepted with an Assembly core panel.
    let panel_asm = CorePanel::new(k, InputType::Assembly, None, core).unwrap();
    let asm_po = dir.path().join("asm_presence_only.ktab");
    write_ktab_u64(&asm_po, "sample", k, InputModality::Assembly, &ones);
    let rep_asm = extract_sample_dosage(
        &asm_po,
        &panel_asm,
        None,
        None,
        &DosageConfig {
            min_core_depth: 1.0,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(rep_asm.dosage_status, DosageStatus::Ok);
    assert!((rep_asm.d_core - 1.0).abs() < 1e-12);
}

#[test]
fn cli_dosage_rejects_unsorted_and_non_canonical_core_panel() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22106, k, 6);
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-f2".to_string()),
        core.clone(),
    )
    .unwrap();
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("sample_f2.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    // 1) Unsorted kmers with matching canonical panel_sha256.
    let mut unsorted = panel.clone();
    unsorted.kmers.reverse();
    let unsorted_path = dir.path().join("unsorted_panel.json");
    fs::write(
        &unsorted_path,
        serde_json::to_vec_pretty(&unsorted).unwrap(),
    )
    .unwrap();

    // 2) Reverse-complemented (non-canonical) k-mer with matching canonical panel_sha256.
    let revcomp = |s: &str| -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => unreachable!(),
            })
            .collect()
    };
    let mut non_canon = panel;
    let target_idx = non_canon
        .kmers
        .iter()
        .position(|s| revcomp(s) != *s)
        .unwrap();
    non_canon.kmers[target_idx] = revcomp(&non_canon.kmers[target_idx]);
    let non_canon_path = dir.path().join("non_canon_panel.json");
    fs::write(
        &non_canon_path,
        serde_json::to_vec_pretty(&non_canon).unwrap(),
    )
    .unwrap();

    for (label, bad_panel_path) in [("unsorted", &unsorted_path), ("non_canon", &non_canon_path)] {
        let res_d = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                bad_panel_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !res_d.status.success(),
            "CLI dosage accepted {label} core panel"
        );
        assert!(
            String::from_utf8_lossy(&res_d.stderr).contains("canonical sorted order"),
            "CLI dosage ({label}) unexpected stderr: {}",
            String::from_utf8_lossy(&res_d.stderr)
        );

        let mat_dir = dir.path().join(format!("mat_{label}"));
        let res_m = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                tab_path.to_str().unwrap(),
                "--out-dir",
                mat_dir.to_str().unwrap(),
                "--mode",
                "dosage",
                "--core-panel",
                bad_panel_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !res_m.status.success(),
            "CLI matrix-export accepted {label} core panel"
        );
        assert!(
            String::from_utf8_lossy(&res_m.stderr).contains("canonical sorted order"),
            "CLI matrix-export ({label}) unexpected stderr: {}",
            String::from_utf8_lossy(&res_m.stderr)
        );
        assert!(!mat_dir.exists());
    }
}

#[test]
fn cli_dosage_refuses_empty_and_duplicate_target_kmers() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(22110, k, 14);
    let core = pool[0..10].to_vec();
    let targets_src = &pool[10..14];

    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-t".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_path = dir.path().join("panel_t.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let mut items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    items.push((targets_src[0].clone(), 45));
    items.push((targets_src[1].clone(), 45));
    let tab_path = dir.path().join("sample_t.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let revcomp = |s: &str| -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => unreachable!(),
            })
            .collect()
    };
    let rc_target = targets_src
        .iter()
        .find(|s| revcomp(s) != **s)
        .unwrap()
        .clone();

    let cases = [
        (
            "empty_plasmid",
            serde_json::json!({
                "k": k,
                "targets": {
                    "empty_plasmid": []
                }
            }),
        ),
        (
            "dup_exact_plasmid",
            serde_json::json!({
                "k": k,
                "targets": {
                    "dup_exact_plasmid": [targets_src[0], targets_src[0], targets_src[1]]
                }
            }),
        ),
        (
            "dup_rc_plasmid",
            serde_json::json!({
                "k": k,
                "targets": {
                    "dup_rc_plasmid": [rc_target, revcomp(&rc_target)]
                }
            }),
        ),
    ];

    for (offending_target, json_val) in cases {
        let tp_path = dir.path().join(format!("{offending_target}.json"));
        fs::write(&tp_path, serde_json::to_vec_pretty(&json_val).unwrap()).unwrap();
        let out_path = dir.path().join(format!("out_{offending_target}.json"));
        let res = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                panel_path.to_str().unwrap(),
                "--targets",
                tp_path.to_str().unwrap(),
                "--out",
                out_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "CLI dosage accepted invalid target panel {offending_target}"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains(offending_target),
            "CLI dosage stderr must name offending target {offending_target}, got: {stderr}"
        );
        assert!(!out_path.exists());
    }

    // Direct API call with empty target k-mer list is also refused and names the target.
    let bad_tp = TargetPanel {
        k,
        targets: BTreeMap::from([("api_empty_target".to_string(), Vec::new())]),
    };
    let err = extract_sample_dosage(
        &tab_path,
        &panel,
        Some(&bad_tp),
        None,
        &DosageConfig::default(),
    )
    .unwrap_err();
    assert!(format!("{err:#}").contains("api_empty_target"));
}

#[test]
fn cli_dosage_refuses_invalid_qc_json_keys_ranges_lengths_and_non_numbers() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22111, k, 10);
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-qc".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_path = dir.path().join("panel_qc.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("sample_qc.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let cases: &[(&str, &str)] = &[
        (
            "misspelled_keys",
            r#"{"gc_fractoin": 0.5, "singleton_fractoin": 0.1}"#,
        ),
        ("extra_key", r#"{"gc_fraction": 0.5, "n_readz": 10}"#),
        (
            "wrapped_unknown_inner",
            r#"{"sample": "s", "qc": {"gc_fractoin": 0.5}}"#,
        ),
        ("gc_neg_one", r#"{"gc_fraction": -1.0}"#),
        ("gc_over_one", r#"{"gc_fraction": 1.5}"#),
        ("singleton_neg", r#"{"singleton_fraction": -0.05}"#),
        ("singleton_over_one", r#"{"singleton_fraction": 1.2}"#),
        ("neg_len_median", r#"{"usable_read_len_median": -1.0}"#),
        ("neg_len_mean", r#"{"usable_read_len_mean": -5.0}"#),
        ("neg_len_p10", r#"{"usable_read_len_p10": -0.1}"#),
        ("neg_len_p90", r#"{"usable_read_len_p90": -10.0}"#),
        ("non_number_str", r#"{"gc_fraction": "0.5"}"#),
        ("non_number_bool", r#"{"gc_fraction": true}"#),
        ("overflow_number", r#"{"gc_fraction": 1e309}"#),
        ("nan_literal", r#"{"gc_fraction": NaN}"#),
        ("neg_reads", r#"{"total_reads": -5}"#),
    ];

    for (label, body) in cases {
        let qc_path = dir.path().join(format!("bad_qc_{label}.json"));
        fs::write(&qc_path, body).unwrap();
        let out_path = dir.path().join(format!("dosage_qc_{label}.json"));
        let res = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                panel_path.to_str().unwrap(),
                "--qc-json",
                qc_path.to_str().unwrap(),
                "--out",
                out_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "CLI dosage accepted invalid --qc-json ({label}): {body}"
        );
        assert!(
            !out_path.exists(),
            "CLI dosage wrote output despite invalid --qc-json ({label})"
        );
    }
}

#[test]
fn cli_matrix_export_dosage_exact_min_core_breadth_reads_sample_d16() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(22116, k, 40);
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-d16".to_string()),
        core.clone(),
    )
    .unwrap();
    let panel_path = dir.path().join("panel_d16.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    // Exactly 32 of 40 core k-mers present at count 20 -> breadth == 0.8 exact, d_core == 20.0.
    let items: Vec<(String, u32)> = core[0..32].iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("sample_d16.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let out_dir = dir.path().join("mat_d16");
    let res = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            tab_path.to_str().unwrap(),
            "--out-dir",
            out_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--layout",
            "dense",
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--min-core-breadth",
            "0.8",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI matrix-export --mode dosage failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let man: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
    assert_eq!(man["n_missing_samples"], 0);
    assert_eq!(man["samples"][0]["missing_core_coverage"], false);
    assert_eq!(man["samples"][0]["dosage_status"], "ok");
    assert!((man["samples"][0]["core_breadth"].as_f64().unwrap() - 0.8).abs() < 1e-12);
    let mat_text = fs::read_to_string(out_dir.join("matrix.tsv")).unwrap();
    assert!(!mat_text.contains("NA"));
    assert!(mat_text.contains("1.000000"));
}

fn build_copy_cap_twenty_table(dir: &Path) -> (PathBuf, String, String) {
    let k = 21;
    let pool = gen_distinct_kmers_u64(22122, k, 39);
    // 37 k-mers at count 10, 1 at count 20 (exact cap), 1 at count 21 (cap + 1).
    // Solid median across 39 k-mers is 10.0; max_copy_factor 2.0 gives copy cap 20.0.
    let mut items: Vec<(String, u32)> = pool[0..37].iter().map(|s| (s.clone(), 10)).collect();
    let k_at_20 = pool[37].clone();
    let k_at_21 = pool[38].clone();
    items.push((k_at_20.clone(), 20));
    items.push((k_at_21.clone(), 21));
    let tab_path = dir.join("copy_cap_20.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);
    (tab_path, k_at_20, k_at_21)
}

#[test]
fn cli_build_core_panel_copy_cap_keeps_exact_twenty_d22() {
    let dir = tempfile::tempdir().unwrap();
    let (tab_path, k_at_20, _) = build_copy_cap_twenty_table(dir.path());
    let panel_path = dir.path().join("panel_d22.json");
    let res = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tab_path.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "1.0",
            "--max-copy-factor",
            "2.0",
            "--out",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI build-core-panel failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let panel = CorePanel::load(&panel_path).unwrap();
    assert_eq!(panel.kmers.len(), 38);
    assert!(
        panel.kmers.contains(&k_at_20),
        "copy cap 20 must retain a k-mer with exact count 20"
    );
}

#[test]
fn cli_build_core_panel_copy_cap_drops_twenty_one_d24() {
    let dir = tempfile::tempdir().unwrap();
    let (tab_path, _, k_at_21) = build_copy_cap_twenty_table(dir.path());
    let panel_path = dir.path().join("panel_d24.json");
    let res = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tab_path.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "1.0",
            "--max-copy-factor",
            "2.0",
            "--out",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI build-core-panel failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let panel = CorePanel::load(&panel_path).unwrap();
    assert_eq!(panel.kmers.len(), 38);
    assert!(
        !panel.kmers.contains(&k_at_21),
        "copy cap 20 must exclude a k-mer with count 21"
    );
}

#[test]
fn cli_build_core_panel_max_kmers_seven_over_three_thousand_d28() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let mut seen = HashSet::new();
    let mut pool = Vec::with_capacity(3_000);
    // Guarantee >= 10 k-mers in bucket 0 plus ~2,990 across later buckets so
    // any off-by-one (> instead of >=) on either the inner key cap or outer
    // bucket cap emits 8 k-mers instead of 7.
    let mut m = 1u64;
    while pool.len() < 10 {
        let raw = sp.unmix(m);
        let seq = sp.decode(raw);
        if sp.canonical(&seq).unwrap() == raw && seen.insert(raw) {
            pool.push(seq);
        }
        m += 1;
    }
    let mut rng = ChaCha8Rng::seed_from_u64(22128);
    while pool.len() < 3_000 {
        let s: String = (0..k)
            .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
            .collect();
        let c = sp.canonical(&s).unwrap();
        if seen.insert(c) {
            pool.push(sp.decode(c));
        }
    }
    let items: Vec<(String, u32)> = pool.iter().map(|s| (s.clone(), 20)).collect();
    let t1 = dir.path().join("d28_t1.ktab");
    let t2 = dir.path().join("d28_t2.ktab");
    write_ktab_u64(&t1, "sample", k, InputModality::Reads, &items);
    write_ktab_u64(&t2, "sample", k, InputModality::Reads, &items);

    let panel_path = dir.path().join("panel_d28.json");
    let res = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            t1.to_str().unwrap(),
            "--input",
            t2.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--min-prevalence",
            "1.0",
            "--max-copy-factor",
            "1.5",
            "--max-kmers",
            "7",
            "--out",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI build-core-panel --max-kmers 7 failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let panel = CorePanel::load(&panel_path).unwrap();
    assert_eq!(
        panel.kmers.len(),
        7,
        "--max-kmers 7 over 3,000 shared k-mers must retain exactly 7"
    );
}

#[test]
fn cli_matrix_export_dosage_expected_fold_id_mismatch_exits_one_m04() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(221040, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, Some("f1".to_string()), core.clone()).unwrap();
    let panel_path = dir.path().join("panel_f1.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("sample_m04.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let out_dir = dir.path().join("mat_m04_fail");
    let res = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            tab_path.to_str().unwrap(),
            "--out-dir",
            out_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--expected-fold-id",
            "f2",
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(1),
        "matrix-export --mode dosage with panel fold f1 and --expected-fold-id f2 must exit 1"
    );
    assert!(
        String::from_utf8_lossy(&res.stderr).contains("fold_id mismatch"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(!out_dir.exists());
}

#[test]
fn cli_dosage_input_type_mismatch_on_reads_table_and_panel_exits_one_m05() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(221050, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = dir.path().join("panel_m05.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("reads_m05.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let out_path = dir.path().join("dosage_m05_fail.json");
    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--input-type",
            "assembly",
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(1),
        "dosage --input-type assembly on reads table and reads panel must exit 1"
    );
    assert!(
        String::from_utf8_lossy(&res.stderr).contains("input_type flag mismatch"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(!out_path.exists());
}

#[test]
fn cli_dosage_qc_json_stores_gc_fraction_in_output_m06() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(221060, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = dir.path().join("panel_m06.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("reads_m06.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let qc_path = dir.path().join("qc_m06.json");
    fs::write(&qc_path, r#"{"gc_fraction": 0.5}"#).unwrap();
    let out_path = dir.path().join("dosage_m06.json");
    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--qc-json",
            qc_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI dosage --qc-json failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let dj: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&out_path).unwrap()).unwrap();
    assert!(
        (dj["qc"]["gc_fraction"].as_f64().unwrap() - 0.5).abs() < 1e-12,
        "dosage.json must store gc_fraction 0.5, got: {}",
        dj["qc"]
    );
    assert!(dj["qc"]["total_reads"].is_null());
}

#[test]
fn cli_dosage_min_count_three_on_count_two_reads_insufficient_m07() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(221070, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = dir.path().join("panel_m07.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();

    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 2)).collect();
    let tab_path = dir.path().join("reads_m07.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let out_path = dir.path().join("dosage_m07.json");
    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--min-count",
            "3",
            "--min-core-depth",
            "1.0",
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI dosage --min-count 3 failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let dj: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&out_path).unwrap()).unwrap();
    assert_eq!(dj["dosage_status"], "insufficient_core_coverage");
    assert_eq!(dj["core_detected"], 0);
    assert_eq!(dj["core_breadth"], 0.0);
}

// ---------------------------------------------------------------------------
// Ruling 134: repeated keys, null QC fields, QC and target coverage, help text.
// ---------------------------------------------------------------------------

/// The 11 QC fields a QC JSON may carry.
const QC_FIELDS: [&str; 11] = [
    "total_reads",
    "total_bases",
    "valid_bases",
    "masked_bases",
    "gc_fraction",
    "usable_read_len_median",
    "usable_read_len_mean",
    "usable_read_len_p10",
    "usable_read_len_p90",
    "n50",
    "singleton_fraction",
];
/// The two metadata keys a QC object may also hold (read and dropped).
const QC_METADATA_KEYS: [&str; 2] = ["is_fastq", "min_qual_applied"];

/// The other top-level keys a `{"qc": {...}}` wrapper may carry (ignored).
const QC_WRAPPER_KEYS: [&str; 18] = [
    "sample",
    "k",
    "key_width_bits",
    "modality",
    "min_count",
    "max_count",
    "distinct_retained",
    "max_count_retained",
    "saturated_counts",
    "presence_only",
    "spilled_to_disk",
    "partitions",
    "minimizer_len",
    "fnv64",
    "keys_sha256",
    "counts_sha256",
    "sketch_hex",
    "histogram",
];

/// A valid JSON value for each accepted QC key.
fn valid_qc_value(key: &str) -> &'static str {
    match key {
        "gc_fraction" | "singleton_fraction" => "0.5",
        "usable_read_len_median"
        | "usable_read_len_mean"
        | "usable_read_len_p10"
        | "usable_read_len_p90" => "150.0",
        "is_fastq" => "true",
        _ => "7",
    }
}

fn write_text(dir: &Path, name: &str, body: &str) -> PathBuf {
    let p = dir.join(name);
    fs::write(&p, body).unwrap();
    p
}

fn err_text<T>(r: anyhow::Result<T>) -> String {
    format!("{:#}", r.err().expect("expected an error"))
}

#[test]
fn repeated_keys_in_target_and_qc_files_are_refused_naming_the_key() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let kmers = gen_distinct_kmers_u64(134001, k, 6);
    let list = serde_json::to_string(&kmers[0..3]).unwrap();
    let other_list = serde_json::to_string(&kmers[3..6]).unwrap();

    // Target files: a bad value first and a good one second must not read as the good one.
    let target_cases: Vec<(&str, String, &str)> = vec![
        (
            "top_level_k",
            format!(r#"{{"k": 4, "k": {k}, "targets": {{"locus": {list}}}}}"#),
            "\"k\"",
        ),
        (
            "top_level_k_non_adjacent",
            format!(r#"{{"k": 4, "targets": {{"locus": {list}}}, "k": {k}}}"#),
            "\"k\"",
        ),
        (
            "top_level_targets",
            format!(r#"{{"k": {k}, "targets": {{}}, "targets": {{"locus": {list}}}}}"#),
            "\"targets\"",
        ),
        (
            "inside_targets",
            format!(r#"{{"k": {k}, "targets": {{"locus": [], "locus": {list}}}}}"#),
            "\"locus\"",
        ),
        (
            "inside_targets_non_adjacent",
            format!(
                r#"{{"k": {k}, "targets": {{"locus": [], "other_locus": {other_list}, "locus": {list}}}}}"#
            ),
            "\"locus\"",
        ),
        (
            "depth3_in_extra_object",
            format!(
                r#"{{"k": {k}, "targets": {{"locus": {list}}}, "extra": {{"inner": {{"dup": 1, "dup": 2}}}}}}"#
            ),
            "\"dup\"",
        ),
        (
            "inside_targets_escaped_spelling",
            format!(r#"{{"k": {k}, "targets": {{"locus": [], "l\u006fcus": {list}}}}}"#),
            "\"locus\"",
        ),
    ];
    for (label, body, key) in &target_cases {
        let p = write_text(dir.path(), &format!("t_{label}.json"), body);
        let msg = err_text(TargetPanel::load(&p));
        assert!(
            msg.contains(key),
            "target case {label}: error must name {key}, got: {msg}"
        );
        assert!(
            msg.contains("more than once"),
            "target case {label}: error must say the key repeats, got: {msg}"
        );
    }
    // The same files without the repeat read cleanly.
    let good = write_text(
        dir.path(),
        "t_good.json",
        &format!(r#"{{"k": {k}, "targets": {{"locus": {list}}}}}"#),
    );
    TargetPanel::load(&good).unwrap();
    let good_depth3 = write_text(
        dir.path(),
        "t_good_depth3.json",
        &format!(
            r#"{{"k": {k}, "targets": {{"locus": {list}}}, "extra": {{"inner": {{"dup": 1}}}}}}"#
        ),
    );
    TargetPanel::load(&good_depth3).unwrap();
    let good_escaped = write_text(
        dir.path(),
        "t_good_escaped.json",
        &format!(r#"{{"k": {k}, "targets": {{"\u006cocus": {list}}}}}"#),
    );
    let tp_escaped = TargetPanel::load(&good_escaped).unwrap();
    assert!(tp_escaped.targets.contains_key("locus"));

    // QC files: bare, non-adjacent, wrapper, nested in the wrapper, inside an ignored value, depth 3, escaped spelling.
    let qc_cases: &[(&str, &str, &str)] = &[
        (
            "bare",
            r#"{"gc_fraction": 2.0, "gc_fraction": 0.5}"#,
            "\"gc_fraction\"",
        ),
        (
            "bare_non_adjacent",
            r#"{"gc_fraction": 2.0, "n50": 100, "gc_fraction": 0.5}"#,
            "\"gc_fraction\"",
        ),
        (
            "bare_good_then_bad",
            r#"{"gc_fraction": 0.5, "gc_fraction": 2.0}"#,
            "\"gc_fraction\"",
        ),
        (
            "wrapper_qc_twice",
            r#"{"qc": {"n50": -1}, "qc": {"n50": 1}}"#,
            "\"qc\"",
        ),
        ("nested_in_qc", r#"{"qc": {"n50": 1, "n50": 2}}"#, "\"n50\""),
        (
            "nested_in_qc_non_adjacent",
            r#"{"sample": "s", "qc": {"n50": 1, "total_reads": 5, "n50": 2}}"#,
            "\"n50\"",
        ),
        (
            "nested_in_ignored_object",
            r#"{"qc": {"n50": 1}, "histogram": {"3": 1, "3": 2}}"#,
            "\"3\"",
        ),
        (
            "depth3_in_ignored_object",
            r#"{"qc": {"n50": 1}, "histogram": {"inner": {"dup": 1, "dup": 2}}}"#,
            "\"dup\"",
        ),
        (
            "nested_in_ignored_array",
            r#"{"qc": {"n50": 1}, "histogram": [{"a": 1}, {"b": 1, "b": 2}]}"#,
            "\"b\"",
        ),
        (
            "escaped_spelling",
            r#"{"gc_fraction": 2.0, "gc\u005ffraction": 0.5}"#,
            "\"gc_fraction\"",
        ),
        (
            "unknown_key_twice",
            r#"{"extra": 1, "extra": 1}"#,
            "\"extra\"",
        ),
    ];
    for (label, body, key) in qc_cases {
        let p = write_text(dir.path(), &format!("q_{label}.json"), body);
        let msg = err_text(load_qc_metrics(&p));
        assert!(
            msg.contains(key),
            "qc case {label}: error must name {key}, got: {msg}"
        );
        assert!(
            msg.contains("more than once"),
            "qc case {label}: error must say the key repeats, got: {msg}"
        );
    }
    // The same key in different objects is not a repeat.
    let ok = write_text(
        dir.path(),
        "q_same_key_two_objects.json",
        r#"{"qc": {"n50": 1}, "histogram": {"n50": 5}}"#,
    );
    assert_eq!(load_qc_metrics(&ok).unwrap().n50, Some(1));
    // Depth-3 object without repeat reads cleanly.
    let ok_depth3 = write_text(
        dir.path(),
        "q_good_depth3.json",
        r#"{"qc": {"n50": 1}, "histogram": {"inner": {"dup": 1}}}"#,
    );
    assert_eq!(load_qc_metrics(&ok_depth3).unwrap().n50, Some(1));
    // A single \u-escaped key without repeat reads cleanly.
    let ok_escaped = write_text(
        dir.path(),
        "q_good_escaped.json",
        r#"{"\u0067c_fraction": 0.5}"#,
    );
    assert_eq!(load_qc_metrics(&ok_escaped).unwrap().gc_fraction, Some(0.5));
}

#[test]
fn null_qc_field_is_refused_naming_the_field_and_a_missing_field_is_allowed() {
    let dir = tempfile::tempdir().unwrap();
    for field in QC_FIELDS {
        let bare = write_text(
            dir.path(),
            &format!("null_bare_{field}.json"),
            &format!(r#"{{"{field}": null}}"#),
        );
        let msg = err_text(load_qc_metrics(&bare));
        assert!(
            msg.contains(field) && msg.contains("null"),
            "bare null {field} must be refused naming the field, got: {msg}"
        );
        let wrapped = write_text(
            dir.path(),
            &format!("null_wrapped_{field}.json"),
            &format!(r#"{{"sample": "s", "qc": {{"{field}": null}}}}"#),
        );
        let msg = err_text(load_qc_metrics(&wrapped));
        assert!(
            msg.contains(field) && msg.contains("null"),
            "wrapped null {field} must be refused naming the field, got: {msg}"
        );
        // One good field beside the null does not rescue it.
        let mixed = write_text(
            dir.path(),
            &format!("null_mixed_{field}.json"),
            &format!(r#"{{"qc": {{"total_reads": 5, "{field}": null}}}}"#),
        );
        assert!(load_qc_metrics(&mixed).is_err(), "mixed null {field}");
    }
    // A missing field stays allowed, bare and wrapped, and reads back as None.
    for (label, body) in [
        ("empty_bare", "{}"),
        ("empty_wrapped", r#"{"qc": {}}"#),
        ("one_bare", r#"{"total_reads": 5}"#),
    ] {
        let p = write_text(dir.path(), &format!("missing_{label}.json"), body);
        let q = load_qc_metrics(&p).unwrap();
        assert_eq!(q.gc_fraction, None, "{label}");
        assert_eq!(q.n50, None, "{label}");
    }
    // The CLI refuses a null too and writes no report.
    let k = 21;
    let core = gen_distinct_kmers_u64(134002, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = write_text(
        dir.path(),
        "panel_null.json",
        &serde_json::to_string(&panel).unwrap(),
    );
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("null.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);
    let qc_path = write_text(dir.path(), "qc_null_cli.json", r#"{"n50": null}"#);
    let out_path = dir.path().join("null_out.json");
    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--qc-json",
            qc_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(res.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&res.stderr).contains("n50"));
    assert!(!out_path.exists());
}

#[test]
fn k64_target_list_loads_and_scores_t09() {
    let dir = tempfile::tempdir().unwrap();
    let k = 64;
    let pool = gen_distinct_kmers_u128(134009, k, 13);
    let core = pool[0..10].to_vec();
    let target = pool[10..13].to_vec();
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let targets_path = write_text(
        dir.path(),
        "targets_k64.json",
        &serde_json::to_string(&serde_json::json!({
            "k": k,
            "targets": { "locus_k64": target }
        }))
        .unwrap(),
    );
    let tp = TargetPanel::load(&targets_path).unwrap();
    assert_eq!(tp.k, 64);

    let mut items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    items.extend(target.iter().map(|s| (s.clone(), 40)));
    let tab = dir.path().join("k64.ktab");
    write_ktab_u128(&tab, "sample", k, InputModality::Reads, &items);

    let rep =
        extract_sample_dosage(&tab, &panel, Some(&tp), None, &DosageConfig::default()).unwrap();
    assert_eq!(rep.k, 64);
    assert_eq!(rep.dosage_status, DosageStatus::Ok);
    assert_eq!(rep.d_core, 20.0);
    assert_eq!(rep.targets.len(), 1);
    assert_eq!(rep.targets[0].target, "locus_k64");
    assert_eq!(rep.targets[0].detected_kmers, 3);
    assert_eq!(rep.targets[0].normalized_dosage, Some(2.0));
}

/// A float written so that parsing it gives back the same bits.
fn json_f64(v: f64) -> String {
    format!("{v:e}")
}

#[test]
fn qc_fractions_refuse_next_double_above_one_and_just_below_zero_q04_q05() {
    let dir = tempfile::tempdir().unwrap();
    let above_one = f64::from_bits(1.0f64.to_bits() + 1);
    let below_zero = -f64::from_bits(1); // -5e-324, the double just below 0
    assert!(above_one > 1.0 && below_zero < 0.0);
    for field in ["gc_fraction", "singleton_fraction"] {
        for (label, v) in [("above_one", above_one), ("below_zero", below_zero)] {
            let body = format!(r#"{{"{field}": {}}}"#, json_f64(v));
            let p = write_text(dir.path(), &format!("{field}_{label}.json"), &body);
            let msg = err_text(load_qc_metrics(&p));
            assert!(
                msg.contains(field),
                "{field} {label} must be refused naming the field, got: {msg}"
            );
            // The vector check refuses it too.
            let mut qc = DosageQcVector::default();
            if field == "gc_fraction" {
                qc.gc_fraction = Some(v);
            } else {
                qc.singleton_fraction = Some(v);
            }
            assert!(qc.validate().is_err(), "{field} {label} via validate");
        }
        // The boundaries themselves stay valid.
        for v in [0.0, 1.0] {
            let p = write_text(
                dir.path(),
                &format!("{field}_edge.json"),
                &format!(r#"{{"{field}": {v:?}}}"#),
            );
            load_qc_metrics(&p).unwrap();
        }
    }
}

#[test]
fn qc_lengths_refuse_just_below_zero_q06() {
    let dir = tempfile::tempdir().unwrap();
    let below_zero = -f64::from_bits(1);
    for field in [
        "usable_read_len_median",
        "usable_read_len_mean",
        "usable_read_len_p10",
        "usable_read_len_p90",
    ] {
        let p = write_text(
            dir.path(),
            &format!("{field}_below_zero.json"),
            &format!(r#"{{"{field}": {}}}"#, json_f64(below_zero)),
        );
        let msg = err_text(load_qc_metrics(&p));
        assert!(msg.contains(field), "{field}: {msg}");
        let p0 = write_text(
            dir.path(),
            &format!("{field}_zero.json"),
            &format!(r#"{{"{field}": 0.0}}"#),
        );
        load_qc_metrics(&p0).unwrap();
    }
}

#[test]
fn qc_wrapper_holding_each_accepted_key_reads_q11() {
    let dir = tempfile::tempdir().unwrap();
    // Every key inside "qc", one at a time.
    for key in QC_FIELDS.iter().chain(QC_METADATA_KEYS.iter()) {
        let p = write_text(
            dir.path(),
            &format!("wrap_inner_{key}.json"),
            &format!(r#"{{"qc": {{"{key}": {}}}}}"#, valid_qc_value(key)),
        );
        load_qc_metrics(&p).unwrap_or_else(|e| panic!("wrapper qc key {key} refused: {e:#}"));
    }
    // Every other top-level key a wrapper may carry, beside "qc".
    for key in QC_WRAPPER_KEYS {
        let p = write_text(
            dir.path(),
            &format!("wrap_outer_{key}.json"),
            &format!(r#"{{"{key}": "x", "qc": {{"n50": 9}}}}"#),
        );
        let q = load_qc_metrics(&p)
            .unwrap_or_else(|e| panic!("wrapper top-level key {key} refused: {e:#}"));
        assert_eq!(q.n50, Some(9));
    }
    // All of them at once.
    let outer: Vec<String> = QC_WRAPPER_KEYS
        .iter()
        .map(|k| format!(r#""{k}": 1"#))
        .collect();
    let inner: Vec<String> = QC_FIELDS
        .iter()
        .chain(QC_METADATA_KEYS.iter())
        .map(|k| format!(r#""{k}": {}"#, valid_qc_value(k)))
        .collect();
    let p = write_text(
        dir.path(),
        "wrap_all.json",
        &format!(
            r#"{{{}, "qc": {{{}}}}}"#,
            outer.join(", "),
            inner.join(", ")
        ),
    );
    let q = load_qc_metrics(&p).unwrap();
    assert_eq!(q.total_reads, Some(7));
    assert_eq!(q.singleton_fraction, Some(0.5));
}

#[test]
fn extract_sample_dosage_refuses_qc_vector_with_fraction_one_and_a_half_q12() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(134012, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab = dir.path().join("q12.ktab");
    write_ktab_u64(&tab, "sample", k, InputModality::Reads, &items);
    for qc in [
        DosageQcVector {
            gc_fraction: Some(1.5),
            ..Default::default()
        },
        DosageQcVector {
            singleton_fraction: Some(1.5),
            ..Default::default()
        },
    ] {
        let err = extract_sample_dosage(&tab, &panel, None, Some(&qc), &DosageConfig::default())
            .unwrap_err();
        assert!(
            format!("{err:#}").contains("1.5"),
            "expected the 1.5 fraction to be named, got: {err:#}"
        );
    }
    // The same table with a valid vector reads.
    let ok = DosageQcVector {
        gc_fraction: Some(0.5),
        ..Default::default()
    };
    extract_sample_dosage(&tab, &panel, None, Some(&ok), &DosageConfig::default()).unwrap();
}

#[test]
fn cli_dosage_json_reads_back_all_eleven_qc_fields_each_with_its_own_value_q13_q14() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let core = gen_distinct_kmers_u64(134013, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = write_text(
        dir.path(),
        "panel_q13.json",
        &serde_json::to_string(&panel).unwrap(),
    );
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("q13.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    // One distinct value per field, so a swapped or dropped field changes the read-back.
    let expected: [(&str, &str); 11] = [
        ("total_reads", "1001"),
        ("total_bases", "2002"),
        ("valid_bases", "3003"),
        ("masked_bases", "4004"),
        ("gc_fraction", "0.4101"),
        ("usable_read_len_median", "151.5"),
        ("usable_read_len_mean", "149.25"),
        ("usable_read_len_p10", "101.125"),
        ("usable_read_len_p90", "250.75"),
        ("n50", "12345"),
        ("singleton_fraction", "0.0707"),
    ];
    let inner: Vec<String> = expected
        .iter()
        .map(|(f, v)| format!(r#""{f}": {v}"#))
        .collect();
    let bare = format!("{{{}}}", inner.join(", "));
    let wrapped = format!(
        r#"{{"sample": "s", "k": 21, "qc": {{{}}}}}"#,
        inner.join(", ")
    );
    for (label, body) in [("bare_q13", bare), ("wrapped_q14", wrapped)] {
        let qc_path = write_text(dir.path(), &format!("qc_{label}.json"), &body);
        let out_path = dir.path().join(format!("out_{label}.json"));
        let res = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                panel_path.to_str().unwrap(),
                "--qc-json",
                qc_path.to_str().unwrap(),
                "--out",
                out_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "{label}: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        let dj: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&out_path).unwrap()).unwrap();
        let qc = dj["qc"].as_object().unwrap();
        assert_eq!(qc.len(), 11, "{label}: dosage.json qc has 11 fields");
        for (field, literal) in expected {
            let want: serde_json::Value = serde_json::from_str(literal).unwrap();
            assert_eq!(
                qc[field], want,
                "{label}: dosage.json qc.{field} must read back {literal}"
            );
        }
    }
}

#[test]
fn qc_near_miss_of_each_accepted_key_is_refused_q18() {
    let dir = tempfile::tempdir().unwrap();
    let mut n = 0;
    for key in QC_FIELDS.iter().chain(QC_METADATA_KEYS.iter()) {
        let mut upper = key.to_string();
        upper[..1].make_ascii_uppercase();
        let near = [
            key[..key.len() - 1].to_string(), // total_base for total_bases
            format!("{key}s"),
            upper,
            key.replace('_', "-"),
        ];
        for miss in near {
            if miss == *key {
                continue; // n50 has no underscore to swap
            }
            let bare = write_text(
                dir.path(),
                &format!("near_bare_{n}.json"),
                &format!(r#"{{"{miss}": {}}}"#, valid_qc_value(key)),
            );
            assert!(
                load_qc_metrics(&bare).is_err(),
                "near miss {miss:?} of {key} was accepted (bare)"
            );
            let wrapped = write_text(
                dir.path(),
                &format!("near_wrapped_{n}.json"),
                &format!(r#"{{"qc": {{"{miss}": {}}}}}"#, valid_qc_value(key)),
            );
            assert!(
                load_qc_metrics(&wrapped).is_err(),
                "near miss {miss:?} of {key} was accepted (wrapped)"
            );
            n += 1;
        }
    }
    // The same near misses of the wrapper's own top-level keys, beside a valid "qc".
    for key in QC_WRAPPER_KEYS {
        let mut upper = key.to_string();
        upper[..1].make_ascii_uppercase();
        for miss in [
            key[..key.len() - 1].to_string(),
            format!("{key}s"),
            upper,
            key.replace('_', "-"),
        ] {
            if miss == key {
                continue; // `k` has no underscore to swap
            }
            let p = write_text(
                dir.path(),
                &format!("near_outer_{n}.json"),
                &format!(r#"{{"{miss}": 1, "qc": {{"n50": 9}}}}"#),
            );
            assert!(
                load_qc_metrics(&p).is_err(),
                "near miss {miss:?} of wrapper key {key} was accepted"
            );
            n += 1;
        }
    }
    assert!(n >= 100, "expected many near misses, ran {n}");
}

#[test]
fn qc_non_finite_error_message_says_finite_q08() {
    for (label, qc) in [
        (
            "gc_nan",
            DosageQcVector {
                gc_fraction: Some(f64::NAN),
                ..Default::default()
            },
        ),
        (
            "singleton_inf",
            DosageQcVector {
                singleton_fraction: Some(f64::INFINITY),
                ..Default::default()
            },
        ),
        (
            "len_median_nan",
            DosageQcVector {
                usable_read_len_median: Some(f64::NAN),
                ..Default::default()
            },
        ),
        (
            "len_p90_neg_inf",
            DosageQcVector {
                usable_read_len_p90: Some(f64::NEG_INFINITY),
                ..Default::default()
            },
        ),
    ] {
        let msg = err_text(qc.validate());
        assert!(
            msg.contains("finite"),
            "{label}: non-finite error must say finite, got: {msg}"
        );
    }
}

/// `grm <args> --help` stdout with runs of whitespace folded to one space.
fn help_text(args: &[&str]) -> String {
    let out = grm_bin().args(args).arg("--help").output().unwrap();
    assert!(out.status.success(), "{args:?} --help failed");
    String::from_utf8_lossy(&out.stdout)
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
}

/// Extracts one command's `Commands:` entry (including wrapped continuation lines)
/// from raw clap `--help` output, folding whitespace runs to one space.
fn extract_command_entry(help_stdout: &str, name: &str) -> Option<String> {
    let mut in_commands = false;
    let mut cmd_indent: Option<usize> = None;
    let mut entry: Option<String> = None;
    for line in help_stdout.lines() {
        if !in_commands {
            if line.trim() == "Commands:" {
                in_commands = true;
            }
            continue;
        }
        if line.trim().is_empty() {
            break;
        }
        let indent = line.len() - line.trim_start().len();
        let expected_indent = *cmd_indent.get_or_insert(indent);
        if indent == expected_indent {
            if entry.is_some() {
                break;
            }
            if line.split_whitespace().next() == Some(name) {
                entry = Some(line.trim().to_string());
            }
        } else if let Some(ref mut acc) = entry {
            acc.push(' ');
            acc.push_str(line.trim());
        }
    }
    entry.map(|s| s.split_whitespace().collect::<Vec<_>>().join(" "))
}

/// Collects the command names listed under `Commands:` in clap `--help` output.
fn listed_subcommands(help_stdout: &str) -> Vec<String> {
    let mut in_commands = false;
    let mut cmd_indent: Option<usize> = None;
    let mut names = Vec::new();
    for line in help_stdout.lines() {
        if !in_commands {
            if line.trim() == "Commands:" {
                in_commands = true;
            }
            continue;
        }
        if line.trim().is_empty() {
            break;
        }
        let indent = line.len() - line.trim_start().len();
        let expected_indent = *cmd_indent.get_or_insert(indent);
        if indent == expected_indent
            && let Some(first) = line.split_whitespace().next()
        {
            names.push(first.to_string());
        }
    }
    names
}

/// Extracts one option's `Options:` entry (flag header + wrapped description
/// lines) from raw clap `--help` output, folding whitespace runs to one space.
fn extract_option_entry(help_stdout: &str, flag: &str) -> Option<String> {
    let mut in_options = false;
    let mut entry: Option<String> = None;
    let mut entry_indent = 0usize;
    for line in help_stdout.lines() {
        if !in_options {
            if line.trim() == "Options:" {
                in_options = true;
            }
            continue;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            if entry.is_some() {
                break;
            }
            continue;
        }
        let indent = line.len() - line.trim_start().len();
        if indent == 0 {
            break;
        }
        let is_opt_header = trimmed.starts_with('-') && (entry.is_none() || indent <= entry_indent);
        if is_opt_header {
            if entry.is_some() {
                break;
            }
            let matches_flag = trimmed
                .split(|c: char| c.is_whitespace() || c == ',')
                .any(|tok| tok == flag);
            if matches_flag {
                entry_indent = indent;
                entry = Some(trimmed.to_string());
            }
        } else if let Some(ref mut acc) = entry {
            acc.push(' ');
            acc.push_str(trimmed);
        }
    }
    entry.map(|s| s.split_whitespace().collect::<Vec<_>>().join(" "))
}

#[test]
fn help_lists_kcount_subcommands_n01() {
    // 1) Top-level `grm --help` lists `kcount` and names every kcount subcommand
    //    in its exact list phrase (so dropping `` `op` `` from `combine (`op`)` or
    //    `` `matrix-export` `` from `export (`matrix-export`)` fails this test).
    let top = grm_bin().arg("--help").output().unwrap();
    assert!(
        top.status.success(),
        "grm --help failed: {}",
        String::from_utf8_lossy(&top.stderr)
    );
    let top_out = String::from_utf8(top.stdout).unwrap();
    let kcount_entry = extract_command_entry(&top_out, "kcount")
        .unwrap_or_else(|| panic!("grm --help missing kcount subcommand:\n{top_out}"));
    let norm = kcount_entry
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ");
    for expected in [
        "Count canonical k-mers",
        "archive, expand, preflight, inspect,",
        "convert (`convert-v1`)",
        "combine (`op`)",
        "export (`matrix-export`)",
        "build core panels (`build-core-panel`)",
        "extract dosage (`dosage`)",
        "`archive`, `op`, and `matrix-export` refuse unchecked `.kset` v1 without `--allow-unchecked-kset`",
    ] {
        assert!(
            norm.contains(expected),
            "grm --help kcount entry missing {expected:?}:\n{norm}"
        );
    }

    // 2) `grm kcount --help` lists every kcount subcommand under Commands:.
    let sub = grm_bin().args(["kcount", "--help"]).output().unwrap();
    assert!(
        sub.status.success(),
        "grm kcount --help failed: {}",
        String::from_utf8_lossy(&sub.stderr)
    );
    let sub_out = String::from_utf8(sub.stdout).unwrap();
    let sub_cmds = listed_subcommands(&sub_out);
    for cmd in [
        "count",
        "archive",
        "expand",
        "preflight",
        "inspect",
        "convert-v1",
        "op",
        "matrix-export",
        "build-core-panel",
        "dosage",
    ] {
        assert!(
            sub_cmds.iter().any(|c| c == cmd),
            "grm kcount --help missing subcommand {cmd:?} (found {sub_cmds:?}):\n{sub_out}"
        );
    }

    // 3) `grm kcount op --help` lists every set-operation subcommand under Commands:.
    let op = grm_bin().args(["kcount", "op", "--help"]).output().unwrap();
    assert!(
        op.status.success(),
        "grm kcount op --help failed: {}",
        String::from_utf8_lossy(&op.stderr)
    );
    let op_out = String::from_utf8(op.stdout).unwrap();
    let op_cmds = listed_subcommands(&op_out);
    for cmd in ["union", "intersect", "diff", "symdiff"] {
        assert!(
            op_cmds.iter().any(|c| c == cmd),
            "grm kcount op --help missing subcommand {cmd:?} (found {op_cmds:?}):\n{op_out}"
        );
    }

    // 4) `grm kcount matrix-export --help` documents control-character refusal on
    //    `--sample-names`, `--core-panel`, and `--expected-fold-id`.
    let mat = grm_bin()
        .args(["kcount", "matrix-export", "--help"])
        .output()
        .unwrap();
    assert!(
        mat.status.success(),
        "grm kcount matrix-export --help failed: {}",
        String::from_utf8_lossy(&mat.stderr)
    );
    let mat_out = String::from_utf8(mat.stdout).unwrap();
    for (flag, required_phrases) in [
        ("--sample-names", &["control characters", "refused"][..]),
        (
            "--core-panel",
            &["fold_id", "control characters", "refused", "any mode"][..],
        ),
        (
            "--expected-fold-id",
            &["control characters", "refused", "every mode"][..],
        ),
    ] {
        let entry = extract_option_entry(&mat_out, flag).unwrap_or_else(|| {
            panic!("grm kcount matrix-export --help missing {flag}:\n{mat_out}")
        });
        for phrase in required_phrases {
            assert!(
                entry.contains(phrase),
                "matrix-export --help {flag} missing {phrase:?}:\n{entry}"
            );
        }
    }

    // 5) `grm kcount dosage --help` documents control-character refusal on
    //    `--core-panel`, `--name`, `--expected-fold-id`, and `--targets`.
    let dos = grm_bin()
        .args(["kcount", "dosage", "--help"])
        .output()
        .unwrap();
    assert!(
        dos.status.success(),
        "grm kcount dosage --help failed: {}",
        String::from_utf8_lossy(&dos.stderr)
    );
    let dos_out = String::from_utf8(dos.stdout).unwrap();
    for (flag, required_phrases) in [
        (
            "--core-panel",
            &["fold_id", "control characters", "refused"][..],
        ),
        ("--name", &["control characters"][..]),
        ("--expected-fold-id", &["control characters"][..]),
        ("--targets", &["control characters"][..]),
    ] {
        let entry = extract_option_entry(&dos_out, flag)
            .unwrap_or_else(|| panic!("grm kcount dosage --help missing {flag}:\n{dos_out}"));
        for phrase in required_phrases {
            assert!(
                entry.contains(phrase),
                "dosage --help {flag} missing {phrase:?}:\n{entry}"
            );
        }
    }

    // 6) `grm kcount build-core-panel --help` and `grm kcount op <action> --help`
    //    document control-character checks on `--fold-id` and `--name`.
    let bcp = grm_bin()
        .args(["kcount", "build-core-panel", "--help"])
        .output()
        .unwrap();
    assert!(bcp.status.success());
    let bcp_out = String::from_utf8(bcp.stdout).unwrap();
    let fold_entry = extract_option_entry(&bcp_out, "--fold-id")
        .unwrap_or_else(|| panic!("build-core-panel --help missing --fold-id:\n{bcp_out}"));
    assert!(
        fold_entry.contains("control characters"),
        "build-core-panel --help --fold-id missing control-character note:\n{fold_entry}"
    );
    for subcmd in ["union", "intersect", "diff", "symdiff"] {
        let op_sub = grm_bin()
            .args(["kcount", "op", subcmd, "--help"])
            .output()
            .unwrap();
        assert!(op_sub.status.success());
        let op_sub_out = String::from_utf8(op_sub.stdout).unwrap();
        let name_entry = extract_option_entry(&op_sub_out, "--name")
            .unwrap_or_else(|| panic!("op {subcmd} --help missing --name:\n{op_sub_out}"));
        assert!(
            name_entry.contains("control characters"),
            "op {subcmd} --help --name missing control-character note:\n{name_entry}"
        );
    }
}

#[test]
fn help_states_the_unchecked_kset_v1_note_h01() {
    for args in [&["kcount", "op"][..], &["kcount", "matrix-export"][..]] {
        let h = help_text(args);
        assert!(
            h.contains("Refuses legacy `.kset` v1 (`GRMKSET1`, no header checksum) inputs unless `--allow-unchecked-kset` is passed"),
            "{args:?} help must state the unchecked .kset v1 opt-in refusal, got: {h}"
        );
    }
    for sub in ["union", "intersect", "diff", "symdiff"] {
        let h = help_text(&["kcount", "op", sub]);
        assert!(
            h.contains("--allow-unchecked-kset") && h.contains("no header checksum"),
            "kcount op {sub} help must document --allow-unchecked-kset, got: {h}"
        );
    }
    let hm = help_text(&["kcount", "matrix-export"]);
    assert!(
        hm.contains("--allow-unchecked-kset"),
        "matrix-export help must list --allow-unchecked-kset, got: {hm}"
    );
    let h = help_text(&["kcount"]);
    assert!(
        h.contains("`archive`, `op`, and `matrix-export` refuse unchecked `.kset` v1 without `--allow-unchecked-kset`"),
        "kcount help must state the unchecked .kset v1 opt-in refusal, got: {h}"
    );
}

#[test]
fn help_states_the_cap_on_tables_h02() {
    let h = help_text(&["kcount", "matrix-export"]);
    assert!(
        h.contains("capped at 4,096 tables") && h.contains("1 to 4,096 inputs"),
        "matrix-export help must state the 4,096 table cap, got: {h}"
    );
    // `kcount op --help` also lists each subcommand's own range, so read the
    // line that describes `op` itself from `kcount --help`.
    let h = help_text(&["kcount"]);
    assert!(
        h.contains("across 2 to 4,096 `.kset` v1, `.grk`, or `.ktab` tables"),
        "kcount help must state the 2 to 4,096 table range of op, got: {h}"
    );
}

#[test]
fn help_lists_the_accepted_qc_keys_and_the_null_rule_and_names_no_struct() {
    let h = help_text(&["kcount", "dosage"]);
    for key in QC_FIELDS.iter().chain(QC_METADATA_KEYS.iter()) {
        assert!(h.contains(key), "dosage help must list {key}");
    }
    assert!(h.contains("A `null` value in one of the 11 QC fields is refused"));
    assert!(h.contains("a missing field is allowed"));
    for banned in ["ReadQcMetrics", "CountSummary", "DosageQcVector"] {
        assert!(!h.contains(banned), "dosage help must not name {banned}");
    }
}

#[test]
fn cli_dosage_accepts_kcount_count_meta_out_as_qc_json() {
    use grm::kcount::superkmer::CountSummary;

    let dir = tempfile::tempdir().unwrap();
    let core_seq = ["ACGT", "CGAT", "TGCA", "GCTA", "ATCG", "TAGC", "CGTA"].concat();
    let mid_seq = ["GGCC", "AATT", "CCGA", "TTGC", "GATC", "CTAG"].concat();
    let lowq_seq = [
        "TTAA", "CGCG", "ATAG", "CTCA", "GGAC", "TCGT", "AACG", "GTAC",
    ]
    .concat();
    let core_qual = "I".repeat(core_seq.len());
    let mid_qual = format!("{}{}", "I".repeat(22), "!!");
    let lowq_qual = format!("{}{}{}", "I".repeat(24), "!!!!", "I".repeat(4));

    let mut fastq = String::new();
    let mut read_idx = 0usize;
    for _ in 0..12 {
        read_idx += 1;
        fastq.push_str(&format!("@r{read_idx}\n{core_seq}\n+\n{core_qual}\n"));
    }
    for _ in 0..2 {
        read_idx += 1;
        fastq.push_str(&format!("@r{read_idx}\n{mid_seq}\n+\n{mid_qual}\n"));
    }
    read_idx += 1;
    fastq.push_str(&format!("@r{read_idx}\n{lowq_seq}\n+\n{lowq_qual}\n"));

    let fq_path = write_text(dir.path(), "reads.fastq", &fastq);
    let ktab_path = dir.path().join("s1.ktab");
    let meta_path = dir.path().join("s1.meta.json");
    let panel_path = dir.path().join("panel.json");
    let dosage_path = dir.path().join("dosage.json");

    // 1) Count synthetic FASTQ with `grm kcount count --meta-out`.
    let count_out = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fq_path.to_str().unwrap(),
            "--k",
            "21",
            "--name",
            "s1",
            "--min-qual",
            "20",
            "--out",
            ktab_path.to_str().unwrap(),
            "--meta-out",
            meta_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        count_out.status.code(),
        Some(0),
        "grm kcount count failed: {}",
        String::from_utf8_lossy(&count_out.stderr)
    );

    let meta_text = fs::read_to_string(&meta_path).unwrap();
    let meta_json: serde_json::Value = serde_json::from_str(&meta_text).unwrap();
    let meta_obj = meta_json.as_object().unwrap();
    assert_eq!(
        meta_obj.len(),
        QC_WRAPPER_KEYS.len() + 1,
        "meta-out must have exact 19 CountSummary top-level keys"
    );
    assert!(meta_obj.contains_key("qc"), "meta-out missing qc key");
    for key in QC_WRAPPER_KEYS {
        assert!(
            meta_obj.contains_key(key),
            "meta-out missing expected CountSummary key {key}"
        );
    }
    assert!(
        meta_json["max_count"].is_null(),
        "meta-out max_count must be null when --max-count is omitted"
    );
    let meta_qc = meta_json["qc"].as_object().unwrap();
    assert_eq!(
        meta_qc.len(),
        QC_FIELDS.len() + QC_METADATA_KEYS.len(),
        "meta-out qc object must have exact 13 keys"
    );
    assert_eq!(meta_qc["is_fastq"], serde_json::json!(true));
    assert_eq!(meta_qc["min_qual_applied"], serde_json::json!(20));
    assert_eq!(meta_qc["total_reads"], serde_json::json!(15));
    assert!(
        meta_qc["masked_bases"].as_u64().unwrap() > 0,
        "expected masked_bases > 0 from low-quality bases"
    );
    assert!(
        meta_qc["singleton_fraction"].as_f64().unwrap() > 0.0,
        "expected singleton_fraction > 0.0"
    );

    // 2) Build a `reads` core panel from `<s1.ktab>`.
    let panel_out = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            ktab_path.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--out",
            panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        panel_out.status.code(),
        Some(0),
        "grm kcount build-core-panel failed: {}",
        String::from_utf8_lossy(&panel_out.stderr)
    );

    // 3) Feed `<s1.meta.json>` directly to `grm kcount dosage --qc-json`.
    let dosage_out = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            ktab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--input-type",
            "reads",
            "--qc-json",
            meta_path.to_str().unwrap(),
            "--out",
            dosage_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        dosage_out.status.code(),
        Some(0),
        "grm kcount dosage failed on kcount count --meta-out: {}",
        String::from_utf8_lossy(&dosage_out.stderr)
    );

    let dosage_json: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&dosage_path).unwrap()).unwrap();
    assert_eq!(dosage_json["dosage_status"], "ok");
    let dosage_qc = dosage_json["qc"].as_object().unwrap();
    assert_eq!(
        dosage_qc.len(),
        QC_FIELDS.len(),
        "dosage.json qc object must contain all 11 QC fields"
    );
    for field in QC_FIELDS {
        assert!(
            !dosage_qc[field].is_null(),
            "dosage.json qc.{field} must be non-null when loaded from count --meta-out"
        );
        assert_eq!(
            dosage_qc[field], meta_qc[field],
            "dosage.json qc.{field} must equal meta-out qc.{field}"
        );
    }

    // 4) Direct API check via `load_qc_metrics` against parsed `CountSummary.qc`.
    let summary: CountSummary = serde_json::from_str(&meta_text).unwrap();
    let loaded = load_qc_metrics(&meta_path).unwrap();
    assert_eq!(loaded.total_reads, Some(summary.qc.total_reads));
    assert_eq!(loaded.total_bases, Some(summary.qc.total_bases));
    assert_eq!(loaded.valid_bases, Some(summary.qc.valid_bases));
    assert_eq!(loaded.masked_bases, Some(summary.qc.masked_bases));
    assert_eq!(loaded.gc_fraction, Some(summary.qc.gc_fraction));
    assert_eq!(
        loaded.usable_read_len_median,
        Some(summary.qc.usable_read_len_median)
    );
    assert_eq!(
        loaded.usable_read_len_mean,
        Some(summary.qc.usable_read_len_mean)
    );
    assert_eq!(
        loaded.usable_read_len_p10,
        Some(summary.qc.usable_read_len_p10)
    );
    assert_eq!(
        loaded.usable_read_len_p90,
        Some(summary.qc.usable_read_len_p90)
    );
    assert_eq!(loaded.n50, Some(summary.qc.n50));
    assert_eq!(
        loaded.singleton_fraction,
        Some(summary.qc.singleton_fraction)
    );
}

#[test]
fn qc_wrapper_with_max_count_null_reads() {
    let dir = tempfile::tempdir().unwrap();
    let qc_path = write_text(
        dir.path(),
        "qc_max_count_null.json",
        r#"{"sample": "s", "k": 21, "max_count": null, "qc": {"total_reads": 15, "n50": 120}}"#,
    );
    let qc = load_qc_metrics(&qc_path).unwrap();
    assert_eq!(qc.total_reads, Some(15));
    assert_eq!(qc.n50, Some(120));
    assert_eq!(qc.gc_fraction, None);

    let k = 21;
    let core = gen_distinct_kmers_u64(158001, k, 10);
    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = write_text(
        dir.path(),
        "panel_max_count_null.json",
        &serde_json::to_string(&panel).unwrap(),
    );
    let items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    let tab_path = dir.path().join("max_count_null.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);
    let out_path = dir.path().join("dosage_max_count_null.json");

    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--qc-json",
            qc_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(0),
        "grm kcount dosage failed on wrapper with max_count null: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let dj: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&out_path).unwrap()).unwrap();
    assert_eq!(dj["dosage_status"], "ok");
    assert_eq!(dj["qc"]["total_reads"], serde_json::json!(15));
    assert_eq!(dj["qc"]["n50"], serde_json::json!(120));
    assert!(dj["qc"]["gc_fraction"].is_null());
}

#[test]
fn target_list_keeps_names_differing_only_in_letter_case_n08() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(158008, k, 16);
    let core = pool[0..10].to_vec();
    let alpha_upper = pool[10..13].to_vec();
    let alpha_lower = pool[13..16].to_vec();

    let panel = CorePanel::new(k, InputType::Reads, None, core.clone()).unwrap();
    let panel_path = write_text(
        dir.path(),
        "panel_n08.json",
        &serde_json::to_string(&panel).unwrap(),
    );
    let targets_path = write_text(
        dir.path(),
        "targets_n08.json",
        &serde_json::to_string(&serde_json::json!({
            "k": k,
            "targets": {
                "AlphaLocus": alpha_upper,
                "alphalocus": alpha_lower,
            }
        }))
        .unwrap(),
    );
    let tp = TargetPanel::load(&targets_path).unwrap();
    assert_eq!(tp.targets.len(), 2);
    assert!(tp.targets.contains_key("AlphaLocus"));
    assert!(tp.targets.contains_key("alphalocus"));

    let mut items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    items.extend(alpha_upper.iter().map(|s| (s.clone(), 40)));
    items.extend(alpha_lower.iter().map(|s| (s.clone(), 60)));
    let tab_path = dir.path().join("n08.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let rep = extract_sample_dosage(&tab_path, &panel, Some(&tp), None, &DosageConfig::default())
        .unwrap();
    assert_eq!(rep.dosage_status, DosageStatus::Ok);
    assert_eq!(rep.d_core, 20.0);
    assert_eq!(rep.targets.len(), 2);

    let upper_rep = rep
        .targets
        .iter()
        .find(|t| t.target == "AlphaLocus")
        .expect("report missing AlphaLocus");
    assert_eq!(upper_rep.detected_kmers, 3);
    assert_eq!(upper_rep.median_raw_count, 40.0);
    assert_eq!(upper_rep.normalized_dosage, Some(2.0));

    let lower_rep = rep
        .targets
        .iter()
        .find(|t| t.target == "alphalocus")
        .expect("report missing alphalocus");
    assert_eq!(lower_rep.detected_kmers, 3);
    assert_eq!(lower_rep.median_raw_count, 60.0);
    assert_eq!(lower_rep.normalized_dosage, Some(3.0));

    let out_path = dir.path().join("dosage_n08.json");
    let res = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--targets",
            targets_path.to_str().unwrap(),
            "--out",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(0),
        "grm kcount dosage failed on case-distinct target names: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let dj: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&out_path).unwrap()).unwrap();
    assert_eq!(dj["dosage_status"], "ok");
    let targets = dj["targets"].as_array().unwrap();
    assert_eq!(targets.len(), 2);
    let upper_cli = targets
        .iter()
        .find(|t| t["target"] == "AlphaLocus")
        .expect("CLI report missing AlphaLocus");
    assert_eq!(upper_cli["median_raw_count"], serde_json::json!(40.0));
    assert_eq!(upper_cli["normalized_dosage"], serde_json::json!(2.0));
    let lower_cli = targets
        .iter()
        .find(|t| t["target"] == "alphalocus")
        .expect("CLI report missing alphalocus");
    assert_eq!(lower_cli["median_raw_count"], serde_json::json!(60.0));
    assert_eq!(lower_cli["normalized_dosage"], serde_json::json!(3.0));
}

#[test]
fn cli_dosage_and_panels_reject_control_characters_and_accept_clean_names() {
    // Synthetic / made-up inputs only.
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(126010, k, 14);
    let core = pool[0..10].to_vec();
    let target_ok = pool[10..12].to_vec();
    let target_alt = pool[12..14].to_vec();

    let clean_panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-clean".to_string()),
        core.clone(),
    )
    .unwrap();
    let clean_panel_path = write_text(
        dir.path(),
        "panel_clean.json",
        &serde_json::to_string(&clean_panel).unwrap(),
    );

    let mut items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    items.extend(target_ok.iter().map(|s| (s.clone(), 40)));
    items.extend(target_alt.iter().map(|s| (s.clone(), 60)));
    let tab_path = dir.path().join("ctrl_sample.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    let cli_bad_args = [
        ("tab", "x\ty"),
        ("lf", "x\ny"),
        ("cr", "x\ry"),
        ("bel", "x\x07y"),
        ("esc", "x\x1by"),
        ("us", "x\x1fy"),
        ("del", "x\x7fy"),
        ("c1_nel", "x\u{0085}y"),
    ];
    let json_bad_values = [
        ("tab", "x\ty"),
        ("lf", "x\ny"),
        ("cr", "x\ry"),
        ("nul", "x\0y"),
        ("bel", "x\x07y"),
        ("esc", "x\x1by"),
        ("us", "x\x1fy"),
        ("del", "x\x7fy"),
        ("c1_nel", "x\u{0085}y"),
    ];

    // 1) CLI `grm kcount dosage --name` refuses control characters and leaves no output file.
    for (label, bad) in cli_bad_args {
        let out = dir.path().join(format!("dosage_bad_name_{label}.json"));
        let res = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                clean_panel_path.to_str().unwrap(),
                "--name",
                bad,
                "--out",
                out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "CLI dosage --name accepted control character ({label})"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("control characters"),
            "CLI dosage --name ({label}) unexpected stderr: {stderr}"
        );
        assert!(!out.exists(), "CLI dosage --name ({label}) wrote output");
    }

    // 2) CLI `--expected-fold-id` refuses control characters in dosage and matrix-export.
    for (label, bad) in [
        ("tab", "fold\t_0"),
        ("lf", "fold\n_0"),
        ("del", "fold\x7f_0"),
    ] {
        let out_d = dir.path().join(format!("dosage_bad_ef_{label}.json"));
        let res_d = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                clean_panel_path.to_str().unwrap(),
                "--expected-fold-id",
                bad,
                "--out",
                out_d.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(res_d.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&res_d.stderr).contains("control characters"));
        assert!(!out_d.exists());

        let out_m = dir.path().join(format!("mat_bad_ef_{label}"));
        let res_m = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                tab_path.to_str().unwrap(),
                "--out-dir",
                out_m.to_str().unwrap(),
                "--mode",
                "dosage",
                "--core-panel",
                clean_panel_path.to_str().unwrap(),
                "--expected-fold-id",
                bad,
            ])
            .output()
            .unwrap();
        assert_eq!(res_m.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&res_m.stderr).contains("control characters"));
        assert!(!out_m.exists());
    }

    // 3) CLI `grm kcount build-core-panel --fold-id` refuses control characters.
    for (label, bad) in cli_bad_args {
        let out_p = dir.path().join(format!("build_bad_fold_{label}.json"));
        let res_p = grm_bin()
            .args([
                "kcount",
                "build-core-panel",
                "--input",
                tab_path.to_str().unwrap(),
                "--k",
                "21",
                "--input-type",
                "reads",
                "--fold-id",
                bad,
                "--out",
                out_p.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_p.status.code(),
            Some(1),
            "CLI build-core-panel --fold-id accepted control character ({label})"
        );
        let stderr = String::from_utf8_lossy(&res_p.stderr);
        assert!(
            stderr.contains("control characters"),
            "CLI build-core-panel --fold-id ({label}) unexpected stderr: {stderr}"
        );
        assert!(!out_p.exists());
    }

    // 4) CorePanel JSON with control chars in `fold_id` (including JSON \u0000) and a
    //    valid recomputed `panel_sha256` is refused by both `dosage` and `matrix-export`.
    for (label, bad) in json_bad_values {
        let forged_panel = CorePanel {
            schema_version: 1,
            k,
            input_type: InputType::Reads,
            fold_id: Some(bad.to_string()),
            panel_sha256: compute_panel_sha256(
                1,
                k,
                InputType::Reads,
                Some(bad),
                &clean_panel.kmers,
            ),
            kmers: clean_panel.kmers.clone(),
        };
        let bad_panel_path = write_text(
            dir.path(),
            &format!("panel_bad_fold_{label}.json"),
            &serde_json::to_string(&forged_panel).unwrap(),
        );

        let out_d = dir.path().join(format!("dosage_bad_panel_{label}.json"));
        let res_d = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                bad_panel_path.to_str().unwrap(),
                "--out",
                out_d.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_d.status.code(),
            Some(1),
            "CLI dosage accepted panel fold_id with control char ({label})"
        );
        assert!(
            String::from_utf8_lossy(&res_d.stderr).contains("control characters"),
            "CLI dosage panel fold_id ({label}) unexpected stderr: {}",
            String::from_utf8_lossy(&res_d.stderr)
        );
        assert!(!out_d.exists());

        let out_m = dir.path().join(format!("mat_bad_panel_{label}"));
        let res_m = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                tab_path.to_str().unwrap(),
                "--out-dir",
                out_m.to_str().unwrap(),
                "--mode",
                "dosage",
                "--core-panel",
                bad_panel_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_m.status.code(),
            Some(1),
            "CLI matrix-export accepted panel fold_id with control char ({label})"
        );
        assert!(
            String::from_utf8_lossy(&res_m.stderr).contains("control characters"),
            "CLI matrix-export panel fold_id ({label}) unexpected stderr: {}",
            String::from_utf8_lossy(&res_m.stderr)
        );
        assert!(!out_m.exists());
    }

    // 5) TargetPanel JSON with control chars in any target name (including JSON \u0000)
    //    is refused by `grm kcount dosage --targets`.
    for (label, bad) in json_bad_values {
        let mut map = BTreeMap::new();
        map.insert("ok_locus".to_string(), target_ok.clone());
        map.insert(bad.to_string(), target_alt.clone());
        let bad_tp = TargetPanel { k, targets: map };
        let bad_tp_path = write_text(
            dir.path(),
            &format!("targets_bad_{label}.json"),
            &serde_json::to_string(&bad_tp).unwrap(),
        );
        let out_t = dir.path().join(format!("dosage_bad_target_{label}.json"));
        let res_t = grm_bin()
            .args([
                "kcount",
                "dosage",
                "--table",
                tab_path.to_str().unwrap(),
                "--core-panel",
                clean_panel_path.to_str().unwrap(),
                "--targets",
                bad_tp_path.to_str().unwrap(),
                "--out",
                out_t.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_t.status.code(),
            Some(1),
            "CLI dosage accepted target name with control char ({label})"
        );
        assert!(
            String::from_utf8_lossy(&res_t.stderr).contains("control characters"),
            "CLI dosage target name ({label}) unexpected stderr: {}",
            String::from_utf8_lossy(&res_t.stderr)
        );
        assert!(!out_t.exists());
    }

    // 6) Clean non-control names pass across build-core-panel, TargetPanel, and dosage.
    let clean_fold = "fold 1_a-b.~";
    let built_panel_path = dir.path().join("built_clean_panel.json");
    let res_build_ok = grm_bin()
        .args([
            "kcount",
            "build-core-panel",
            "--input",
            tab_path.to_str().unwrap(),
            "--k",
            "21",
            "--input-type",
            "reads",
            "--fold-id",
            clean_fold,
            "--out",
            built_panel_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_build_ok.status.success(),
        "CLI build-core-panel clean fold_id failed: {}",
        String::from_utf8_lossy(&res_build_ok.stderr)
    );
    let built_json: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&built_panel_path).unwrap()).unwrap();
    assert_eq!(built_json["fold_id"], clean_fold);

    let clean_target = "locus 1_a-b.~";
    let clean_tp_path = write_text(
        dir.path(),
        "targets_clean.json",
        &serde_json::to_string(&serde_json::json!({
            "k": k,
            "targets": { clean_target: target_ok }
        }))
        .unwrap(),
    );
    let clean_sample = "sample 1_a-b.~";
    let clean_out = dir.path().join("dosage_clean.json");
    let res_ok = grm_bin()
        .args([
            "kcount",
            "dosage",
            "--table",
            tab_path.to_str().unwrap(),
            "--core-panel",
            built_panel_path.to_str().unwrap(),
            "--name",
            clean_sample,
            "--expected-fold-id",
            clean_fold,
            "--targets",
            clean_tp_path.to_str().unwrap(),
            "--out",
            clean_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_ok.status.success(),
        "CLI dosage clean names failed: {}",
        String::from_utf8_lossy(&res_ok.stderr)
    );
    let dj: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&clean_out).unwrap()).unwrap();
    assert_eq!(dj["sample"], clean_sample);
    assert_eq!(dj["fold_id"], clean_fold);
    assert_eq!(dj["dosage_status"], "ok");
    assert_eq!(dj["targets"][0]["target"], clean_target);
}

#[test]
fn cli_dosage_and_panels_reject_leading_and_trailing_control_chars() {
    // Synthetic / made-up inputs only.
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_distinct_kmers_u64(167001, k, 14);
    let core = pool[0..10].to_vec();
    let target_ok = pool[10..12].to_vec();
    let target_alt = pool[12..14].to_vec();

    let clean_panel = CorePanel::new(
        k,
        InputType::Reads,
        Some("fold-clean".to_string()),
        core.clone(),
    )
    .unwrap();
    let clean_panel_path = write_text(
        dir.path(),
        "panel_clean_b.json",
        &serde_json::to_string(&clean_panel).unwrap(),
    );

    let mut items: Vec<(String, u32)> = core.iter().map(|s| (s.clone(), 20)).collect();
    items.extend(target_ok.iter().map(|s| (s.clone(), 40)));
    items.extend(target_alt.iter().map(|s| (s.clone(), 60)));
    let tab_path = dir.path().join("boundary_sample.ktab");
    write_ktab_u64(&tab_path, "sample", k, InputModality::Reads, &items);

    // Whitespace controls (\t, \n, U+0085) plus C0/DEL/C1 edge chars.
    let cli_boundary_chars: [(&str, char); 7] = [
        ("tab", '\t'),
        ("lf", '\n'),
        ("nel", '\u{0085}'),
        ("us", '\x1f'),
        ("del", '\x7f'),
        ("c1_start", '\u{0080}'),
        ("c1_end", '\u{009f}'),
    ];
    let json_boundary_chars: [(&str, char); 8] = [
        ("tab", '\t'),
        ("lf", '\n'),
        ("nel", '\u{0085}'),
        ("nul", '\0'),
        ("us", '\x1f'),
        ("del", '\x7f'),
        ("c1_start", '\u{0080}'),
        ("c1_end", '\u{009f}'),
    ];

    // 1) CLI `grm kcount dosage --name` and `--expected-fold-id`, plus
    //    `grm kcount build-core-panel --fold-id`: leading and trailing separately.
    for (label, c) in cli_boundary_chars {
        for (end_lbl, bad) in [
            ("leading", format!("{c}val")),
            ("trailing", format!("val{c}")),
        ] {
            let out_dn = dir.path().join(format!("d_name_{label}_{end_lbl}.json"));
            let res_dn = grm_bin()
                .args([
                    "kcount",
                    "dosage",
                    "--table",
                    tab_path.to_str().unwrap(),
                    "--core-panel",
                    clean_panel_path.to_str().unwrap(),
                    "--name",
                    &bad,
                    "--out",
                    out_dn.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res_dn.status.code(),
                Some(1),
                "CLI dosage --name accepted {label} {end_lbl}"
            );
            assert!(
                String::from_utf8_lossy(&res_dn.stderr).contains("control characters"),
                "CLI dosage --name ({label} {end_lbl}) stderr: {}",
                String::from_utf8_lossy(&res_dn.stderr)
            );
            assert!(!out_dn.exists());

            let out_ef = dir.path().join(format!("d_ef_{label}_{end_lbl}.json"));
            let res_ef = grm_bin()
                .args([
                    "kcount",
                    "dosage",
                    "--table",
                    tab_path.to_str().unwrap(),
                    "--core-panel",
                    clean_panel_path.to_str().unwrap(),
                    "--expected-fold-id",
                    &bad,
                    "--out",
                    out_ef.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res_ef.status.code(),
                Some(1),
                "CLI dosage --expected-fold-id accepted {label} {end_lbl}"
            );
            assert!(
                String::from_utf8_lossy(&res_ef.stderr).contains("control characters"),
                "CLI dosage --expected-fold-id ({label} {end_lbl}) stderr: {}",
                String::from_utf8_lossy(&res_ef.stderr)
            );
            assert!(!out_ef.exists());

            let out_bcp = dir.path().join(format!("bcp_{label}_{end_lbl}.json"));
            let res_bcp = grm_bin()
                .args([
                    "kcount",
                    "build-core-panel",
                    "--input",
                    tab_path.to_str().unwrap(),
                    "--k",
                    "21",
                    "--input-type",
                    "reads",
                    "--fold-id",
                    &bad,
                    "--out",
                    out_bcp.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res_bcp.status.code(),
                Some(1),
                "CLI build-core-panel --fold-id accepted {label} {end_lbl}"
            );
            assert!(
                String::from_utf8_lossy(&res_bcp.stderr).contains("control characters"),
                "CLI build-core-panel --fold-id ({label} {end_lbl}) stderr: {}",
                String::from_utf8_lossy(&res_bcp.stderr)
            );
            assert!(!out_bcp.exists());
        }
    }

    // 2) CLI `grm kcount matrix-export --expected-fold-id` across pa, counts, and dosage:
    //    leading, middle, and trailing separately.
    for (label, c) in cli_boundary_chars {
        for (pos, bad) in [
            ("leading", format!("{c}fold")),
            ("middle", format!("fo{c}ld")),
            ("trailing", format!("fold{c}")),
        ] {
            for mode in ["pa", "counts", "dosage"] {
                let out_m = dir.path().join(format!("m_ef_{mode}_{label}_{pos}"));
                let mut cmd = grm_bin();
                cmd.args([
                    "kcount",
                    "matrix-export",
                    "--input",
                    tab_path.to_str().unwrap(),
                    "--out-dir",
                    out_m.to_str().unwrap(),
                    "--mode",
                    mode,
                    "--expected-fold-id",
                    &bad,
                ]);
                if mode == "dosage" {
                    cmd.args(["--core-panel", clean_panel_path.to_str().unwrap()]);
                }
                let res_m = cmd.output().unwrap();
                assert_eq!(
                    res_m.status.code(),
                    Some(1),
                    "CLI matrix-export --mode {mode} --expected-fold-id accepted {label} {pos}"
                );
                assert!(
                    String::from_utf8_lossy(&res_m.stderr).contains("control characters"),
                    "CLI matrix-export --mode {mode} --expected-fold-id ({label} {pos}) stderr: {}",
                    String::from_utf8_lossy(&res_m.stderr)
                );
                assert!(!out_m.exists());
            }
        }
    }

    // 3) Forged CorePanel JSON with valid recomputed panel_sha256: leading, middle, and
    //    trailing control characters (including JSON \u0000) refused by CLI dosage and
    //    matrix-export in --mode pa, --mode counts, and --mode dosage.
    for (label, c) in json_boundary_chars {
        for (pos, bad) in [
            ("leading", format!("{c}fold")),
            ("middle", format!("fo{c}ld")),
            ("trailing", format!("fold{c}")),
        ] {
            let forged_panel = CorePanel {
                schema_version: 1,
                k,
                input_type: InputType::Reads,
                fold_id: Some(bad.clone()),
                panel_sha256: compute_panel_sha256(
                    1,
                    k,
                    InputType::Reads,
                    Some(&bad),
                    &clean_panel.kmers,
                ),
                kmers: clean_panel.kmers.clone(),
            };
            let bad_panel_path = write_text(
                dir.path(),
                &format!("panel_b_{label}_{pos}.json"),
                &serde_json::to_string(&forged_panel).unwrap(),
            );

            // dosage --core-panel
            let out_d = dir.path().join(format!("d_cp_{label}_{pos}.json"));
            let res_d = grm_bin()
                .args([
                    "kcount",
                    "dosage",
                    "--table",
                    tab_path.to_str().unwrap(),
                    "--core-panel",
                    bad_panel_path.to_str().unwrap(),
                    "--out",
                    out_d.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res_d.status.code(),
                Some(1),
                "CLI dosage --core-panel accepted {label} {pos}"
            );
            assert!(
                String::from_utf8_lossy(&res_d.stderr).contains("control characters"),
                "CLI dosage --core-panel ({label} {pos}) stderr: {}",
                String::from_utf8_lossy(&res_d.stderr)
            );
            assert!(!out_d.exists());

            // matrix-export --mode pa/counts/dosage --core-panel
            for mode in ["pa", "counts", "dosage"] {
                let out_m = dir.path().join(format!("m_cp_{mode}_{label}_{pos}"));
                let res_m = grm_bin()
                    .args([
                        "kcount",
                        "matrix-export",
                        "--input",
                        tab_path.to_str().unwrap(),
                        "--out-dir",
                        out_m.to_str().unwrap(),
                        "--mode",
                        mode,
                        "--core-panel",
                        bad_panel_path.to_str().unwrap(),
                    ])
                    .output()
                    .unwrap();
                assert_eq!(
                    res_m.status.code(),
                    Some(1),
                    "CLI matrix-export --mode {mode} --core-panel accepted {label} {pos}"
                );
                assert!(
                    String::from_utf8_lossy(&res_m.stderr).contains("control characters"),
                    "CLI matrix-export --mode {mode} --core-panel ({label} {pos}) stderr: {}",
                    String::from_utf8_lossy(&res_m.stderr)
                );
                assert!(!out_m.exists());
            }
        }
    }

    // 4) TargetPanel JSON with leading and trailing control characters (including JSON \u0000)
    //    refused by CLI `grm kcount dosage --targets`.
    for (label, c) in json_boundary_chars {
        for (end_lbl, bad) in [
            ("leading", format!("{c}locus")),
            ("trailing", format!("locus{c}")),
        ] {
            let mut map = BTreeMap::new();
            map.insert("ok_locus".to_string(), target_ok.clone());
            map.insert(bad, target_alt.clone());
            let bad_tp = TargetPanel { k, targets: map };
            let bad_tp_path = write_text(
                dir.path(),
                &format!("tp_b_{label}_{end_lbl}.json"),
                &serde_json::to_string(&bad_tp).unwrap(),
            );
            let out_t = dir.path().join(format!("d_tp_{label}_{end_lbl}.json"));
            let res_t = grm_bin()
                .args([
                    "kcount",
                    "dosage",
                    "--table",
                    tab_path.to_str().unwrap(),
                    "--core-panel",
                    clean_panel_path.to_str().unwrap(),
                    "--targets",
                    bad_tp_path.to_str().unwrap(),
                    "--out",
                    out_t.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res_t.status.code(),
                Some(1),
                "CLI dosage --targets accepted {label} {end_lbl}"
            );
            assert!(
                String::from_utf8_lossy(&res_t.stderr).contains("control characters"),
                "CLI dosage --targets ({label} {end_lbl}) stderr: {}",
                String::from_utf8_lossy(&res_t.stderr)
            );
            assert!(!out_t.exists());
        }
    }

    // 5) Clean --core-panel and --expected-fold-id succeed under --mode pa and --mode counts.
    for mode in ["pa", "counts"] {
        let out_ok = dir.path().join(format!("m_ok_{mode}"));
        let res_ok = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                tab_path.to_str().unwrap(),
                "--out-dir",
                out_ok.to_str().unwrap(),
                "--mode",
                mode,
                "--core-panel",
                clean_panel_path.to_str().unwrap(),
                "--expected-fold-id",
                "fold-clean",
            ])
            .output()
            .unwrap();
        assert!(
            res_ok.status.success(),
            "CLI matrix-export --mode {mode} clean panel+fold failed: {}",
            String::from_utf8_lossy(&res_ok.stderr)
        );
    }
}
