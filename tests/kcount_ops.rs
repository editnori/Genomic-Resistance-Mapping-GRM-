// All inputs in this file are made up (synthetic); none comes from a real genome or sample.
//! Integration and CLI tests for streaming k-mer set algebra (`grm kcount op`)
//! and matrix export capped at 4,096 tables (`grm kcount matrix-export`).

use grm::dna::KmerSpace;
use grm::kcount::dosage::{CorePanel, InputType};
use grm::kcount::format::{
    DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, KtabWriteMeta, MAX_COUNT,
    encode_bucket_counts, encode_bucket_keys, hex_bytes, write_gr_kset, write_ktab,
    write_ktab_from_buckets,
};
use grm::kcount::key::{KmerKey, KmerSpace64, KmerSpace128, reverse_complement_u64};
use grm::kcount::ops::{
    MatrixExportConfig, MatrixLayout, MatrixMode, SetOp, SetOpConfig, export_matrix, run_set_op,
};
use grm::kset::{self, BUCKET_BITS, BUCKETS};
use grm::matrix::REVIEWED_COLUMNS;
use ring::digest::{Context as Sha256Context, SHA256};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn rep_kmer(pattern: &str, k: usize) -> String {
    pattern.chars().cycle().take(k).collect()
}

fn is_staging_name(name: &str) -> bool {
    name.ends_with(".part") || name.contains(".part.") || name.starts_with(".grm-ops-counts-")
}

fn assert_no_staging_files(dir: &Path) {
    for entry in fs::read_dir(dir).unwrap() {
        let name = entry.unwrap().file_name().to_string_lossy().into_owned();
        assert!(!is_staging_name(&name), "leftover staging file: {name}");
    }
}

fn assert_cli_inspect_verified(path: &Path) -> serde_json::Value {
    let inspect = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        inspect.status.success(),
        "CLI inspect --verify ({}) failed: {}",
        path.display(),
        String::from_utf8_lossy(&inspect.stderr)
    );
    let rep: serde_json::Value = serde_json::from_slice(&inspect.stdout).unwrap();
    assert_eq!(
        rep["verified"],
        true,
        "CLI inspect --verify ({}) did not report verified=true: {rep}",
        path.display()
    );
    rep
}

fn synth_key_in_bucket_u64(k: usize, bucket: usize, offset: u64) -> u64 {
    u64::bucket_floor(bucket, k, BUCKET_BITS) + offset
}

fn synth_key_in_bucket_u128(k: usize, bucket: usize, offset: u128) -> u128 {
    u128::bucket_floor(bucket, k, BUCKET_BITS) + offset
}

fn sha256_file(path: &Path) -> String {
    let bytes = fs::read(path).unwrap();
    let mut ctx = Sha256Context::new(&SHA256);
    ctx.update(&bytes);
    hex_bytes(ctx.finish().as_ref())
}

fn build_ktab_u64(
    path: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    items: &[(&str, u32)],
) {
    let sp = KmerSpace64::new(k);
    let mut entries: Vec<(u64, u32)> = items
        .iter()
        .map(|&(s, c)| (sp.mix(sp.canonical(s).unwrap()), c))
        .collect();
    entries.sort_unstable_by_key(|&(key, _)| key);
    let sat = entries.iter().filter(|&&(_, c)| c == MAX_COUNT).count() as u64;
    write_ktab(path, name, k, modality, 1, sat, &entries).unwrap();
}

fn build_grk_u64(path: &Path, name: &str, k: usize, modality: InputModality, kmers: &[&str]) {
    let sp = KmerSpace64::new(k);
    let mut keys: Vec<u64> = kmers
        .iter()
        .map(|&s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    keys.sort_unstable();
    write_gr_kset(path, name, k, modality, &keys).unwrap();
}

fn build_v1_u64(path: &Path, name: &str, k: usize, kmers: &[&str]) {
    let sp = KmerSpace::new(k);
    let mut keys: Vec<u64> = kmers
        .iter()
        .map(|&s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    keys.sort_unstable();
    kset::write(path, name, &sp, &keys).unwrap();
}

fn build_ktab_u128(
    path: &Path,
    name: &str,
    k: usize,
    modality: InputModality,
    items: &[(&str, u32)],
) {
    let sp = KmerSpace128::new(k);
    let mut entries: Vec<(u128, u32)> = items
        .iter()
        .map(|&(s, c)| (sp.mix(sp.canonical(s).unwrap()), c))
        .collect();
    entries.sort_unstable_by_key(|&(key, _)| key);
    let sat = entries.iter().filter(|&&(_, c)| c == MAX_COUNT).count() as u64;
    write_ktab(path, name, k, modality, 1, sat, &entries).unwrap();
}

fn build_grk_u128(path: &Path, name: &str, k: usize, modality: InputModality, kmers: &[&str]) {
    let sp = KmerSpace128::new(k);
    let mut keys: Vec<u128> = kmers
        .iter()
        .map(|&s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    keys.sort_unstable();
    write_gr_kset(path, name, k, modality, &keys).unwrap();
}

#[test]
fn set_ops_exact_counts_and_saturation_for_u64_and_u128() {
    let dir = tempfile::tempdir().unwrap();

    // --- k = 21 (u64 path), mixing .ktab, .kset v1, and .grk across 2 and 3 tables ---
    let k21 = 21;
    let sp21 = KmerSpace64::new(k21);
    let a_s = rep_kmer("A", k21);
    let b_s = rep_kmer("C", k21);
    let c_s = rep_kmer("ACGT", k21);
    let d_s = rep_kmer("TGCA", k21);
    let e_s = rep_kmer("GCTA", k21);
    let (a, b, c, d, e) = (
        a_s.as_str(),
        b_s.as_str(),
        c_s.as_str(),
        d_s.as_str(),
        e_s.as_str(),
    );

    let t1 = dir.path().join("t1.ktab");
    let t2 = dir.path().join("t2.ktab");
    let t3_v1 = dir.path().join("t3.kset");
    let t3_gr = dir.path().join("t3.grk");

    build_ktab_u64(
        &t1,
        "s1",
        k21,
        InputModality::Reads,
        &[(a, 5), (b, 10), (c, 4), (e, 9)],
    );
    build_ktab_u64(
        &t2,
        "s2",
        k21,
        InputModality::Reads,
        &[(a, 7), (b, 3), (d, 11)],
    );
    build_v1_u64(&t3_v1, "s3", k21, &[b, c, d]); // presence-only (count = 1 each)
    build_grk_u64(&t3_gr, "s3", k21, InputModality::Reads, &[b, c, d]);

    let key21 = |s: &str| sp21.mix(sp21.canonical(s).unwrap());

    // 2-table union: exact sums 5 + 7 = 12, 10 + 3 = 13, 4, 11, 9; modality Reads.
    let u2_path = dir.path().join("u2.ktab");
    let u2 = run_set_op(
        SetOp::Union,
        &[t1.clone(), t2.clone()],
        &u2_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(u2.n_kmers_out, 5);
    assert_eq!(u2.max_count_out, 13);
    assert_eq!(u2.saturated_counts, 0);
    assert!(!u2.counts_saturated);
    assert_eq!(u2.modality, InputModality::Reads);
    let u2_map: HashMap<u64, u32> = KtabReader::open_verified(&u2_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(u2_map[&key21(a)], 12);
    assert_eq!(u2_map[&key21(b)], 13);
    assert_eq!(u2_map[&key21(c)], 4);
    assert_eq!(u2_map[&key21(d)], 11);
    assert_eq!(u2_map[&key21(e)], 9);

    // 2-table intersect: min counts (a -> min(5,7)=5, b -> min(10,3)=3).
    let i2_path = dir.path().join("i2.ktab");
    let i2 = run_set_op(
        SetOp::Intersect,
        &[t1.clone(), t2.clone()],
        &i2_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(i2.n_kmers_out, 2);
    assert_eq!(i2.max_count_out, 5);
    let i2_map: HashMap<u64, u32> = KtabReader::open_verified(&i2_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(i2_map[&key21(a)], 5);
    assert_eq!(i2_map[&key21(b)], 3);

    // 2-table diff (t1 \ t2): c (4), e (9).
    let d2_path = dir.path().join("d2.ktab");
    let d2 = run_set_op(
        SetOp::Diff,
        &[t1.clone(), t2.clone()],
        &d2_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(d2.n_kmers_out, 2);
    let d2_map: HashMap<u64, u32> = KtabReader::open_verified(&d2_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(d2_map[&key21(c)], 4);
    assert_eq!(d2_map[&key21(e)], 9);

    // 2-table symdiff: c (4), d (11), e (9).
    let s2_path = dir.path().join("s2.ktab");
    let s2 = run_set_op(
        SetOp::SymDiff,
        &[t1.clone(), t2.clone()],
        &s2_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(s2.n_kmers_out, 3);
    let s2_map: HashMap<u64, u32> = KtabReader::open_verified(&s2_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(s2_map[&key21(c)], 4);
    assert_eq!(s2_map[&key21(d)], 11);
    assert_eq!(s2_map[&key21(e)], 9);

    // 3-table mixed formats (.ktab + .kset v1 + .grk):
    // Legacy .kset v1 requires allow_unchecked_kset: true; refused by default.
    let inputs3 = vec![t1.clone(), t2.clone(), t3_v1.clone()];
    let v1_cfg = SetOpConfig {
        allow_unchecked_kset: true,
        ..Default::default()
    };
    let u3_path = dir.path().join("u3.ktab");
    let err_u3_default =
        run_set_op(SetOp::Union, &inputs3, &u3_path, &SetOpConfig::default()).unwrap_err();
    assert!(
        format!("{err_u3_default:#}").contains("--allow-unchecked-kset")
            && format!("{err_u3_default:#}").contains("checksum"),
        "expected unchecked kset refusal, got: {err_u3_default:#}"
    );
    assert!(!u3_path.exists());

    // Union: a=12, b=14, c=5, d=12, e=9; modality Unknown because t3_v1 has no modality.
    let u3 = run_set_op(SetOp::Union, &inputs3, &u3_path, &v1_cfg).unwrap();
    assert_eq!(u3.modality, InputModality::Unknown);
    let u3_map: HashMap<u64, u32> = KtabReader::open_verified(&u3_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(u3_map[&key21(a)], 12);
    assert_eq!(u3_map[&key21(b)], 14);
    assert_eq!(u3_map[&key21(c)], 5);
    assert_eq!(u3_map[&key21(d)], 12);
    assert_eq!(u3_map[&key21(e)], 9);

    // Intersect of 3: only b (min(10, 3, 1) = 1).
    let i3_path = dir.path().join("i3.ktab");
    let i3 = run_set_op(SetOp::Intersect, &inputs3, &i3_path, &v1_cfg).unwrap();
    assert_eq!(i3.n_kmers_out, 1);
    assert_eq!(i3.max_count_out, 1);
    assert!(i3.presence_only);
    let i3_entries = KtabReader::open_verified(&i3_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(i3_entries, vec![(key21(b), 1)]);

    // Diff of 3 (t1 \ (t2 U t3_v1)): only e (9).
    let d3_path = dir.path().join("d3.ktab");
    let d3 = run_set_op(SetOp::Diff, &inputs3, &d3_path, &v1_cfg).unwrap();
    assert_eq!(d3.n_kmers_out, 1);
    let d3_entries = KtabReader::open_verified(&d3_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(d3_entries, vec![(key21(e), 9)]);

    // SymDiff of 3 (odd occurrence counts): b (in 3 -> sum 14), e (in 1 -> sum 9).
    let s3_path = dir.path().join("s3.ktab");
    let s3 = run_set_op(SetOp::SymDiff, &inputs3, &s3_path, &v1_cfg).unwrap();
    assert_eq!(s3.n_kmers_out, 2);
    let s3_map: HashMap<u64, u32> = KtabReader::open_verified(&s3_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(s3_map[&key21(b)], 14);
    assert_eq!(s3_map[&key21(e)], 9);

    // Mixing t1 (.ktab, Reads), t2 (.ktab, Reads), and t3_gr (.grk, Reads) preserves Reads.
    let u3_reads_path = dir.path().join("u3_reads.grk");
    let u3_reads = run_set_op(
        SetOp::Union,
        &[t1, t2, t3_gr],
        &u3_reads_path,
        &SetOpConfig {
            presence_only_out: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(u3_reads.modality, InputModality::Reads);
    assert_eq!(u3_reads.format, "GRMKGR1");
    assert_eq!(
        GrKsetReader::open_verified(&u3_reads_path)
            .unwrap()
            .modality,
        InputModality::Reads
    );

    // --- k = 45 (u128 path), mixing .ktab and .grk across 2 and 3 tables ---
    let k45 = 45;
    let sp45 = KmerSpace128::new(k45);
    let w1_s = rep_kmer("ACGT", k45);
    let w2_s = rep_kmer("TGCA", k45);
    let w3_s = rep_kmer("GGATCC", k45);
    let w4_s = rep_kmer("AATTCC", k45);
    let (w1, w2, w3, w4) = (w1_s.as_str(), w2_s.as_str(), w3_s.as_str(), w4_s.as_str());
    let key45 = |s: &str| sp45.mix(sp45.canonical(s).unwrap());

    let wt1 = dir.path().join("w1.ktab");
    let wt2 = dir.path().join("w2.ktab");
    let wt3 = dir.path().join("w3.grk");
    build_ktab_u128(
        &wt1,
        "w1",
        k45,
        InputModality::Assembly,
        &[(w1, 6), (w2, 2_500_000_000), (w3, 8)],
    );
    build_ktab_u128(
        &wt2,
        "w2",
        k45,
        InputModality::Assembly,
        &[(w1, 9), (w2, 2_500_000_000), (w4, 3)],
    );
    build_grk_u128(&wt3, "w3", k45, InputModality::Assembly, &[w1, w2, w4]);

    // 3-table symdiff overflows u32 on w2 (2.5e9 + 2.5e9 + 1 > u32::MAX): refused by default.
    let w_sym_fail = dir.path().join("w_sym_fail.ktab");
    assert!(
        run_set_op(
            SetOp::SymDiff,
            &[wt1.clone(), wt2.clone(), wt3.clone()],
            &w_sym_fail,
            &SetOpConfig::default(),
        )
        .is_err()
    );
    // Allowed with allow_saturation: w1 (6+9+1=16), w2 (clamped u32::MAX), w3 (8); w4 is in 2 (even -> excluded).
    let w_sym_ok = dir.path().join("w_sym_ok.ktab");
    let ws = run_set_op(
        SetOp::SymDiff,
        &[wt1.clone(), wt2.clone(), wt3.clone()],
        &w_sym_ok,
        &SetOpConfig {
            allow_saturation: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(ws.n_kmers_out, 3);
    assert_eq!(ws.saturated_counts, 1);
    assert!(ws.counts_saturated);
    assert_eq!(ws.modality, InputModality::Assembly);
    let ws_map: HashMap<u128, u32> = KtabReader::open_verified(&w_sym_ok)
        .unwrap()
        .read_all::<u128>()
        .unwrap()
        .into_iter()
        .collect();
    assert_eq!(ws_map[&key45(w1)], 16);
    assert_eq!(ws_map[&key45(w2)], u32::MAX);
    assert_eq!(ws_map[&key45(w3)], 8);

    // Intersect at k = 45 across 3 tables: w1 (min(6,9,1)=1), w2 (min(2.5e9,2.5e9,1)=1).
    let wi_path = dir.path().join("w_inter.ktab");
    let wi = run_set_op(
        SetOp::Intersect,
        &[wt1.clone(), wt2.clone(), wt3.clone()],
        &wi_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(wi.n_kmers_out, 2);
    assert_eq!(wi.max_count_out, 1);

    // Diff at k = 45: only w3 (8).
    let wd_path = dir.path().join("w_diff.ktab");
    let wd = run_set_op(
        SetOp::Diff,
        &[wt1, wt2, wt3],
        &wd_path,
        &SetOpConfig::default(),
    )
    .unwrap();
    assert_eq!(wd.n_kmers_out, 1);
    let wd_entries = KtabReader::open_verified(&wd_path)
        .unwrap()
        .read_all::<u128>()
        .unwrap();
    assert_eq!(wd_entries, vec![(key45(w3), 8)]);
}

#[test]
fn unequal_k_rejected_across_all_ops_and_matrix_export() {
    let dir = tempfile::tempdir().unwrap();
    let k21_path = dir.path().join("k21.ktab");
    let k31_path = dir.path().join("k31.ktab");
    let s21 = rep_kmer("ACGT", 21);
    let s31 = rep_kmer("ACGT", 31);
    build_ktab_u64(
        &k21_path,
        "sample",
        21,
        InputModality::Assembly,
        &[(s21.as_str(), 2)],
    );
    build_ktab_u64(
        &k31_path,
        "sample",
        31,
        InputModality::Assembly,
        &[(s31.as_str(), 2)],
    );

    let pair = vec![k21_path, k31_path];
    for op in [SetOp::Union, SetOp::Intersect, SetOp::Diff, SetOp::SymDiff] {
        let err = run_set_op(
            op,
            &pair,
            &dir.path().join(format!("{op:?}.ktab")),
            &SetOpConfig::default(),
        )
        .unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("k mismatch"),
            "op {op:?} did not report k mismatch: {msg}"
        );
    }

    let err = export_matrix(
        &pair,
        &dir.path().join("mat"),
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err:#}").contains("k mismatch"),
        "matrix-export did not report k mismatch: {err:#}"
    );
}

#[test]
fn matrix_export_exact_cells_sparse_and_dense_prevalence_and_cap() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let k1_s = rep_kmer("A", k); // support 1: [5, 0, 0]
    let k2_s = rep_kmer("C", k); // support 2: [2, 8, 0]
    let k3_s = rep_kmer("ACGT", k); // support 3: [4, 1, 9]
    let k4_s = rep_kmer("TGCA", k); // support 2: [0, 3, 6]
    let (k1, k2, k3, k4) = (k1_s.as_str(), k2_s.as_str(), k3_s.as_str(), k4_s.as_str());

    let t0 = dir.path().join("secret_genome_alpha.ktab");
    let t1 = dir.path().join("secret_genome_beta.ktab");
    let t2 = dir.path().join("secret_genome_gamma.ktab");
    build_ktab_u64(
        &t0,
        "secret_header_a",
        k,
        InputModality::Reads,
        &[(k1, 5), (k2, 2), (k3, 4)],
    );
    build_ktab_u64(
        &t1,
        "secret_header_b",
        k,
        InputModality::Reads,
        &[(k2, 8), (k3, 1), (k4, 3)],
    );
    build_ktab_u64(
        &t2,
        "secret_header_c",
        k,
        InputModality::Reads,
        &[(k3, 9), (k4, 6)],
    );

    let inputs = vec![t0, t1, t2];

    // Expected counts indexed by canonical decoded k-mer sequence.
    let expected_counts: HashMap<String, [u32; 3]> = [
        (sp.decode(sp.canonical(k1).unwrap()), [5, 0, 0]),
        (sp.decode(sp.canonical(k2).unwrap()), [2, 8, 0]),
        (sp.decode(sp.canonical(k3).unwrap()), [4, 1, 9]),
        (sp.decode(sp.canonical(k4).unwrap()), [0, 3, 6]),
    ]
    .into_iter()
    .collect();

    // 1) Dense PA (all 4 features), default sample names s000001..s000003.
    let dense_pa_dir = dir.path().join("dense_pa");
    let man = export_matrix(
        &inputs,
        &dense_pa_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Pa,
            layout: MatrixLayout::Dense,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(man.n_samples, 3);
    assert_eq!(man.n_features, 4);
    assert_eq!(man.n_missing_samples, 0);
    assert_eq!(
        man.samples
            .iter()
            .map(|s| s.sample.as_str())
            .collect::<Vec<_>>(),
        vec!["s000001", "s000002", "s000003"]
    );
    assert_eq!(
        man.sha256_features,
        sha256_file(&dense_pa_dir.join("features.tsv"))
    );
    assert_eq!(
        man.sha256_matrix,
        sha256_file(&dense_pa_dir.join("matrix.tsv"))
    );
    assert_eq!(
        man.sha256_missing_mask,
        sha256_file(&dense_pa_dir.join("missing_mask.tsv"))
    );

    // Check zero leaks of filenames or embedded .ktab header names across ALL outputs.
    for fname in [
        "features.tsv",
        "matrix.tsv",
        "missing_mask.tsv",
        "manifest.json",
    ] {
        let content = fs::read_to_string(dense_pa_dir.join(fname)).unwrap();
        for forbidden in [
            "secret_genome_alpha",
            "secret_genome_beta",
            "secret_genome_gamma",
            "secret_header_a",
            "secret_header_b",
            "secret_header_c",
        ] {
            assert!(
                !content.contains(forbidden),
                "{fname} leaked forbidden token {forbidden}"
            );
        }
    }

    let feat_text = fs::read_to_string(dense_pa_dir.join("features.tsv")).unwrap();
    let feat_rows: Vec<Vec<&str>> = feat_text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(feat_rows.len(), 4);

    let mat_text = fs::read_to_string(dense_pa_dir.join("matrix.tsv")).unwrap();
    let mut mat_lines = mat_text.lines();
    assert_eq!(
        mat_lines.next().unwrap(),
        "feature_idx\ts000001\ts000002\ts000003"
    );
    for (row_idx, line) in mat_lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 4);
        assert_eq!(cols[0], row_idx.to_string());
        let seq = feat_rows[row_idx][2];
        let want_cnt = expected_counts[seq];
        for s in 0..3 {
            let want_pa = if want_cnt[s] > 0 { "1" } else { "0" };
            assert_eq!(
                cols[s + 1],
                want_pa,
                "dense PA mismatch on {seq} sample {s}"
            );
        }
    }

    // 2) Dense Counts with custom sample names.
    let dense_cnt_dir = dir.path().join("dense_cnt");
    let man_cnt = export_matrix(
        &inputs,
        &dense_cnt_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Counts,
            layout: MatrixLayout::Dense,
            sample_names: Some(vec!["gA".into(), "gB".into(), "gC".into()]),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(man_cnt.n_features, 4);
    let cnt_text = fs::read_to_string(dense_cnt_dir.join("matrix.tsv")).unwrap();
    let mut cnt_lines = cnt_text.lines();
    assert_eq!(cnt_lines.next().unwrap(), "feature_idx\tgA\tgB\tgC");
    for (row_idx, line) in cnt_lines.enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        let seq = feat_rows[row_idx][2];
        let want_cnt = expected_counts[seq];
        for s in 0..3 {
            assert_eq!(
                cols[s + 1],
                want_cnt[s].to_string(),
                "dense counts mismatch on {seq} sample {s}"
            );
        }
    }

    // 3) Sparse PA: exact non-zero entries ONLY (zero absent entries emitted!).
    let sparse_pa_dir = dir.path().join("sparse_pa");
    export_matrix(
        &inputs,
        &sparse_pa_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Pa,
            layout: MatrixLayout::Sparse,
            ..Default::default()
        },
    )
    .unwrap();
    let spa_text = fs::read_to_string(sparse_pa_dir.join("matrix.tsv")).unwrap();
    let mut spa_lines = spa_text.lines();
    assert_eq!(spa_lines.next().unwrap(), "feature_idx\tsample_idx\tvalue");
    let mut observed_pa: HashMap<(usize, usize), &str> = HashMap::new();
    for line in spa_lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 3);
        let fi: usize = cols[0].parse().unwrap();
        let si: usize = cols[1].parse().unwrap();
        assert_eq!(cols[2], "1");
        assert!(observed_pa.insert((fi, si), cols[2]).is_none());
    }
    // Total present pairs across k1(1), k2(2), k3(3), k4(2) = 8 exact entries!
    assert_eq!(observed_pa.len(), 8);
    for (fi, frow) in feat_rows.iter().enumerate() {
        let want_cnt = expected_counts[frow[2]];
        for (si, &c) in want_cnt.iter().enumerate() {
            assert_eq!(
                observed_pa.contains_key(&(fi, si)),
                c > 0,
                "sparse PA presence mismatch at ({fi}, {si})"
            );
        }
    }

    // 4) Sparse Counts with --min-prevalence 0.65 (keeps support >= 2 of 3 -> k2, k3, k4).
    let sparse_cnt_dir = dir.path().join("sparse_cnt_prev");
    let man_sp = export_matrix(
        &inputs,
        &sparse_cnt_dir,
        &MatrixExportConfig {
            mode: MatrixMode::Counts,
            layout: MatrixLayout::Sparse,
            min_prevalence: Some(0.65),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(man_sp.n_features, 3);
    let sp_feats_text = fs::read_to_string(sparse_cnt_dir.join("features.tsv")).unwrap();
    let sp_feats: Vec<Vec<&str>> = sp_feats_text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(sp_feats.len(), 3);
    for frow in &sp_feats {
        assert_ne!(frow[2], sp.decode(sp.canonical(k1).unwrap()));
    }
    let sc_text = fs::read_to_string(sparse_cnt_dir.join("matrix.tsv")).unwrap();
    let mut sc_observed: HashMap<(usize, usize), u32> = HashMap::new();
    for line in sc_text.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let fi: usize = cols[0].parse().unwrap();
        let si: usize = cols[1].parse().unwrap();
        let val: u32 = cols[2].parse().unwrap();
        assert!(val > 0, "sparse counts must never emit 0");
        sc_observed.insert((fi, si), val);
    }
    // k2(2) + k3(3) + k4(2) = 7 exact non-zero entries.
    assert_eq!(sc_observed.len(), 7);
    for (fi, frow) in sp_feats.iter().enumerate() {
        let want_cnt = expected_counts[frow[2]];
        for (si, &c) in want_cnt.iter().enumerate() {
            if c > 0 {
                assert_eq!(sc_observed[&(fi, si)], c);
            } else {
                assert!(!sc_observed.contains_key(&(fi, si)));
            }
        }
    }

    // 5) REVIEWED_COLUMNS + 1 inputs rejected without opening files.
    let too_many: Vec<PathBuf> = (0..=REVIEWED_COLUMNS)
        .map(|i| dir.path().join(format!("missing_path_{i}.ktab")))
        .collect();
    let err_cap = export_matrix(
        &too_many,
        &dir.path().join("never"),
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    let cap_msg = format!("{err_cap:#}");
    assert!(
        cap_msg.contains("4096"),
        "expected REVIEWED_COLUMNS (4096) rejection before opening files, got: {cap_msg}"
    );
    assert!(!dir.path().join("never").exists());
}

#[test]
fn cli_op_and_matrix_export_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1_s = rep_kmer("A", k);
    let k2_s = rep_kmer("C", k);
    let k3_s = rep_kmer("ACGT", k);
    let (k1, k2, k3) = (k1_s.as_str(), k2_s.as_str(), k3_s.as_str());

    let secret_a = "private_isolate_path_11111";
    let secret_b = "private_isolate_path_22222";
    let in_a = dir.path().join(format!("{secret_a}.ktab"));
    let in_b = dir.path().join(format!("{secret_b}.ktab"));
    build_ktab_u64(
        &in_a,
        secret_a,
        k,
        InputModality::Reads,
        &[(k1, 5), (k2, 3_000_000_000)],
    );
    build_ktab_u64(
        &in_b,
        secret_b,
        k,
        InputModality::Reads,
        &[(k1, 7), (k2, 2_000_000_000), (k3, 4)],
    );

    // 1) CLI union without --allow-saturation fails non-zero.
    let u_fail = dir.path().join("u_fail.ktab");
    let res = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out",
            u_fail.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res.status.success());
    assert!(!u_fail.exists());

    // 2) CLI union with --allow-saturation succeeds, defaults sample name to "sample",
    //    records saturation, and leaks 0 input filename/path strings.
    let u_ok = dir.path().join("u_ok.ktab");
    let res = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out",
            u_ok.to_str().unwrap(),
            "--allow-saturation",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "cli union failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let stdout = String::from_utf8(res.stdout).unwrap();
    assert!(!stdout.contains(secret_a));
    assert!(!stdout.contains(secret_b));
    let j: serde_json::Value = serde_json::from_str(&stdout).unwrap();
    assert_eq!(j["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(j["modality"], "reads");
    assert_eq!(j["n_kmers_out"], 3);
    assert_eq!(j["max_count_out"], u32::MAX);
    assert_eq!(j["saturated_counts"], 1);
    assert_eq!(j["counts_saturated"], true);
    let r_u = KtabReader::open_verified(&u_ok).unwrap();
    assert_eq!(r_u.name, DEFAULT_SAMPLE_NAME);
    assert_eq!(r_u.saturated_counts, 1);

    // 3) Extension mismatch refused by CLI.
    let res_ext = grm_bin()
        .args([
            "kcount",
            "op",
            "intersect",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.grk").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res_ext.status.success());
    assert!(String::from_utf8_lossy(&res_ext.stderr).contains("disagrees"));

    // 4) CLI intersect --presence-only, diff, and symdiff write verified outputs with default sample "sample".
    let i_gr = dir.path().join("inter.grk");
    let res_i = grm_bin()
        .args([
            "kcount",
            "op",
            "intersect",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out",
            i_gr.to_str().unwrap(),
            "--presence-only",
        ])
        .output()
        .unwrap();
    assert!(res_i.status.success());
    assert_eq!(
        GrKsetReader::open_verified(&i_gr).unwrap().name,
        DEFAULT_SAMPLE_NAME
    );

    let d_tab = dir.path().join("diff.ktab");
    let res_d = grm_bin()
        .args([
            "kcount",
            "op",
            "diff",
            "--input",
            in_b.to_str().unwrap(),
            "--input",
            in_a.to_str().unwrap(),
            "--out",
            d_tab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res_d.status.success());
    let dj: serde_json::Value = serde_json::from_slice(&res_d.stdout).unwrap();
    assert_eq!(dj["n_kmers_out"], 1);
    assert_eq!(dj["max_count_out"], 4);
    assert_eq!(dj["sample"], DEFAULT_SAMPLE_NAME);

    let sd_tab = dir.path().join("symdiff.ktab");
    let res_sd = grm_bin()
        .args([
            "kcount",
            "op",
            "symdiff",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out",
            sd_tab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res_sd.status.success());
    let sdj: serde_json::Value = serde_json::from_slice(&res_sd.stdout).unwrap();
    assert_eq!(sdj["n_kmers_out"], 1);
    assert_eq!(sdj["max_count_out"], 4);
    assert_eq!(sdj["sample"], DEFAULT_SAMPLE_NAME);

    // 5) CLI matrix-export default naming ("s000001", "s000002"), --min-prevalence, 0 leaks.
    let mat_dir = dir.path().join("cli_mat");
    let res_m = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            in_a.to_str().unwrap(),
            "--input",
            in_b.to_str().unwrap(),
            "--out-dir",
            mat_dir.to_str().unwrap(),
            "--mode",
            "counts",
            "--layout",
            "dense",
            "--min-prevalence",
            "1.0",
        ])
        .output()
        .unwrap();
    assert!(
        res_m.status.success(),
        "cli matrix-export failed: {}",
        String::from_utf8_lossy(&res_m.stderr)
    );
    let m_stdout = String::from_utf8(res_m.stdout).unwrap();
    assert!(!m_stdout.contains(secret_a));
    assert!(!m_stdout.contains(secret_b));
    let mj: serde_json::Value = serde_json::from_str(&m_stdout).unwrap();
    assert_eq!(mj["n_features"], 2); // k1 and k2 have prevalence 1.0; k3 is 0.5
    assert_eq!(mj["samples"][0]["sample"], "s000001");
    assert_eq!(mj["samples"][1]["sample"], "s000002");

    for fname in [
        "features.tsv",
        "matrix.tsv",
        "missing_mask.tsv",
        "manifest.json",
    ] {
        let text = fs::read_to_string(mat_dir.join(fname)).unwrap();
        assert!(!text.contains(secret_a), "{fname} leaked {secret_a}");
        assert!(!text.contains(secret_b), "{fname} leaked {secret_b}");
    }
    let mat_text = fs::read_to_string(mat_dir.join("matrix.tsv")).unwrap();
    assert!(mat_text.starts_with("feature_idx\ts000001\ts000002\n"));
}

#[test]
fn cli_matrix_export_4097_preopen_cap_atomicity_and_ktab_header_checks() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1_s = rep_kmer("A", k);
    let k2_s = rep_kmer("C", k);
    let (k1, k2) = (k1_s.as_str(), k2_s.as_str());

    // 1) F221-F1 + F221-F2: CLI matrix-export --mode dosage with 4,097 nonexistent
    //    inputs AND a nonexistent --core-panel rejects via REVIEWED_COLUMNS (4096)
    //    before opening the core panel or any input file.
    let never_dir = dir.path().join("cli_never_created");
    let missing_panel = dir.path().join("does_not_exist_panel.json");
    let mut cmd = grm_bin();
    cmd.args([
        "kcount",
        "matrix-export",
        "--mode",
        "dosage",
        "--core-panel",
        missing_panel.to_str().unwrap(),
        "--out-dir",
        never_dir.to_str().unwrap(),
    ]);
    for i in 0..=REVIEWED_COLUMNS {
        cmd.arg("--input").arg(format!("no_{i}"));
    }
    let res = cmd.output().unwrap();
    assert!(!res.status.success());
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(
        stderr.contains("4096"),
        "expected REVIEWED_COLUMNS (4096) refusal before opening core panel, got: {stderr}"
    );
    assert!(
        !stderr.contains("read core panel"),
        "core panel should not be opened before REVIEWED_COLUMNS check: {stderr}"
    );
    assert!(!never_dir.exists());

    // 2) F221-F5: Mid-stream bucket failure on a damaged .kset v1 must leave ZERO
    //    output files behind (no stale missing_mask.tsv, features.tsv, matrix.tsv,
    //    manifest.json, or .part files).
    let damaged_v1 = dir.path().join("damaged.kset");
    build_v1_u64(&damaged_v1, "v1", k, &[k1, k2]);
    let mut v1_bytes = fs::read(&damaged_v1).unwrap();
    // Flip high continuation bit on last payload byte so KsetReader::open succeeds
    // and read_bucket fails mid-stream with truncated varint.
    *v1_bytes.last_mut().unwrap() |= 0x80;
    fs::write(&damaged_v1, &v1_bytes).unwrap();

    let good_ktab = dir.path().join("good.ktab");
    build_ktab_u64(&good_ktab, "sample", k, InputModality::Reads, &[(k1, 5)]);

    let atomic_dir = dir.path().join("atomic_err_out");
    let err_no_opt = export_matrix(
        &[good_ktab.clone(), damaged_v1.clone()],
        &atomic_dir,
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_no_opt:#}").contains("--allow-unchecked-kset"),
        "expected unchecked kset refusal without opt-in, got: {err_no_opt:#}"
    );
    assert!(!atomic_dir.exists());

    let err = export_matrix(
        &[good_ktab.clone(), damaged_v1],
        &atomic_dir,
        &MatrixExportConfig {
            allow_unchecked_kset: true,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err:#}").contains("varint"),
        "expected mid-stream varint error on damaged .kset v1, got: {err:#}"
    );
    for fname in [
        "missing_mask.tsv",
        "missing_mask.tsv.part",
        "features.tsv",
        "features.tsv.part",
        "matrix.tsv",
        "matrix.tsv.part",
        "manifest.json",
        "manifest.json.part",
    ] {
        assert!(
            !atomic_dir.join(fname).exists(),
            "mid-stream error left behind partial file {fname}"
        );
    }

    // 3) Rehashed .ktab with forged saturated_counts > counts_at_cap passes open()
    //    SHA-256 check but must be rejected by both run_set_op and export_matrix
    //    before writing any output file.
    let forged_ktab = dir.path().join("forged_sat.ktab");
    build_ktab_u64(
        &forged_ktab,
        "sample",
        k,
        InputModality::Reads,
        &[(k1, 5), (k2, MAX_COUNT)],
    );
    let mut raw = fs::read(&forged_ktab).unwrap();
    // Patch saturated_counts [32..40] from 1 -> 2 (<= n_kmers=2, but > at_cap=1) and rehash [48..80].
    raw[32..40].copy_from_slice(&2u64.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw[0..48]);
    sha.update(&raw[80..]);
    raw[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_ktab, &raw).unwrap();

    let forged_op_out = dir.path().join("forged_union.ktab");
    let err_op = run_set_op(
        SetOp::Union,
        &[good_ktab.clone(), forged_ktab.clone()],
        &forged_op_out,
        &SetOpConfig {
            allow_saturation: true,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{err_op:#}").contains("saturated_counts"),
        "run_set_op did not reject forged saturated_counts: {err_op:#}"
    );
    assert!(!forged_op_out.exists());

    let forged_mat_dir = dir.path().join("forged_mat");
    let err_mat = export_matrix(
        &[good_ktab, forged_ktab],
        &forged_mat_dir,
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_mat:#}").contains("saturated_counts"),
        "export_matrix did not reject forged saturated_counts: {err_mat:#}"
    );
    for fname in [
        "missing_mask.tsv",
        "features.tsv",
        "matrix.tsv",
        "manifest.json",
    ] {
        assert!(
            !forged_mat_dir.join(fname).exists(),
            "forged ktab failure left behind {fname}"
        );
    }
}

#[test]
fn count_zero_ktab_cli_union_and_inspect_verify() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let m1 = sp.mix(sp.canonical(&rep_kmer("ACGT", k)).unwrap());
    let m2 = sp.mix(sp.canonical(&rep_kmer("TGCA", k)).unwrap());
    let mut keys = [m1, m2];
    keys.sort_unstable();

    let z0 = dir.path().join("z0.ktab");
    let z1 = dir.path().join("z1.ktab");
    let pos = dir.path().join("pos.ktab");
    write_ktab(
        &z0,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Reads,
        0,
        0,
        &[(keys[0], 0)],
    )
    .unwrap();
    write_ktab(
        &z1,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Reads,
        0,
        0,
        &[(keys[1], 0)],
    )
    .unwrap();
    write_ktab(
        &pos,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Reads,
        1,
        0,
        &[(keys[1], 7)],
    )
    .unwrap();

    for (label, rhs, expect_max) in [("all_zero", &z1, 0u32), ("mixed_zero", &pos, 7u32)] {
        let out = dir.path().join(format!("union_{label}.ktab"));
        let res = grm_bin()
            .args([
                "kcount",
                "op",
                "union",
                "--input",
                z0.to_str().unwrap(),
                "--input",
                rhs.to_str().unwrap(),
                "--out",
                out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "CLI union ({label}) failed: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        let summary: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
        assert_eq!(summary["n_kmers_out"], 2);
        assert_eq!(summary["max_count_out"], expect_max);
        assert_eq!(summary["presence_only"], false);

        let inspect = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                out.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(
            inspect.status.success(),
            "CLI inspect --verify ({label}) failed: {}",
            String::from_utf8_lossy(&inspect.stderr)
        );
        let rep: serde_json::Value = serde_json::from_slice(&inspect.stdout).unwrap();
        assert_eq!(rep["verified"], true);
        assert_eq!(rep["n_kmers"], 2);
        assert_eq!(rep["max_count_observed"], expect_max);
        assert_eq!(rep["presence_only"], false);
    }
}

#[test]
fn cli_sample_names_reject_control_characters() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("A", k);
    let t0 = dir.path().join("t0.ktab");
    build_ktab_u64(&t0, "sample", k, InputModality::Reads, &[(k1.as_str(), 5)]);

    for (label, bad_name) in [
        ("bel", "s\x07one"),
        ("esc", "s\x1bone"),
        ("us", "s\x1fone"),
        ("del", "s\x7fone"),
        ("c1_nel", "s\u{0085}one"),
        ("tab", "s\tone"),
        ("lf", "s\none"),
        ("cr", "s\rone"),
    ] {
        let out_dir = dir.path().join(format!("ctrl_{label}"));
        let res = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                t0.to_str().unwrap(),
                "--out-dir",
                out_dir.to_str().unwrap(),
                "--sample-names",
                bad_name,
            ])
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "CLI matrix-export accepted control character ({label})"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("control characters"),
            "CLI control character ({label}) unexpected stderr: {stderr}"
        );
        assert!(
            !out_dir.exists(),
            "CLI control character ({label}) created output dir"
        );
    }
}

#[test]
fn rehashed_ktab_forged_max_count_zero_sat_rejected_by_op_and_matrix_export() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("A", k);
    let k2 = rep_kmer("C", k);

    let good = dir.path().join("good.ktab");
    build_ktab_u64(
        &good,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 5)],
    );

    // Valid .ktab with saturated_counts == 0 and actual counts [5, 20].
    let forged_max = dir.path().join("forged_max_zero_sat.ktab");
    build_ktab_u64(
        &forged_max,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 5), (k2.as_str(), 20)],
    );
    let mut raw = fs::read(&forged_max).unwrap();
    assert_eq!(u64::from_le_bytes(raw[32..40].try_into().unwrap()), 0);
    // Forge max_count_observed [20..24] from 20 -> 99_999 while saturated_counts stays 0, then rehash [48..80].
    raw[20..24].copy_from_slice(&99_999u32.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw[0..48]);
    sha.update(&raw[80..]);
    raw[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_max, &raw).unwrap();

    // Header SHA-256 itself is valid on open.
    let opened = KtabReader::open_verified(&forged_max).unwrap();
    assert_eq!(opened.saturated_counts, 0);
    assert_eq!(opened.max_count_observed, 99_999);

    // 1) API and CLI `grm kcount op union` must reject forged max_count_observed.
    let op_out = dir.path().join("forged_max_union.ktab");
    let err_op = run_set_op(
        SetOp::Union,
        &[good.clone(), forged_max.clone()],
        &op_out,
        &SetOpConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_op:#}").contains("max_count_observed"),
        "run_set_op did not reject forged max_count_observed: {err_op:#}"
    );
    assert!(!op_out.exists());

    let cli_op = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            good.to_str().unwrap(),
            "--input",
            forged_max.to_str().unwrap(),
            "--out",
            op_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!cli_op.status.success());
    assert!(
        String::from_utf8_lossy(&cli_op.stderr).contains("max_count_observed"),
        "CLI op union unexpected stderr: {}",
        String::from_utf8_lossy(&cli_op.stderr)
    );
    assert!(!op_out.exists());

    // 2) API and CLI `grm kcount matrix-export` must reject forged max_count_observed.
    let mat_dir = dir.path().join("forged_max_mat");
    let err_mat = export_matrix(
        &[good.clone(), forged_max.clone()],
        &mat_dir,
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_mat:#}").contains("max_count_observed"),
        "export_matrix did not reject forged max_count_observed: {err_mat:#}"
    );
    for fname in [
        "missing_mask.tsv",
        "features.tsv",
        "matrix.tsv",
        "manifest.json",
    ] {
        assert!(!mat_dir.join(fname).exists());
    }

    let cli_mat_dir = dir.path().join("forged_max_mat_cli");
    let cli_mat = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            good.to_str().unwrap(),
            "--input",
            forged_max.to_str().unwrap(),
            "--out-dir",
            cli_mat_dir.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!cli_mat.status.success());
    assert!(
        String::from_utf8_lossy(&cli_mat.stderr).contains("max_count_observed"),
        "CLI matrix-export unexpected stderr: {}",
        String::from_utf8_lossy(&cli_mat.stderr)
    );
    for fname in [
        "missing_mask.tsv",
        "features.tsv",
        "matrix.tsv",
        "manifest.json",
    ] {
        assert!(!cli_mat_dir.join(fname).exists());
    }

    // 3) Rehashed .ktab with forged min_count > decoded min count (min_count=10, counts=[5, 20])
    //    is also rejected by both run_set_op and export_matrix.
    let forged_min = dir.path().join("forged_min.ktab");
    build_ktab_u64(
        &forged_min,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 5), (k2.as_str(), 20)],
    );
    let mut raw_min = fs::read(&forged_min).unwrap();
    raw_min[16..20].copy_from_slice(&10u32.to_le_bytes());
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&raw_min[0..48]);
    sha.update(&raw_min[80..]);
    raw_min[48..80].copy_from_slice(sha.finish().as_ref());
    fs::write(&forged_min, &raw_min).unwrap();

    let err_min_op = run_set_op(
        SetOp::Union,
        &[good.clone(), forged_min.clone()],
        &dir.path().join("forged_min_out.ktab"),
        &SetOpConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_min_op:#}").contains("min_count"),
        "run_set_op did not reject forged min_count: {err_min_op:#}"
    );
    let err_min_mat = export_matrix(
        &[good, forged_min],
        &dir.path().join("forged_min_mat"),
        &MatrixExportConfig::default(),
    )
    .unwrap_err();
    assert!(
        format!("{err_min_mat:#}").contains("min_count"),
        "export_matrix did not reject forged min_count: {err_min_mat:#}"
    );
}

fn gen_bucket0_canonical_kmers_below_u32(k: usize, n: usize, start_mixed: u64) -> Vec<String> {
    let sp = KmerSpace64::new(k);
    let mut out = Vec::with_capacity(n);
    let mut m = start_mixed;
    while out.len() < n {
        assert!(m < (1u64 << 32), "mixed key exceeded 2^32");
        let raw = sp.unmix(m);
        let seq = sp.decode(raw);
        if sp.canonical(&seq).unwrap() == raw {
            assert_eq!(sp.mix(raw), m);
            out.push(seq);
        }
        m += 1;
    }
    out
}

#[test]
fn cli_op_union_single_input_exits_one_o01() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("ACGT", k);
    let t1 = dir.path().join("only_one.ktab");
    build_ktab_u64(&t1, "sample", k, InputModality::Reads, &[(k1.as_str(), 5)]);

    let out = dir.path().join("out_single.ktab");
    let res = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            t1.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(1),
        "single-input op union should exit 1, stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(
        String::from_utf8_lossy(&res.stderr).contains("at least 2 inputs"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(!out.exists());
}

#[test]
fn cli_matrix_export_duplicate_sample_names_refused_o07() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("ACGT", k);
    let t1 = dir.path().join("t1.ktab");
    let t2 = dir.path().join("t2.ktab");
    build_ktab_u64(&t1, "sample", k, InputModality::Reads, &[(k1.as_str(), 3)]);
    build_ktab_u64(&t2, "sample", k, InputModality::Reads, &[(k1.as_str(), 4)]);

    let out_dir = dir.path().join("dup_names_out");
    let res = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            t1.to_str().unwrap(),
            "--input",
            t2.to_str().unwrap(),
            "--out-dir",
            out_dir.to_str().unwrap(),
            "--sample-names",
            "x,x",
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(1),
        "duplicate --sample-names x,x should exit 1, stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(
        String::from_utf8_lossy(&res.stderr).contains("duplicate sample name"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(!out_dir.exists());
}

#[test]
fn cli_op_and_matrix_export_third_input_different_k_refused_o09() {
    let dir = tempfile::tempdir().unwrap();
    let kmers_k22_a = gen_bucket0_canonical_kmers_below_u32(22, 18, 1);
    let kmers_k22_b = gen_bucket0_canonical_kmers_below_u32(22, 18, 100);
    let kmers_k21_c = gen_bucket0_canonical_kmers_below_u32(21, 18, 1);

    let t1 = dir.path().join("in1_k22.ktab");
    let t2 = dir.path().join("in2_k22.ktab");
    let t3 = dir.path().join("in3_k21.ktab");
    let items1: Vec<(&str, u32)> = kmers_k22_a.iter().map(|s| (s.as_str(), 2)).collect();
    let items2: Vec<(&str, u32)> = kmers_k22_b.iter().map(|s| (s.as_str(), 3)).collect();
    let items3: Vec<(&str, u32)> = kmers_k21_c.iter().map(|s| (s.as_str(), 4)).collect();
    build_ktab_u64(&t1, "sample", 22, InputModality::Reads, &items1);
    build_ktab_u64(&t2, "sample", 22, InputModality::Reads, &items2);
    build_ktab_u64(&t3, "sample", 21, InputModality::Reads, &items3);

    let op_out = dir.path().join("third_k_mismatch.ktab");
    let res_op = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            t1.to_str().unwrap(),
            "--input",
            t2.to_str().unwrap(),
            "--input",
            t3.to_str().unwrap(),
            "--out",
            op_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res_op.status.code(),
        Some(1),
        "3rd input at another k must exit 1 in op union, stderr: {}",
        String::from_utf8_lossy(&res_op.stderr)
    );
    assert!(
        String::from_utf8_lossy(&res_op.stderr).contains("k mismatch"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res_op.stderr)
    );
    assert!(!op_out.exists());

    let mat_dir = dir.path().join("third_k_mismatch_mat");
    let res_mat = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            t1.to_str().unwrap(),
            "--input",
            t2.to_str().unwrap(),
            "--input",
            t3.to_str().unwrap(),
            "--out-dir",
            mat_dir.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res_mat.status.code(),
        Some(1),
        "3rd input at another k must exit 1 in matrix-export, stderr: {}",
        String::from_utf8_lossy(&res_mat.stderr)
    );
    assert!(
        String::from_utf8_lossy(&res_mat.stderr).contains("k mismatch"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&res_mat.stderr)
    );
    assert!(!mat_dir.exists());
}

#[test]
fn cli_op_union_exact_two_pow_32_sum_exits_one_o17() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let k1 = rep_kmer("ACGT", k);

    // Case A: u32::MAX + 1 == 2^32 exactly -> refused without --allow-saturation.
    let a1 = dir.path().join("max_a.ktab");
    let a2 = dir.path().join("one_b.ktab");
    build_ktab_u64(
        &a1,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), u32::MAX)],
    );
    build_ktab_u64(&a2, "sample", k, InputModality::Reads, &[(k1.as_str(), 1)]);
    let out_a = dir.path().join("sum_2pow32_a.ktab");
    let res_a = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            a1.to_str().unwrap(),
            "--input",
            a2.to_str().unwrap(),
            "--out",
            out_a.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res_a.status.code(),
        Some(1),
        "exact sum u32::MAX + 1 (2^32) must exit 1 without --allow-saturation, stderr: {}",
        String::from_utf8_lossy(&res_a.stderr)
    );
    assert!(String::from_utf8_lossy(&res_a.stderr).contains("allow-saturation"));
    assert!(!out_a.exists());

    // Case B: 2^31 + 2^31 == 2^32 exactly -> refused without --allow-saturation.
    let half: u32 = 1u32 << 31;
    let b1 = dir.path().join("half_a.ktab");
    let b2 = dir.path().join("half_b.ktab");
    build_ktab_u64(
        &b1,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), half)],
    );
    build_ktab_u64(
        &b2,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), half)],
    );
    let out_b = dir.path().join("sum_2pow32_b.ktab");
    let res_b = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            b1.to_str().unwrap(),
            "--input",
            b2.to_str().unwrap(),
            "--out",
            out_b.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        res_b.status.code(),
        Some(1),
        "exact sum 2^31 + 2^31 (2^32) must exit 1 without --allow-saturation, stderr: {}",
        String::from_utf8_lossy(&res_b.stderr)
    );
    assert!(String::from_utf8_lossy(&res_b.stderr).contains("allow-saturation"));
    assert!(!out_b.exists());

    // Boundary check: 2^31 + (2^31 - 1) == u32::MAX succeeds without --allow-saturation.
    let b3 = dir.path().join("half_minus1.ktab");
    build_ktab_u64(
        &b3,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), half - 1)],
    );
    let out_ok = dir.path().join("sum_u32max_ok.ktab");
    let res_ok = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            b1.to_str().unwrap(),
            "--input",
            b3.to_str().unwrap(),
            "--out",
            out_ok.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_ok.status.success(),
        "exact u32::MAX sum must succeed, stderr: {}",
        String::from_utf8_lossy(&res_ok.stderr)
    );
    let ok_j: serde_json::Value = serde_json::from_slice(&res_ok.stdout).unwrap();
    assert_eq!(ok_j["max_count_out"], u32::MAX);
    assert_eq!(ok_j["saturated_counts"], 0);
    let entries = KtabReader::open_verified(&out_ok)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(
        entries,
        vec![(sp.mix(sp.canonical(&k1).unwrap()), u32::MAX)]
    );
}

#[test]
fn cli_matrix_export_max_prevalence_exact_half_on_six_tables_o22() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let pool = gen_bucket0_canonical_kmers_below_u32(k, 24, 1);
    let lt_half_1 = &pool[0..6]; // support 1 of 6 (1/6 < 0.5)
    let lt_half_2 = &pool[6..12]; // support 2 of 6 (2/6 < 0.5)
    let eq_half = &pool[12..18]; // support 3 of 6 (3/6 == 0.5)
    let gt_half = &pool[18..24]; // support 4 of 6 (4/6 > 0.5)

    let mut inputs = Vec::new();
    for t in 0..6 {
        let mut items: Vec<(&str, u32)> = Vec::new();
        if t == 0 {
            for s in lt_half_1 {
                items.push((s.as_str(), 2));
            }
        }
        if t < 2 {
            for s in lt_half_2 {
                items.push((s.as_str(), 2));
            }
        }
        if t < 3 {
            for s in eq_half {
                items.push((s.as_str(), 2));
            }
        }
        if t < 4 {
            for s in gt_half {
                items.push((s.as_str(), 2));
            }
        }
        let p = dir.path().join(format!("prev6_{t}.ktab"));
        build_ktab_u64(&p, "sample", k, InputModality::Reads, &items);
        inputs.push(p);
    }

    let out_dir = dir.path().join("max_prev_half");
    let mut cmd = grm_bin();
    cmd.args(["kcount", "matrix-export"]);
    for p in &inputs {
        cmd.arg("--input").arg(p);
    }
    cmd.args([
        "--out-dir",
        out_dir.to_str().unwrap(),
        "--max-prevalence",
        "0.5",
    ]);
    let res = cmd.output().unwrap();
    assert!(
        res.status.success(),
        "CLI matrix-export --max-prevalence 0.5 failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let man: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
    assert_eq!(man["n_samples"], 6);
    assert_eq!(
        man["n_features"], 18,
        "expected 18 features (12 with prevalence < 0.5 + 6 with prevalence == 0.5)"
    );
    let feat_text = fs::read_to_string(out_dir.join("features.tsv")).unwrap();
    let feat_rows: Vec<&str> = feat_text.lines().skip(1).collect();
    assert_eq!(feat_rows.len(), 18);
}

#[test]
fn cli_op_intersect_returns_intersection_count_not_union_m02() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let pool = gen_bucket0_canonical_kmers_below_u32(k, 50, 1);
    let shared = &pool[0..10];
    let only_a = &pool[10..30];
    let only_b = &pool[30..50];

    let mut items_a: Vec<(&str, u32)> = shared.iter().map(|s| (s.as_str(), 4)).collect();
    items_a.extend(only_a.iter().map(|s| (s.as_str(), 5)));
    let mut items_b: Vec<(&str, u32)> = shared.iter().map(|s| (s.as_str(), 9)).collect();
    items_b.extend(only_b.iter().map(|s| (s.as_str(), 7)));

    let ta = dir.path().join("m02_a.ktab");
    let tb = dir.path().join("m02_b.ktab");
    build_ktab_u64(&ta, "sample", k, InputModality::Reads, &items_a);
    build_ktab_u64(&tb, "sample", k, InputModality::Reads, &items_b);

    let out = dir.path().join("m02_inter.ktab");
    let res = grm_bin()
        .args([
            "kcount",
            "op",
            "intersect",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI op intersect failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
    assert_eq!(j["op"], "intersect");
    assert_eq!(
        j["n_kmers_out"], 10,
        "intersect of 30+30 sharing 10 must emit 10, not union 50"
    );
    assert_eq!(j["max_count_out"], 4);

    let decoded = KtabReader::open_verified(&out)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    let mut expected: Vec<(u64, u32)> = shared
        .iter()
        .map(|s| (sp.mix(sp.canonical(s).unwrap()), 4))
        .collect();
    expected.sort_unstable_by_key(|&(key, _)| key);
    assert_eq!(decoded, expected);
}

#[test]
fn cli_op_diff_presence_only_writes_grk_m03() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let sp = KmerSpace64::new(k);
    let pool = gen_bucket0_canonical_kmers_below_u32(k, 7, 1);
    let diff_only = &pool[0..3];
    let shared = &pool[3..5];
    let only_b = &pool[5..7];

    let mut items_a: Vec<(&str, u32)> = diff_only.iter().map(|s| (s.as_str(), 6)).collect();
    items_a.extend(shared.iter().map(|s| (s.as_str(), 4)));
    let mut items_b: Vec<(&str, u32)> = shared.iter().map(|s| (s.as_str(), 3)).collect();
    items_b.extend(only_b.iter().map(|s| (s.as_str(), 8)));

    let ta = dir.path().join("m03_a.ktab");
    let tb = dir.path().join("m03_b.ktab");
    build_ktab_u64(&ta, "sample", k, InputModality::Reads, &items_a);
    build_ktab_u64(&tb, "sample", k, InputModality::Reads, &items_b);

    let out = dir.path().join("m03_diff.grk");
    let res = grm_bin()
        .args([
            "kcount",
            "op",
            "diff",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--presence-only",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "CLI op diff --presence-only to .grk must exit 0, stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
    assert_eq!(j["op"], "diff");
    assert_eq!(j["format"], "GRMKGR1");
    assert_eq!(j["presence_only"], true);
    assert_eq!(j["n_kmers_out"], 3);

    let decoded = GrKsetReader::open_verified(&out)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    let mut expected: Vec<u64> = diff_only
        .iter()
        .map(|s| sp.mix(sp.canonical(s).unwrap()))
        .collect();
    expected.sort_unstable();
    assert_eq!(decoded, expected);
}

fn write_raw_kset_v1(path: &Path, k: usize, name: &str, bucket_gaps: &[(usize, Vec<u64>)]) {
    let mut by_bucket: Vec<Vec<u64>> = vec![Vec::new(); BUCKETS];
    for (b, gaps) in bucket_gaps {
        by_bucket[*b].extend_from_slice(gaps);
    }
    let mut data = Vec::new();
    let mut offsets = [0u64; BUCKETS + 1];
    let mut counts = [0u32; BUCKETS];
    let mut n_kmers = 0u64;
    for b in 0..BUCKETS {
        offsets[b] = data.len() as u64;
        counts[b] = by_bucket[b].len() as u32;
        n_kmers += counts[b] as u64;
        for &g in &by_bucket[b] {
            let mut v = g;
            while v >= 0x80 {
                data.push((v as u8) | 0x80);
                v >>= 7;
            }
            data.push(v as u8);
        }
    }
    offsets[BUCKETS] = data.len() as u64;

    let mut raw = Vec::new();
    raw.extend_from_slice(b"GRMKSET1");
    raw.push(k as u8);
    raw.push(BUCKET_BITS as u8);
    raw.extend_from_slice(&[0u8, 0u8]);
    raw.extend_from_slice(&n_kmers.to_le_bytes());
    raw.extend_from_slice(&(name.len() as u32).to_le_bytes());
    raw.extend_from_slice(name.as_bytes());
    for o in offsets {
        raw.extend_from_slice(&o.to_le_bytes());
    }
    for c in counts {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.extend_from_slice(&data);
    fs::write(path, raw).unwrap();
}

struct SynthUnionBucket {
    a_keys: Vec<u64>,
    a_counts: Vec<u32>,
    b_keys: Vec<u64>,
    b_counts: Vec<u32>,
    u_keys: Vec<u64>,
    u_counts: Vec<u32>,
}

impl SynthUnionBucket {
    fn with_capacity(cap: usize) -> Self {
        Self {
            a_keys: Vec::with_capacity(cap),
            a_counts: Vec::with_capacity(cap),
            b_keys: Vec::with_capacity(cap),
            b_counts: Vec::with_capacity(cap),
            u_keys: Vec::with_capacity(cap),
            u_counts: Vec::with_capacity(cap),
        }
    }

    fn fill(&mut self, bucket: usize, n_union: usize) {
        self.a_keys.clear();
        self.a_counts.clear();
        self.b_keys.clear();
        self.b_counts.clear();
        self.u_keys.clear();
        self.u_counts.clear();

        let low_bits = 2 * 31u32 - BUCKET_BITS;
        let floor = (bucket as u64) << low_bits;
        let bucket_span = 1u64 << low_bits;
        let base_step = bucket_span / (n_union as u64 + 500);
        let half_step = base_step / 2;

        let mut state = ((bucket as u64) + 1)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(0xbf58_476d_1ce4_e5b9);
        let mut cur = floor;
        for j in 0..n_union {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let gap = half_step + (state % half_step);
            cur += gap;
            debug_assert!(cur < floor + bucket_span);

            match j % 3 {
                0 => {
                    let ca = ((bucket + j) % 250 + 2) as u32;
                    self.a_keys.push(cur);
                    self.a_counts.push(ca);
                    self.u_keys.push(cur);
                    self.u_counts.push(ca);
                }
                1 => {
                    let cb = ((bucket + j) % 250 + 3) as u32;
                    self.b_keys.push(cur);
                    self.b_counts.push(cb);
                    self.u_keys.push(cur);
                    self.u_counts.push(cb);
                }
                _ => {
                    let ca = ((j % 200) + 2) as u32;
                    let cb = ((j % 300) + 5) as u32;
                    self.a_keys.push(cur);
                    self.a_counts.push(ca);
                    self.b_keys.push(cur);
                    self.b_counts.push(cb);
                    self.u_keys.push(cur);
                    self.u_counts.push(ca + cb);
                }
            }
        }
    }
}

#[test]
fn cli_op_streaming_memory_capped_multi_bucket_union() {
    // Synthetic 1,024-bucket tables whose union output (.ktab > 48 MiB, .grk > 40 MiB)
    // is strictly larger than the child process's kernel RLIMIT_AS memory cap.
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let n_per_bucket = 8_000usize; // 8,192,000 union k-mers (~50 MiB .ktab, ~42 MiB .grk)

    let mut a_bc = [0u32; BUCKETS];
    let mut b_bc = [0u32; BUCKETS];
    let mut a_kp = vec![Vec::new(); BUCKETS];
    let mut a_cp = vec![Vec::new(); BUCKETS];
    let mut b_kp = vec![Vec::new(); BUCKETS];
    let mut b_cp = vec![Vec::new(); BUCKETS];
    let mut a_max = 0u32;
    let mut b_max = 0u32;

    let mut sb = SynthUnionBucket::with_capacity(n_per_bucket);

    for b in 0..BUCKETS {
        sb.fill(b, n_per_bucket);
        a_bc[b] = sb.a_keys.len() as u32;
        b_bc[b] = sb.b_keys.len() as u32;
        if let Some(&m) = sb.a_counts.iter().max() {
            a_max = a_max.max(m);
        }
        if let Some(&m) = sb.b_counts.iter().max() {
            b_max = b_max.max(m);
        }
        encode_bucket_keys(k, b, &sb.a_keys, &mut a_kp[b]);
        encode_bucket_counts(&sb.a_counts, &mut a_cp[b]);
        encode_bucket_keys(k, b, &sb.b_keys, &mut b_kp[b]);
        encode_bucket_counts(&sb.b_counts, &mut b_cp[b]);
    }

    let a_path = dir.path().join("memcap_a.ktab");
    let b_path = dir.path().join("memcap_b.ktab");
    write_ktab_from_buckets(
        &a_path,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: a_max,
            saturated_counts: 0,
            presence_only: false,
        },
        &a_bc,
        &a_kp,
        &a_cp,
    )
    .unwrap();
    write_ktab_from_buckets(
        &b_path,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: b_max,
            saturated_counts: 0,
            presence_only: false,
        },
        &b_bc,
        &b_kp,
        &b_cp,
    )
    .unwrap();
    drop((a_kp, a_cp, b_kp, b_cp));

    // 1) Counted .ktab union under a hard 44 MiB kernel RLIMIT_AS cap (< ~50 MiB output!).
    let ktab_cap_kib: u64 = 44 * 1024;
    let union_ktab = dir.path().join("memcap_union.ktab");
    let res = Command::new("sh")
        .args([
            "-c",
            &format!("ulimit -v {ktab_cap_kib} && exec \"$@\""),
            "_",
            env!("CARGO_BIN_EXE_grm"),
            "kcount",
            "op",
            "union",
            "--input",
            a_path.to_str().unwrap(),
            "--input",
            b_path.to_str().unwrap(),
            "--out",
            union_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "memory-capped ({ktab_cap_kib} KiB) op union (.ktab) failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let out_bytes = fs::metadata(&union_ktab).unwrap().len();
    assert!(
        out_bytes > ktab_cap_kib * 1024,
        "output .ktab ({out_bytes} B) must exceed the child RLIMIT_AS cap ({} B)",
        ktab_cap_kib * 1024
    );
    let summary: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
    assert_eq!(summary["n_kmers_out"], (n_per_bucket * BUCKETS) as u64);
    assert_eq!(summary["presence_only"], false);
    assert_eq!(summary["saturated_counts"], 0);

    // Verify zero leftover .part* or counts spill files.
    assert_no_staging_files(dir.path());

    // Verify EVERY single k-mer and count across all 1,024 buckets!
    let reader = KtabReader::open_verified(&union_ktab).unwrap();
    assert_eq!(reader.n_kmers, (n_per_bucket * BUCKETS) as u64);
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut got_k = Vec::with_capacity(n_per_bucket);
    let mut got_c = Vec::with_capacity(n_per_bucket);
    for b in 0..BUCKETS {
        sb.fill(b, n_per_bucket);
        got_k.clear();
        got_c.clear();
        reader
            .read_bucket::<u64>(b, &mut kbuf, &mut cbuf, &mut got_k, &mut got_c)
            .unwrap();
        assert_eq!(got_k, sb.u_keys, "union .ktab key mismatch in bucket {b}");
        assert_eq!(
            got_c, sb.u_counts,
            "union .ktab count mismatch in bucket {b}"
        );
    }

    // 2) Presence-only .grk union under a hard 38 MiB kernel RLIMIT_AS cap (< ~42 MiB output!).
    let grk_cap_kib: u64 = 38 * 1024;
    let union_grk = dir.path().join("memcap_union.grk");
    let res_grk = Command::new("sh")
        .args([
            "-c",
            &format!("ulimit -v {grk_cap_kib} && exec \"$@\""),
            "_",
            env!("CARGO_BIN_EXE_grm"),
            "kcount",
            "op",
            "union",
            "--presence-only",
            "--input",
            a_path.to_str().unwrap(),
            "--input",
            b_path.to_str().unwrap(),
            "--out",
            union_grk.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res_grk.status.success(),
        "memory-capped ({grk_cap_kib} KiB) op union (.grk) failed: {}",
        String::from_utf8_lossy(&res_grk.stderr)
    );
    let grk_bytes = fs::metadata(&union_grk).unwrap().len();
    assert!(
        grk_bytes > grk_cap_kib * 1024,
        "output .grk ({grk_bytes} B) must exceed the child RLIMIT_AS cap ({} B)",
        grk_cap_kib * 1024
    );
    let gr_reader = GrKsetReader::open_verified(&union_grk).unwrap();
    assert_eq!(gr_reader.n_kmers, (n_per_bucket * BUCKETS) as u64);
    for b in 0..BUCKETS {
        sb.fill(b, n_per_bucket);
        got_k.clear();
        gr_reader
            .read_bucket::<u64>(b, &mut kbuf, &mut got_k)
            .unwrap();
        assert_eq!(got_k, sb.u_keys, "union .grk key mismatch in bucket {b}");
    }
    assert_no_staging_files(dir.path());
}

#[test]
fn cli_op_and_matrix_export_unchecked_kset_v1_flag_and_validation() {
    // Synthetic .kset v1, .grk, and .ktab inputs verifying --allow-unchecked-kset across
    // all four `grm kcount op` subcommands and `grm kcount matrix-export`.
    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let sp = KmerSpace64::new(k);
    let k1_s = rep_kmer("A", k);
    let k2_s = rep_kmer("C", k);
    let k3_s = rep_kmer("ACGT", k);
    let k4_s = rep_kmer("TGCA", k);
    let (k1, k2, k3, k4) = (k1_s.as_str(), k2_s.as_str(), k3_s.as_str(), k4_s.as_str());

    let v1_path = dir.path().join("in_v1.kset");
    let ktab_path = dir.path().join("in_ktab.ktab");
    let grk_path = dir.path().join("in_grk.grk");
    build_v1_u64(&v1_path, "sample", k, &[k1, k2, k3]);
    build_ktab_u64(
        &ktab_path,
        "sample",
        k,
        InputModality::Reads,
        &[(k1, 5), (k2, 3), (k4, 7)],
    );
    build_grk_u64(&grk_path, "sample", k, InputModality::Reads, &[k2, k3, k4]);

    // 1) Refused WITHOUT --allow-unchecked-kset on all 4 op subcommands and matrix-export,
    //    whether .kset v1 is 1st, 2nd (middle), or 3rd (last) input.
    let orderings = [
        ("first", [&v1_path, &ktab_path, &grk_path]),
        ("middle", [&ktab_path, &v1_path, &grk_path]),
        ("last", [&ktab_path, &grk_path, &v1_path]),
    ];
    for (pos, inputs) in &orderings {
        for sub in ["union", "intersect", "diff", "symdiff"] {
            let out = dir.path().join(format!("refuse_{sub}_{pos}.ktab"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "op",
                    sub,
                    "--input",
                    inputs[0].to_str().unwrap(),
                    "--input",
                    inputs[1].to_str().unwrap(),
                    "--input",
                    inputs[2].to_str().unwrap(),
                    "--out",
                    out.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "op {sub} {pos} should refuse v1"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("--allow-unchecked-kset") && stderr.contains("checksum"),
                "op {sub} {pos} stderr missing opt-in message: {stderr}"
            );
            assert!(!out.exists());
            assert_no_staging_files(dir.path());
        }

        let mat_dir = dir.path().join(format!("refuse_mat_{pos}"));
        let res_m = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                inputs[0].to_str().unwrap(),
                "--input",
                inputs[1].to_str().unwrap(),
                "--input",
                inputs[2].to_str().unwrap(),
                "--out-dir",
                mat_dir.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_m.status.code(),
            Some(1),
            "matrix-export {pos} should refuse v1"
        );
        let stderr_m = String::from_utf8_lossy(&res_m.stderr);
        assert!(
            stderr_m.contains("--allow-unchecked-kset") && stderr_m.contains("checksum"),
            "matrix-export {pos} stderr missing opt-in message: {stderr_m}"
        );
        assert!(!mat_dir.exists());
    }

    // 2) Accepted WITH --allow-unchecked-kset on all 4 op subcommands and matrix-export.
    //    Inputs: [ktab={k1:5,k2:3,k4:7}, v1={k1:1,k2:1,k3:1}, grk={k2:1,k3:1,k4:1}]
    //    union: k1=6, k2=5, k3=2, k4=8 (4 keys)
    //    intersect: k2=1 (1 key, presence_only=true)
    //    diff (ktab \ (v1 U grk)): empty (0 keys)
    //    symdiff (odd occurrence counts): k2 (3 -> sum 5) (1 key)
    let key21 = |s: &str| sp.mix(sp.canonical(s).unwrap());
    for (sub, want_pairs) in [
        (
            "union",
            vec![
                (key21(k1), 6u32),
                (key21(k2), 5),
                (key21(k3), 2),
                (key21(k4), 8),
            ],
        ),
        ("intersect", vec![(key21(k2), 1)]),
        ("diff", vec![]),
        ("symdiff", vec![(key21(k2), 5)]),
    ] {
        let out = dir.path().join(format!("ok_{sub}.ktab"));
        let res = grm_bin()
            .args([
                "kcount",
                "op",
                sub,
                "--input",
                ktab_path.to_str().unwrap(),
                "--input",
                v1_path.to_str().unwrap(),
                "--input",
                grk_path.to_str().unwrap(),
                "--out",
                out.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "op {sub} --allow-unchecked-kset failed: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        let mut want_sorted = want_pairs;
        want_sorted.sort_unstable_by_key(|&(key, _)| key);
        let got = KtabReader::open_verified(&out)
            .unwrap()
            .read_all::<u64>()
            .unwrap();
        assert_eq!(got, want_sorted, "op {sub} output mismatch");
    }

    let ok_mat_dir = dir.path().join("ok_mat_v1");
    let res_mat = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            ktab_path.to_str().unwrap(),
            "--input",
            v1_path.to_str().unwrap(),
            "--input",
            grk_path.to_str().unwrap(),
            "--out-dir",
            ok_mat_dir.to_str().unwrap(),
            "--mode",
            "counts",
            "--layout",
            "dense",
            "--allow-unchecked-kset",
        ])
        .output()
        .unwrap();
    assert!(
        res_mat.status.success(),
        "matrix-export --allow-unchecked-kset failed: {}",
        String::from_utf8_lossy(&res_mat.stderr)
    );
    let mj: serde_json::Value = serde_json::from_slice(&res_mat.stdout).unwrap();
    assert_eq!(mj["n_samples"], 3);
    assert_eq!(mj["n_features"], 4);

    // 3) Even-k palindrome .kset v1 accepted with --allow-unchecked-kset.
    for even_k in [6usize, 8usize] {
        let dna_sp = KmerSpace::new(even_k);
        let sp64 = KmerSpace64::new(even_k);
        let half_bits = even_k as u32;
        let half_mask = (1u64 << half_bits) - 1;
        let half = 0x1b_u64 & half_mask;
        let pal_raw = (half << half_bits) | reverse_complement_u64(half, even_k / 2);
        assert_eq!(pal_raw, sp64.reverse_complement(pal_raw));
        let mut mixed = vec![sp64.mix(0u64), sp64.mix(pal_raw)];
        mixed.sort_unstable();
        mixed.dedup();
        let pal_v1 = dir.path().join(format!("pal_k{even_k}.kset"));
        let pal_grk = dir.path().join(format!("pal_k{even_k}.grk"));
        kset::write(&pal_v1, DEFAULT_SAMPLE_NAME, &dna_sp, &mixed).unwrap();
        write_gr_kset(
            &pal_grk,
            DEFAULT_SAMPLE_NAME,
            even_k,
            InputModality::Assembly,
            &mixed,
        )
        .unwrap();

        let pal_out = dir.path().join(format!("pal_union_k{even_k}.ktab"));
        let res_p = grm_bin()
            .args([
                "kcount",
                "op",
                "union",
                "--input",
                pal_v1.to_str().unwrap(),
                "--input",
                pal_grk.to_str().unwrap(),
                "--out",
                pal_out.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert!(
            res_p.status.success(),
            "even-k={even_k} palindrome union failed: {}",
            String::from_utf8_lossy(&res_p.stderr)
        );
        let pal_entries = KtabReader::open_verified(&pal_out)
            .unwrap()
            .read_all::<u64>()
            .unwrap();
        let want_pal: Vec<(u64, u32)> = mixed.iter().map(|&m| (m, 2)).collect();
        assert_eq!(pal_entries, want_pal);
        assert_no_staging_files(dir.path());

        let pal_grk_out = dir.path().join(format!("pal_union_k{even_k}.grk"));
        let res_pg = grm_bin()
            .args([
                "kcount",
                "op",
                "union",
                "--presence-only",
                "--input",
                pal_v1.to_str().unwrap(),
                "--input",
                pal_grk.to_str().unwrap(),
                "--out",
                pal_grk_out.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert!(
            res_pg.status.success(),
            "even-k={even_k} palindrome grk union failed: {}",
            String::from_utf8_lossy(&res_pg.stderr)
        );
        assert_eq!(
            GrKsetReader::open_verified(&pal_grk_out)
                .unwrap()
                .read_all::<u64>()
                .unwrap(),
            mixed
        );
        assert_no_staging_files(dir.path());

        let pal_mat = dir.path().join(format!("pal_mat_k{even_k}"));
        let res_pm = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                pal_v1.to_str().unwrap(),
                "--out-dir",
                pal_mat.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert!(
            res_pm.status.success(),
            "even-k={even_k} palindrome matrix-export failed: {}",
            String::from_utf8_lossy(&res_pm.stderr)
        );
    }

    // 4) Structurally corrupt .kset v1 STILL refused even WITH --allow-unchecked-kset.
    let nc_mixed = sp.mix(sp.mask());
    let nc_b = nc_mixed.bucket_of(k, BUCKET_BITS);
    let nc_gap = nc_mixed - u64::bucket_floor(nc_b, k, BUCKET_BITS);
    let bad_nc = dir.path().join("cli_bad_nc.kset");
    write_raw_kset_v1(&bad_nc, k, "sample", &[(nc_b, vec![nc_gap])]);

    let bucket_span = 1u64 << (2 * k as u32 - BUCKET_BITS);
    let bad_oob = dir.path().join("cli_bad_oob.kset");
    write_raw_kset_v1(&bad_oob, k, "sample", &[(BUCKETS - 1, vec![bucket_span])]);

    let bad_bucket = dir.path().join("cli_bad_bucket.kset");
    write_raw_kset_v1(&bad_bucket, k, "sample", &[(0, vec![bucket_span])]);

    let c0_mixed = sp.mix(0);
    let c0_b = c0_mixed.bucket_of(k, BUCKET_BITS);
    let c0_gap = c0_mixed - u64::bucket_floor(c0_b, k, BUCKET_BITS);
    let bad_dup = dir.path().join("cli_bad_dup.kset");
    write_raw_kset_v1(&bad_dup, k, "sample", &[(c0_b, vec![c0_gap, 0])]);

    let bad_trunc = dir.path().join("cli_bad_trunc.kset");
    let mut trunc_bytes = fs::read(&v1_path).unwrap();
    trunc_bytes.pop();
    fs::write(&bad_trunc, &trunc_bytes).unwrap();

    for (label, bad_v1, expect_sub) in [
        ("non_canonical", &bad_nc, Some("non-canonical")),
        ("oob_ge_4k", &bad_oob, None),
        ("wrong_bucket", &bad_bucket, None),
        ("dup_unsorted", &bad_dup, None),
        ("truncated", &bad_trunc, None),
    ] {
        let out_op = dir.path().join(format!("corrupt_v1_op_{label}.ktab"));
        let res_op = grm_bin()
            .args([
                "kcount",
                "op",
                "union",
                "--input",
                ktab_path.to_str().unwrap(),
                "--input",
                bad_v1.to_str().unwrap(),
                "--out",
                out_op.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_op.status.code(),
            Some(1),
            "corrupt v1 ({label}) must fail op even with --allow-unchecked-kset"
        );
        if let Some(sub) = expect_sub {
            assert!(
                String::from_utf8_lossy(&res_op.stderr).contains(sub),
                "corrupt v1 op ({label}) stderr: {}",
                String::from_utf8_lossy(&res_op.stderr)
            );
        }
        assert!(!out_op.exists());
        assert_no_staging_files(dir.path());

        let mat_dir = dir.path().join(format!("corrupt_v1_mat_{label}"));
        let res_mat = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                ktab_path.to_str().unwrap(),
                "--input",
                bad_v1.to_str().unwrap(),
                "--out-dir",
                mat_dir.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert_eq!(
            res_mat.status.code(),
            Some(1),
            "corrupt v1 ({label}) must fail matrix-export even with --allow-unchecked-kset"
        );
        if let Some(sub) = expect_sub {
            assert!(
                String::from_utf8_lossy(&res_mat.stderr).contains(sub),
                "corrupt v1 mat ({label}) stderr: {}",
                String::from_utf8_lossy(&res_mat.stderr)
            );
        }
        for fname in [
            "missing_mask.tsv",
            "missing_mask.tsv.part",
            "features.tsv",
            "features.tsv.part",
            "matrix.tsv",
            "matrix.tsv.part",
            "manifest.json",
        ] {
            assert!(!mat_dir.join(fname).exists());
        }
    }

    // 5) Valid v2 .grk + .ktab succeed WITHOUT --allow-unchecked-kset, while corrupted v2
    //    inputs STILL fail even WITH --allow-unchecked-kset.
    let v2_ok_out = dir.path().join("v2_only_ok.ktab");
    let res_v2_ok = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ktab_path.to_str().unwrap(),
            "--input",
            grk_path.to_str().unwrap(),
            "--out",
            v2_ok_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res_v2_ok.status.success());

    let corrupt_v2 = dir.path().join("cli_corrupt_v2.ktab");
    let mut bad_v2_bytes = fs::read(&ktab_path).unwrap();
    *bad_v2_bytes.last_mut().unwrap() ^= 0x01;
    fs::write(&corrupt_v2, &bad_v2_bytes).unwrap();
    let v2_bad_out = dir.path().join("v2_corrupt_out.ktab");
    let res_v2_bad = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ktab_path.to_str().unwrap(),
            "--input",
            corrupt_v2.to_str().unwrap(),
            "--out",
            v2_bad_out.to_str().unwrap(),
            "--allow-unchecked-kset",
        ])
        .output()
        .unwrap();
    assert_eq!(res_v2_bad.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&res_v2_bad.stderr).contains("SHA-256"));
    assert!(!v2_bad_out.exists());

    let v2_bad_mat = dir.path().join("v2_corrupt_mat");
    let res_v2_bad_m = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            ktab_path.to_str().unwrap(),
            "--input",
            corrupt_v2.to_str().unwrap(),
            "--out-dir",
            v2_bad_mat.to_str().unwrap(),
            "--allow-unchecked-kset",
        ])
        .output()
        .unwrap();
    assert_eq!(res_v2_bad_m.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&res_v2_bad_m.stderr).contains("SHA-256"));
    assert!(!v2_bad_mat.exists());

    // 6) --mode dosage STILL refuses .kset v1 even when --allow-unchecked-kset is passed.
    let panel = CorePanel::new(
        k,
        InputType::Reads,
        None,
        vec![k1.to_string(), k2.to_string()],
    )
    .unwrap();
    let panel_path = dir.path().join("core_panel.json");
    fs::write(&panel_path, serde_json::to_vec_pretty(&panel).unwrap()).unwrap();
    let dosage_v1_dir = dir.path().join("dosage_v1_refused");
    let res_dv1 = grm_bin()
        .args([
            "kcount",
            "matrix-export",
            "--input",
            v1_path.to_str().unwrap(),
            "--out-dir",
            dosage_v1_dir.to_str().unwrap(),
            "--mode",
            "dosage",
            "--core-panel",
            panel_path.to_str().unwrap(),
            "--allow-unchecked-kset",
        ])
        .output()
        .unwrap();
    assert_eq!(res_dv1.status.code(), Some(1));
    assert!(!dosage_v1_dir.exists());
}

#[test]
fn cli_op_streaming_error_cleanup_preserves_existing_target_and_refuses_symlinks() {
    // Synthetic inputs verifying CLI streaming op error cleanup and symlink / input guards.
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let k1 = rep_kmer("ACGT", k);
    let k2 = rep_kmer("TGCA", k);
    let ta = dir.path().join("ta.ktab");
    let tb = dir.path().join("tb.ktab");
    build_ktab_u64(
        &ta,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 4), (k2.as_str(), 3_000_000_000)],
    );
    build_ktab_u64(
        &tb,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 6), (k2.as_str(), 2_000_000_000)],
    );

    // Pre-existing file at --out must survive a mid-stream saturation failure untouched.
    let existing = dir.path().join("keep_me.ktab");
    fs::write(&existing, b"keep-existing-content").unwrap();
    let res_fail = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            existing.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(res_fail.status.code(), Some(1));
    assert_eq!(fs::read(&existing).unwrap(), b"keep-existing-content");
    assert_no_staging_files(dir.path());

    // Symlink at --out is refused without modifying its target.
    let victim = dir.path().join("victim.dat");
    fs::write(&victim, b"untouched-victim").unwrap();
    let link_out = dir.path().join("sym_out.ktab");
    symlink(&victim, &link_out).unwrap();
    let res_sym = grm_bin()
        .args([
            "kcount",
            "op",
            "intersect",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            link_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(res_sym.status.code(), Some(1));
    assert_eq!(fs::read(&victim).unwrap(), b"untouched-victim");
    assert_no_staging_files(dir.path());

    // Output equal to an input is refused without modifying the input.
    let ta_before = fs::read(&ta).unwrap();
    let res_same = grm_bin()
        .args([
            "kcount",
            "op",
            "intersect",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            ta.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(res_same.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&res_same.stderr).contains("same file as input"));
    assert_eq!(fs::read(&ta).unwrap(), ta_before);
    assert_no_staging_files(dir.path());
}

fn write_synth_pair_ktab(
    dir: &Path,
    prefix: &str,
    k: usize,
    n_per_bucket: usize,
    seed_salt: u64,
) -> (PathBuf, PathBuf) {
    let mut a_bc = [0u32; BUCKETS];
    let mut b_bc = [0u32; BUCKETS];
    let mut a_kp = vec![Vec::new(); BUCKETS];
    let mut a_cp = vec![Vec::new(); BUCKETS];
    let mut b_kp = vec![Vec::new(); BUCKETS];
    let mut b_cp = vec![Vec::new(); BUCKETS];
    let mut a_max = 0u32;
    let mut b_max = 0u32;

    let low_bits = 2 * (k as u32) - BUCKET_BITS;
    let bucket_span = 1u64 << low_bits;
    let base_step = bucket_span / (n_per_bucket as u64 + 500);
    let half_step = (base_step / 2).max(1);

    let mut a_keys = Vec::with_capacity(n_per_bucket);
    let mut a_counts = Vec::with_capacity(n_per_bucket);
    let mut b_keys = Vec::with_capacity(n_per_bucket);
    let mut b_counts = Vec::with_capacity(n_per_bucket);

    for b in 0..BUCKETS {
        a_keys.clear();
        a_counts.clear();
        b_keys.clear();
        b_counts.clear();

        let floor = (b as u64) << low_bits;
        let mut state = ((b as u64) + 1)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(seed_salt);
        let mut cur = floor;
        for j in 0..n_per_bucket {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let gap = half_step + (state % half_step);
            cur += gap;
            match j % 3 {
                0 => {
                    let ca = ((b + j + (seed_salt as usize)) % 240 + 2) as u32;
                    a_keys.push(cur);
                    a_counts.push(ca);
                    a_max = a_max.max(ca);
                }
                1 => {
                    let cb = ((b + j + (seed_salt as usize)) % 240 + 3) as u32;
                    b_keys.push(cur);
                    b_counts.push(cb);
                    b_max = b_max.max(cb);
                }
                _ => {
                    let ca = ((j % 180) + 2) as u32;
                    let cb = ((j % 220) + 4) as u32;
                    a_keys.push(cur);
                    a_counts.push(ca);
                    b_keys.push(cur);
                    b_counts.push(cb);
                    a_max = a_max.max(ca);
                    b_max = b_max.max(cb);
                }
            }
        }
        a_bc[b] = a_keys.len() as u32;
        b_bc[b] = b_keys.len() as u32;
        encode_bucket_keys(k, b, &a_keys, &mut a_kp[b]);
        encode_bucket_counts(&a_counts, &mut a_cp[b]);
        encode_bucket_keys(k, b, &b_keys, &mut b_kp[b]);
        encode_bucket_counts(&b_counts, &mut b_cp[b]);
    }

    let a_path = dir.join(format!("{prefix}_a.ktab"));
    let b_path = dir.join(format!("{prefix}_b.ktab"));
    write_ktab_from_buckets(
        &a_path,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: a_max,
            saturated_counts: 0,
            presence_only: false,
        },
        &a_bc,
        &a_kp,
        &a_cp,
    )
    .unwrap();
    write_ktab_from_buckets(
        &b_path,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: b_max,
            saturated_counts: 0,
            presence_only: false,
        },
        &b_bc,
        &b_kp,
        &b_cp,
    )
    .unwrap();
    (a_path, b_path)
}

#[test]
fn cli_op_concurrent_same_output_path_never_corrupts_or_leaks_staging() {
    // Synthetic stress test spawning 2 concurrent `grm kcount op union` processes
    // targeting the exact same output path (.ktab and .grk) with two distinct input pairs.
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let (p1_a, p1_b) = write_synth_pair_ktab(dir.path(), "pair1", k, 400, 0xbf58_476d_1ce4_e5b9);
    let (p2_a, p2_b) = write_synth_pair_ktab(dir.path(), "pair2", k, 650, 0x94d0_49bb_1331_11eb);

    let run_union_ref = |a: &Path, b: &Path, out: &Path, presence_only: bool| -> Vec<u8> {
        let mut cmd = grm_bin();
        cmd.args([
            "kcount",
            "op",
            "union",
            "--input",
            a.to_str().unwrap(),
            "--input",
            b.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]);
        if presence_only {
            cmd.arg("--presence-only");
        }
        let res = cmd.output().unwrap();
        assert!(
            res.status.success(),
            "reference union ({}) failed: {}",
            out.display(),
            String::from_utf8_lossy(&res.stderr)
        );
        assert_cli_inspect_verified(out);
        fs::read(out).unwrap()
    };

    let ref_dir = dir.path().join("refs");
    fs::create_dir_all(&ref_dir).unwrap();
    let ref1_ktab = run_union_ref(&p1_a, &p1_b, &ref_dir.join("ref1.ktab"), false);
    let ref2_ktab = run_union_ref(&p2_a, &p2_b, &ref_dir.join("ref2.ktab"), false);
    assert_ne!(ref1_ktab.len(), ref2_ktab.len());
    assert_ne!(ref1_ktab, ref2_ktab);

    let ref1_grk = run_union_ref(&p1_a, &p1_b, &ref_dir.join("ref1.grk"), true);
    let ref2_grk = run_union_ref(&p2_a, &p2_b, &ref_dir.join("ref2.grk"), true);
    assert_ne!(ref1_grk.len(), ref2_grk.len());
    assert_ne!(ref1_grk, ref2_grk);
    assert_no_staging_files(&ref_dir);

    let spawn_union = |a: &Path, b: &Path, out: &Path, presence_only: bool| {
        let mut cmd = grm_bin();
        cmd.args([
            "kcount",
            "op",
            "union",
            "--input",
            a.to_str().unwrap(),
            "--input",
            b.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]);
        if presence_only {
            cmd.arg("--presence-only");
        }
        cmd.stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .unwrap()
    };

    // 24 concurrent .ktab pairs + 12 concurrent .grk pairs on identical output path.
    for (fmt, presence_only, iters, ref1, ref2) in [
        ("ktab", false, 24usize, &ref1_ktab, &ref2_ktab),
        ("grk", true, 12usize, &ref1_grk, &ref2_grk),
    ] {
        for iter in 0..iters {
            let iter_dir = dir.path().join(format!("race_{fmt}_{iter}"));
            fs::create_dir_all(&iter_dir).unwrap();
            let shared_out = iter_dir.join(format!("shared.{fmt}"));
            if iter % 2 == 1 {
                // Pre-seed target on odd iterations to also exercise concurrent replacement.
                fs::write(&shared_out, ref1).unwrap();
            }
            let (first, second) = if iter % 2 == 0 {
                (
                    spawn_union(&p1_a, &p1_b, &shared_out, presence_only),
                    spawn_union(&p2_a, &p2_b, &shared_out, presence_only),
                )
            } else {
                (
                    spawn_union(&p2_a, &p2_b, &shared_out, presence_only),
                    spawn_union(&p1_a, &p1_b, &shared_out, presence_only),
                )
            };
            let o1 = first.wait_with_output().unwrap();
            let o2 = second.wait_with_output().unwrap();
            assert!(
                o1.status.success(),
                "race {fmt} iter {iter} child 1 failed: {}",
                String::from_utf8_lossy(&o1.stderr)
            );
            assert!(
                o2.status.success(),
                "race {fmt} iter {iter} child 2 failed: {}",
                String::from_utf8_lossy(&o2.stderr)
            );

            assert_cli_inspect_verified(&shared_out);
            let got = fs::read(&shared_out).unwrap();
            assert!(
                got == *ref1 || got == *ref2,
                "race {fmt} iter {iter}: output ({} B) matched neither ref1 ({} B) nor ref2 ({} B)",
                got.len(),
                ref1.len(),
                ref2.len()
            );
            assert_no_staging_files(&iter_dir);
        }
    }
}

#[test]
fn cli_op_streaming_lazy_spill_bucket0_and_singleton_early_bucket_f24_f26() {
    // Synthetic counted .ktab unions killing F24 (bucket 0 marker loop starting at 1)
    // and F26 (early bucket marker gated on bucket_counts[b] > 1 instead of > 0).
    let dir = tempfile::tempdir().unwrap();

    // Case A (F24): bucket 0 holds 2 keys of count 1 before bucket 512 triggers lazy count spill.
    let k = 21usize;
    let f24_dir = dir.path().join("f24");
    fs::create_dir_all(&f24_dir).unwrap();
    let a24 = f24_dir.join("a24.ktab");
    let b24 = f24_dir.join("b24.ktab");
    let k_b0_1 = synth_key_in_bucket_u64(k, 0, 11);
    let k_b0_2 = synth_key_in_bucket_u64(k, 0, 29);
    let k_b512 = synth_key_in_bucket_u64(k, 512, 7);
    write_ktab(
        &a24,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b0_1, 1), (k_b512, 4)],
    )
    .unwrap();
    write_ktab(
        &b24,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b0_2, 1), (k_b512, 6)],
    )
    .unwrap();
    let out24 = f24_dir.join("union24.ktab");
    let res24 = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            a24.to_str().unwrap(),
            "--input",
            b24.to_str().unwrap(),
            "--out",
            out24.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res24.status.success(),
        "F24 union failed: {}",
        String::from_utf8_lossy(&res24.stderr)
    );
    assert_no_staging_files(&f24_dir);
    assert_cli_inspect_verified(&out24);

    let r24 = KtabReader::open_verified(&out24).unwrap();
    assert_eq!(r24.bucket_len(0), 2, "F24 requires bucket_counts[0] >= 1");
    assert!(!r24.presence_only);
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut bk = Vec::new();
    let mut bc = Vec::new();
    r24.read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut bk, &mut bc)
        .unwrap();
    assert_eq!(bk, vec![k_b0_1, k_b0_2]);
    assert_eq!(bc, vec![1, 1]);
    let ref24 = f24_dir.join("ref24.ktab");
    write_ktab(
        &ref24,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b0_1, 1), (k_b0_2, 1), (k_b512, 10)],
    )
    .unwrap();
    assert_eq!(
        fs::read(&out24).unwrap(),
        fs::read(&ref24).unwrap(),
        "F24 streaming output differed byte-for-byte from reference"
    );

    // Case B (F26): early bucket 7 holds EXACTLY 1 key of count 1 (bucket 0 empty)
    // before bucket 512 triggers lazy count spill.
    let f26_dir = dir.path().join("f26");
    fs::create_dir_all(&f26_dir).unwrap();
    let a26 = f26_dir.join("a26.ktab");
    let b26 = f26_dir.join("b26.ktab");
    let k_b7_only = synth_key_in_bucket_u64(k, 7, 13);
    write_ktab(
        &a26,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b7_only, 1), (k_b512, 3)],
    )
    .unwrap();
    write_ktab(
        &b26,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b512, 5)],
    )
    .unwrap();
    let out26 = f26_dir.join("union26.ktab");
    let res26 = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            a26.to_str().unwrap(),
            "--input",
            b26.to_str().unwrap(),
            "--out",
            out26.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res26.status.success(),
        "F26 union failed: {}",
        String::from_utf8_lossy(&res26.stderr)
    );
    assert_no_staging_files(&f26_dir);
    assert_cli_inspect_verified(&out26);

    let r26 = KtabReader::open_verified(&out26).unwrap();
    assert_eq!(r26.bucket_len(0), 0);
    assert_eq!(
        r26.bucket_len(7),
        1,
        "F26 requires an early bucket with exact bucket_counts[b] == 1"
    );
    assert!(!r26.presence_only);
    bk.clear();
    bc.clear();
    r26.read_bucket::<u64>(7, &mut kbuf, &mut cbuf, &mut bk, &mut bc)
        .unwrap();
    assert_eq!(bk, vec![k_b7_only]);
    assert_eq!(bc, vec![1]);
    let ref26 = f26_dir.join("ref26.ktab");
    write_ktab(
        &ref26,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Reads,
        1,
        0,
        &[(k_b7_only, 1), (k_b512, 8)],
    )
    .unwrap();
    assert_eq!(
        fs::read(&out26).unwrap(),
        fs::read(&ref26).unwrap(),
        "F26 streaming output differed byte-for-byte from reference"
    );

    // Case C: combined bucket-0 exact-1-key + later-bucket spill on u128 (k = 33).
    let k33 = 33usize;
    let c_dir = dir.path().join("f24_f26_k33");
    fs::create_dir_all(&c_dir).unwrap();
    let a33 = c_dir.join("a33.ktab");
    let b33 = c_dir.join("b33.ktab");
    let u0 = synth_key_in_bucket_u128(k33, 0, 5);
    let u900 = synth_key_in_bucket_u128(k33, 900, 19);
    write_ktab(
        &a33,
        "sample",
        k33,
        InputModality::Reads,
        1,
        0,
        &[(u0, 1), (u900, 2)],
    )
    .unwrap();
    write_ktab(
        &b33,
        "sample",
        k33,
        InputModality::Reads,
        1,
        0,
        &[(u900, 7)],
    )
    .unwrap();
    let out33 = c_dir.join("union33.ktab");
    let res33 = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            a33.to_str().unwrap(),
            "--input",
            b33.to_str().unwrap(),
            "--out",
            out33.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res33.status.success(),
        "k=33 bucket-0 singleton union failed: {}",
        String::from_utf8_lossy(&res33.stderr)
    );
    assert_no_staging_files(&c_dir);
    assert_cli_inspect_verified(&out33);
    let r33 = KtabReader::open_verified(&out33).unwrap();
    assert_eq!(r33.bucket_len(0), 1);
    let ref33 = c_dir.join("ref33.ktab");
    write_ktab(
        &ref33,
        DEFAULT_SAMPLE_NAME,
        k33,
        InputModality::Reads,
        1,
        0,
        &[(u0, 1), (u900, 9)],
    )
    .unwrap();
    assert_eq!(fs::read(&out33).unwrap(), fs::read(&ref33).unwrap());
}

#[test]
fn cli_op_streaming_k21_k32_k33_byte_parity_and_verify_f10_f16() {
    // Synthetic CLI streaming tests at k = 21, k = 32 (MAX_K_U64 boundary), and k = 33 (u128)
    // across .ktab and .grk (including .grk intersect) killing F10 and F16.
    let dir = tempfile::tempdir().unwrap();

    // u64 widths: k = 21 and k = 32 (k = 32 kills F10: k <= MAX_K_U64 -> k < MAX_K_U64).
    for k in [21usize, 32usize] {
        let kdir = dir.path().join(format!("k{k}"));
        fs::create_dir_all(&kdir).unwrap();
        let a_entries = vec![
            (synth_key_in_bucket_u64(k, 0, 3), 1u32),
            (synth_key_in_bucket_u64(k, 5, 17), 1),
            (synth_key_in_bucket_u64(k, 300, 41), 4),
            (synth_key_in_bucket_u64(k, 777, 99), 9),
        ];
        let b_entries = vec![
            (synth_key_in_bucket_u64(k, 0, 3), 1u32),
            (synth_key_in_bucket_u64(k, 300, 41), 6),
            (synth_key_in_bucket_u64(k, 900, 12), 2),
        ];
        let a_path = kdir.join("a.ktab");
        let b_path = kdir.join("b.ktab");
        write_ktab(&a_path, "s", k, InputModality::Reads, 1, 0, &a_entries).unwrap();
        write_ktab(&b_path, "s", k, InputModality::Reads, 1, 0, &b_entries).unwrap();

        let cases: [(&str, Vec<(u64, u32)>); 4] = [
            (
                "union",
                vec![
                    (synth_key_in_bucket_u64(k, 0, 3), 2),
                    (synth_key_in_bucket_u64(k, 5, 17), 1),
                    (synth_key_in_bucket_u64(k, 300, 41), 10),
                    (synth_key_in_bucket_u64(k, 777, 99), 9),
                    (synth_key_in_bucket_u64(k, 900, 12), 2),
                ],
            ),
            (
                "intersect",
                vec![
                    (synth_key_in_bucket_u64(k, 0, 3), 1),
                    (synth_key_in_bucket_u64(k, 300, 41), 4),
                ],
            ),
            (
                "diff",
                vec![
                    (synth_key_in_bucket_u64(k, 5, 17), 1),
                    (synth_key_in_bucket_u64(k, 777, 99), 9),
                ],
            ),
            (
                "symdiff",
                vec![
                    (synth_key_in_bucket_u64(k, 5, 17), 1),
                    (synth_key_in_bucket_u64(k, 777, 99), 9),
                    (synth_key_in_bucket_u64(k, 900, 12), 2),
                ],
            ),
        ];

        for (sub, expected_entries) in cases {
            for presence_only in [false, true] {
                let ext = if presence_only { "grk" } else { "ktab" };
                let run_dir = kdir.join(format!("{sub}_{ext}"));
                fs::create_dir_all(&run_dir).unwrap();
                let out = run_dir.join(format!("out.{ext}"));
                let ref_out = run_dir.join(format!("ref.{ext}"));

                let mut cmd = grm_bin();
                cmd.args([
                    "kcount",
                    "op",
                    sub,
                    "--input",
                    a_path.to_str().unwrap(),
                    "--input",
                    b_path.to_str().unwrap(),
                    "--out",
                    out.to_str().unwrap(),
                ]);
                if presence_only {
                    cmd.arg("--presence-only");
                }
                let res = cmd.output().unwrap();
                assert!(
                    res.status.success(),
                    "k={k} {sub} ({ext}) failed: {}",
                    String::from_utf8_lossy(&res.stderr)
                );
                assert_no_staging_files(&run_dir);
                assert_cli_inspect_verified(&out);

                if presence_only {
                    let expected_keys: Vec<u64> =
                        expected_entries.iter().map(|&(key, _)| key).collect();
                    write_gr_kset(
                        &ref_out,
                        DEFAULT_SAMPLE_NAME,
                        k,
                        InputModality::Reads,
                        &expected_keys,
                    )
                    .unwrap();
                } else {
                    write_ktab(
                        &ref_out,
                        DEFAULT_SAMPLE_NAME,
                        k,
                        InputModality::Reads,
                        1,
                        0,
                        &expected_entries,
                    )
                    .unwrap();
                }
                assert_eq!(
                    fs::read(&out).unwrap(),
                    fs::read(&ref_out).unwrap(),
                    "k={k} {sub} ({ext}) byte-for-byte parity mismatch"
                );
            }
        }
    }

    // u128 width: k = 33 (immediately above MAX_K_U64).
    let k = 33usize;
    let kdir = dir.path().join("k33");
    fs::create_dir_all(&kdir).unwrap();
    let a_entries = vec![
        (synth_key_in_bucket_u128(k, 0, 3), 1u32),
        (synth_key_in_bucket_u128(k, 9, 25), 1),
        (synth_key_in_bucket_u128(k, 400, 55), 5),
        (synth_key_in_bucket_u128(k, 888, 101), 11),
    ];
    let b_entries = vec![
        (synth_key_in_bucket_u128(k, 0, 3), 1u32),
        (synth_key_in_bucket_u128(k, 400, 55), 7),
        (synth_key_in_bucket_u128(k, 1000, 14), 3),
    ];
    let a_path = kdir.join("a.ktab");
    let b_path = kdir.join("b.ktab");
    write_ktab(&a_path, "s", k, InputModality::Reads, 1, 0, &a_entries).unwrap();
    write_ktab(&b_path, "s", k, InputModality::Reads, 1, 0, &b_entries).unwrap();

    let cases128: [(&str, Vec<(u128, u32)>); 4] = [
        (
            "union",
            vec![
                (synth_key_in_bucket_u128(k, 0, 3), 2),
                (synth_key_in_bucket_u128(k, 9, 25), 1),
                (synth_key_in_bucket_u128(k, 400, 55), 12),
                (synth_key_in_bucket_u128(k, 888, 101), 11),
                (synth_key_in_bucket_u128(k, 1000, 14), 3),
            ],
        ),
        (
            "intersect",
            vec![
                (synth_key_in_bucket_u128(k, 0, 3), 1),
                (synth_key_in_bucket_u128(k, 400, 55), 5),
            ],
        ),
        (
            "diff",
            vec![
                (synth_key_in_bucket_u128(k, 9, 25), 1),
                (synth_key_in_bucket_u128(k, 888, 101), 11),
            ],
        ),
        (
            "symdiff",
            vec![
                (synth_key_in_bucket_u128(k, 9, 25), 1),
                (synth_key_in_bucket_u128(k, 888, 101), 11),
                (synth_key_in_bucket_u128(k, 1000, 14), 3),
            ],
        ),
    ];

    for (sub, expected_entries) in cases128 {
        for presence_only in [false, true] {
            let ext = if presence_only { "grk" } else { "ktab" };
            let run_dir = kdir.join(format!("{sub}_{ext}"));
            fs::create_dir_all(&run_dir).unwrap();
            let out = run_dir.join(format!("out.{ext}"));
            let ref_out = run_dir.join(format!("ref.{ext}"));

            let mut cmd = grm_bin();
            cmd.args([
                "kcount",
                "op",
                sub,
                "--input",
                a_path.to_str().unwrap(),
                "--input",
                b_path.to_str().unwrap(),
                "--out",
                out.to_str().unwrap(),
            ]);
            if presence_only {
                cmd.arg("--presence-only");
            }
            let res = cmd.output().unwrap();
            assert!(
                res.status.success(),
                "k=33 {sub} ({ext}) failed: {}",
                String::from_utf8_lossy(&res.stderr)
            );
            assert_no_staging_files(&run_dir);
            assert_cli_inspect_verified(&out);

            if presence_only {
                let expected_keys: Vec<u128> =
                    expected_entries.iter().map(|&(key, _)| key).collect();
                write_gr_kset(
                    &ref_out,
                    DEFAULT_SAMPLE_NAME,
                    k,
                    InputModality::Reads,
                    &expected_keys,
                )
                .unwrap();
            } else {
                write_ktab(
                    &ref_out,
                    DEFAULT_SAMPLE_NAME,
                    k,
                    InputModality::Reads,
                    1,
                    0,
                    &expected_entries,
                )
                .unwrap();
            }
            assert_eq!(
                fs::read(&out).unwrap(),
                fs::read(&ref_out).unwrap(),
                "k=33 {sub} ({ext}) byte-for-byte parity mismatch"
            );
        }
    }
}

#[test]
fn cli_op_preexisting_stale_part_files_neither_block_nor_reach_output_f01() {
    // Synthetic inputs verifying pre-existing stale `<out>.part` and `<out>.part.99999.0`
    // files neither block a new run, nor get deleted/overwritten, nor reach `<out>` (kills F01).
    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let k1 = synth_key_in_bucket_u64(k, 0, 7);
    let k2 = synth_key_in_bucket_u64(k, 250, 19);
    let a = dir.path().join("a.ktab");
    let b = dir.path().join("b.ktab");
    write_ktab(&a, "s", k, InputModality::Reads, 1, 0, &[(k1, 2), (k2, 3)]).unwrap();
    write_ktab(&b, "s", k, InputModality::Reads, 1, 0, &[(k1, 4)]).unwrap();

    let sentinel = b"STALE-SENTINEL-GARBAGE-BYTES-DO-NOT-REACH-OUT";
    for presence_only in [false, true] {
        let ext = if presence_only { "grk" } else { "ktab" };
        let sub_dir = dir.path().join(format!("stale_{ext}"));
        fs::create_dir_all(&sub_dir).unwrap();
        let out = sub_dir.join(format!("union.{ext}"));
        let stale_legacy = sub_dir.join(format!("union.{ext}.part"));
        let stale_unique = sub_dir.join(format!("union.{ext}.part.99999.0"));
        fs::write(&stale_legacy, sentinel).unwrap();
        fs::write(&stale_unique, sentinel).unwrap();

        let mut cmd = grm_bin();
        cmd.args([
            "kcount",
            "op",
            "union",
            "--input",
            a.to_str().unwrap(),
            "--input",
            b.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]);
        if presence_only {
            cmd.arg("--presence-only");
        }
        let res = cmd.output().unwrap();
        assert!(
            res.status.success(),
            "stale .part ({ext}) blocked run: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        assert_cli_inspect_verified(&out);

        let ref_out = dir.path().join(format!("ref_f01.{ext}"));
        if presence_only {
            write_gr_kset(
                &ref_out,
                DEFAULT_SAMPLE_NAME,
                k,
                InputModality::Reads,
                &[k1, k2],
            )
            .unwrap();
        } else {
            write_ktab(
                &ref_out,
                DEFAULT_SAMPLE_NAME,
                k,
                InputModality::Reads,
                1,
                0,
                &[(k1, 6), (k2, 3)],
            )
            .unwrap();
        }
        let out_bytes = fs::read(&out).unwrap();
        assert_eq!(out_bytes, fs::read(&ref_out).unwrap());
        assert!(
            !out_bytes.windows(sentinel.len()).any(|w| w == sentinel),
            "stale sentinel bytes leaked into {ext} output"
        );

        // Pre-existing stale files were NEVER deleted or modified, and zero NEW staging files remain.
        assert_eq!(fs::read(&stale_legacy).unwrap(), sentinel);
        assert_eq!(fs::read(&stale_unique).unwrap(), sentinel);
        let legacy_name = stale_legacy
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        let unique_name = stale_unique
            .file_name()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        for entry in fs::read_dir(&sub_dir).unwrap() {
            let name = entry.unwrap().file_name().to_string_lossy().into_owned();
            if name == legacy_name || name == unique_name {
                continue;
            }
            assert!(
                !is_staging_name(&name),
                "unexpected leftover staging file in {ext} stale test: {name}"
            );
        }
    }
}

#[test]
fn cli_op_name_rejects_control_characters_and_accepts_clean_names() {
    // Synthetic / made-up inputs only.
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("ACGT", k);
    let k2 = rep_kmer("TGCA", k);
    let ta = dir.path().join("op_ctrl_a.ktab");
    let tb = dir.path().join("op_ctrl_b.ktab");
    build_ktab_u64(
        &ta,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 4), (k2.as_str(), 6)],
    );
    build_ktab_u64(&tb, "sample", k, InputModality::Reads, &[(k1.as_str(), 3)]);

    let cli_bad_names = [
        ("tab", "s\tone"),
        ("lf", "s\none"),
        ("cr", "s\rone"),
        ("bel", "s\x07one"),
        ("esc", "s\x1bone"),
        ("us", "s\x1fone"),
        ("del", "s\x7fone"),
        ("c1_nel", "s\u{0085}one"),
    ];

    for subcmd in ["union", "intersect", "diff", "symdiff"] {
        for (label, bad_name) in cli_bad_names {
            let out = dir.path().join(format!("op_{subcmd}_{label}.ktab"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "op",
                    subcmd,
                    "--input",
                    ta.to_str().unwrap(),
                    "--input",
                    tb.to_str().unwrap(),
                    "--out",
                    out.to_str().unwrap(),
                    "--name",
                    bad_name,
                ])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "CLI op {subcmd} accepted control character ({label})"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("control characters"),
                "CLI op {subcmd} ({label}) unexpected stderr: {stderr}"
            );
            assert!(!out.exists(), "CLI op {subcmd} ({label}) wrote output file");
        }
    }

    // Also verify --presence-only (.grk) output refuses control characters.
    let out_grk_bad = dir.path().join("op_grk_bad.grk");
    let res_grk = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            out_grk_bad.to_str().unwrap(),
            "--presence-only",
            "--name",
            "s\tone",
        ])
        .output()
        .unwrap();
    assert_eq!(res_grk.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&res_grk.stderr).contains("control characters"));
    assert!(!out_grk_bad.exists());

    // Interior NUL (\0) cannot cross OS argv, so verify the library entry point directly.
    let out_nul = dir.path().join("op_nul.ktab");
    let err_nul = run_set_op(
        SetOp::Union,
        &[ta.clone(), tb.clone()],
        &out_nul,
        &SetOpConfig {
            sample_name: "s\0one".to_string(),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{err_nul:#}").contains("control characters"));
    assert!(!out_nul.exists());

    // Clean non-control name passes CLI op union (both .ktab and .grk) and round-trips.
    let clean_name = "sample 1_a-b.~";
    let out_ktab = dir.path().join("op_clean.ktab");
    let res_ok = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            out_ktab.to_str().unwrap(),
            "--name",
            clean_name,
        ])
        .output()
        .unwrap();
    assert!(
        res_ok.status.success(),
        "CLI op union clean name failed: {}",
        String::from_utf8_lossy(&res_ok.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&res_ok.stdout).unwrap();
    assert_eq!(j["sample"], clean_name);
    assert_eq!(
        KtabReader::open_verified(&out_ktab).unwrap().name,
        clean_name
    );

    let out_grk = dir.path().join("op_clean.grk");
    let res_grk_ok = grm_bin()
        .args([
            "kcount",
            "op",
            "union",
            "--input",
            ta.to_str().unwrap(),
            "--input",
            tb.to_str().unwrap(),
            "--out",
            out_grk.to_str().unwrap(),
            "--presence-only",
            "--name",
            clean_name,
        ])
        .output()
        .unwrap();
    assert!(
        res_grk_ok.status.success(),
        "CLI op union --presence-only clean name failed: {}",
        String::from_utf8_lossy(&res_grk_ok.stderr)
    );
    let jg: serde_json::Value = serde_json::from_slice(&res_grk_ok.stdout).unwrap();
    assert_eq!(jg["sample"], clean_name);
    assert_eq!(
        GrKsetReader::open_verified(&out_grk).unwrap().name,
        clean_name
    );
}

#[test]
fn cli_op_and_matrix_export_reject_leading_and_trailing_control_chars() {
    // Synthetic / made-up inputs only.
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let k1 = rep_kmer("ACGT", k);
    let k2 = rep_kmer("TGCA", k);
    let ta = dir.path().join("boundary_a.ktab");
    let tb = dir.path().join("boundary_b.ktab");
    build_ktab_u64(
        &ta,
        "sample",
        k,
        InputModality::Reads,
        &[(k1.as_str(), 4), (k2.as_str(), 6)],
    );
    build_ktab_u64(&tb, "sample", k, InputModality::Reads, &[(k1.as_str(), 3)]);

    // Whitespace controls (\t, \n, U+0085) plus C0/DEL/C1 edge chars (CLI argv safe).
    let cli_boundary_chars: [(&str, char); 7] = [
        ("tab", '\t'),
        ("lf", '\n'),
        ("nel", '\u{0085}'),
        ("us", '\x1f'),
        ("del", '\x7f'),
        ("c1_start", '\u{0080}'),
        ("c1_end", '\u{009f}'),
    ];
    let ws_boundary_chars: [(&str, char); 3] = [("tab", '\t'), ("lf", '\n'), ("nel", '\u{0085}')];

    // 1) CLI `grm kcount op union --name`: leading and trailing separately for all 7 chars.
    for (label, c) in cli_boundary_chars {
        for (end_lbl, bad) in [
            ("leading", format!("{c}one")),
            ("trailing", format!("one{c}")),
        ] {
            let out = dir.path().join(format!("op_u_{label}_{end_lbl}.ktab"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "op",
                    "union",
                    "--input",
                    ta.to_str().unwrap(),
                    "--input",
                    tb.to_str().unwrap(),
                    "--out",
                    out.to_str().unwrap(),
                    "--name",
                    &bad,
                ])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "CLI op union --name accepted {label} {end_lbl}"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("control characters"),
                "CLI op union --name ({label} {end_lbl}) unexpected stderr: {stderr}"
            );
            assert!(!out.exists());
        }
    }

    // Also cover intersect, diff, symdiff, and --presence-only with leading & trailing
    // \t, \n, and U+0085.
    for (label, c) in ws_boundary_chars {
        for (end_lbl, bad) in [
            ("leading", format!("{c}one")),
            ("trailing", format!("one{c}")),
        ] {
            for subcmd in ["intersect", "diff", "symdiff"] {
                let out = dir
                    .path()
                    .join(format!("op_{subcmd}_{label}_{end_lbl}.ktab"));
                let res = grm_bin()
                    .args([
                        "kcount",
                        "op",
                        subcmd,
                        "--input",
                        ta.to_str().unwrap(),
                        "--input",
                        tb.to_str().unwrap(),
                        "--out",
                        out.to_str().unwrap(),
                        "--name",
                        &bad,
                    ])
                    .output()
                    .unwrap();
                assert_eq!(res.status.code(), Some(1));
                assert!(String::from_utf8_lossy(&res.stderr).contains("control characters"));
                assert!(!out.exists());
            }
            let out_g = dir.path().join(format!("op_grk_{label}_{end_lbl}.grk"));
            let res_g = grm_bin()
                .args([
                    "kcount",
                    "op",
                    "union",
                    "--input",
                    ta.to_str().unwrap(),
                    "--input",
                    tb.to_str().unwrap(),
                    "--out",
                    out_g.to_str().unwrap(),
                    "--presence-only",
                    "--name",
                    &bad,
                ])
                .output()
                .unwrap();
            assert_eq!(res_g.status.code(), Some(1));
            assert!(String::from_utf8_lossy(&res_g.stderr).contains("control characters"));
            assert!(!out_g.exists());
        }
    }

    // 2) CLI `grm kcount matrix-export --sample-names`: leading and trailing separately
    //    for single-sample and comma-separated multi-sample inputs.
    for (label, c) in cli_boundary_chars {
        for (end_lbl, bad) in [
            ("leading", format!("{c}one")),
            ("trailing", format!("one{c}")),
        ] {
            let out_dir = dir.path().join(format!("mat_sn_{label}_{end_lbl}"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "matrix-export",
                    "--input",
                    ta.to_str().unwrap(),
                    "--out-dir",
                    out_dir.to_str().unwrap(),
                    "--sample-names",
                    &bad,
                ])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "CLI matrix-export --sample-names accepted {label} {end_lbl}"
            );
            assert!(
                String::from_utf8_lossy(&res.stderr).contains("control characters"),
                "CLI matrix-export --sample-names ({label} {end_lbl}) stderr: {}",
                String::from_utf8_lossy(&res.stderr)
            );
            assert!(!out_dir.exists());
        }
    }
    for (label, c) in ws_boundary_chars {
        for (end_lbl, bad_pair) in [
            ("leading", format!("clean,{c}two")),
            ("trailing", format!("clean,two{c}")),
        ] {
            let out_dir = dir.path().join(format!("mat_sn2_{label}_{end_lbl}"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "matrix-export",
                    "--input",
                    ta.to_str().unwrap(),
                    "--input",
                    tb.to_str().unwrap(),
                    "--out-dir",
                    out_dir.to_str().unwrap(),
                    "--mode",
                    "counts",
                    "--sample-names",
                    &bad_pair,
                ])
                .output()
                .unwrap();
            assert_eq!(res.status.code(), Some(1));
            assert!(String::from_utf8_lossy(&res.stderr).contains("control characters"));
            assert!(!out_dir.exists());
        }
    }

    // 3) CLI `grm kcount matrix-export --mode pa --expected-fold-id` and
    //    `--mode counts --expected-fold-id`: start, middle, and end refused before open.
    for mode in ["pa", "counts"] {
        for (label, c) in cli_boundary_chars {
            for (pos, bad) in [
                ("leading", format!("{c}fold")),
                ("middle", format!("fo{c}ld")),
                ("trailing", format!("fold{c}")),
            ] {
                let out_dir = dir.path().join(format!("mat_ef_{mode}_{label}_{pos}"));
                let res = grm_bin()
                    .args([
                        "kcount",
                        "matrix-export",
                        "--input",
                        ta.to_str().unwrap(),
                        "--out-dir",
                        out_dir.to_str().unwrap(),
                        "--mode",
                        mode,
                        "--expected-fold-id",
                        &bad,
                    ])
                    .output()
                    .unwrap();
                assert_eq!(
                    res.status.code(),
                    Some(1),
                    "CLI matrix-export --mode {mode} --expected-fold-id accepted {label} {pos}"
                );
                let stderr = String::from_utf8_lossy(&res.stderr);
                assert!(
                    stderr.contains("control characters"),
                    "CLI matrix-export --mode {mode} --expected-fold-id ({label} {pos}) stderr: {stderr}"
                );
                assert!(!out_dir.exists());
            }
        }

        // Clean --expected-fold-id succeeds in pa and counts modes.
        let out_ok = dir.path().join(format!("mat_ef_{mode}_clean"));
        let res_ok = grm_bin()
            .args([
                "kcount",
                "matrix-export",
                "--input",
                ta.to_str().unwrap(),
                "--out-dir",
                out_ok.to_str().unwrap(),
                "--mode",
                mode,
                "--expected-fold-id",
                "fold-clean",
            ])
            .output()
            .unwrap();
        assert!(
            res_ok.status.success(),
            "CLI matrix-export --mode {mode} clean --expected-fold-id failed: {}",
            String::from_utf8_lossy(&res_ok.stderr)
        );
    }

    // 4) Library NUL (\0) at leading and trailing ends in run_set_op and export_matrix
    //    (cannot cross OS argv).
    for (end_lbl, bad) in [("leading", "\0sample"), ("trailing", "sample\0")] {
        let out_op = dir.path().join(format!("lib_nul_op_{end_lbl}.ktab"));
        let err_op = run_set_op(
            SetOp::Union,
            &[ta.clone(), tb.clone()],
            &out_op,
            &SetOpConfig {
                sample_name: bad.to_string(),
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(format!("{err_op:#}").contains("control characters"));
        assert!(!out_op.exists());

        for mode in [MatrixMode::Pa, MatrixMode::Counts] {
            let out_ef = dir.path().join(format!("lib_nul_ef_{mode:?}_{end_lbl}"));
            let err_ef = export_matrix(
                std::slice::from_ref(&ta),
                &out_ef,
                &MatrixExportConfig {
                    mode,
                    dosage: grm::kcount::dosage::DosageConfig {
                        expected_fold_id: Some(bad.to_string()),
                        ..Default::default()
                    },
                    ..Default::default()
                },
            )
            .unwrap_err();
            assert!(format!("{err_ef:#}").contains("control characters"));
            assert!(!out_ef.exists());
        }
    }
}
