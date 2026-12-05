// All inputs in this file are made up (synthetic); none comes from a real genome or sample.
//! Integration and CLI tests for streaming k-mer set algebra (`grm kcount op`)
//! and matrix export capped at 4,096 tables (`grm kcount matrix-export`).

use grm::dna::KmerSpace;
use grm::kcount::format::{
    DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, MAX_COUNT, hex_bytes,
    write_gr_kset, write_ktab,
};
use grm::kcount::key::{KmerSpace64, KmerSpace128};
use grm::kcount::ops::{
    MatrixExportConfig, MatrixLayout, MatrixMode, SetOp, SetOpConfig, export_matrix, run_set_op,
};
use grm::kset;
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
    // t1={a:5,b:10,c:4,e:9}, t3_v1={b:1,c:1,d:1}, t2={a:7,b:3,d:11}
    // Wait: mix t1(.ktab), t3_v1(.kset v1), t3_gr(.grk) AND t1, t2, t3_v1!
    let inputs3 = vec![t1.clone(), t2.clone(), t3_v1.clone()];
    // Union: a=12, b=14, c=5, d=12, e=9; modality Unknown because t3_v1 has no modality.
    let u3_path = dir.path().join("u3.ktab");
    let u3 = run_set_op(SetOp::Union, &inputs3, &u3_path, &SetOpConfig::default()).unwrap();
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
    let i3 = run_set_op(
        SetOp::Intersect,
        &inputs3,
        &i3_path,
        &SetOpConfig::default(),
    )
    .unwrap();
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
    let d3 = run_set_op(SetOp::Diff, &inputs3, &d3_path, &SetOpConfig::default()).unwrap();
    assert_eq!(d3.n_kmers_out, 1);
    let d3_entries = KtabReader::open_verified(&d3_path)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(d3_entries, vec![(key21(e), 9)]);

    // SymDiff of 3 (odd occurrence counts): b (in 3 -> sum 14), e (in 1 -> sum 9).
    let s3_path = dir.path().join("s3.ktab");
    let s3 = run_set_op(SetOp::SymDiff, &inputs3, &s3_path, &SetOpConfig::default()).unwrap();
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
    let err = export_matrix(
        &[good_ktab.clone(), damaged_v1],
        &atomic_dir,
        &MatrixExportConfig::default(),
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
