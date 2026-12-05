//! Integration tests for `grm::kcount::superkmer` and `grm kcount count`:
//! - slow reference counter parity across `k = 5..=64` on plain/gzip/multi-member
//!   gzip FASTA and FASTQ, CRLF, lowercase, N/IUPAC runs, palindromes, homopolymer
//!   runs > 255 bp, short/empty contigs, and empty files;
//! - exact `--min-qual 20` boundary testing (`Q19`/`Q20`/`Q21`);
//! - exact QC metrics (`gc_fraction`, `total_bases`, `valid_bases`,
//!   `usable_read_len_median`, `singleton_fraction`, `n50`) and `peak_coverage`
//!   histogram parity against a slow reference;
//! - `u32::MAX` saturation refusal and `--allow-saturation` clamping;
//! - spill vs in-memory SHA-256 byte identity and 1-thread vs 8-thread SHA-256
//!   byte identity;
//! - `.kset` v1 parity against `grm count` at `k = 5, 21, 31, 32`;
//! - `.prof.bin` per-position count parity, anonymized `r000001` IDs vs
//!   `--keep-record-ids`, and `inspect --verify`;
//! - end-to-end CLI checks (`sample` default name, `InputModality`, `--input-type`
//!   mismatch errors, `--minimizer-len` validation, extension checks, `SIGINT`/
//!   `SIGTERM` spill cleanup, and dead-PID stale spill folder cleanup).

use flate2::Compression;
use flate2::write::GzEncoder;
use grm::dna::KmerSpace;
use grm::kcount::format::{
    DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, convert_to_v1, hex_bytes,
    read_profiles_verified, write_ktab,
};
use grm::kcount::key::{KmerSpace64, KmerSpace128, MAX_K_U64};
use grm::kcount::superkmer::{CountConfig, InputTypeChoice, count_inputs, finalize_u32_count};
use grm::kset::{self, KsetReader};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use ring::digest::{SHA256, digest};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn sha256_file(path: &Path) -> String {
    let bytes = fs::read(path).unwrap();
    hex_bytes(digest(&SHA256, &bytes).as_ref())
}

fn gzip_bytes(data: &[u8]) -> Vec<u8> {
    let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(data).unwrap();
    enc.finish().unwrap()
}

fn rc_dna(s: &str) -> String {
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
}

fn canonical_kmer_str(s: &str) -> String {
    let rc = rc_dna(s);
    if s <= rc.as_str() { s.to_string() } else { rc }
}

struct SlowRefResult {
    counts: BTreeMap<String, u32>,
    total_reads: u64,
    total_bases: u64,
    valid_bases: u64,
    gc_bases: u64,
    masked_bases: u64,
    raw_lens: Vec<u64>,
    usable_lens: Vec<u64>,
    per_seq_profiles: Vec<(String, u64, Vec<u32>)>,
}

/// Pure slow reference parser and counter directly over ASCII strings.
fn slow_count_records(
    records: &[(String, String, Option<String>)],
    k: usize,
    min_qual: u8,
    min_count: u32,
) -> SlowRefResult {
    let mut counts: BTreeMap<String, u32> = BTreeMap::new();
    let qual_floor = 33u16 + u16::from(min_qual);
    let mut total_bases = 0u64;
    let mut valid_bases = 0u64;
    let mut gc_bases = 0u64;
    let mut masked_bases = 0u64;
    let mut raw_lens = Vec::new();
    let mut usable_lens = Vec::new();

    for (_, seq, qual) in records {
        let sb = seq.as_bytes();
        let qb = qual.as_deref().map(str::as_bytes);
        total_bases += sb.len() as u64;
        raw_lens.push(sb.len() as u64);

        let mut clean: Vec<Option<u8>> = Vec::with_capacity(sb.len());
        let mut rec_valid = 0u64;
        for (i, &b) in sb.iter().enumerate() {
            let up = b.to_ascii_uppercase();
            let low_q = min_qual > 0 && qb.is_some_and(|q| u16::from(q[i]) < qual_floor);
            if !low_q && matches!(up, b'A' | b'C' | b'G' | b'T') {
                rec_valid += 1;
                valid_bases += 1;
                if matches!(up, b'C' | b'G') {
                    gc_bases += 1;
                }
                clean.push(Some(up));
            } else {
                masked_bases += 1;
                clean.push(None);
            }
        }
        usable_lens.push(rec_valid);

        if clean.len() >= k {
            for w in clean.windows(k) {
                if w.iter().all(Option::is_some) {
                    let s: String = w.iter().map(|c| c.unwrap() as char).collect();
                    let can = canonical_kmer_str(&s);
                    *counts.entry(can).or_insert(0) += 1;
                }
            }
        }
    }

    let kept: BTreeMap<String, u32> = counts
        .iter()
        .filter(|&(_, &c)| c >= min_count)
        .map(|(s, &c)| (s.clone(), c))
        .collect();

    let mut per_seq_profiles = Vec::new();
    for (name, seq, qual) in records {
        let sb = seq.as_bytes();
        let qb = qual.as_deref().map(str::as_bytes);
        let mut clean: Vec<Option<u8>> = Vec::with_capacity(sb.len());
        for (i, &b) in sb.iter().enumerate() {
            let up = b.to_ascii_uppercase();
            let low_q = min_qual > 0 && qb.is_some_and(|q| u16::from(q[i]) < qual_floor);
            if !low_q && matches!(up, b'A' | b'C' | b'G' | b'T') {
                clean.push(Some(up));
            } else {
                clean.push(None);
            }
        }
        let mut pos_counts = Vec::new();
        if clean.len() >= k {
            for w in clean.windows(k) {
                if w.iter().all(Option::is_some) {
                    let s: String = w.iter().map(|c| c.unwrap() as char).collect();
                    let can = canonical_kmer_str(&s);
                    pos_counts.push(*kept.get(&can).unwrap_or(&0));
                } else {
                    pos_counts.push(0);
                }
            }
        }
        per_seq_profiles.push((name.clone(), sb.len() as u64, pos_counts));
    }

    SlowRefResult {
        counts,
        total_reads: records.len() as u64,
        total_bases,
        valid_bases,
        gc_bases,
        masked_bases,
        raw_lens,
        usable_lens,
        per_seq_profiles,
    }
}

fn decode_ktab_to_map(path: &Path, k: usize) -> BTreeMap<String, u32> {
    let reader = KtabReader::open_verified(path).unwrap();
    assert_eq!(reader.k, k);
    let mut map = BTreeMap::new();
    if k <= MAX_K_U64 {
        let space = KmerSpace64::new(k);
        for (mixed, c) in reader.read_all::<u64>().unwrap() {
            let dec = space.decode(space.unmix(mixed));
            let prev = map.insert(dec, c);
            assert!(prev.is_none());
        }
    } else {
        let space = KmerSpace128::new(k);
        for (mixed, c) in reader.read_all::<u128>().unwrap() {
            let dec = space.decode(space.unmix(mixed));
            let prev = map.insert(dec, c);
            assert!(prev.is_none());
        }
    }
    map
}

fn random_dna(rng: &mut ChaCha8Rng, len: usize) -> String {
    (0..len)
        .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
        .collect()
}

// ---------------------------------------------------------------------------
// 1. Slow reference counter parity across k = 5..=64 and tricky formats
// ---------------------------------------------------------------------------

#[test]
fn slow_reference_parity_across_k_5_to_64_and_edge_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(202_601);

    let half32 = random_dna(&mut rng, 32);
    let pal64 = format!("{half32}{}", rc_dna(&half32));
    let half16 = random_dna(&mut rng, 16);
    let pal32 = format!("{half16}{}", rc_dna(&half16));
    let repeat_unit = random_dna(&mut rng, 80);

    let fasta_records: Vec<(String, String, Option<String>)> = vec![
        (
            "c_mix".into(),
            format!(
                "acgtACGTnnNN{}RYSWKM{}",
                random_dna(&mut rng, 140),
                random_dna(&mut rng, 90)
            ),
            None,
        ),
        ("c_pal64".into(), format!("{pal64}{pal64}{pal32}"), None),
        ("c_hom255".into(), "A".repeat(255), None),
        ("c_hom256".into(), "C".repeat(256), None),
        ("c_hom600".into(), "G".repeat(600), None),
        ("c_hom1000".into(), "T".repeat(1000), None),
        ("c_rep".into(), repeat_unit.repeat(7), None),
        ("c_short".into(), "ACG".into(), None),
        ("c_empty".into(), String::new(), None),
    ];

    let mut fasta_text = String::new();
    for (idx, (name, seq, _)) in fasta_records.iter().enumerate() {
        fasta_text.push('>');
        fasta_text.push_str(name);
        fasta_text.push_str(" extra desc\r\n");
        for chunk in seq.as_bytes().chunks(60) {
            fasta_text.push_str(std::str::from_utf8(chunk).unwrap());
            if idx + 1 < fasta_records.len() {
                fasta_text.push_str("\r\n");
            } else {
                fasta_text.push('\n');
            }
        }
    }
    if fasta_text.ends_with('\n') {
        fasta_text.pop();
    }
    let fasta_plain = dir.path().join("edge.fa");
    fs::write(&fasta_plain, fasta_text.as_bytes()).unwrap();

    let mid = fasta_text.len() / 2;
    let fasta_mgz = dir.path().join("edge_multi.fa.gz");
    let multi_gz = [
        gzip_bytes(&fasta_text.as_bytes()[..mid]),
        gzip_bytes(&fasta_text.as_bytes()[mid..]),
    ]
    .concat();
    fs::write(&fasta_mgz, &multi_gz).unwrap();

    let mut fq_records: Vec<(String, String, Option<String>)> = Vec::new();
    let mut fq_text = String::new();
    for i in 0..80 {
        let seq = if i % 10 == 0 {
            format!(
                "{}NNN{}",
                random_dna(&mut rng, 40),
                random_dna(&mut rng, 40)
            )
        } else if i == 1 {
            "ACG".to_string()
        } else {
            random_dna(&mut rng, 110)
        };
        let mut qual: String = (0..seq.len())
            .map(|j| {
                if j == 0 && i % 2 == 0 {
                    '@'
                } else if j == 0 {
                    '+'
                } else {
                    (33u8 + rng.random_range(10u8..=40u8)) as char
                }
            })
            .collect();
        if seq.is_empty() {
            qual.clear();
        }
        fq_text.push_str(&format!("@read_{i} lane=1\r\n{seq}\r\n+\r\n{qual}\r\n"));
        fq_records.push((format!("read_{i}"), seq, Some(qual)));
    }
    let fq_gz = dir.path().join("reads.fq.gz");
    fs::write(&fq_gz, gzip_bytes(fq_text.as_bytes())).unwrap();

    let empty_path = dir.path().join("empty.fa");
    fs::write(&empty_path, b"").unwrap();
    let empty_ktab = dir.path().join("empty.ktab");
    let empty_cfg = CountConfig {
        k: 31,
        out_path: empty_ktab.clone(),
        ..Default::default()
    };
    let empty_sum = count_inputs(&[empty_path], &empty_cfg).unwrap();
    assert_eq!(empty_sum.distinct_retained, 0);
    assert_eq!(empty_sum.modality, InputModality::Unknown);
    assert_eq!(empty_sum.histogram.peak_coverage, 0);
    let empty_reader = KtabReader::open_verified(&empty_ktab).unwrap();
    assert_eq!(empty_reader.n_kmers, 0);
    assert_eq!(empty_reader.modality, InputModality::Unknown);

    for &k in &[5usize, 15, 21, 31, 32, 33, 45, 61, 64] {
        let slow_fa = slow_count_records(&fasta_records, k, 0, 1);
        let ktab_plain = dir.path().join(format!("fa_{k}_plain.ktab"));
        let ktab_mgz = dir.path().join(format!("fa_{k}_mgz.ktab"));
        let grk_mgz = dir.path().join(format!("fa_{k}_mgz.grk"));

        let s_plain = count_inputs(
            std::slice::from_ref(&fasta_plain),
            &CountConfig {
                k,
                out_path: ktab_plain.clone(),
                ..Default::default()
            },
        )
        .unwrap();
        let s_mgz = count_inputs(
            std::slice::from_ref(&fasta_mgz),
            &CountConfig {
                k,
                out_path: ktab_mgz.clone(),
                gr_kset_out: Some(grk_mgz.clone()),
                ..Default::default()
            },
        )
        .unwrap();

        assert_eq!(s_plain.modality, InputModality::Assembly);
        assert_eq!(s_mgz.modality, InputModality::Assembly);
        assert_eq!(sha256_file(&ktab_plain), sha256_file(&ktab_mgz));
        assert_eq!(
            decode_ktab_to_map(&ktab_plain, k),
            slow_fa.counts,
            "FASTA k={k}"
        );

        let gr = GrKsetReader::open_verified(&grk_mgz).unwrap();
        assert_eq!(gr.modality, InputModality::Assembly);
        assert_eq!(gr.n_kmers, slow_fa.counts.len() as u64);

        let slow_fq = slow_count_records(&fq_records, k, 20, 1);
        let ktab_fq = dir.path().join(format!("fq_{k}.ktab"));
        let s_fq = count_inputs(
            std::slice::from_ref(&fq_gz),
            &CountConfig {
                k,
                min_qual: 20,
                out_path: ktab_fq.clone(),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(s_fq.modality, InputModality::Reads);
        assert_eq!(
            decode_ktab_to_map(&ktab_fq, k),
            slow_fq.counts,
            "FASTQ k={k}"
        );
    }
}

// ---------------------------------------------------------------------------
// 2. Exact --min-qual 20 boundary test (Q19 masked, Q20 & Q21 kept!)
// ---------------------------------------------------------------------------

#[test]
fn min_qual_20_exact_boundary_q19_masked_q20_q21_kept() {
    let dir = tempfile::tempdir().unwrap();
    let k = 11usize;
    let s1 = "ACGTACGTACGTA";
    let s2 = "TGCATGCATGCAT";
    let s3 = "GGGGCCCCAAAAT";

    let q19 = (33u8 + 19) as char;
    let q20 = (33u8 + 20) as char;
    let q21 = (33u8 + 21) as char;

    let mut qual_s1 = vec![q21; s1.len()];
    qual_s1[6] = q19;
    let qual_s1_str: String = qual_s1.into_iter().collect();
    let qual_s2_str: String = std::iter::repeat_n(q20, s2.len()).collect();
    let qual_s3_str: String = std::iter::repeat_n(q21, s3.len()).collect();

    let records = vec![
        (
            "q19_mid".to_string(),
            s1.to_string(),
            Some(qual_s1_str.clone()),
        ),
        (
            "q20_all".to_string(),
            s2.to_string(),
            Some(qual_s2_str.clone()),
        ),
        (
            "q21_all".to_string(),
            s3.to_string(),
            Some(qual_s3_str.clone()),
        ),
    ];
    let fq_path = dir.path().join("qual_edge.fq");
    let mut text = String::new();
    for (id, s, q) in &records {
        text.push_str(&format!("@{id}\n{s}\n+\n{}\n", q.as_ref().unwrap()));
    }
    fs::write(&fq_path, text).unwrap();

    let slow = slow_count_records(&records, k, 20, 1);
    let ktab_path = dir.path().join("qual_edge.ktab");
    let prof_path = dir.path().join("qual_edge.prof.bin");
    let sum = count_inputs(
        &[fq_path],
        &CountConfig {
            k,
            min_qual: 20,
            out_path: ktab_path.clone(),
            profile_out: Some(prof_path.clone()),
            ..Default::default()
        },
    )
    .unwrap();

    assert_eq!(sum.qc.masked_bases, 1);
    assert_eq!(sum.qc.valid_bases, 38);
    assert_eq!(sum.qc.total_bases, 39);
    assert_eq!(decode_ktab_to_map(&ktab_path, k), slow.counts);

    let (_, profs) = read_profiles_verified(&prof_path).unwrap();
    assert_eq!(profs.len(), 3);
    assert_eq!(profs[0].counts, vec![0, 0, 0]);
    assert!(profs[1].counts.iter().all(|&c| c > 0));
    assert!(profs[2].counts.iter().all(|&c| c > 0));
    for (got, (_, want_len, want_counts)) in profs.iter().zip(&slow.per_seq_profiles) {
        assert_eq!(got.seq_len, *want_len);
        assert_eq!(got.counts, *want_counts);
    }
}

// ---------------------------------------------------------------------------
// 3. Exact QC metrics, peak_coverage histogram, and split long FASTA contig
// ---------------------------------------------------------------------------

#[test]
fn qc_metrics_and_peak_coverage_match_slow_reference_exactly() {
    let dir = tempfile::tempdir().unwrap();
    let k = 15usize;

    let mut rng = ChaCha8Rng::seed_from_u64(4242);
    let mut records: Vec<(String, String, Option<String>)> = Vec::new();
    let peak_seq = ["GGGG", "CCCC", "GGCC", "GGCC", "GGCC"].concat();
    for i in 0..5 {
        records.push((format!("peak_{i}"), peak_seq.clone(), Some("I".repeat(20))));
    }
    let minor_seq = "AAAATTTTAAAACCCC".to_string();
    for i in 0..3 {
        records.push((
            format!("minor_{i}"),
            minor_seq.clone(),
            Some("I".repeat(16)),
        ));
    }
    let sing_a = format!("NN{}NN", random_dna(&mut rng, 20));
    let sing_b = format!("NN{}NN", random_dna(&mut rng, 20));
    let sing_c = random_dna(&mut rng, 22);
    records.push(("s_a".into(), sing_a.clone(), Some("I".repeat(sing_a.len()))));
    records.push(("s_b".into(), sing_b.clone(), Some("I".repeat(sing_b.len()))));
    records.push(("s_c".into(), sing_c.clone(), Some("I".repeat(sing_c.len()))));

    let fq_path = dir.path().join("qc_exact.fq");
    let mut text = String::new();
    for (id, s, q) in &records {
        text.push_str(&format!("@{id}\n{s}\n+\n{}\n", q.as_ref().unwrap()));
    }
    fs::write(&fq_path, text).unwrap();

    let slow = slow_count_records(&records, k, 0, 1);
    let ktab_path = dir.path().join("qc_exact.ktab");
    let hist_path = dir.path().join("qc_exact.hist.json");
    let sum = count_inputs(
        &[fq_path],
        &CountConfig {
            k,
            out_path: ktab_path,
            hist_out: Some(hist_path.clone()),
            ..Default::default()
        },
    )
    .unwrap();

    assert_eq!(sum.qc.total_reads, slow.total_reads);
    assert_eq!(sum.qc.total_bases, slow.total_bases);
    assert_eq!(sum.qc.valid_bases, slow.valid_bases);
    assert_eq!(sum.qc.masked_bases, slow.masked_bases);
    let want_gc = slow.gc_bases as f64 / slow.valid_bases as f64;
    assert!(
        (sum.qc.gc_fraction - want_gc).abs() < 1e-12,
        "gc got {} want {want_gc}",
        sum.qc.gc_fraction
    );
    let mut usable_sorted = slow.usable_lens.clone();
    usable_sorted.sort_unstable();
    let n = usable_sorted.len();
    let want_median = if n % 2 == 1 {
        usable_sorted[n / 2] as f64
    } else {
        (usable_sorted[n / 2 - 1] + usable_sorted[n / 2]) as f64 / 2.0
    };
    assert_eq!(sum.qc.usable_read_len_median, want_median);
    assert!(
        (sum.qc.usable_read_len_mean - (slow.valid_bases as f64 / slow.total_reads as f64)).abs()
            < 1e-12
    );
    assert_eq!(
        sum.qc.usable_read_len_p10,
        usable_sorted[((n - 1) as f64 * 0.1).round() as usize] as f64
    );
    assert_eq!(
        sum.qc.usable_read_len_p90,
        usable_sorted[((n - 1) as f64 * 0.9).round() as usize] as f64
    );

    let mut raw_desc = slow.raw_lens.clone();
    raw_desc.sort_unstable_by(|a, b| b.cmp(a));
    let mut run = 0u64;
    let mut want_n50 = 0u64;
    for &l in &raw_desc {
        run += l;
        if run * 2 >= slow.total_bases {
            want_n50 = l;
            break;
        }
    }
    assert_eq!(sum.qc.n50, want_n50);

    let want_f1 = slow.counts.values().filter(|&&c| c == 1).count() as u64;
    assert_eq!(sum.histogram.f1, want_f1);
    assert_eq!(sum.histogram.distinct_total, slow.counts.len() as u64);
    assert!(
        (sum.qc.singleton_fraction - (want_f1 as f64 / slow.counts.len() as f64)).abs() < 1e-12
    );
    assert!(sum.histogram.f1 > 6);
    assert_eq!(sum.histogram.peak_coverage, 5);
    assert!(hist_path.exists());

    // Peak coverage tie-break test: equal frequency (2 distinct k-mers each)
    // at c=4 and c=9 -> smaller count (4) wins.
    let seq_c4 = "ACGTTTGCAGTCGATG".to_string();
    let seq_c9 = "TGCAAACCGGTAAGTC".to_string();
    let mut tie_fa = String::new();
    for i in 0..4 {
        tie_fa.push_str(&format!(">a{i}\n{seq_c4}\n"));
    }
    for i in 0..9 {
        tie_fa.push_str(&format!(">b{i}\n{seq_c9}\n"));
    }
    let tie_path = dir.path().join("tie.fa");
    fs::write(&tie_path, tie_fa).unwrap();
    let tie_sum = count_inputs(
        &[tie_path],
        &CountConfig {
            k,
            out_path: dir.path().join("tie.ktab"),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(tie_sum.histogram.peak_coverage, 4);

    // Singletons-only peak_coverage == 1.
    let s_only_path = dir.path().join("singletons.fa");
    fs::write(&s_only_path, format!(">s\n{}\n", random_dna(&mut rng, 40))).unwrap();
    let s_only_sum = count_inputs(
        &[s_only_path],
        &CountConfig {
            k,
            out_path: dir.path().join("singletons.ktab"),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(s_only_sum.histogram.peak_coverage, 1);

    // Long single FASTA contig exceeding the 256 KiB chunk split threshold at
    // `--max-memory-mb 1` in BOTH wrapped multi-line (80 bp) and unwrapped
    // single-line forms verifies cross-slice `k - 1` overlap continuity and
    // exact QC totals (kills M17 and verifies FU-2 single-line splitting).
    let long_seq = format!(
        "{}NNNN{}",
        random_dna(&mut rng, 350_000),
        random_dna(&mut rng, 350_000)
    );
    let expected_long_occ: u64 = 2 * (350_000 - 31 + 1);
    let long_single_fa = dir.path().join("long_contig_single.fa");
    fs::write(&long_single_fa, format!(">long1\n{long_seq}\n")).unwrap();

    let long_wrapped_fa = dir.path().join("long_contig_wrapped.fa");
    let mut wrapped_text = String::from(">long1\n");
    for line in long_seq.as_bytes().chunks(80) {
        wrapped_text.push_str(std::str::from_utf8(line).unwrap());
        wrapped_text.push('\n');
    }
    fs::write(&long_wrapped_fa, wrapped_text).unwrap();

    let long_ktab_mem = dir.path().join("long_mem.ktab");
    let s_long_mem = count_inputs(
        std::slice::from_ref(&long_wrapped_fa),
        &CountConfig {
            k: 31,
            input_type: InputTypeChoice::Assembly,
            max_memory_mb: 512,
            out_path: long_ktab_mem.clone(),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(s_long_mem.histogram.total_occurrences, expected_long_occ);

    for (label, fa_path) in [
        ("wrapped", &long_wrapped_fa),
        ("single_line", &long_single_fa),
    ] {
        let long_ktab_spill = dir.path().join(format!("long_spill_{label}.ktab"));
        let s_long_spill = count_inputs(
            std::slice::from_ref(fa_path),
            &CountConfig {
                k: 31,
                input_type: InputTypeChoice::Assembly,
                max_memory_mb: 1,
                out_path: long_ktab_spill.clone(),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(s_long_spill.qc.total_reads, 1, "{label}");
        assert_eq!(s_long_spill.qc.total_bases, 700_004, "{label}");
        assert_eq!(s_long_spill.qc.valid_bases, 700_000, "{label}");
        assert_eq!(s_long_spill.qc.masked_bases, 4, "{label}");
        assert_eq!(s_long_spill.qc.n50, 700_004, "{label}");
        assert_eq!(
            s_long_spill.histogram.total_occurrences, expected_long_occ,
            "{label}: split overlap lost boundary k-mers"
        );
        assert_eq!(s_long_spill.qc, s_long_mem.qc, "{label}");
        assert_eq!(s_long_spill.histogram, s_long_mem.histogram, "{label}");
        assert_eq!(
            sha256_file(&long_ktab_spill),
            sha256_file(&long_ktab_mem),
            "{label}"
        );
    }
}

// ---------------------------------------------------------------------------
// 4. u32::MAX saturation refusal & --allow-saturation clamping (Finding 5)
// ---------------------------------------------------------------------------

#[test]
fn u32_max_saturation_refuses_by_default_and_clamps_when_enabled() {
    assert_eq!(
        finalize_u32_count(4_294_967_295, false).unwrap(),
        (u32::MAX, false)
    );
    let err = finalize_u32_count(4_294_967_296, false).unwrap_err();
    assert!(format!("{err:#}").contains("u32::MAX"));
    assert!(format!("{err:#}").contains("--allow-saturation"));
    assert_eq!(
        finalize_u32_count(5_000_000_000, true).unwrap(),
        (u32::MAX, true)
    );

    let dir = tempfile::tempdir().unwrap();
    let ktab_path = dir.path().join("sat_check.ktab");
    let entries: Vec<(u64, u32)> = vec![(11, u32::MAX), (22, 150)];
    write_ktab(
        &ktab_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        1,
        &entries,
    )
    .unwrap();
    let reader = KtabReader::open_verified(&ktab_path).unwrap();
    assert_eq!(reader.saturated_counts, 1);
    assert_eq!(reader.max_count_observed, u32::MAX);
    assert_eq!(reader.read_all::<u64>().unwrap(), entries);
}

// ---------------------------------------------------------------------------
// 5. Spill vs in-memory AND 1-thread vs 8-thread SHA-256 byte identity
// ---------------------------------------------------------------------------

#[test]
fn spill_vs_in_memory_and_1_vs_8_threads_are_byte_for_byte_identical() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(9900);

    let base_chr = random_dna(&mut rng, 150_000);
    let fq_path = dir.path().join("noisy.fq");
    {
        let mut f = File::create(&fq_path).unwrap();
        let bytes = base_chr.as_bytes();
        let qual = "I".repeat(150);
        for i in 0..15_000 {
            let pos = rng.random_range(0..(bytes.len() - 150));
            let mut read = bytes[pos..pos + 150].to_vec();
            if i % 3 == 0 {
                let err_pos = rng.random_range(0..150);
                read[err_pos] = b"ACGT"[(read[err_pos] as usize + 1) % 4];
            }
            writeln!(f, "@r{i}").unwrap();
            f.write_all(&read).unwrap();
            writeln!(f, "\n+\n{qual}").unwrap();
        }
    }

    let spill_tmp = dir.path().join("spill_tmp");
    let mem_ktab = dir.path().join("mem.ktab");
    let mem_grk = dir.path().join("mem.grk");
    let mem_prof = dir.path().join("mem.prof.bin");
    let mem_hist = dir.path().join("mem.hist.json");

    let spill_ktab = dir.path().join("spill.ktab");
    let spill_grk = dir.path().join("spill.grk");
    let spill_prof = dir.path().join("spill.prof.bin");
    let spill_hist = dir.path().join("spill.hist.json");

    let s_mem = count_inputs(
        std::slice::from_ref(&fq_path),
        &CountConfig {
            k: 31,
            max_memory_mb: 512,
            out_path: mem_ktab.clone(),
            gr_kset_out: Some(mem_grk.clone()),
            profile_out: Some(mem_prof.clone()),
            hist_out: Some(mem_hist.clone()),
            ..Default::default()
        },
    )
    .unwrap();

    let s_spill = count_inputs(
        std::slice::from_ref(&fq_path),
        &CountConfig {
            k: 31,
            max_memory_mb: 1,
            tmp_dir: Some(spill_tmp.clone()),
            out_path: spill_ktab.clone(),
            gr_kset_out: Some(spill_grk.clone()),
            profile_out: Some(spill_prof.clone()),
            hist_out: Some(spill_hist.clone()),
            ..Default::default()
        },
    )
    .unwrap();

    assert!(!s_mem.spilled_to_disk);
    assert!(s_spill.spilled_to_disk);
    assert_eq!(s_mem.fnv64, s_spill.fnv64);
    assert_eq!(s_mem.keys_sha256, s_spill.keys_sha256);
    assert_eq!(s_mem.counts_sha256, s_spill.counts_sha256);
    assert_eq!(s_mem.sketch_hex, s_spill.sketch_hex);
    assert_eq!(s_mem.histogram, s_spill.histogram);
    assert_eq!(s_mem.qc, s_spill.qc);
    assert_eq!(sha256_file(&mem_ktab), sha256_file(&spill_ktab));
    assert_eq!(sha256_file(&mem_grk), sha256_file(&spill_grk));
    assert_eq!(sha256_file(&mem_prof), sha256_file(&spill_prof));
    assert_eq!(sha256_file(&mem_hist), sha256_file(&spill_hist));
    let leftovers: Vec<_> = fs::read_dir(&spill_tmp).unwrap().collect();
    assert!(
        leftovers.is_empty(),
        "leftover spill entries: {leftovers:?}"
    );

    for (label, max_mem) in [("inmem", "512"), ("spill", "1")] {
        let mut hashes = Vec::new();
        for threads in ["1", "8"] {
            let ktab = dir.path().join(format!("t{threads}_{label}.ktab"));
            let grk = dir.path().join(format!("t{threads}_{label}.grk"));
            let prof = dir.path().join(format!("t{threads}_{label}.prof.bin"));
            let hist = dir.path().join(format!("t{threads}_{label}.hist.json"));
            let meta = dir.path().join(format!("t{threads}_{label}.meta.json"));
            let out = grm_bin()
                .env("RAYON_NUM_THREADS", threads)
                .args([
                    "kcount",
                    "count",
                    "--input",
                    fq_path.to_str().unwrap(),
                    "--k",
                    "31",
                    "--max-memory-mb",
                    max_mem,
                    "--out",
                    ktab.to_str().unwrap(),
                    "--gr-kset-out",
                    grk.to_str().unwrap(),
                    "--profile-out",
                    prof.to_str().unwrap(),
                    "--hist-out",
                    hist.to_str().unwrap(),
                    "--meta-out",
                    meta.to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "threads={threads} {label} failed: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            hashes.push((
                sha256_file(&ktab),
                sha256_file(&grk),
                sha256_file(&prof),
                sha256_file(&hist),
                sha256_file(&meta),
            ));
        }
        assert_eq!(
            hashes[0], hashes[1],
            "1-thread vs 8-thread differed ({label})"
        );
    }
}

// ---------------------------------------------------------------------------
// 6. .kset v1 parity against grm count at k = 5, 21, 31, 32
// ---------------------------------------------------------------------------

#[test]
fn kset_v1_parity_against_grm_count_at_k_5_21_31_32() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(5213132);

    let fa_text = format!(
        ">ctg1\n{}NNN{}rys{}\n>ctg2\n{}\n>short\nACGT\n",
        random_dna(&mut rng, 15_000),
        random_dna(&mut rng, 5_000).to_ascii_lowercase(),
        random_dna(&mut rng, 10_000),
        random_dna(&mut rng, 12_000),
    );
    let fa_path = dir.path().join("asm.fna");
    fs::write(&fa_path, &fa_text).unwrap();

    for &k in &[5usize, 21, 31, 32] {
        let space = KmerSpace::new(k);
        let (v1_keys, _) = kset::count_file(&fa_path, &space, 1).unwrap();
        let v1_path = dir.path().join(format!("ref_k{k}.kset"));
        kset::write(&v1_path, "sample", &space, &v1_keys).unwrap();
        let v1_reader = KsetReader::open(&v1_path).unwrap();

        let ktab_path = dir.path().join(format!("kc_k{k}.ktab"));
        let grk_path = dir.path().join(format!("kc_k{k}.grk"));
        let sum = count_inputs(
            std::slice::from_ref(&fa_path),
            &CountConfig {
                k,
                sample_name: "sample".to_string(),
                out_path: ktab_path.clone(),
                gr_kset_out: Some(grk_path.clone()),
                ..Default::default()
            },
        )
        .unwrap();

        assert_eq!(sum.distinct_retained, v1_reader.n_kmers, "n_kmers k={k}");
        assert_eq!(sum.fnv64, kset::digest(&v1_keys), "fnv64 k={k}");

        let want_sketch: Vec<String> = v1_reader
            .sketch(1000)
            .unwrap()
            .into_iter()
            .map(|v| format!("{v:016x}"))
            .collect();
        assert_eq!(sum.sketch_hex, want_sketch, "sketch k={k}");

        let back_v1 = dir.path().join(format!("back_k{k}.kset"));
        convert_to_v1(&ktab_path, &back_v1, "sample").unwrap();
        assert_eq!(
            sha256_file(&v1_path),
            sha256_file(&back_v1),
            "convert-v1 bytes differed at k={k}"
        );
    }

    let root = dir.path().join("grm_root");
    fs::create_dir_all(root.join("fasta")).unwrap();
    fs::create_dir_all(root.join("species/syn")).unwrap();
    fs::write(root.join("fasta/g1.fna.gz"), gzip_bytes(fa_text.as_bytes())).unwrap();
    fs::write(root.join("species/syn/genomes.txt"), "g1\n").unwrap();

    let count_out = grm_bin()
        .args([
            "--data",
            root.to_str().unwrap(),
            "count",
            "--species",
            "syn",
            "--k",
            "31",
            "--allow-missing-catalog",
        ])
        .output()
        .unwrap();
    assert!(
        count_out.status.success(),
        "grm count failed: {}",
        String::from_utf8_lossy(&count_out.stderr)
    );
    let grm_kset = root.join("species/syn/ksets/g1.kset");
    assert!(grm_kset.exists(), "grm count did not create g1.kset");
    let kc_ktab = dir.path().join("cli_g1.ktab");
    let kc_out = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            root.join("fasta/g1.fna.gz").to_str().unwrap(),
            "--k",
            "31",
            "--name",
            "g1",
            "--out",
            kc_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(kc_out.status.success());

    let i1: serde_json::Value = serde_json::from_slice(
        &grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                grm_kset.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap();
    let i2: serde_json::Value = serde_json::from_slice(
        &grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                kc_ktab.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap();
    assert_eq!(i1["n_kmers"], i2["n_kmers"]);
    assert_eq!(i1["fnv64"], i2["fnv64"]);
    assert_eq!(i1["keys_sha256"], i2["keys_sha256"]);
    assert_eq!(i2["verified"], true);
}

// ---------------------------------------------------------------------------
// 7. .prof.bin per-position parity, anonymized IDs vs --keep-record-ids,
//    and inspect --verify
// ---------------------------------------------------------------------------

#[test]
fn profile_bin_matches_slow_reference_and_anonymizes_ids_by_default() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(777);

    let shared = random_dna(&mut rng, 80);
    // Include a > 300 bp homopolymer to exercise MAX_PROFILE_RUN (256) run splitting.
    let hom400 = "A".repeat(400);
    let records: Vec<(String, String, Option<String>)> = vec![
        (
            "SECRET_READ_ALPHA".into(),
            format!("{shared}NNNN{}", random_dna(&mut rng, 70)),
            Some("I".repeat(154)),
        ),
        (
            "SECRET_READ_BETA".into(),
            shared.clone(),
            Some("I".repeat(80)),
        ),
        (
            "SECRET_HOM400".into(),
            hom400.clone(),
            Some("I".repeat(hom400.len())),
        ),
        ("SECRET_SHORT".into(), "ACGT".into(), Some("IIII".into())),
        ("SECRET_EMPTY".into(), String::new(), Some(String::new())),
    ];
    let fq_path = dir.path().join("prof_in.fq");
    let mut fq_text = String::new();
    for (id, s, q) in &records {
        fq_text.push_str(&format!("@{id}\n{s}\n+\n{}\n", q.as_ref().unwrap()));
    }
    fs::write(&fq_path, fq_text).unwrap();

    // Test k = 5..=8 as well as 9, 21, 31, 45, 64 to cover the 10-bit vs 18-bit
    // sub-bucket threshold in CompactKmerIndex (kills M11).
    for &k in &[5usize, 6, 7, 8, 9, 21, 31, 45, 64] {
        let slow = slow_count_records(&records, k, 0, 2);
        let ktab = dir.path().join(format!("p_{k}.ktab"));
        let prof_anon = dir.path().join(format!("p_{k}_anon.prof.bin"));
        let prof_keep = dir.path().join(format!("p_{k}_keep.prof.bin"));

        count_inputs(
            std::slice::from_ref(&fq_path),
            &CountConfig {
                k,
                min_count: 2,
                keep_record_ids: false,
                out_path: ktab.clone(),
                profile_out: Some(prof_anon.clone()),
                ..Default::default()
            },
        )
        .unwrap();

        let (hdr, got_anon) = read_profiles_verified(&prof_anon).unwrap();
        assert_eq!(hdr.k, k);
        assert_eq!(hdr.modality, InputModality::Reads);
        assert_eq!(hdr.saturated_counts, 0);
        assert_eq!(got_anon.len(), records.len());
        for (i, (got, (_, want_len, want_counts))) in
            got_anon.iter().zip(&slow.per_seq_profiles).enumerate()
        {
            assert_eq!(got.name, format!("r{:06}", i + 1));
            assert_eq!(got.seq_len, *want_len);
            assert_eq!(got.counts, *want_counts, "k={k} record {i}");
        }
        let raw_anon = fs::read(&prof_anon).unwrap();
        assert!(!raw_anon.windows(11).any(|w| w == b"SECRET_READ"));

        count_inputs(
            std::slice::from_ref(&fq_path),
            &CountConfig {
                k,
                min_count: 2,
                keep_record_ids: true,
                out_path: ktab.clone(),
                profile_out: Some(prof_keep.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        let (_, got_keep) = read_profiles_verified(&prof_keep).unwrap();
        for (got, (want_name, want_len, want_counts)) in got_keep.iter().zip(&slow.per_seq_profiles)
        {
            assert_eq!(got.name, *want_name);
            assert_eq!(got.seq_len, *want_len);
            assert_eq!(got.counts, *want_counts);
        }

        let insp_out = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                prof_anon.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(insp_out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&insp_out.stdout).unwrap();
        assert_eq!(j["verified"], true);
        assert_eq!(j["k"], k);
        assert_eq!(j["modality"], "reads");
        assert_eq!(j["saturated_counts"], 0);
        assert_eq!(j["n_sequences"], records.len());
        assert_eq!(j["total_bases"], slow.total_bases);
    }

    let grk_only = dir.path().join("pres.grk");
    let grk_prof = dir.path().join("pres.prof.bin");
    count_inputs(
        &[fq_path],
        &CountConfig {
            k: 31,
            min_count: 2,
            presence_only_out: true,
            out_path: grk_only,
            profile_out: Some(grk_prof.clone()),
            ..Default::default()
        },
    )
    .unwrap();
    let (_, gp) = read_profiles_verified(&grk_prof).unwrap();
    assert!(gp[1].counts.iter().all(|&c| c == 1));
}

// ---------------------------------------------------------------------------
// 8. End-to-end CLI contracts (Findings 7, 9, 13, 24, 25)
// ---------------------------------------------------------------------------

#[test]
fn cli_count_contracts_no_filename_leak_modality_minimizer_and_extensions() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(8080);

    let secret_fq = dir.path().join("DO_NOT_LEAK_STEM_999.fq");
    let seq = random_dna(&mut rng, 200);
    fs::write(
        &secret_fq,
        format!("@SECRET_SEQ_HEADER\n{seq}\n+\n{}\n", "I".repeat(200)),
    )
    .unwrap();

    let secret_fa = dir.path().join("ANOTHER_PRIVATE_STEM.fna");
    fs::write(&secret_fa, format!(">CONTIG_PRIVATE\n{seq}\n")).unwrap();

    let ktab = dir.path().join("out.ktab");
    let grk = dir.path().join("out.grk");
    let hist = dir.path().join("out.hist.json");
    let meta = dir.path().join("out.meta.json");
    let prof = dir.path().join("out.prof.bin");

    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fq.to_str().unwrap(),
            "--k",
            "31",
            "--out",
            ktab.to_str().unwrap(),
            "--gr-kset-out",
            grk.to_str().unwrap(),
            "--hist-out",
            hist.to_str().unwrap(),
            "--meta-out",
            meta.to_str().unwrap(),
            "--profile-out",
            prof.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "cli count failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    let stdout_str = String::from_utf8(run.stdout).unwrap();
    let j: serde_json::Value = serde_json::from_str(&stdout_str).unwrap();
    assert_eq!(j["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(j["k"], 31);
    assert_eq!(j["modality"], "reads");
    assert_eq!(j["saturated_counts"], 0);
    assert_eq!(j["distinct_retained"], 170);
    assert!(!stdout_str.contains("DO_NOT_LEAK_STEM_999"));
    assert!(!stdout_str.contains("SECRET_SEQ_HEADER"));

    for p in [&ktab, &grk, &hist, &meta, &prof] {
        let raw = fs::read(p).unwrap();
        assert!(
            !raw.windows(16).any(|w| w == b"DO_NOT_LEAK_STEM"),
            "filename leaked into {}",
            p.display()
        );
        assert!(
            !raw.windows(17).any(|w| w == b"SECRET_SEQ_HEADER"),
            "record id leaked into {}",
            p.display()
        );
    }

    for p in [&ktab, &grk] {
        let insp = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                p.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(insp.status.success());
        let ij: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
        assert_eq!(ij["verified"], true);
        assert_eq!(ij["sample"], "sample");
        assert_eq!(ij["modality"], "reads");
    }

    let fa_ktab = dir.path().join("fa.ktab");
    let fa_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fa.to_str().unwrap(),
            "--k",
            "31",
            "--out",
            fa_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(fa_run.status.success());
    let fa_j: serde_json::Value = serde_json::from_slice(&fa_run.stdout).unwrap();
    assert_eq!(fa_j["modality"], "assembly");
    assert_eq!(
        KtabReader::open_verified(&fa_ktab).unwrap().modality,
        InputModality::Assembly
    );

    let bad_reads_on_fa = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fa.to_str().unwrap(),
            "--input-type",
            "reads",
            "--out",
            dir.path().join("bad1.ktab").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_reads_on_fa.status.success());
    assert!(
        String::from_utf8_lossy(&bad_reads_on_fa.stderr)
            .contains("conflicts with --input-type reads")
    );

    let bad_asm_on_fq = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fq.to_str().unwrap(),
            "--input-type",
            "assembly",
            "--out",
            dir.path().join("bad2.ktab").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_asm_on_fq.status.success());
    assert!(
        String::from_utf8_lossy(&bad_asm_on_fq.stderr)
            .contains("conflicts with --input-type assembly")
    );

    let help = grm_bin()
        .args(["kcount", "count", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    let help_str = String::from_utf8(help.stdout).unwrap();
    assert!(
        help_str.contains("min(k, 31)"),
        "help missing min(k, 31): {help_str}"
    );
    assert!(!help_str.to_ascii_lowercase().contains("uncapped"));
    for k_str in ["32", "33", "64"] {
        let bad_m = grm_bin()
            .args([
                "kcount",
                "count",
                "--input",
                secret_fa.to_str().unwrap(),
                "--k",
                k_str,
                "--minimizer-len",
                "32",
                "--out",
                dir.path().join("badm.ktab").to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(!bad_m.status.success());
        assert!(String::from_utf8_lossy(&bad_m.stderr).contains("min(k, 31)"));
    }

    let bad_ext = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fa.to_str().unwrap(),
            "--presence-only",
            "--out",
            dir.path().join("wrong.ktab").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_ext.status.success());
    assert!(String::from_utf8_lossy(&bad_ext.stderr).contains("expected .grk"));

    let ok_pres = dir.path().join("ok_pres.grk");
    let ok_pres_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            secret_fa.to_str().unwrap(),
            "--presence-only",
            "--out",
            ok_pres.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(ok_pres_run.status.success());
    assert_eq!(GrKsetReader::open_verified(&ok_pres).unwrap().n_kmers, 170);
}

// ---------------------------------------------------------------------------
// 9. Regression tests for mixed FASTA/FASTQ, --presence-only summary,
//    duplicate output paths, --max-memory-mb 0, --min-qual > 222, empty reads
// ---------------------------------------------------------------------------

#[test]
fn duplicate_output_check_keys_by_parent_folder_and_file_name() {
    use std::os::unix::fs::{MetadataExt, symlink};
    // Made-up input: one random record from a fixed seed.
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut rng = ChaCha8Rng::seed_from_u64(219);
    let input = d.join("in.fa");
    fs::write(&input, format!(">r1\n{}\n", random_dna(&mut rng, 3000))).unwrap();
    let run = |out: PathBuf, hist: Option<PathBuf>, meta: Option<PathBuf>| {
        count_inputs(
            std::slice::from_ref(&input),
            &CountConfig {
                k: 11,
                out_path: out,
                hist_out: hist,
                meta_out: meta,
                ..Default::default()
            },
        )
    };
    let refused = |out: PathBuf, hist: Option<PathBuf>, meta: Option<PathBuf>, want: &str| {
        let err = format!("{:#}", run(out, hist, meta).unwrap_err());
        assert!(err.contains(want), "{err}");
    };
    let dup = "duplicate output path";

    let real_sub = d.join("real").join("sub");
    fs::create_dir_all(&real_sub).unwrap();
    symlink(&real_sub, d.join("link")).unwrap();
    // A missing folder, `..`, then a linked folder: new/../link is real/sub.
    let via_new = d.join("new").join("..").join("link");
    refused(
        real_sub.join("a.ktab"),
        None,
        Some(via_new.join("a.ktab")),
        dup,
    );
    // The same, then `..` once more: new2/../link/.. is real.
    let via_new2 = d.join("new2").join("..").join("link").join("..");
    let real_b = d.join("real").join("b.json");
    refused(
        d.join("b.ktab"),
        Some(real_b),
        Some(via_new2.join("b.json")),
        dup,
    );
    // A linked folder in the middle, with no `..`.
    refused(
        real_sub.join("c.ktab"),
        None,
        Some(d.join("link").join("c.ktab")),
        dup,
    );
    // `.` and `..` in folders that do not exist yet.
    let m_y = d.join("m").join("y");
    let m_x_y = d.join("m").join("x").join("..").join(".").join("y");
    refused(m_y.join("e.ktab"), None, Some(m_x_y.join("e.ktab")), dup);
    // A dangling link whose target the earlier writer's folder makes.
    symlink(d.join("made"), d.join("dangling")).unwrap();
    let made = d.join("made").join("f.ktab");
    refused(made, None, Some(d.join("dangling").join("f.ktab")), dup);

    // A link as the last part, aimed at a finished table, is refused before
    // any output is written, so the table keeps its inode.
    let table = d.join("t.ktab");
    run(table.clone(), None, None).unwrap();
    let ino = fs::metadata(&table).unwrap().ino();
    symlink(&table, d.join("last")).unwrap();
    refused(table.clone(), None, Some(d.join("last")), "symlink");
    assert_eq!(fs::metadata(&table).unwrap().ino(), ino);

    // 2 names that differ only in case, and one name in 2 new folders, are 2 files.
    let (upper, lower) = (d.join("g").join("Same.json"), d.join("g").join("same.json"));
    run(d.join("g.ktab"), Some(upper.clone()), Some(lower.clone())).unwrap();
    assert!(upper.is_file() && lower.is_file());
    let (h1, h2) = (d.join("h1").join("s.json"), d.join("h2").join("s.json"));
    run(d.join("h.ktab"), Some(h1.clone()), Some(h2.clone())).unwrap();
    assert!(h1.is_file() && h2.is_file());

    // From the working folder: a relative path against an absolute one, and
    // `./x` against `x`.
    let cli = |out: &str, meta: &str| {
        grm_bin()
            .current_dir(d)
            .args(["kcount", "count", "--input", input.to_str().unwrap()])
            .args(["--k", "11", "--out", out, "--meta-out", meta])
            .output()
            .unwrap()
    };
    let abs = d.join("rel.ktab");
    for (out, meta) in [
        ("rel.ktab", abs.to_str().unwrap()),
        ("dot.ktab", "./dot.ktab"),
    ] {
        let res = cli(out, meta);
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(!res.status.success() && stderr.contains(dup), "{stderr}");
    }

    // A working folder deeper than the 4,096-byte path limit, where no full
    // path can be built: link/../r.ktab is still real/r.ktab.
    let script = format!(
        "set -e; cd \"$1\"; i=0; while [ $i -lt 45 ]; do mkdir {n}; cd -P {n}; i=$((i+1)); done; \
         mkdir -p real/sub; ln -s real/sub link; \
         exec \"$2\" kcount count --input \"$3\" --k 11 --out real/r.ktab --meta-out link/../r.ktab",
        n = "d".repeat(100)
    );
    let res = Command::new("sh")
        .args(["-c", &script, "sh"])
        .arg(d)
        .arg(env!("CARGO_BIN_EXE_grm"))
        .arg(&input)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(!res.status.success() && stderr.contains(dup), "{stderr}");
}

#[test]
fn output_check_second_pass_refuses_blocked_paths_before_any_output() {
    use std::os::unix::fs::symlink;
    // Made-up input: one random record from a fixed seed.
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut rng = ChaCha8Rng::seed_from_u64(2193);
    let input = d.join("in.fa");
    fs::write(&input, format!(">r1\n{}\n", random_dna(&mut rng, 3000))).unwrap();
    // Each case is refused with `want` in the message, every want names the
    // flag, and none of its outputs is written.
    let refused = |out: PathBuf, hist: Option<PathBuf>, meta: PathBuf, want: &str| {
        let res = count_inputs(
            std::slice::from_ref(&input),
            &CountConfig {
                k: 11,
                out_path: out.clone(),
                hist_out: hist.clone(),
                meta_out: Some(meta.clone()),
                ..Default::default()
            },
        );
        let err = format!("{:#}", res.unwrap_err());
        assert!(err.contains(want), "{err}");
        for p in [Some(out), hist, Some(meta)].into_iter().flatten() {
            assert!(
                !p.is_file(),
                "{} written before the refusal: {err}",
                p.display()
            );
        }
    };
    let out_part = "temporary .part path for --out";
    let hist_part = "temporary .part path for --hist-out";
    let hist_out = "output path for --hist-out";

    // A later output's directory at the table's `.part` name.
    let x = d.join("x");
    refused(
        x.join("r.ktab"),
        None,
        x.join("r.ktab.part").join("m.json"),
        out_part,
    );
    // The same between the histogram and the summary, by plain path and
    // through a link: the table is not written.
    let y = d.join("y");
    let hist = y.join("h.json");
    refused(
        d.join("b.ktab"),
        Some(hist),
        y.join("h.json.part").join("m.json"),
        hist_part,
    );
    fs::create_dir(d.join("y2")).unwrap();
    symlink(d.join("y2"), d.join("y2link")).unwrap();
    let hist = d.join("y2").join("h.json");
    let meta = d.join("y2link").join("h.json.part").join("m.json");
    refused(d.join("b2.ktab"), Some(hist), meta, hist_part);
    // A later output's directory at an earlier output's own name.
    let z = d.join("z");
    refused(
        d.join("c.ktab"),
        Some(z.join("h.json")),
        z.join("h.json").join("m.json"),
        hist_out,
    );
    // `sub/../sub` names the directory its own parent step makes.
    let sub_sub = d.join("sub").join("..").join("sub");
    refused(
        d.join("e.ktab"),
        None,
        sub_sub,
        "output path for --meta-out",
    );
    // A link to a file, a dangling link and a FIFO at the histogram's `.part`
    // name: the table is not written, and the linked file keeps its bytes.
    let w = d.join("w");
    fs::create_dir(&w).unwrap();
    fs::write(w.join("kept.txt"), b"made-up").unwrap();
    symlink(w.join("kept.txt"), w.join("h1.json.part")).unwrap();
    symlink(w.join("absent.txt"), w.join("h2.json.part")).unwrap();
    let fifo = Command::new("mkfifo")
        .arg(w.join("h3.json.part"))
        .status()
        .unwrap();
    assert!(fifo.success(), "mkfifo failed: {fifo}");
    for (i, name) in ["h1.json", "h2.json", "h3.json"].into_iter().enumerate() {
        let meta = w.join(format!("m{i}.json"));
        refused(
            w.join(format!("t{i}.ktab")),
            Some(w.join(name)),
            meta,
            hist_part,
        );
    }
    assert_eq!(fs::read(w.join("kept.txt")).unwrap(), b"made-up");
    assert!(!w.join("absent.txt").exists());
    // A path whose last part is `..` has no file name.
    refused(
        d.join("f.ktab"),
        None,
        d.join("q").join(".."),
        "output path for --meta-out has no file name",
    );
    // A parent the run cannot make: a regular file stands in its place.
    let plain = d.join("plain.txt");
    fs::write(&plain, b"made-up").unwrap();
    let want = format!("output path for --meta-out: create {}: ", plain.display());
    refused(d.join("g.ktab"), None, plain.join("m.json"), &want);
    // A path whose text ends in `/` or `/.`.
    for end in ["/", "/."] {
        let meta = PathBuf::from(format!("{}{end}", d.join("s.json").display()));
        let want = "output path for --meta-out ends in `/` or `/.`";
        refused(d.join("h.ktab"), None, meta, want);
    }

    // 2 tmpfs mounts whose root directories share an inode are 2 files, kept
    // apart by the device. Mounts need a user namespace; where one is barred,
    // the case prints a skip line and runs by hand.
    let script = "cd \"$1\" && mkdir m1 m2 || exit 3; \
        mount -t tmpfs none m1 && mount -t tmpfs none m2 || { echo skip-mount; exit 0; }; \
        [ \"$(stat -c %i m1)\" = \"$(stat -c %i m2)\" ] || { echo skip-inode; exit 0; }; \
        \"$2\" kcount count --input \"$3\" --k 11 --out m1/r.ktab --meta-out m2/r.ktab \
        >/dev/null || exit 4; { test -f m1/r.ktab && test -f m2/r.ktab && echo two-files; } || exit 5";
    if let Some((passed, text)) = in_mount_namespace(d, &input, script) {
        assert!(passed && text.contains("two-files"), "{text}");
    }
}

/// Runs `script` with `sh -c` in a new user and mount namespace, with `$1` the
/// test's directory, `$2` the `grm` binary and `$3` the input. Where unshare is
/// missing, a user namespace is barred, or the script prints a `skip-` line,
/// it prints a skip line, the case runs by hand, and it returns
/// `None`. Otherwise it returns whether the script passed, and its output.
fn in_mount_namespace(d: &Path, input: &Path, script: &str) -> Option<(bool, String)> {
    let res = Command::new("unshare")
        .args(["-rm", "sh", "-c", script, "sh"])
        .arg(d)
        .arg(env!("CARGO_BIN_EXE_grm"))
        .arg(input)
        .output();
    let res = match res {
        Ok(r) => r,
        Err(_) => {
            eprintln!("skip: unshare is missing, so the 2-mount case runs by hand");
            return None;
        }
    };
    let stdout = String::from_utf8_lossy(&res.stdout);
    let stderr = String::from_utf8_lossy(&res.stderr);
    // Exit 3 to 5 come from the script itself; any other failure is unshare's.
    if !matches!(res.status.code(), Some(0 | 3 | 4 | 5)) {
        eprintln!(
            "skip: no user namespace here ({}), so the 2-mount case runs by hand",
            stderr.trim()
        );
        return None;
    }
    if stdout.contains("skip-") {
        eprintln!("skip: {}", stdout.trim());
        return None;
    }
    Some((res.status.success(), format!("{stdout}{stderr}")))
}

#[test]
fn output_check_refuses_an_output_or_part_path_that_is_an_input() {
    use std::os::unix::fs::symlink;
    // Made-up input: one random record from a fixed seed.
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut rng = ChaCha8Rng::seed_from_u64(2194);
    let fasta = format!(">r1\n{}\n", random_dna(&mut rng, 3000));
    let input = d.join("in.fa");
    fs::write(&input, &fasta).unwrap();
    // Each case is refused with `want` in the message, every input keeps its
    // bytes, and the table keeps what it held before: nothing, or an old table.
    let refused_all = |given: &[PathBuf],
                       out: PathBuf,
                       hist: Option<PathBuf>,
                       meta: Option<PathBuf>,
                       want: &str| {
        let out_before = fs::read(&out).ok();
        let res = count_inputs(
            given,
            &CountConfig {
                k: 11,
                out_path: out.clone(),
                hist_out: hist,
                meta_out: meta,
                ..Default::default()
            },
        );
        let err = format!("{:#}", res.unwrap_err());
        assert!(err.contains(want), "{err}");
        for p in given {
            assert_eq!(fs::read(p).unwrap(), fasta.as_bytes(), "{err}");
        }
        assert_eq!(
            fs::read(&out).ok(),
            out_before,
            "{} written before the refusal: {err}",
            out.display()
        );
    };
    let refused =
        |given: &Path, out: PathBuf, hist: Option<PathBuf>, meta: Option<PathBuf>, want: &str| {
            refused_all(&[given.to_path_buf()], out, hist, meta, want)
        };
    // Each want names the flag and the input as given.
    let same =
        |what: &str, given: &Path| format!("{what} is the same file as input {}", given.display());
    let meta_in = "output path for --meta-out";

    // The summary named as the input, by its own path and through `..`.
    let want = same(meta_in, &input);
    refused(&input, d.join("a.ktab"), None, Some(input.clone()), &want);
    let back = d.join("sub").join("..").join("in.fa");
    refused(&input, d.join("b.ktab"), None, Some(back), &want);
    // A hard link to the input is the same file.
    fs::hard_link(&input, d.join("hl.json")).unwrap();
    refused(
        &input,
        d.join("c.ktab"),
        None,
        Some(d.join("hl.json")),
        &want,
    );
    // The input given through a link, and the histogram at the file it names.
    symlink(&input, d.join("lk.fa")).unwrap();
    let want = same("output path for --hist-out", &d.join("lk.fa"));
    refused(
        &d.join("lk.fa"),
        d.join("e.ktab"),
        Some(input.clone()),
        None,
        &want,
    );
    // An input at the table's `.part` name would be removed as a stale `.part`.
    let part_in = d.join("t.ktab.part");
    fs::write(&part_in, &fasta).unwrap();
    let want = same("temporary .part path for --out", &part_in);
    refused(&part_in, d.join("t.ktab"), None, None, &want);
    // 3 inputs with the summary at the middle one: the check reads every
    // input, not the first or the last alone.
    let (first, last) = (d.join("first.fa"), d.join("last.fa"));
    fs::write(&first, &fasta).unwrap();
    fs::write(&last, &fasta).unwrap();
    let want = same(meta_in, &input);
    let three = [first, input.clone(), last];
    refused_all(&three, d.join("m3.ktab"), None, Some(input.clone()), &want);
    // An old table at `--out` and the summary named as the input: the check
    // goes on past an output that is no input, and the old table stays.
    fs::write(d.join("old.ktab"), b"made-up old table").unwrap();
    refused(&input, d.join("old.ktab"), None, Some(input.clone()), &want);
    // The input and the summary both named through `made/..`, with `made`
    // absent: the check reads the inputs after it makes the parents.
    let through = d.join("made").join("..").join("in.fa");
    assert!(!d.join("made").exists());
    let want = same(meta_in, &through);
    refused(
        &through,
        d.join("m4.ktab"),
        None,
        Some(through.clone()),
        &want,
    );
    // A link to the input at the table's `.part` name is refused as a link.
    symlink(&input, d.join("l.ktab.part")).unwrap();
    let want = "temporary .part path for --out: refusing to write through symlink";
    refused(&input, d.join("l.ktab"), None, None, want);
    // An old table at `--out` and the input at its `.part` name: the check
    // reads the `.part` path past an old output, and both keep their bytes.
    fs::write(d.join("p.ktab"), b"made-up old table").unwrap();
    let part_old = d.join("p.ktab.part");
    fs::write(&part_old, &fasta).unwrap();
    let want = same("temporary .part path for --out", &part_old);
    refused(&part_old, d.join("p.ktab"), None, None, &want);
    // The histogram and the summary at 2 inputs: the check refuses the
    // first flag in output order.
    let (ha, mb) = (d.join("ha.fa"), d.join("mb.fa"));
    fs::write(&ha, &fasta).unwrap();
    fs::write(&mb, &fasta).unwrap();
    let want = same("output path for --hist-out", &ha);
    let two = [ha.clone(), mb.clone()];
    refused_all(&two, d.join("two.ktab"), Some(ha), Some(mb), &want);
    // An input that does not exist passes the check and stops where it is
    // opened, with no output written.
    let none = d.join("none.fa");
    let res = count_inputs(
        std::slice::from_ref(&none),
        &CountConfig {
            k: 11,
            out_path: d.join("n.ktab"),
            meta_out: Some(d.join("n.json")),
            ..Default::default()
        },
    );
    let err = format!("{:#}", res.unwrap_err());
    assert!(err.contains(&format!("open {}", none.display())), "{err}");
    assert!(!d.join("n.ktab").exists() && !d.join("n.json").exists());

    // The same input with outputs beside it is counted.
    let res = count_inputs(
        std::slice::from_ref(&input),
        &CountConfig {
            k: 11,
            out_path: d.join("ok.ktab"),
            meta_out: Some(d.join("ok.json")),
            ..Default::default()
        },
    );
    res.unwrap();
    assert!(d.join("ok.ktab").is_file() && d.join("ok.json").is_file());
    assert_eq!(fs::read(&input).unwrap(), fasta.as_bytes());

    // The input and an old summary as 2 files with the same inode number on 2
    // tmpfs mounts: the device keeps them apart, so the run passes, the input
    // keeps its bytes and the summary replaces the old file with JSON.
    let script = "cd \"$1\" && mkdir m1 m2 || exit 3; \
        mount -t tmpfs none m1 && mount -t tmpfs none m2 || { echo skip-mount; exit 0; }; \
        cp \"$3\" m1/in.fa && printf made-up > m2/old.json || exit 3; \
        [ \"$(stat -c %i m1/in.fa)\" = \"$(stat -c %i m2/old.json)\" ] || { echo skip-inode; exit 0; }; \
        \"$2\" kcount count --input m1/in.fa --k 11 --out m1/r.ktab --meta-out m2/old.json \
        >/dev/null || exit 4; cmp -s \"$3\" m1/in.fa && test -f m1/r.ktab \
        && [ \"$(head -c 1 m2/old.json)\" = \"{\" ] && echo kept-input || exit 5";
    if let Some((passed, text)) = in_mount_namespace(d, &input, script) {
        assert!(passed && text.contains("kept-input"), "{text}");
    }
}

#[test]
fn review_regressions_mixed_inputs_presence_only_duplicates_min_qual_and_empty_qc() {
    let dir = tempfile::tempdir().unwrap();

    // MF-1: Mixed FASTA-then-FASTQ (non-empty and empty FASTA) and FASTQ-then-FASTA must error.
    let mixed_fa_fq = dir.path().join("mixed_fa_fq.fa");
    fs::write(
        &mixed_fa_fq,
        ">c1\nACGTACGTACGT\n@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n",
    )
    .unwrap();
    let mixed_empty_fa_fq = dir.path().join("mixed_empty_fa_fq.fa");
    fs::write(
        &mixed_empty_fa_fq,
        ">c1\n@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n",
    )
    .unwrap();
    let mixed_fq_fa = dir.path().join("mixed_fq_fa.fq");
    fs::write(
        &mixed_fq_fa,
        "@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n>c1\nACGTACGTACGT\n",
    )
    .unwrap();
    for (idx, p) in [&mixed_fa_fq, &mixed_empty_fa_fq, &mixed_fq_fa]
        .iter()
        .enumerate()
    {
        let err = count_inputs(
            std::slice::from_ref(*p),
            &CountConfig {
                k: 7,
                out_path: dir.path().join(format!("mixed_{idx}.ktab")),
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(
            format!("{err:#}").contains("mixed FASTA and FASTQ"),
            "case {idx}: unexpected error {err:#}"
        );
    }

    // MF-2: --presence-only must report presence_only == true in stdout JSON and --meta-out
    // even when underlying k-mer counts are > 1, matching `grm kcount inspect`.
    let rep_fa = dir.path().join("rep.fa");
    let mut rep_text = String::new();
    let rep_seq = "ACGT".repeat(8);
    for i in 0..5 {
        rep_text.push_str(&format!(">c{i}\n{rep_seq}\n"));
    }
    fs::write(&rep_fa, rep_text).unwrap();
    let pres_grk = dir.path().join("pres.grk");
    let pres_meta = dir.path().join("pres.meta.json");
    let pres_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            rep_fa.to_str().unwrap(),
            "--k",
            "11",
            "--presence-only",
            "--out",
            pres_grk.to_str().unwrap(),
            "--meta-out",
            pres_meta.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        pres_run.status.success(),
        "{}",
        String::from_utf8_lossy(&pres_run.stderr)
    );
    let pres_stdout: serde_json::Value = serde_json::from_slice(&pres_run.stdout).unwrap();
    let pres_meta_j: serde_json::Value =
        serde_json::from_slice(&fs::read(&pres_meta).unwrap()).unwrap();
    let pres_insp: serde_json::Value = serde_json::from_slice(
        &grm_bin()
            .args(["kcount", "inspect", "--input", pres_grk.to_str().unwrap()])
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap();
    assert_eq!(pres_stdout["presence_only"], true);
    assert_eq!(pres_meta_j["presence_only"], true);
    assert_eq!(pres_insp["presence_only"], true);

    // MF-6: Reject --max-memory-mb 0 and duplicate / colliding output paths upfront.
    let zero_mem = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            rep_fa.to_str().unwrap(),
            "--k",
            "11",
            "--max-memory-mb",
            "0",
            "--out",
            dir.path().join("zmem.ktab").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!zero_mem.status.success());
    assert!(
        String::from_utf8_lossy(&zero_mem.stderr).contains("max_memory_mb must be >= 1"),
        "{}",
        String::from_utf8_lossy(&zero_mem.stderr)
    );

    let dup_grk = dir.path().join("dup.grk");
    let dup_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            rep_fa.to_str().unwrap(),
            "--k",
            "11",
            "--presence-only",
            "--out",
            dup_grk.to_str().unwrap(),
            "--gr-kset-out",
            dup_grk.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!dup_run.status.success());
    assert!(
        String::from_utf8_lossy(&dup_run.stderr).contains("duplicate output path"),
        "{}",
        String::from_utf8_lossy(&dup_run.stderr)
    );

    let dup_rel_err = count_inputs(
        std::slice::from_ref(&rep_fa),
        &CountConfig {
            k: 11,
            out_path: dir.path().join("same.ktab"),
            meta_out: Some(dir.path().join(".").join("same.ktab")),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{dup_rel_err:#}").contains("duplicate output path"));

    // A symlinked directory followed by `..`: the kernel resolves the link
    // first, so link/../x names real/x, which a lexical collapse would miss.
    let real_sub = dir.path().join("real").join("sub");
    fs::create_dir_all(&real_sub).unwrap();
    std::os::unix::fs::symlink(&real_sub, dir.path().join("link")).unwrap();
    let dup_link_err = count_inputs(
        std::slice::from_ref(&rep_fa),
        &CountConfig {
            k: 11,
            out_path: dir.path().join("real").join("linked.ktab"),
            meta_out: Some(dir.path().join("link").join("..").join("linked.ktab")),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        format!("{dup_link_err:#}").contains("duplicate output path"),
        "{dup_link_err:#}"
    );
    count_inputs(
        std::slice::from_ref(&rep_fa),
        &CountConfig {
            k: 11,
            out_path: dir.path().join("real").join("linked.ktab"),
            meta_out: Some(dir.path().join("link").join("..").join("linked.json")),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(dir.path().join("real").join("linked.json").is_file());
    assert!(KtabReader::open_verified(&dir.path().join("real").join("linked.ktab")).is_ok());

    let part_collision_err = count_inputs(
        std::slice::from_ref(&rep_fa),
        &CountConfig {
            k: 11,
            out_path: dir.path().join("collide.ktab"),
            meta_out: Some(dir.path().join("collide.ktab.part")),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(format!("{part_collision_err:#}").contains(".part"));

    // FU-4: --min-qual > 222 (e.g. 223) must mask byte 0xFF (Phred 222),
    // while --min-qual 222 keeps byte 0xFF.
    let hi_q_fq = dir.path().join("hi_q.fq");
    let mut raw_fq = Vec::new();
    raw_fq.extend_from_slice(b"@r1\nACGTACGTACGT\n+\n");
    raw_fq.extend_from_slice(&[0xffu8; 12]);
    raw_fq.push(b'\n');
    fs::write(&hi_q_fq, &raw_fq).unwrap();

    let prof_223 = dir.path().join("q223.prof.bin");
    let sum_223 = count_inputs(
        std::slice::from_ref(&hi_q_fq),
        &CountConfig {
            k: 7,
            min_qual: 223,
            out_path: dir.path().join("q223.ktab"),
            profile_out: Some(prof_223.clone()),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(sum_223.qc.valid_bases, 0);
    assert_eq!(sum_223.qc.masked_bases, 12);
    assert_eq!(sum_223.distinct_retained, 0);
    let (_, p223) = read_profiles_verified(&prof_223).unwrap();
    assert_eq!(p223[0].counts, vec![0u32; 6]);

    let sum_222 = count_inputs(
        std::slice::from_ref(&hi_q_fq),
        &CountConfig {
            k: 7,
            min_qual: 222,
            out_path: dir.path().join("q222.ktab"),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(sum_222.qc.valid_bases, 12);
    assert_eq!(sum_222.qc.masked_bases, 0);
    assert!(sum_222.distinct_retained > 0);

    // FU-5: Empty input with --input-type reads keeps qc.is_fastq == false.
    let empty_fq = dir.path().join("empty_reads.fq");
    fs::write(&empty_fq, b"").unwrap();
    let empty_sum = count_inputs(
        &[empty_fq],
        &CountConfig {
            k: 11,
            input_type: InputTypeChoice::Reads,
            out_path: dir.path().join("empty_reads.ktab"),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(empty_sum.modality, InputModality::Reads);
    assert!(!empty_sum.qc.is_fastq);
}

// ---------------------------------------------------------------------------
// 10. Stale dead-PID spill cleanup & anonymous unlinked spills under signals
// ---------------------------------------------------------------------------

#[cfg(target_os = "linux")]
#[test]
fn stale_dead_pid_spill_cleaned_and_signals_leave_zero_spill_files() {
    use std::os::unix::process::ExitStatusExt;

    let dir = tempfile::tempdir().unwrap();
    let spill_root = dir.path().join("spills");
    fs::create_dir_all(&spill_root).unwrap();

    let mut short = Command::new("true").spawn().unwrap();
    let dead_pid = short.id();
    let _ = short.wait().unwrap();

    let dead_dir = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
    fs::create_dir_all(&dead_dir).unwrap();
    fs::write(dead_dir.join("stage1.tmp"), b"").unwrap();

    let live_pid = std::process::id();
    let live_dir = spill_root.join(format!("grm-kcount-{live_pid}-999999"));
    fs::create_dir_all(&live_dir).unwrap();
    fs::write(live_dir.join("keep.tmp"), b"live").unwrap();

    let tiny_fa = dir.path().join("tiny.fa");
    let tiny_seq = "ACGT".repeat(9);
    fs::write(&tiny_fa, format!(">c1\n{tiny_seq}\n")).unwrap();
    let tiny_out = dir.path().join("tiny.ktab");

    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            tiny_fa.to_str().unwrap(),
            "--k",
            "21",
            "--tmp-dir",
            spill_root.to_str().unwrap(),
            "--out",
            tiny_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(run.status.success());
    assert!(
        !dead_dir.exists(),
        "dead-PID spill directory should have been removed"
    );
    assert!(
        live_dir.exists(),
        "live-PID spill directory must NOT be removed"
    );
    let _ = fs::remove_dir_all(&live_dir);

    let mut rng = ChaCha8Rng::seed_from_u64(1212);
    let big_fq = dir.path().join("sig_input.fq");
    {
        let mut f = File::create(&big_fq).unwrap();
        let qual = "I".repeat(150);
        let pool: Vec<String> = (0..64).map(|_| random_dna(&mut rng, 150)).collect();
        for i in 0..200_000 {
            let s = &pool[i & 63];
            writeln!(f, "@r{i}\n{s}\n+\n{qual}").unwrap();
        }
    }

    for (sig_name, sig_num) in [
        ("SIGTERM", libc::SIGTERM),
        ("SIGINT", libc::SIGINT),
        ("SIGKILL", libc::SIGKILL),
    ] {
        let sig_spills = dir.path().join(format!("sig_spills_{sig_name}"));
        fs::create_dir_all(&sig_spills).unwrap();
        let sig_spills_canon = fs::canonicalize(&sig_spills).unwrap();
        let sig_out = dir.path().join(format!("sig_{sig_name}.ktab"));

        let mut child = grm_bin()
            .args([
                "kcount",
                "count",
                "--input",
                big_fq.to_str().unwrap(),
                "--k",
                "31",
                "--max-memory-mb",
                "1",
                "--tmp-dir",
                sig_spills.to_str().unwrap(),
                "--out",
                sig_out.to_str().unwrap(),
            ])
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let cpid = child.id();
        let proc_fd = PathBuf::from(format!("/proc/{cpid}/fd"));
        let needle = format!("{}/grm-kcount-{cpid}-", sig_spills_canon.display());

        let deadline = Instant::now() + Duration::from_secs(15);
        let mut saw_anon_spill_fd = false;
        while Instant::now() < deadline {
            if let Ok(entries) = fs::read_dir(&proc_fd) {
                for entry in entries.flatten() {
                    if let Ok(target) = fs::read_link(entry.path()) {
                        let s = target.to_string_lossy();
                        if s.starts_with(&needle) && s.contains("(deleted)") {
                            saw_anon_spill_fd = true;
                            break;
                        }
                    }
                }
            }
            if saw_anon_spill_fd {
                // Even while actively spilling, zero spill files or dirs appear on disk.
                assert_eq!(
                    fs::read_dir(&sig_spills).unwrap().count(),
                    0,
                    "{sig_name}: visible spill entry on disk while spilling"
                );
                // SAFETY: Deliver test termination signal to our spawned child process.
                unsafe {
                    libc::kill(cpid as libc::pid_t, sig_num);
                }
                break;
            }
            if child.try_wait().unwrap().is_some() {
                break;
            }
            std::thread::sleep(Duration::from_millis(2));
        }

        let output = child.wait_with_output().unwrap();
        assert!(
            saw_anon_spill_fd,
            "{sig_name}: anonymous unlinked spill FD never appeared before child exited"
        );
        assert_eq!(
            output.status.signal(),
            Some(sig_num),
            "{sig_name}: expected native OS signal termination {sig_num}, got {:?}",
            output.status
        );
        let leftovers: Vec<PathBuf> = fs::read_dir(&sig_spills)
            .unwrap()
            .flatten()
            .map(|e| e.path())
            .collect();
        assert!(
            leftovers.is_empty(),
            "{sig_name}: spill directory leaked after signal: {leftovers:?}"
        );
        assert!(
            !sig_out.exists(),
            "{sig_name}: partial output table left behind"
        );
        assert!(
            !PathBuf::from(format!("{}.part", sig_out.display())).exists(),
            "{sig_name}: .part file left behind"
        );
    }
}

// ---------------------------------------------------------------------------
// 11. Ruling 124 boundary, spill/sub-run/shard, FASTQ, and CLI fault tests
// ---------------------------------------------------------------------------

#[test]
fn n50_exact_half_boundary_contigs_yield_8000() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_010);
    let fa_path = dir.path().join("n50_half.fa");
    let text = format!(
        ">c1\n{}\n>c2\n{}\n>c3\n{}\n",
        random_dna(&mut rng, 8_000),
        random_dna(&mut rng, 5_000),
        random_dna(&mut rng, 3_000),
    );
    fs::write(&fa_path, text).unwrap();

    let out_ktab = dir.path().join("n50_half.ktab");
    let sum = count_inputs(
        &[fa_path],
        &CountConfig {
            k: 21,
            out_path: out_ktab,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(sum.qc.total_reads, 3);
    assert_eq!(sum.qc.total_bases, 16_000);
    assert_eq!(sum.qc.n50, 8_000);
}

#[test]
fn max_count_boundary_retains_exact_limit_and_drops_above() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_020);
    let k = 11usize;

    let seq_c2 = random_dna(&mut rng, 40);
    let seq_c3 = random_dna(&mut rng, 40);
    let seq_c4 = random_dna(&mut rng, 40);

    let mut records: Vec<(String, String, Option<String>)> = Vec::new();
    let mut fa_text = String::new();
    for i in 0..2 {
        fa_text.push_str(&format!(">a{i}\n{seq_c2}\n"));
        records.push((format!("a{i}"), seq_c2.clone(), None));
    }
    for i in 0..3 {
        fa_text.push_str(&format!(">b{i}\n{seq_c3}\n"));
        records.push((format!("b{i}"), seq_c3.clone(), None));
    }
    for i in 0..4 {
        fa_text.push_str(&format!(">c{i}\n{seq_c4}\n"));
        records.push((format!("c{i}"), seq_c4.clone(), None));
    }
    let fa_path = dir.path().join("max_count.fa");
    fs::write(&fa_path, fa_text).unwrap();

    let slow = slow_count_records(&records, k, 0, 1);
    let expected_kept: BTreeMap<String, u32> =
        slow.counts.into_iter().filter(|&(_, c)| c <= 3).collect();
    assert!(
        expected_kept.values().any(|&c| c == 3),
        "test fixture must contain k-mers with exact count 3"
    );
    assert!(
        expected_kept.values().any(|&c| c == 2),
        "test fixture must contain k-mers with count 2"
    );

    let out_ktab = dir.path().join("max_count.ktab");
    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "11",
            "--max-count",
            "3",
            "--out",
            out_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "cli --max-count 3 failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    let summary: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    assert_eq!(summary["max_count"], 3);
    assert_eq!(summary["max_count_retained"], 3);
    assert_eq!(summary["distinct_retained"], expected_kept.len() as u64);

    let got = decode_ktab_to_map(&out_ktab, k);
    assert_eq!(got, expected_kept);
}

#[test]
fn stage2_u128_subrun_spill_and_kway_merge_matches_in_memory() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_023);
    let k = 35usize;

    // Two 60,000-bp random contigs repeated across 14 records (839,524 total
    // 35-mer occurrences). With m = 1, virtually every 35-mer shares the same
    // canonical 1-mer minimizer and routes into a single partition, forcing
    // Stage 2 at --max-memory-mb 1 to split into multiple 262,144-key chunks,
    // spill > 1 MiB u128 sub-runs to disk (24-byte entries crossing 32 KiB
    // sub-run read buffers), and k-way merge repeated within-run counts.
    let seq_a = random_dna(&mut rng, 60_000);
    let seq_b = random_dna(&mut rng, 60_000);
    let fa_path = dir.path().join("skew_u128.fa");
    {
        let mut f = File::create(&fa_path).unwrap();
        for i in 0..5 {
            writeln!(f, ">a1_{i}\n{seq_a}").unwrap();
        }
        for i in 0..5 {
            writeln!(f, ">b1_{i}\n{seq_b}").unwrap();
        }
        for i in 0..2 {
            writeln!(f, ">a2_{i}\n{seq_a}").unwrap();
        }
        for i in 0..2 {
            writeln!(f, ">b2_{i}\n{seq_b}").unwrap();
        }
    }

    let ktab_mem = dir.path().join("skew_mem.ktab");
    let s_mem = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k,
            partitions: 16,
            minimizer_len: Some(1),
            max_memory_mb: 512,
            out_path: ktab_mem.clone(),
            ..Default::default()
        },
    )
    .unwrap();

    let ktab_spill = dir.path().join("skew_spill.ktab");
    let s_spill = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k,
            partitions: 16,
            minimizer_len: Some(1),
            max_memory_mb: 1,
            out_path: ktab_spill.clone(),
            ..Default::default()
        },
    )
    .unwrap();

    let expected_occ = 14u64 * (60_000 - k as u64 + 1);
    assert!(!s_mem.spilled_to_disk);
    assert!(s_spill.spilled_to_disk);
    assert_eq!(s_spill.histogram.total_occurrences, expected_occ);
    assert_eq!(s_spill.histogram.max_count, 7);
    assert_eq!(s_spill.max_count_retained, 7);
    assert_eq!(s_spill.distinct_retained, s_mem.distinct_retained);
    assert_eq!(s_spill.histogram, s_mem.histogram);
    assert_eq!(s_spill.counts_sha256, s_mem.counts_sha256);
    assert_eq!(sha256_file(&ktab_spill), sha256_file(&ktab_mem));
}

#[test]
fn stage2_spills_at_half_memory_budget_without_stage1_spill() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_025);

    // 100,000 random bases pack to ~35 KiB in Stage 1 (far below the 349 KiB
    // Stage 1 ingest spill budget at 1 MiB, so Stage 1 stays in memory), while
    // Stage 2's estimated in-memory footprint (~2.0 MiB) sits strictly between
    // 0.5x (0.5 MiB) and 16x (16 MiB) of --max-memory-mb 1.
    let fa_path = dir.path().join("half_budget.fa");
    fs::write(
        &fa_path,
        format!(">c1\n{}\n", random_dna(&mut rng, 100_000)),
    )
    .unwrap();

    let ktab_spill = dir.path().join("half_spill.ktab");
    let s_spill = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k: 31,
            max_memory_mb: 1,
            out_path: ktab_spill.clone(),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        s_spill.spilled_to_disk,
        "expected Stage 2 to spill when estimated footprint exceeds 0.5x budget"
    );

    let ktab_mem = dir.path().join("half_mem.ktab");
    let s_mem = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k: 31,
            max_memory_mb: 8,
            out_path: ktab_mem.clone(),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        !s_mem.spilled_to_disk,
        "expected in-memory path when estimated footprint is below 0.5x budget"
    );

    assert_eq!(s_spill.counts_sha256, s_mem.counts_sha256);
    assert_eq!(sha256_file(&ktab_spill), sha256_file(&ktab_mem));
}

#[test]
fn stage3_shard_read_handles_entries_split_across_64kib_buffer() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_026);
    let k = 35usize;

    // 1.5 Mbp at k = 35 (20-byte u128 shard entries, 36-byte Stage 2 footprint
    // estimate -> ~54 MB > 48 MiB at max_memory_mb = 96) flushes ~19.2 MiB
    // across 256 super-buckets (~78.6 KiB per super-bucket chunk > 64 KiB read
    // buffer, splitting 20-byte entries across 64 KiB refills).
    let fa_path = dir.path().join("shard_64k.fa");
    fs::write(
        &fa_path,
        format!(">c1\n{}\n", random_dna(&mut rng, 1_500_000)),
    )
    .unwrap();

    let ktab_spill = dir.path().join("shard_spill.ktab");
    let s_spill = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k,
            max_memory_mb: 96,
            out_path: ktab_spill.clone(),
            ..Default::default()
        },
    )
    .unwrap();

    let ktab_mem = dir.path().join("shard_mem.ktab");
    let s_mem = count_inputs(
        std::slice::from_ref(&fa_path),
        &CountConfig {
            k,
            max_memory_mb: 512,
            out_path: ktab_mem.clone(),
            ..Default::default()
        },
    )
    .unwrap();

    assert!(s_spill.spilled_to_disk);
    assert!(!s_mem.spilled_to_disk);
    assert_eq!(s_spill.distinct_retained, s_mem.distinct_retained);
    assert_eq!(s_spill.counts_sha256, s_mem.counts_sha256);
    assert_eq!(sha256_file(&ktab_spill), sha256_file(&ktab_mem));
}

#[test]
fn cli_rejects_fastq_longer_quality_line_and_bad_separator() {
    let dir = tempfile::tempdir().unwrap();
    let seq = "ACGT".repeat(3);

    // S36: quality line longer than sequence line must exit non-zero.
    let long_qual_fq = dir.path().join("long_qual.fq");
    fs::write(
        &long_qual_fq,
        format!("@r1\n{seq}\n+\n{}\n", "I".repeat(seq.len() + 1)),
    )
    .unwrap();
    let run_long = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            long_qual_fq.to_str().unwrap(),
            "--k",
            "7",
            "--out",
            dir.path().join("long_qual.ktab").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !run_long.status.success(),
        "longer FASTQ quality line must fail"
    );
    assert!(
        String::from_utf8_lossy(&run_long.stderr).contains("differs from sequence length"),
        "unexpected stderr: {}",
        String::from_utf8_lossy(&run_long.stderr)
    );

    // S37: 3rd separator line not starting with '+' must exit non-zero.
    for (idx, sep) in ["-", "x"].iter().enumerate() {
        let bad_sep_fq = dir.path().join(format!("bad_sep_{idx}.fq"));
        fs::write(
            &bad_sep_fq,
            format!("@r1\n{seq}\n{sep}\n{}\n", "I".repeat(seq.len())),
        )
        .unwrap();
        let run_sep = grm_bin()
            .args([
                "kcount",
                "count",
                "--input",
                bad_sep_fq.to_str().unwrap(),
                "--k",
                "7",
                "--out",
                dir.path()
                    .join(format!("bad_sep_{idx}.ktab"))
                    .to_str()
                    .unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !run_sep.status.success(),
            "FASTQ separator '{sep}' must fail"
        );
        assert!(
            String::from_utf8_lossy(&run_sep.stderr).contains("malformed FASTQ separator"),
            "unexpected stderr for '{sep}': {}",
            String::from_utf8_lossy(&run_sep.stderr)
        );
    }
}

#[test]
fn cli_profile_labels_continue_across_multiple_input_files() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_038);

    let f1 = dir.path().join("in1.fa");
    let f2 = dir.path().join("in2.fa");
    fs::write(
        &f1,
        format!(
            ">f1_a\n{}\n>f1_b\n{}\n",
            random_dna(&mut rng, 40),
            random_dna(&mut rng, 40)
        ),
    )
    .unwrap();
    fs::write(
        &f2,
        format!(
            ">f2_a\n{}\n>f2_b\n{}\n",
            random_dna(&mut rng, 40),
            random_dna(&mut rng, 40)
        ),
    )
    .unwrap();

    let out_ktab = dir.path().join("multi.ktab");
    let out_prof = dir.path().join("multi.prof.bin");
    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            f1.to_str().unwrap(),
            "--input",
            f2.to_str().unwrap(),
            "--k",
            "11",
            "--out",
            out_ktab.to_str().unwrap(),
            "--profile-out",
            out_prof.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "multi-file profile count failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );

    let (_, profs) = read_profiles_verified(&out_prof).unwrap();
    let names: Vec<&str> = profs.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(names, vec!["r000001", "r000002", "r000003", "r000004"]);
}

#[test]
fn cli_default_min_qual_is_zero_and_retains_q0_bases() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_005);
    let k = 11usize;
    let seq = random_dna(&mut rng, 50);
    let qual = "!".repeat(seq.len()); // ASCII 33 == Phred Q0

    let fq_path = dir.path().join("q0.fq");
    fs::write(&fq_path, format!("@r1\n{seq}\n+\n{qual}\n")).unwrap();

    let slow = slow_count_records(&[("r1".into(), seq.clone(), Some(qual))], k, 0, 1);
    let out_ktab = dir.path().join("q0.ktab");
    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fq_path.to_str().unwrap(),
            "--k",
            "11",
            "--out",
            out_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "default --min-qual run failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );

    let summary: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    assert_eq!(summary["qc"]["min_qual_applied"], 0);
    assert_eq!(summary["qc"]["valid_bases"], 50);
    assert_eq!(summary["qc"]["masked_bases"], 0);
    assert_eq!(summary["distinct_retained"], slow.counts.len() as u64);
    assert_eq!(decode_ktab_to_map(&out_ktab, k), slow.counts);
}

#[test]
fn cli_json_writers_create_missing_parent_directories() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(124_006);

    let fa_path = dir.path().join("in.fa");
    fs::write(&fa_path, format!(">c1\n{}\n", random_dna(&mut rng, 40))).unwrap();

    let out_ktab = dir.path().join("out.ktab");
    let meta_path = dir.path().join("new_meta_dir/sub/meta.json");
    let hist_path = dir.path().join("new_hist_dir/sub/hist.json");
    assert!(!meta_path.parent().unwrap().exists());
    assert!(!hist_path.parent().unwrap().exists());

    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "11",
            "--out",
            out_ktab.to_str().unwrap(),
            "--meta-out",
            meta_path.to_str().unwrap(),
            "--hist-out",
            hist_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "json parent-dir creation failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );

    assert!(meta_path.exists());
    assert!(hist_path.exists());
    let stdout_j: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    let meta_j: serde_json::Value = serde_json::from_slice(&fs::read(&meta_path).unwrap()).unwrap();
    let hist_j: serde_json::Value = serde_json::from_slice(&fs::read(&hist_path).unwrap()).unwrap();
    assert_eq!(meta_j, stdout_j);
    assert_eq!(hist_j, stdout_j["histogram"]);
}

#[test]
fn cli_help_lists_kcount_and_count_subcommands() {
    let top = grm_bin().arg("--help").output().unwrap();
    assert!(
        top.status.success(),
        "grm --help failed: {}",
        String::from_utf8_lossy(&top.stderr)
    );
    let top_out = String::from_utf8(top.stdout).unwrap();
    assert!(
        top_out
            .lines()
            .any(|line| line.trim_start().starts_with("kcount")),
        "grm --help missing kcount subcommand:\n{top_out}"
    );
    assert!(
        top_out.lines().any(|line| {
            let line = line.trim_start();
            line.starts_with("kcount") && line.contains("Count canonical k-mers")
        }),
        "grm --help kcount line lost its count description:\n{top_out}"
    );

    let sub = grm_bin().args(["kcount", "--help"]).output().unwrap();
    assert!(
        sub.status.success(),
        "grm kcount --help failed: {}",
        String::from_utf8_lossy(&sub.stderr)
    );
    let sub_out = String::from_utf8(sub.stdout).unwrap();
    assert!(
        sub_out
            .lines()
            .any(|line| line.trim_start().starts_with("count")),
        "grm kcount --help missing count subcommand:\n{sub_out}"
    );
    assert!(sub_out.contains("inspect"));
    assert!(sub_out.contains("convert-v1"));

    let count_help = grm_bin()
        .args(["kcount", "count", "--help"])
        .output()
        .unwrap();
    assert!(count_help.status.success());
    let count_help_out = String::from_utf8(count_help.stdout).unwrap();
    assert!(
        !count_help_out.to_ascii_lowercase().contains("bounded"),
        "grm kcount count --help still mentions bounded:\n{count_help_out}"
    );
}

// ---------------------------------------------------------------------------
// 12. Rulings 140 and 141: Stage 3 memory/pool bounding, safe stale-spill
//     cleanup, .part error cleanup, and --sketch-size cap
// ---------------------------------------------------------------------------

#[test]
fn cli_stage3_bounded_external_spill_matches_in_memory_and_threads() {
    // Synthetic / made-up 1.8 Mbp random DNA sequence from a fixed seed;
    // no real genomic sequence, gene, variant, or accession.
    // At k = 35 (u128) and --max-memory-mb 1 (Stage 3 budget = 349,525 B),
    // each of the 256 super-buckets holds ~7,031 entries (~393,736 B > 349,525 B),
    // triggering real production Stage 3 external-run spilling and streaming
    // Golomb-Rice / count finalization without test hooks.
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(141_001);
    let seq = random_dna(&mut rng, 1_800_000);
    let fa_path = dir.path().join("syn_stage3_ext.fa");
    fs::write(
        &fa_path,
        format!(">syn1\n{seq}\n>syn2\n{}\n", &seq[..5_000]),
    )
    .unwrap();

    let mem_ktab = dir.path().join("mem.ktab");
    let mem_grk = dir.path().join("mem.grk");
    let mem_out = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "35",
            "--max-memory-mb",
            "512",
            "--out",
            mem_ktab.to_str().unwrap(),
            "--gr-kset-out",
            mem_grk.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        mem_out.status.success(),
        "in-memory count failed: {}",
        String::from_utf8_lossy(&mem_out.stderr)
    );
    let mem_j: serde_json::Value = serde_json::from_slice(&mem_out.stdout).unwrap();
    assert_eq!(mem_j["spilled_to_disk"], false);

    let mem_ktab_sha = sha256_file(&mem_ktab);
    let mem_grk_sha = sha256_file(&mem_grk);

    for threads in ["1", "4"] {
        let spill_tmp = dir.path().join(format!("s3_tmp_t{threads}"));
        fs::create_dir_all(&spill_tmp).unwrap();
        let spill_ktab = dir.path().join(format!("spill_t{threads}.ktab"));
        let spill_grk = dir.path().join(format!("spill_t{threads}.grk"));

        let run = grm_bin()
            .env("RAYON_NUM_THREADS", threads)
            .args([
                "kcount",
                "count",
                "--input",
                fa_path.to_str().unwrap(),
                "--k",
                "35",
                "--max-memory-mb",
                "1",
                "--tmp-dir",
                spill_tmp.to_str().unwrap(),
                "--out",
                spill_ktab.to_str().unwrap(),
                "--gr-kset-out",
                spill_grk.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "spill threads={threads} failed: {}",
            String::from_utf8_lossy(&run.stderr)
        );
        let j: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
        assert_eq!(j["spilled_to_disk"], true);
        assert_eq!(j["distinct_retained"], mem_j["distinct_retained"]);
        assert_eq!(j["fnv64"], mem_j["fnv64"]);
        assert_eq!(j["keys_sha256"], mem_j["keys_sha256"]);
        assert_eq!(j["counts_sha256"], mem_j["counts_sha256"]);
        assert_eq!(j["sketch_hex"], mem_j["sketch_hex"]);
        assert_eq!(
            sha256_file(&spill_ktab),
            mem_ktab_sha,
            "ktab differed at threads={threads}"
        );
        assert_eq!(
            sha256_file(&spill_grk),
            mem_grk_sha,
            "grk differed at threads={threads}"
        );
        assert_eq!(
            fs::read_dir(&spill_tmp).unwrap().count(),
            0,
            "leftover spill files at threads={threads}"
        );

        let insp = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                spill_ktab.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(insp.status.success());
        let ij: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
        assert_eq!(ij["verified"], true);
    }
}

#[test]
fn cli_sketch_size_allows_zero_and_above_100000() {
    // Synthetic / made-up tiny FASTA input; no real sequence data.
    let dir = tempfile::tempdir().unwrap();
    let fa_path = dir.path().join("syn_sketch_cli.fa");
    fs::write(&fa_path, ">s1\nACGTACGTACGTACGTACGTACGT\n").unwrap();

    let help = grm_bin()
        .args(["kcount", "count", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    let help_str = String::from_utf8(help.stdout).unwrap();
    assert!(
        !help_str.contains("0..=100000"),
        "help must not advertise removed sketch-size cap:\n{help_str}"
    );

    let out0 = dir.path().join("s0.ktab");
    let run0 = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "11",
            "--sketch-size",
            "0",
            "--out",
            out0.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run0.status.success(),
        "--sketch-size 0 failed: {}",
        String::from_utf8_lossy(&run0.stderr)
    );
    let j0: serde_json::Value = serde_json::from_slice(&run0.stdout).unwrap();
    assert_eq!(j0["sketch_hex"].as_array().unwrap().len(), 0);

    for large in ["100001", "250000"] {
        let out_large = dir.path().join(format!("s_{large}.ktab"));
        let run_large = grm_bin()
            .args([
                "kcount",
                "count",
                "--input",
                fa_path.to_str().unwrap(),
                "--k",
                "11",
                "--sketch-size",
                large,
                "--out",
                out_large.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            run_large.status.success(),
            "--sketch-size {large} failed: {}",
            String::from_utf8_lossy(&run_large.stderr)
        );
        let j: serde_json::Value = serde_json::from_slice(&run_large.stdout).unwrap();
        assert_eq!(
            j["sketch_hex"].as_array().unwrap().len() as u64,
            j["distinct_retained"].as_u64().unwrap()
        );
    }
}

#[cfg(target_os = "linux")]
#[test]
fn cli_stale_spill_cleanup_preserves_unsafe_dirs_and_cleans_valid_dead_dirs() {
    use std::os::unix::fs::symlink;

    // Synthetic / made-up FASTA input and temporary spill directories.
    let dir = tempfile::tempdir().unwrap();
    let spill_root = dir.path().join("spills");
    fs::create_dir_all(&spill_root).unwrap();

    let mut short = Command::new("true").spawn().unwrap();
    let dead_pid = short.id();
    let _ = short.wait().unwrap();

    // Valid dead dir with 0-byte known counter spill filename: MUST be removed.
    let valid_dead = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
    fs::create_dir(&valid_dead).unwrap();
    fs::write(valid_dead.join("stage1.tmp"), b"").unwrap();

    let nested_dead = spill_root.join(format!("grm-kcount-{dead_pid}-1"));
    fs::create_dir_all(nested_dead.join("sub")).unwrap();
    fs::write(nested_dead.join("stage1.tmp"), b"").unwrap();

    let foreign_dead = spill_root.join(format!("grm-kcount-{dead_pid}-2"));
    fs::create_dir(&foreign_dead).unwrap();
    fs::write(foreign_dead.join("keep.txt"), b"").unwrap();

    let skm_dead = spill_root.join(format!("grm-kcount-{dead_pid}-4"));
    fs::create_dir(&skm_dead).unwrap();
    fs::write(skm_dead.join("stage1.tmp"), b"").unwrap();
    fs::write(skm_dead.join("p0000.skm"), b"").unwrap();

    // Non-empty known spill file (data > 0 bytes): MUST stay untouched.
    let nonempty_dead = spill_root.join(format!("grm-kcount-{dead_pid}-5"));
    fs::create_dir(&nonempty_dead).unwrap();
    fs::write(nonempty_dead.join("stage1.tmp"), b"spill-data").unwrap();

    // Older `.tmp` file not in the 6 counter spill names (even at 0 bytes): MUST stay untouched.
    let old_tmp_dead = spill_root.join(format!("grm-kcount-{dead_pid}-6"));
    fs::create_dir(&old_tmp_dead).unwrap();
    fs::write(old_tmp_dead.join("old_output.tmp"), b"").unwrap();

    // Hidden `.tmp` file (even at 0 bytes): MUST stay untouched (kills B06).
    let hidden_tmp_dead = spill_root.join(format!("grm-kcount-{dead_pid}-7"));
    fs::create_dir(&hidden_tmp_dead).unwrap();
    fs::write(hidden_tmp_dead.join(".hidden.tmp"), b"").unwrap();

    let real_target = dir.path().join("outside_real");
    fs::create_dir(&real_target).unwrap();
    fs::write(real_target.join("stage1.tmp"), b"").unwrap();
    let sym_dead = spill_root.join(format!("grm-kcount-{dead_pid}-3"));
    symlink(&real_target, &sym_dead).unwrap();

    let live_dir = spill_root.join(format!("grm-kcount-{}-0", std::process::id()));
    fs::create_dir(&live_dir).unwrap();
    fs::write(live_dir.join("stage1.tmp"), b"").unwrap();

    let fa_path = dir.path().join("syn_cleanup.fa");
    fs::write(&fa_path, format!(">s1\n{}\n", "ACGT".repeat(9))).unwrap();
    let out_ktab = dir.path().join("syn_cleanup.ktab");

    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "21",
            "--tmp-dir",
            spill_root.to_str().unwrap(),
            "--out",
            out_ktab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "cleanup cli run failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(!valid_dead.exists(), "valid dead spill dir must be removed");
    assert!(nested_dead.join("sub").is_dir());
    assert!(nested_dead.join("stage1.tmp").is_file());
    assert!(foreign_dead.join("keep.txt").is_file());
    assert!(skm_dead.join("stage1.tmp").is_file());
    assert!(skm_dead.join("p0000.skm").is_file());
    assert_eq!(
        fs::read(nonempty_dead.join("stage1.tmp")).unwrap(),
        b"spill-data"
    );
    assert!(old_tmp_dead.join("old_output.tmp").is_file());
    assert!(hidden_tmp_dead.join(".hidden.tmp").is_file());
    assert!(sym_dead.is_symlink());
    assert!(real_target.join("stage1.tmp").is_file());
    assert!(live_dir.join("stage1.tmp").is_file());
}

#[cfg(target_os = "linux")]
#[test]
fn cli_stale_spill_cleanup_protects_run_inputs_and_outputs() {
    use std::os::unix::fs::symlink;

    // Synthetic / made-up FASTA inputs and all 5 output flags placed inside
    // dead stale spill dirs containing 0-byte `stage1.tmp` siblings so each
    // protection guard is independently exercised (including B16, B17, B18).
    let dir = tempfile::tempdir().unwrap();
    let spill_root = dir.path().join("spills");
    fs::create_dir_all(&spill_root).unwrap();

    let mut short = Command::new("true").spawn().unwrap();
    let dead_pid = short.id();
    let _ = short.wait().unwrap();

    // Unrelated valid dead dir (0-byte `stage1.tmp`) that should be cleaned up.
    let valid_dead = spill_root.join(format!("grm-kcount-{dead_pid}-0"));
    fs::create_dir(&valid_dead).unwrap();
    fs::write(valid_dead.join("stage1.tmp"), b"").unwrap();

    // 1) Direct `.tmp` input file placed inside a dead stale spill dir.
    let input_dead = spill_root.join(format!("grm-kcount-{dead_pid}-1"));
    fs::create_dir(&input_dead).unwrap();
    let seq1 = "ACGTACGTACGTACGTACGTACGTACGT";
    let fa_in_dead = input_dead.join("x.tmp");
    let fa1_bytes = format!(">syn1\n{seq1}\n");
    fs::write(&fa_in_dead, &fa1_bytes).unwrap();
    fs::write(input_dead.join("stage1.tmp"), b"").unwrap();

    // 2) Symlinked 0-byte `stage1.tmp` input pointing from outside into a dead
    //    spill dir so parent-dir protection alone cannot mask child (dev, ino)
    //    protection even when the target is 0 bytes with a known spill name.
    let sym_in_dead = spill_root.join(format!("grm-kcount-{dead_pid}-2"));
    fs::create_dir(&sym_in_dead).unwrap();
    let empty_target_in_dead = sym_in_dead.join("stage1.tmp");
    fs::write(&empty_target_in_dead, b"").unwrap();
    let sym_input_link = dir.path().join("linked_empty_input.fa");
    symlink(&empty_target_in_dead, &sym_input_link).unwrap();

    // 3) All 5 output flags (`--out`, `--gr-kset-out`, `--profile-out`,
    //    `--hist-out`, `--meta-out`), each in its own dead spill dir with ONLY
    //    a 0-byte `stage1.tmp` sibling (plus an existing sentinel for meta-out
    //    on the Stage-1-failure pass).
    let out_dead = spill_root.join(format!("grm-kcount-{dead_pid}-3"));
    fs::create_dir(&out_dead).unwrap();
    fs::write(out_dead.join("stage1.tmp"), b"").unwrap();
    let out_in_dead = out_dead.join("result.ktab");

    let grk_dead = spill_root.join(format!("grm-kcount-{dead_pid}-4"));
    fs::create_dir(&grk_dead).unwrap();
    fs::write(grk_dead.join("stage1.tmp"), b"").unwrap();
    let grk_in_dead = grk_dead.join("sidecar.grk");

    let prof_dead = spill_root.join(format!("grm-kcount-{dead_pid}-5"));
    fs::create_dir(&prof_dead).unwrap();
    fs::write(prof_dead.join("stage1.tmp"), b"").unwrap();
    let prof_in_dead = prof_dead.join("out.prof.bin");

    let hist_dead = spill_root.join(format!("grm-kcount-{dead_pid}-6"));
    fs::create_dir(&hist_dead).unwrap();
    fs::write(hist_dead.join("stage1.tmp"), b"").unwrap();
    let hist_in_dead = hist_dead.join("out.hist.json");

    let meta_dead = spill_root.join(format!("grm-kcount-{dead_pid}-7"));
    fs::create_dir(&meta_dead).unwrap();
    fs::write(meta_dead.join("stage1.tmp"), b"").unwrap();
    let meta_in_dead = meta_dead.join("meta.tmp");
    fs::write(&meta_in_dead, b"existing-meta-sentinel").unwrap();

    // First verify that when a run fails in Stage 1 (--input-type reads on FASTA),
    // cleanup removes only `valid_dead` and leaves all 5 output dirs and inputs intact.
    let fail_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_in_dead.to_str().unwrap(),
            "--input",
            sym_input_link.to_str().unwrap(),
            "--input-type",
            "reads",
            "--k",
            "15",
            "--tmp-dir",
            spill_root.to_str().unwrap(),
            "--out",
            out_in_dead.to_str().unwrap(),
            "--gr-kset-out",
            grk_in_dead.to_str().unwrap(),
            "--profile-out",
            prof_in_dead.to_str().unwrap(),
            "--hist-out",
            hist_in_dead.to_str().unwrap(),
            "--meta-out",
            meta_in_dead.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !fail_run.status.success(),
        "FASTQ-only flag on FASTA input must fail"
    );
    assert!(!valid_dead.exists(), "unrelated dead dir should be cleaned");
    assert_eq!(fs::read_to_string(&fa_in_dead).unwrap(), fa1_bytes);
    assert!(input_dead.join("stage1.tmp").is_file());
    assert!(empty_target_in_dead.is_file());
    assert!(out_dead.join("stage1.tmp").is_file());
    assert!(grk_dead.join("stage1.tmp").is_file());
    assert!(prof_dead.join("stage1.tmp").is_file());
    assert!(hist_dead.join("stage1.tmp").is_file());
    assert!(meta_dead.join("stage1.tmp").is_file());
    assert_eq!(
        fs::read(&meta_in_dead).unwrap(),
        b"existing-meta-sentinel",
        "existing .tmp output must not be deleted by stale-spill cleanup"
    );

    // Recreate unrelated dead dir and run the full succeeding count writing all 5 outputs.
    fs::create_dir(&valid_dead).unwrap();
    fs::write(valid_dead.join("stage1.tmp"), b"").unwrap();

    let slow = slow_count_records(&[("syn1".into(), seq1.into(), None)], 15, 0, 1);
    let ok_run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_in_dead.to_str().unwrap(),
            "--input",
            sym_input_link.to_str().unwrap(),
            "--k",
            "15",
            "--tmp-dir",
            spill_root.to_str().unwrap(),
            "--out",
            out_in_dead.to_str().unwrap(),
            "--gr-kset-out",
            grk_in_dead.to_str().unwrap(),
            "--profile-out",
            prof_in_dead.to_str().unwrap(),
            "--hist-out",
            hist_in_dead.to_str().unwrap(),
            "--meta-out",
            meta_in_dead.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        ok_run.status.success(),
        "protected-path count failed: {}",
        String::from_utf8_lossy(&ok_run.stderr)
    );
    assert!(!valid_dead.exists(), "unrelated dead dir must be cleaned");
    assert_eq!(fs::read_to_string(&fa_in_dead).unwrap(), fa1_bytes);
    assert!(input_dead.join("stage1.tmp").is_file());
    assert!(empty_target_in_dead.is_file());
    assert!(out_dead.join("stage1.tmp").is_file());
    assert!(grk_dead.join("stage1.tmp").is_file());
    assert!(prof_dead.join("stage1.tmp").is_file());
    assert!(hist_dead.join("stage1.tmp").is_file());
    assert!(meta_dead.join("stage1.tmp").is_file());
    assert_eq!(decode_ktab_to_map(&out_in_dead, 15), slow.counts);
    assert!(grk_in_dead.is_file());
    assert!(prof_in_dead.is_file());
    assert!(hist_in_dead.is_file());
    let meta_json: serde_json::Value =
        serde_json::from_slice(&fs::read(&meta_in_dead).unwrap()).unwrap();
    assert_eq!(meta_json["distinct_retained"], slow.counts.len() as u64);
}

fn staging_files_in_dir(dir: &Path) -> Vec<PathBuf> {
    let mut out: Vec<PathBuf> = fs::read_dir(dir)
        .unwrap()
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|s| s.contains(".part"))
        })
        .collect();
    out.sort();
    out
}

#[test]
fn cli_error_during_spill_leaves_zero_part_files() {
    use std::os::unix::fs::{MetadataExt, PermissionsExt};

    struct ChmodRestore(PathBuf);
    impl Drop for ChmodRestore {
        fn drop(&mut self) {
            let _ = fs::set_permissions(&self.0, fs::Permissions::from_mode(0o755));
        }
    }

    // Synthetic / made-up FASTA large enough to trigger Stage 2 spilling at
    // --max-memory-mb 1; passing a regular file as --tmp-dir forces spill
    // creation to fail cleanly with zero staging files left behind.
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(140_002);
    let fa_path = dir.path().join("syn_part_err.fa");
    fs::write(
        &fa_path,
        format!(">s1\n{}\n", random_dna(&mut rng, 120_000)),
    )
    .unwrap();

    let not_a_dir = dir.path().join("tmp_is_file");
    fs::write(&not_a_dir, b"synthetic").unwrap();

    let out_dir_a = dir.path().join("out_a");
    fs::create_dir(&out_dir_a).unwrap();
    let out_ktab = out_dir_a.join("fail_out.ktab");
    let out_grk = out_dir_a.join("fail_sidecar.grk");
    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "31",
            "--max-memory-mb",
            "1",
            "--tmp-dir",
            not_a_dir.to_str().unwrap(),
            "--out",
            out_ktab.to_str().unwrap(),
            "--gr-kset-out",
            out_grk.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!run.status.success(), "run with file --tmp-dir must fail");
    assert!(!out_ktab.exists());
    assert!(!out_grk.exists());
    assert!(
        staging_files_in_dir(&out_dir_a).is_empty(),
        "leftover staging files after spill failure: {:?}",
        staging_files_in_dir(&out_dir_a)
    );

    // End-to-end CLI failure AFTER primary `.ktab` unique staging file already
    // exists on disk (plain non-root user): writable dir for `--out` with a
    // pre-existing sentinel file, read-only `0o555` dir for `--gr-kset-out` so
    // `StreamingKtabWriter::create` creates its staging file first and then
    // `StreamingGrkWriter::create` fails with PermissionDenied, exercising
    // `PartFileGuard::drop` in the real binary.
    if fs::metadata("/proc/self").map(|m| m.uid()).unwrap_or(0) != 0 {
        let writable_dir = dir.path().join("writable_out");
        let readonly_dir = dir.path().join("readonly_grk");
        fs::create_dir(&writable_dir).unwrap();
        fs::create_dir(&readonly_dir).unwrap();
        let existing_ktab = writable_dir.join("keep.ktab");
        fs::write(&existing_ktab, b"existing-ktab-bytes").unwrap();
        fs::set_permissions(&readonly_dir, fs::Permissions::from_mode(0o555)).unwrap();
        let _restore = ChmodRestore(readonly_dir.clone());

        let blocked_grk = readonly_dir.join("blocked.grk");
        let run2 = grm_bin()
            .args([
                "kcount",
                "count",
                "--input",
                fa_path.to_str().unwrap(),
                "--k",
                "31",
                "--max-memory-mb",
                "64",
                "--out",
                existing_ktab.to_str().unwrap(),
                "--gr-kset-out",
                blocked_grk.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !run2.status.success(),
            "run with read-only --gr-kset-out dir must fail"
        );
        assert!(
            staging_files_in_dir(&writable_dir).is_empty(),
            "primary .ktab staging file leaked on sidecar creation failure: {:?}",
            staging_files_in_dir(&writable_dir)
        );
        assert!(
            staging_files_in_dir(&readonly_dir).is_empty(),
            "sidecar staging file leaked"
        );
        assert_eq!(
            fs::read(&existing_ktab).unwrap(),
            b"existing-ktab-bytes",
            "pre-existing output file must remain intact on failure"
        );
    }
}

#[test]
fn cli_concurrent_same_output_leaves_verified_table_and_zero_staging_files() {
    // Synthetic / made-up FASTA inputs A and B with distinct k-mer tables;
    // stresses 2 concurrent `grm kcount count` processes writing the exact
    // same output path (24 rounds for `.ktab`, 12 rounds for `--presence-only` `.grk`).
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(170_234);
    let seq_a = random_dna(&mut rng, 40_000);
    let seq_b = random_dna(&mut rng, 42_000);
    let fa_a = dir.path().join("syn_a.fa");
    let fa_b = dir.path().join("syn_b.fa");
    fs::write(&fa_a, format!(">a1\n{seq_a}\n>a2\n{}\n", &seq_a[..4_000])).unwrap();
    fs::write(&fa_b, format!(">b1\n{seq_b}\n>b2\n{}\n", &seq_b[..5_000])).unwrap();

    // Generate reference `.ktab` and `.grk` bytes for A and B sequentially.
    let ref_ktab_a_path = dir.path().join("ref_a.ktab");
    let ref_ktab_b_path = dir.path().join("ref_b.ktab");
    let ref_grk_a_path = dir.path().join("ref_a.grk");
    let ref_grk_b_path = dir.path().join("ref_b.grk");
    for (fa, out, presence) in [
        (&fa_a, &ref_ktab_a_path, false),
        (&fa_b, &ref_ktab_b_path, false),
        (&fa_a, &ref_grk_a_path, true),
        (&fa_b, &ref_grk_b_path, true),
    ] {
        let mut cmd = grm_bin();
        cmd.args([
            "kcount",
            "count",
            "--input",
            fa.to_str().unwrap(),
            "--k",
            "21",
            "--out",
            out.to_str().unwrap(),
        ]);
        if presence {
            cmd.arg("--presence-only");
        }
        let res = cmd.output().unwrap();
        assert!(
            res.status.success(),
            "ref run failed: {}",
            String::from_utf8_lossy(&res.stderr)
        );
    }
    let ref_ktab_a = fs::read(&ref_ktab_a_path).unwrap();
    let ref_ktab_b = fs::read(&ref_ktab_b_path).unwrap();
    let ref_grk_a = fs::read(&ref_grk_a_path).unwrap();
    let ref_grk_b = fs::read(&ref_grk_b_path).unwrap();
    assert_ne!(ref_ktab_a, ref_ktab_b);
    assert_ne!(ref_grk_a, ref_grk_b);

    let run_pair_stress = |subdir_name: &str,
                           file_name: &str,
                           presence: bool,
                           rounds: usize,
                           ref_a: &[u8],
                           ref_b: &[u8]| {
        let out_dir = dir.path().join(subdir_name);
        fs::create_dir(&out_dir).unwrap();
        let shared_out = out_dir.join(file_name);

        for round in 0..rounds {
            let mut cmd_a = grm_bin();
            cmd_a
                .env("RAYON_NUM_THREADS", "1")
                .args([
                    "kcount",
                    "count",
                    "--input",
                    fa_a.to_str().unwrap(),
                    "--k",
                    "21",
                    "--out",
                    shared_out.to_str().unwrap(),
                ])
                .stdout(Stdio::piped())
                .stderr(Stdio::piped());
            let mut cmd_b = grm_bin();
            cmd_b
                .env("RAYON_NUM_THREADS", "1")
                .args([
                    "kcount",
                    "count",
                    "--input",
                    fa_b.to_str().unwrap(),
                    "--k",
                    "21",
                    "--out",
                    shared_out.to_str().unwrap(),
                ])
                .stdout(Stdio::piped())
                .stderr(Stdio::piped());
            if presence {
                cmd_a.arg("--presence-only");
                cmd_b.arg("--presence-only");
            }

            let child_a = cmd_a.spawn().unwrap();
            let child_b = cmd_b.spawn().unwrap();
            let out_a = child_a.wait_with_output().unwrap();
            let out_b = child_b.wait_with_output().unwrap();

            assert!(
                out_a.status.success(),
                "{subdir_name} round {round}: run A failed: {}",
                String::from_utf8_lossy(&out_a.stderr)
            );
            assert!(
                out_b.status.success(),
                "{subdir_name} round {round}: run B failed: {}",
                String::from_utf8_lossy(&out_b.stderr)
            );

            let insp = grm_bin()
                .args([
                    "kcount",
                    "inspect",
                    "--input",
                    shared_out.to_str().unwrap(),
                    "--verify",
                ])
                .output()
                .unwrap();
            assert!(
                insp.status.success(),
                "{subdir_name} round {round}: inspect --verify failed: {}",
                String::from_utf8_lossy(&insp.stderr)
            );
            let ij: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
            assert_eq!(
                ij["verified"], true,
                "{subdir_name} round {round}: not verified"
            );

            let actual = fs::read(&shared_out).unwrap();
            assert!(
                actual == ref_a || actual == ref_b,
                "{subdir_name} round {round}: final output ({} bytes) matched neither reference ({} / {} bytes)",
                actual.len(),
                ref_a.len(),
                ref_b.len()
            );

            let leftover_parts = staging_files_in_dir(&out_dir);
            assert!(
                leftover_parts.is_empty(),
                "{subdir_name} round {round}: leftover staging files: {leftover_parts:?}"
            );
        }
    };

    run_pair_stress(
        "race_ktab",
        "shared.ktab",
        false,
        24,
        &ref_ktab_a,
        &ref_ktab_b,
    );
    run_pair_stress("race_grk", "shared.grk", true, 12, &ref_grk_a, &ref_grk_b);
}

#[test]
fn cli_sketch_size_above_100000_retains_every_entry() {
    // Deterministic synthetic DNA only; kills S03 (clamping sketch_size at 100,000).
    const SKETCH_SIZE: usize = 105_000;
    const SEQ_LEN: usize = 140_000;

    let dir = tempfile::tempdir().unwrap();
    let mut state = 0x2026_1205_a1b2_c3d4u64;
    let mut seq = String::with_capacity(SEQ_LEN);
    for _ in 0..SEQ_LEN {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let base = b"ACGT"[(state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 62) as usize];
        seq.push(base as char);
    }

    let fa_path = dir.path().join("syn_sketch_large.fa");
    fs::write(&fa_path, format!(">s1\n{seq}\n")).unwrap();
    let out_ktab = dir.path().join("syn_sketch_large.ktab");
    let out_meta = dir.path().join("syn_sketch_large.meta.json");

    let run = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fa_path.to_str().unwrap(),
            "--k",
            "31",
            "--sketch-size",
            &SKETCH_SIZE.to_string(),
            "--out",
            out_ktab.to_str().unwrap(),
            "--meta-out",
            out_meta.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "kcount count with --sketch-size {SKETCH_SIZE} failed: {}",
        String::from_utf8_lossy(&run.stderr)
    );

    let summary: serde_json::Value = serde_json::from_slice(&run.stdout).unwrap();
    let distinct_retained = summary["distinct_retained"].as_u64().unwrap();
    assert!(
        distinct_retained > SKETCH_SIZE as u64,
        "synthetic input must produce strictly more distinct 31-mers than {SKETCH_SIZE}, got {distinct_retained}"
    );
    let sketch = summary["sketch_hex"].as_array().unwrap();
    assert_eq!(
        sketch.len(),
        SKETCH_SIZE,
        "sketch must hold every requested entry above 100,000"
    );
    for pair in sketch.windows(2) {
        let a = pair[0].as_str().unwrap();
        let b = pair[1].as_str().unwrap();
        assert_eq!(a.len(), 16);
        assert!(a < b, "sketch entries must be strictly sorted: {a} >= {b}");
    }
    assert_eq!(sketch.last().unwrap().as_str().unwrap().len(), 16);

    let meta: serde_json::Value = serde_json::from_slice(&fs::read(&out_meta).unwrap()).unwrap();
    assert_eq!(meta["sketch_hex"], summary["sketch_hex"]);

    let insp = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            out_ktab.to_str().unwrap(),
            "--verify",
            "--sketch",
            &SKETCH_SIZE.to_string(),
        ])
        .output()
        .unwrap();
    assert!(
        insp.status.success(),
        "kcount inspect --verify failed: {}",
        String::from_utf8_lossy(&insp.stderr)
    );
    let ij: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
    assert_eq!(ij["verified"], true);
    assert_eq!(ij["n_kmers"].as_u64().unwrap(), distinct_retained);
    assert_eq!(ij["sketch_hex"], summary["sketch_hex"]);
}
