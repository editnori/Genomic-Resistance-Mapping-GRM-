//! Checked 2-bit SPSS simplitig archive integrity, damaged-file stress,
//! fixed-size regression, byte-for-byte `.kset` v1 / `.grk` round-trip, and
//! end-to-end CLI tests for `grm::kcount::spss` and
//! `grm kcount archive` / `expand` / `inspect`.
//!
//! All test inputs in this file are made up (synthetic).

use flate2::Compression;
use flate2::write::GzEncoder;
use grm::dna::KmerSpace;
use grm::kcount::format::{
    DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, KtabWriteMeta,
    encode_bucket_counts, encode_bucket_keys, read_profiles_verified, write_gr_kset, write_ktab,
    write_ktab_from_buckets,
};
use grm::kcount::key::{KmerKey, KmerSpace64, KmerSpace128};
use grm::kcount::spss::{
    MAGIC_SPSS1, archive_auto, archive_from_fasta, archive_from_table, expand_spss_keys,
    expand_to_gr, expand_to_kset_v1, expand_to_ktab, read_spss_header, verify_spss,
    verify_spss_with_digests, write_spss_from_mixed,
};
use grm::kset::{self, BUCKET_BITS, BUCKETS};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use ring::digest::{Context as Sha256Context, SHA256};
use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::process::Command;
use std::time::Instant;

const SPSS_DIGEST_START: usize = 48;
const SPSS_DIGEST_END: usize = 80;

fn rehash_spss(bytes: &mut [u8]) {
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&bytes[..SPSS_DIGEST_START]);
    sha.update(&bytes[SPSS_DIGEST_END..]);
    let digest = sha.finish();
    bytes[SPSS_DIGEST_START..SPSS_DIGEST_END].copy_from_slice(digest.as_ref());
}

fn rand_dna(rng: &mut ChaCha8Rng, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.random_range(0..4)]).collect()
}

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn write_and_verify_spss_fails(dir: &Path, tag: &str, bytes: &[u8], expect_header_fail: bool) {
    let p = dir.join(format!("{tag}.spss"));
    fs::write(&p, bytes).unwrap();
    if expect_header_fail {
        assert!(
            read_spss_header(&p).is_err(),
            "expected read_spss_header (inspect) to reject damaged spss {tag}"
        );
    }
    assert!(
        expand_spss_keys::<u64>(&p).is_err(),
        "expected expand_spss_keys (expand) to reject damaged spss {tag}"
    );
    assert!(
        verify_spss(&p).is_err(),
        "expected verify_spss (inspect --verify) to reject damaged spss {tag}"
    );
}

// ---------------------------------------------------------------------------
// 1. Every single-byte flip anywhere in .spss is caught by expand and verify
// ---------------------------------------------------------------------------

#[test]
fn spss_rejects_every_single_byte_flip() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(3141);
    let seq = rand_dna(&mut rng, 1_200);
    let fna = dir.path().join("mini.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss_path = dir.path().join("intact.spss");
    archive_from_fasta(&fna, &spss_path, 31, "sample", InputModality::Assembly).unwrap();
    let spss_bytes = fs::read(&spss_path).unwrap();
    assert!(spss_bytes.len() > 350);

    let flip_path = dir.path().join("flip.spss");
    for pos in 0..spss_bytes.len() {
        let mut bad = spss_bytes.clone();
        bad[pos] ^= 0x01;
        fs::write(&flip_path, &bad).unwrap();
        assert!(
            expand_spss_keys::<u64>(&flip_path).is_err(),
            "spss byte flip at offset {pos} of {} escaped expand",
            spss_bytes.len()
        );
        assert!(
            verify_spss(&flip_path).is_err(),
            "spss byte flip at offset {pos} of {} escaped verify",
            spss_bytes.len()
        );
    }
}

// ---------------------------------------------------------------------------
// 2. Damaged .spss stress test (>600 damaged files: truncations, flips,
//    wrong magic, huge u32::MAX / u64::MAX / 1<<31 / 1<<63 lengths raw and
//    rehashed) -> 0 panics, 0 OOM aborts, 100% clean Err in expand & inspect
// ---------------------------------------------------------------------------

#[test]
fn damaged_spss_stress_zero_panics_in_expand_and_inspect() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(20261127);

    let fna = dir.path().join("base.fna");
    let mut seq = rand_dna(&mut rng, 400);
    seq.extend_from_slice(b"NNNN");
    seq.extend_from_slice(&rand_dna(&mut rng, 350));
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss_path = dir.path().join("base.spss");
    archive_from_fasta(&fna, &spss_path, 31, "sample", InputModality::Assembly).unwrap();
    let base = fs::read(&spss_path).unwrap();

    let huge_u32s: &[u32] = &[u32::MAX, u32::MAX - 1, 1u32 << 31, (1u32 << 31) + 7];
    let huge_u64s: &[u64] = &[
        u64::MAX,
        u64::MAX - 1,
        1u64 << 63,
        1u64 << 62,
        1u64 << 40,
        1u64 << 31,
        u32::MAX as u64,
    ];

    let mut total_cases = 0usize;

    // All byte-by-byte truncations up to base.len() (280+ cuts) must fail BOTH
    // read_spss_header (inspect) AND expand_spss_keys (expand).
    for cut in 0..base.len() {
        write_and_verify_spss_fails(dir.path(), &format!("trunc_{cut}"), &base[..cut], true);
        total_cases += 1;
    }

    // Wrong magic (40) + random single/multi-byte corruptions (200).
    for i in 0..240 {
        let mut bad = base.clone();
        let header_fail = i < 40;
        if i < 40 {
            bad[i % 8] ^= 0x5a;
        } else {
            let n_flips = rng.random_range(1..=4);
            for _ in 0..n_flips {
                let at = rng.random_range(0..bad.len());
                bad[at] ^= rng.random_range(1u8..=255);
            }
        }
        write_and_verify_spss_fails(dir.path(), &format!("mut_{i}"), &bad, header_fail);
        total_cases += 1;
    }

    // Huge lengths (both raw and rehashed) at every length/count header field:
    // name_len [12..16], n_kmers [16..24], n_simplitigs [24..32],
    // total_bases [32..40], and lengths_byte_len [80 + name_len .. +8].
    // EVERY one of these MUST fail in BOTH inspect (read_spss_header) AND expand!
    let len_field_off = 80 + "sample".len();

    for (idx, &v32) in huge_u32s.iter().enumerate() {
        for rehash in [false, true] {
            let mut bad = base.clone();
            bad[12..16].copy_from_slice(&v32.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(dir.path(), &format!("hname_{idx}_{rehash}"), &bad, true);
            total_cases += 1;
        }
    }

    for (idx, &v64) in huge_u64s.iter().enumerate() {
        for rehash in [false, true] {
            // Huge n_simplitigs alone (exact Finding 1 repro: 1 << 63!)
            let mut bad = base.clone();
            bad[24..32].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(dir.path(), &format!("hsimp_{idx}_{rehash}"), &bad, true);
            total_cases += 1;

            // Huge n_simplitigs + matching n_kmers + wrapped total_bases
            let mut bad = base.clone();
            let wrapped_bases = v64.wrapping_add(30u64.wrapping_mul(v64));
            bad[16..24].copy_from_slice(&v64.to_le_bytes());
            bad[24..32].copy_from_slice(&v64.to_le_bytes());
            bad[32..40].copy_from_slice(&wrapped_bases.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(
                dir.path(),
                &format!("hsimp_wrap_{idx}_{rehash}"),
                &bad,
                true,
            );
            total_cases += 1;

            // Huge n_kmers
            let mut bad = base.clone();
            bad[16..24].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(dir.path(), &format!("hnk_{idx}_{rehash}"), &bad, true);
            total_cases += 1;

            // Huge total_bases
            let mut bad = base.clone();
            bad[32..40].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(dir.path(), &format!("hbases_{idx}_{rehash}"), &bad, true);
            total_cases += 1;

            // Huge lengths_byte_len
            let mut bad = base.clone();
            bad[len_field_off..len_field_off + 8].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_spss(&mut bad);
            }
            write_and_verify_spss_fails(dir.path(), &format!("hlenb_{idx}_{rehash}"), &bad, true);
            total_cases += 1;
        }
    }

    assert!(
        total_cases > 550,
        "expected > 550 damaged SPSS cases, ran {total_cases}"
    );
}

// ---------------------------------------------------------------------------
// 3. Rehashed malformed .spss files checking EVERY header/body/uniqueness gate
//    (including exact duplicate k-mer gate at spss.rs bucket uniqueness check!)
// ---------------------------------------------------------------------------

#[test]
fn rehashed_spss_validation_rejects_malformed_fields_and_duplicates() {
    let dir = tempfile::tempdir().unwrap();

    // Build a valid base .spss at k = 5 (2 simplitigs of length 5 -> 10 bases ->
    // 3 packed bytes with 4 unused trailing padding bits in the final byte).
    let space5 = KmerSpace64::new(5);
    let c1 = space5.canonical("AAAAA").unwrap();
    let c2 = space5.canonical("CCCCC").unwrap();
    let mut mixed2 = vec![space5.mix(c1), space5.mix(c2)];
    mixed2.sort_unstable();
    let ok_path = dir.path().join("ok5.spss");
    write_spss_from_mixed(&ok_path, "ok", 5, InputModality::Assembly, &mixed2).unwrap();
    let ok_bytes = fs::read(&ok_path).unwrap();

    type Mutator = (&'static str, bool, fn(&mut Vec<u8>));

    let cases: &[Mutator] = &[
        ("bad_magic", true, |b| b[0] = b'X'),
        ("bad_k_low", true, |b| b[8] = 4),
        ("bad_k_high", true, |b| b[8] = 65),
        ("bad_modality", true, |b| b[9] = 3),
        ("nonzero_reserved", true, |b| b[10] = 1),
        ("bad_utf8_name", true, |b| b[80] = 0xff),
        ("trailing_byte", true, |b| b.push(0)),
        ("nonzero_padding_bits", false, |b| {
            let last = b.len() - 1;
            b[last] |= 0xf0;
        }),
        ("wrong_fnv64", false, |b| {
            b[40] ^= 0x01;
        }),
    ];
    for &(label, header_fail, mutate) in cases {
        let mut bad = ok_bytes.clone();
        mutate(&mut bad);
        rehash_spss(&mut bad);
        write_and_verify_spss_fails(dir.path(), &format!("rehash_{label}"), &bad, header_fail);
    }

    // Craft a rehashed .spss with a malformed length stream:
    // n_simplitigs = 2, n_kmers = 3, total_bases = 3 + 4*2 = 11, lengths_byte_len = 2,
    // ULEB extras [2, 0] -> sum_bases = 7 + 5 = 12 != 11 (exceeds total_bases!).
    {
        let mut bad = Vec::new();
        bad.extend_from_slice(MAGIC_SPSS1);
        bad.push(5); // k
        bad.push(0); // modality
        bad.extend_from_slice(&[0, 0]);
        bad.extend_from_slice(&2u32.to_le_bytes()); // name_len
        bad.extend_from_slice(&3u64.to_le_bytes()); // n_kmers
        bad.extend_from_slice(&2u64.to_le_bytes()); // n_simplitigs
        bad.extend_from_slice(&11u64.to_le_bytes()); // total_bases
        bad.extend_from_slice(&0u64.to_le_bytes()); // fnv
        bad.extend_from_slice(&[0u8; 32]); // digest placeholder
        bad.extend_from_slice(b"ok");
        bad.extend_from_slice(&2u64.to_le_bytes()); // lengths_byte_len
        bad.extend_from_slice(&[2u8, 0u8]); // extras -> 7 + 5 = 12 != 11
        bad.extend_from_slice(&[0u8; 3]); // ceil(11/4) = 3 packed bytes
        rehash_spss(&mut bad);
        write_and_verify_spss_fails(dir.path(), "rehash_sum_bases_mismatch", &bad, false);
    }

    // Craft a rehashed .spss with leftover unconsumed length byte:
    // n_simplitigs = 1, n_kmers = 1, total_bases = 5, lengths_byte_len = 2,
    // len_bytes = [0, 0] (reads first 0, leaves second byte unconsumed!).
    {
        let mut bad = Vec::new();
        bad.extend_from_slice(MAGIC_SPSS1);
        bad.push(5);
        bad.push(0);
        bad.extend_from_slice(&[0, 0]);
        bad.extend_from_slice(&2u32.to_le_bytes());
        bad.extend_from_slice(&1u64.to_le_bytes());
        bad.extend_from_slice(&1u64.to_le_bytes());
        bad.extend_from_slice(&5u64.to_le_bytes());
        bad.extend_from_slice(&0u64.to_le_bytes());
        bad.extend_from_slice(&[0u8; 32]);
        bad.extend_from_slice(b"ok");
        bad.extend_from_slice(&2u64.to_le_bytes());
        bad.extend_from_slice(&[0u8, 0u8]);
        bad.extend_from_slice(&[0u8; 2]); // ceil(5/4) = 2
        rehash_spss(&mut bad);
        write_and_verify_spss_fails(dir.path(), "rehash_leftover_len_byte", &bad, false);
    }

    // Craft a rehashed .spss with a truncated ULEB128 varint (continuation bit set).
    {
        let mut bad = Vec::new();
        bad.extend_from_slice(MAGIC_SPSS1);
        bad.push(5);
        bad.push(0);
        bad.extend_from_slice(&[0, 0]);
        bad.extend_from_slice(&2u32.to_le_bytes());
        bad.extend_from_slice(&1u64.to_le_bytes());
        bad.extend_from_slice(&1u64.to_le_bytes());
        bad.extend_from_slice(&5u64.to_le_bytes());
        bad.extend_from_slice(&0u64.to_le_bytes());
        bad.extend_from_slice(&[0u8; 32]);
        bad.extend_from_slice(b"ok");
        bad.extend_from_slice(&1u64.to_le_bytes());
        bad.extend_from_slice(&[0x80u8]); // truncated ULEB
        bad.extend_from_slice(&[0u8; 2]);
        rehash_spss(&mut bad);
        write_and_verify_spss_fails(dir.path(), "rehash_trunc_uleb", &bad, false);
    }

    // Craft a rehashed .spss encoding TWO IDENTICAL k-mers ("AAAAA" twice) WITH
    // matching n_kmers = 2, matching n_simplitigs = 2, matching total_bases = 10,
    // valid zero-padded packed bases, matching FNV-1a64 over [mixed(AAAAA), mixed(AAAAA)],
    // AND valid SHA-256! ONLY the duplicate-k-mer check inside expand_spss_keys
    // catches this file (kills the spss.rs bucket uniqueness fault).
    {
        let m_a = space5.mix(c1);
        let fnv_dup = u64::from_str_radix(&kset::digest(&[m_a, m_a]), 16).unwrap();

        let mut dup = Vec::new();
        dup.extend_from_slice(MAGIC_SPSS1);
        dup.push(5); // k
        dup.push(InputModality::Assembly.as_byte());
        dup.extend_from_slice(&[0, 0]);
        dup.extend_from_slice(&2u32.to_le_bytes()); // name "ok"
        dup.extend_from_slice(&2u64.to_le_bytes()); // n_kmers = 2
        dup.extend_from_slice(&2u64.to_le_bytes()); // n_simplitigs = 2
        dup.extend_from_slice(&10u64.to_le_bytes()); // total_bases = 2 + 4*2 = 10
        dup.extend_from_slice(&fnv_dup.to_le_bytes()); // matching fnv64!
        dup.extend_from_slice(&[0u8; 32]); // digest slot
        dup.extend_from_slice(b"ok");
        dup.extend_from_slice(&2u64.to_le_bytes()); // lengths_byte_len = 2
        dup.extend_from_slice(&[0u8, 0u8]); // two length-5 simplitigs
        dup.extend_from_slice(&[0u8, 0u8, 0u8]); // 10 'A' bases (all 0 bits) + 0 padding
        rehash_spss(&mut dup);

        let p = dir.path().join("rehash_duplicate_kmer.spss");
        fs::write(&p, &dup).unwrap();
        // Header is structurally valid; expand MUST reject on duplicate k-mer!
        assert!(read_spss_header(&p).is_ok());
        let err = expand_spss_keys::<u64>(&p).unwrap_err();
        assert!(
            format!("{err:#}").contains("duplicate k-mer"),
            "expected duplicate k-mer error, got: {err:#}"
        );
        assert!(verify_spss(&p).is_err());
    }
}

// ---------------------------------------------------------------------------
// 4. Fixed-size regression on deterministic synthetic 500-contig input
//    (kills spss.rs right/left greedy simplitig extension size faults!)
// ---------------------------------------------------------------------------

#[test]
fn fixed_size_regression_on_synthetic_500_contig_genome() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(500_031);
    let k = 31usize;
    let space = KmerSpace::new(k);

    // Deterministic synthetic 500-contig assembly (~459 kb) with shared
    // repeats and N runs to exercise both left/right greedy simplitig extension
    // and branching splits.
    let shared_rep = rand_dna(&mut rng, 180);
    let fna = dir.path().join("synth_500_contigs.fna");
    {
        let mut w = std::io::BufWriter::new(File::create(&fna).unwrap());
        for c in 0..500usize {
            let mut contig = rand_dna(&mut rng, 900);
            if c % 25 == 0 {
                contig.extend_from_slice(&shared_rep);
            }
            if c % 10 == 0 {
                contig.extend_from_slice(b"NNNNN");
                contig.extend_from_slice(&rand_dna(&mut rng, 100));
            }
            writeln!(w, ">contig_{c}").unwrap();
            w.write_all(&contig).unwrap();
            writeln!(w).unwrap();
        }
        w.flush().unwrap();
    }

    let (values, _) = kset::count_file(&fna, &space, 1).unwrap();
    let v1_path = dir.path().join("synth_500.kset");
    kset::write(&v1_path, DEFAULT_SAMPLE_NAME, &space, &values).unwrap();
    let v1_bytes = fs::metadata(&v1_path).unwrap().len();

    let grk_path = dir.path().join("synth_500.grk");
    write_gr_kset(
        &grk_path,
        DEFAULT_SAMPLE_NAME,
        k,
        InputModality::Assembly,
        &values,
    )
    .unwrap();
    let grk_bytes = fs::metadata(&grk_path).unwrap().len();

    let spss_path = dir.path().join("synth_500.spss");
    let arch = archive_from_table(
        &v1_path,
        &spss_path,
        DEFAULT_SAMPLE_NAME,
        Some(InputModality::Assembly),
        false,
        true,
    )
    .unwrap();

    // Exact pinned counts and byte size: any regression in right/left greedy
    // extension increases n_simplitigs and archive_bytes and fails immediately.
    assert_eq!(arch.n_kmers, 439_226, "500-contig n_kmers changed");
    assert_eq!(arch.n_simplitigs, 550, "500-contig n_simplitigs changed");
    assert_eq!(arch.total_bases, 455_726, "500-contig total_bases changed");
    assert_eq!(
        arch.archive_bytes, 115_076,
        "500-contig .spss byte size changed"
    );
    assert_eq!(grk_bytes, 2_471_268, "500-contig .grk byte size changed");
    assert!(arch.bytes_per_kmer < 0.27);
    assert!(arch.archive_bytes * 20 < v1_bytes);

    // Exact byte-for-byte round-trip back to .kset v1.
    let rebuilt_v1 = dir.path().join("rebuilt_500.kset");
    let exp = expand_to_kset_v1(&spss_path, &rebuilt_v1).unwrap();
    assert_eq!(exp.fnv64, arch.fnv64);
    assert_eq!(fs::read(&rebuilt_v1).unwrap(), fs::read(&v1_path).unwrap());
}

// ---------------------------------------------------------------------------
// 5. Exact byte-for-byte .kset v1 -> .spss -> .kset v1 (k = 5, 21, 31, 32)
//    AND .grk -> .spss -> .grk (k = 33, 45, 61, 64) + direct FASTA/FASTQ.gz
// ---------------------------------------------------------------------------

#[test]
fn round_trip_byte_for_byte_kset_v1_u64_and_grk_u128() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(6432);

    // Multi-contig synthetic genome with repeats, N runs, and lowercase bases.
    let c1 = rand_dna(&mut rng, 6_000);
    let rep = c1[1_000..1_200].to_vec();
    let mut c2 = rand_dna(&mut rng, 3_000);
    c2.extend_from_slice(b"NNNN");
    c2.extend_from_slice(&rep);
    c2.extend_from_slice(b"acgtacgt");
    let fna = dir.path().join("multi.fna");
    fs::write(
        &fna,
        [b">c1\n".as_slice(), &c1, b"\n>c2\n", &c2, b"\n"].concat(),
    )
    .unwrap();
    let fna_gz = dir.path().join("multi.fna.gz");
    {
        let mut enc = GzEncoder::new(File::create(&fna_gz).unwrap(), Compression::fast());
        enc.write_all(&fs::read(&fna).unwrap()).unwrap();
        enc.finish().unwrap();
    }

    // 1) u64 widths: .kset v1 -> .spss -> .kset v1 byte-for-byte at k = 5, 21, 31, 32.
    for k in [5usize, 21, 31, 32] {
        let space = KmerSpace::new(k);
        let (values, _) = kset::count_file(&fna, &space, 1).unwrap();
        let v1_orig = dir.path().join(format!("orig_k{k}.kset"));
        kset::write(&v1_orig, "sample", &space, &values).unwrap();
        let want_v1 = fs::read(&v1_orig).unwrap();

        let spss = dir.path().join(format!("arch_k{k}.spss"));
        let arch = archive_from_table(&v1_orig, &spss, "sample", None, false, true).unwrap();
        assert_eq!(arch.k, k);
        assert_eq!(arch.n_kmers as usize, values.len());
        assert_eq!(arch.fnv64, kset::digest(&values));

        let v1_back = dir.path().join(format!("back_k{k}.kset"));
        let exp = expand_to_kset_v1(&spss, &v1_back).unwrap();
        assert_eq!(exp.fnv64, arch.fnv64);
        assert_eq!(
            fs::read(&v1_back).unwrap(),
            want_v1,
            ".kset v1 round-trip differed at k={k}"
        );

        // Direct FASTA.gz archive produces the exact same .spss bytes!
        let spss_gz = dir.path().join(format!("arch_gz_k{k}.spss"));
        archive_from_fasta(&fna_gz, &spss_gz, k, "sample", InputModality::Unknown).unwrap();
        assert_eq!(
            fs::read(&spss_gz).unwrap(),
            fs::read(&spss).unwrap(),
            "FASTA.gz archive differed from table archive at k={k}"
        );
    }

    // 2) u128 widths: .grk -> .spss -> .grk byte-for-byte at k = 33, 45, 61, 64.
    for (idx, k) in [33usize, 45, 61, 64].into_iter().enumerate() {
        let space = KmerSpace128::new(k);
        let modality = if idx % 2 == 0 {
            InputModality::Assembly
        } else {
            InputModality::Reads
        };
        let mut mixed: Vec<u128> = Vec::new();
        space.for_each_canonical(&c1, |x| mixed.push(space.mix(x)));
        space.for_each_canonical(&c2, |x| mixed.push(space.mix(x)));
        mixed.sort_unstable();
        mixed.dedup();

        let grk_orig = dir.path().join(format!("orig_k{k}.grk"));
        write_gr_kset(&grk_orig, "sample", k, modality, &mixed).unwrap();
        let want_grk = fs::read(&grk_orig).unwrap();

        let spss = dir.path().join(format!("arch_k{k}.spss"));
        let arch = archive_from_table(&grk_orig, &spss, "sample", None, false, false).unwrap();
        assert_eq!(arch.k, k);
        assert_eq!(arch.modality, modality);
        assert_eq!(arch.n_kmers as usize, mixed.len());

        let grk_back = dir.path().join(format!("back_k{k}.grk"));
        let exp = expand_to_gr(&spss, &grk_back).unwrap();
        assert_eq!(exp.fnv64, arch.fnv64);
        assert_eq!(exp.modality, Some(modality));
        assert_eq!(
            fs::read(&grk_back).unwrap(),
            want_grk,
            ".grk round-trip differed at k={k}"
        );

        // Expanding k > 32 to .kset v1 must fail cleanly.
        assert!(expand_to_kset_v1(&spss, &dir.path().join(format!("bad_{k}.kset"))).is_err());

        // Expanding to presence-only .ktab preserves all keys and modality with count = 1.
        let tab_back = dir.path().join(format!("back_k{k}.ktab"));
        expand_to_ktab(&spss, &tab_back).unwrap();
        let rtab = KtabReader::open_verified(&tab_back).unwrap();
        assert!(rtab.presence_only);
        assert_eq!(rtab.modality, modality);
        let tab_entries = rtab.read_all::<u128>().unwrap();
        assert_eq!(tab_entries.len(), mixed.len());
        assert!(tab_entries.iter().all(|&(_, c)| c == 1));
        assert_eq!(
            tab_entries
                .into_iter()
                .map(|(key, _)| key)
                .collect::<Vec<_>>(),
            mixed
        );

        // Direct FASTA.gz archive matches table archive byte-for-byte when modality matches.
        let spss_gz = dir.path().join(format!("arch_gz_k{k}.spss"));
        archive_from_fasta(&fna_gz, &spss_gz, k, "sample", modality).unwrap();
        assert_eq!(
            fs::read(&spss_gz).unwrap(),
            fs::read(&spss).unwrap(),
            "FASTA.gz u128 archive differed at k={k}"
        );
    }

    // 3) Verify k = 61 high-bit / low-bit pairs round-trip cleanly without collision.
    let s61 = KmerSpace128::new(61);
    let prefix32 = "ACGT".repeat(8);
    let suffix32 = "TGCA".repeat(8);
    let mut pair_keys = vec![
        s61.mix(
            s61.canonical(&format!("{prefix32}{}", "A".repeat(29)))
                .unwrap(),
        ),
        s61.mix(
            s61.canonical(&format!("{prefix32}{}C", "A".repeat(28)))
                .unwrap(),
        ),
        s61.mix(
            s61.canonical(&format!("{}{suffix32}", "C".repeat(29)))
                .unwrap(),
        ),
        s61.mix(
            s61.canonical(&format!("{}G{suffix32}", "C".repeat(28)))
                .unwrap(),
        ),
    ];
    pair_keys.sort_unstable();
    let gr61 = dir.path().join("pairs61.grk");
    write_gr_kset(&gr61, "sample", 61, InputModality::Reads, &pair_keys).unwrap();
    let sp61 = dir.path().join("pairs61.spss");
    archive_from_table(&gr61, &sp61, "sample", None, false, false).unwrap();
    let gr61_back = dir.path().join("pairs61_back.grk");
    expand_to_gr(&sp61, &gr61_back).unwrap();
    assert_eq!(
        GrKsetReader::open_verified(&gr61_back)
            .unwrap()
            .read_all::<u128>()
            .unwrap(),
        pair_keys
    );
}

// ---------------------------------------------------------------------------
// 6. End-to-end CLI tests:
//    - archive refuses counted .ktab without --drop-counts
//    - archive succeeds with --drop-counts and expands to counts = 1
//    - archive defaults --name to "sample" (zero filename stem leak)
//    - expand enforces output extensions
//    - inspect rejects crafted n_simplitigs = 1<<63 without --verify
//    - inspect without --verify -> verified: false; with --verify -> true
//    - inspect --verify rejects 1-byte-flipped .spss
// ---------------------------------------------------------------------------

#[test]
fn cli_archive_expand_inspect_drop_counts_and_no_filename_leak() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let space = KmerSpace::new(k);
    let mut rng = ChaCha8Rng::seed_from_u64(777);
    let seq = rand_dna(&mut rng, 2_500);

    let secret_stem = "arbitrary_archive_stem_77777";
    let fna_in = dir.path().join(format!("{secret_stem}.fna"));
    fs::write(&fna_in, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let (values, _) = kset::count_file(&fna_in, &space, 1).unwrap();
    let want_fnv = kset::digest(&values);

    // Write a counted .ktab with counts > 1 AND a presence-only .ktab.
    let counted_entries: Vec<(u64, u32)> = values
        .iter()
        .enumerate()
        .map(|(i, &key)| (key, if i % 3 == 0 { 12 } else { 1 }))
        .collect();
    let counted_tab = dir.path().join(format!("{secret_stem}.ktab"));
    write_ktab(
        &counted_tab,
        secret_stem,
        k,
        InputModality::Reads,
        1,
        0,
        &counted_entries,
    )
    .unwrap();

    let presence_entries: Vec<(u64, u32)> = values.iter().map(|&key| (key, 1)).collect();
    let presence_tab = dir.path().join("presence_only.ktab");
    write_ktab(
        &presence_tab,
        secret_stem,
        k,
        InputModality::Assembly,
        1,
        0,
        &presence_entries,
    )
    .unwrap();

    // 1) Archive on counted .ktab WITHOUT --drop-counts MUST FAIL cleanly!
    let refused_spss = dir.path().join("refused.spss");
    let out = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            counted_tab.to_str().unwrap(),
            "--out",
            refused_spss.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "archive must refuse counted .ktab without --drop-counts"
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("--drop-counts"),
        "expected error mentioning --drop-counts, got: {stderr}"
    );
    assert!(!refused_spss.exists());

    // 2) Archive on counted .ktab WITH --drop-counts succeeds, defaults sample
    //    to "sample" (NO filename leak!), and reports counts_dropped: true.
    let dropped_spss = dir.path().join("dropped.spss");
    let out = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            counted_tab.to_str().unwrap(),
            "--out",
            dropped_spss.to_str().unwrap(),
            "--drop-counts",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "archive --drop-counts failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(
        !stdout.contains(secret_stem),
        "archive stdout leaked input filename stem"
    );
    let arch_j: serde_json::Value = serde_json::from_str(&stdout).unwrap();
    assert_eq!(arch_j["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(arch_j["k"], k);
    assert_eq!(arch_j["modality"], "reads");
    assert_eq!(arch_j["n_kmers"], values.len() as u64);
    assert_eq!(arch_j["counts_dropped"], true);
    assert_eq!(arch_j["fnv64"], want_fnv);
    assert_eq!(arch_j["header_sha256"].as_str().unwrap().len(), 64);

    // Expanding dropped.spss to .ktab produces presence-only counts == 1.
    let exp_tab = dir.path().join("expanded.ktab");
    let out = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            dropped_spss.to_str().unwrap(),
            "--out",
            exp_tab.to_str().unwrap(),
            "--format",
            "ktab",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "expand --format ktab failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let exp_j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(exp_j["format"], "GRMKTB1");
    assert_eq!(exp_j["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(exp_j["fnv64"], want_fnv);
    let exp_reader = KtabReader::open_verified(&exp_tab).unwrap();
    assert!(exp_reader.presence_only);
    assert_eq!(exp_reader.max_count_observed, 1);
    assert_eq!(exp_reader.name, DEFAULT_SAMPLE_NAME);
    let exp_entries = exp_reader.read_all::<u64>().unwrap();
    assert!(exp_entries.iter().all(|&(_, c)| c == 1));
    assert_eq!(
        exp_entries
            .into_iter()
            .map(|(key, _)| key)
            .collect::<Vec<_>>(),
        values
    );

    // 3) Archive on presence-only .ktab succeeds WITHOUT --drop-counts.
    let pres_spss = dir.path().join("presence.spss");
    let out = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            presence_tab.to_str().unwrap(),
            "--out",
            pres_spss.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let pres_j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(pres_j["counts_dropped"], false);
    assert_eq!(pres_j["sample"], DEFAULT_SAMPLE_NAME);

    // 4) Archive directly from FASTA WITHOUT --name defaults to "sample" and
    //    never leaks the input filename stem into header or stdout.
    let fa_spss = dir.path().join("from_fa.spss");
    let out = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            fna_in.to_str().unwrap(),
            "--out",
            fa_spss.to_str().unwrap(),
            "--k",
            "31",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let fa_stdout = String::from_utf8(out.stdout).unwrap();
    assert!(!fa_stdout.contains(secret_stem));
    let fa_j: serde_json::Value = serde_json::from_str(&fa_stdout).unwrap();
    assert_eq!(fa_j["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(
        read_spss_header(&fa_spss).unwrap().name,
        DEFAULT_SAMPLE_NAME
    );

    // 5) Expand enforces output extension agreement.
    let bad_ext = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            fa_spss.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.ktab").to_str().unwrap(),
            "--format",
            "kset-v1",
        ])
        .output()
        .unwrap();
    assert!(!bad_ext.status.success());
    assert!(String::from_utf8_lossy(&bad_ext.stderr).contains("disagrees"));

    // 6) inspect WITHOUT --verify reports verified: false and no input path;
    //    inspect WITH --verify reports verified: true, fnv64, keys_sha256, sketch.
    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            dropped_spss.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let insp_no: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(insp_no["format"], "spss-archive (GRMSPS1)");
    assert_eq!(insp_no["k"], k);
    assert_eq!(insp_no["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(insp_no["verified"], false);
    assert!(insp_no["fnv64"].is_null());
    assert!(insp_no["keys_sha256"].is_null());
    assert_eq!(insp_no["header_sha256"], arch_j["header_sha256"]);
    assert!(insp_no["n_simplitigs"].as_u64().unwrap() >= 1);
    assert!(insp_no.get("path").is_none());

    let insp_file = dir.path().join("insp_verified.json");
    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            dropped_spss.to_str().unwrap(),
            "--verify",
            "--sketch",
            "8",
            "--out",
            insp_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let insp_yes: serde_json::Value =
        serde_json::from_slice(&fs::read(&insp_file).unwrap()).unwrap();
    assert_eq!(insp_yes["format"], "spss-archive (GRMSPS1)");
    assert_eq!(insp_yes["verified"], true);
    assert_eq!(insp_yes["fnv64"], want_fnv);
    assert_eq!(insp_yes["keys_sha256"].as_str().unwrap().len(), 64);
    assert_eq!(insp_yes["sketch_hex"].as_array().unwrap().len(), 8);

    // 7) 1-byte-flipped .spss MUST fail `inspect --verify` AND `expand`!
    let mut flipped = fs::read(&dropped_spss).unwrap();
    let last = flipped.len() - 1;
    flipped[last] ^= 0x01;
    let flipped_spss = dir.path().join("flipped.spss");
    fs::write(&flipped_spss, &flipped).unwrap();

    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            flipped_spss.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "inspect --verify must reject 1-byte-flipped .spss"
    );

    let out = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            flipped_spss.to_str().unwrap(),
            "--out",
            dir.path().join("should_not_exist.kset").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "expand must reject 1-byte-flipped .spss"
    );

    // 8) Crafted .spss with n_simplitigs = 1 << 63 MUST fail `inspect` even
    //    WITHOUT `--verify` (never returning exit code 0)!
    let mut crafted = fs::read(&dropped_spss).unwrap();
    crafted[24..32].copy_from_slice(&(1u64 << 63).to_le_bytes());
    let crafted_spss = dir.path().join("crafted_huge.spss");
    fs::write(&crafted_spss, &crafted).unwrap();

    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            crafted_spss.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "inspect without --verify must reject n_simplitigs = 1<<63"
    );
}

// ---------------------------------------------------------------------------
// 7. Regression for F220-M1: valid-SHA-256 crafted k = 64 all-A and periodic
//    simplitig bombs (including the exact 40 MB / 160,000,000-base repro)
//    must fail cleanly on duplicate k-mer in < 1 s with low RAM (zero SIGABRT).
// ---------------------------------------------------------------------------

fn put_uleb_test(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn write_crafted_single_simplitig_spss(path: &Path, k: usize, total_bases: u64, fill_byte: u8) {
    let n_kmers = total_bases - (k as u64 - 1);
    let n_simplitigs = 1u64;
    let name = b"sample";
    let mut len_bytes = Vec::new();
    put_uleb_test(&mut len_bytes, total_bases - k as u64);
    let lengths_byte_len = len_bytes.len() as u64;
    let packed_len = total_bases.div_ceil(4) as usize;

    let mut prefix = [0u8; SPSS_DIGEST_START];
    prefix[0..8].copy_from_slice(MAGIC_SPSS1);
    prefix[8] = k as u8;
    prefix[9] = InputModality::Assembly.as_byte();
    prefix[12..16].copy_from_slice(&(name.len() as u32).to_le_bytes());
    prefix[16..24].copy_from_slice(&n_kmers.to_le_bytes());
    prefix[24..32].copy_from_slice(&n_simplitigs.to_le_bytes());
    prefix[32..40].copy_from_slice(&total_bases.to_le_bytes());
    prefix[40..48].copy_from_slice(&0u64.to_le_bytes());

    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&prefix);
    sha.update(name);
    sha.update(&lengths_byte_len.to_le_bytes());
    sha.update(&len_bytes);

    let mut f = OpenOptions::new()
        .create(true)
        .truncate(true)
        .read(true)
        .write(true)
        .open(path)
        .unwrap();
    f.write_all(&prefix).unwrap();
    f.write_all(&[0u8; 32]).unwrap();
    f.write_all(name).unwrap();
    f.write_all(&lengths_byte_len.to_le_bytes()).unwrap();
    f.write_all(&len_bytes).unwrap();

    let chunk = [fill_byte; 64 * 1024];
    let mut rem = packed_len;
    while rem > 0 {
        let take = rem.min(chunk.len());
        let slice = &chunk[..take];
        sha.update(slice);
        f.write_all(slice).unwrap();
        rem -= take;
    }
    let digest = sha.finish();
    f.write_all_at(digest.as_ref(), SPSS_DIGEST_START as u64)
        .unwrap();
    f.flush().unwrap();
}

#[test]
fn crafted_homopolymer_and_periodic_spss_bombs_fail_fast_without_oom() {
    let dir = tempfile::tempdir().unwrap();

    // 1) Small valid-SHA-256 k = 64 all-A simplitig (100 bases -> 37 duplicate k-mers).
    let small_bomb = dir.path().join("bomb_small_k64.spss");
    write_crafted_single_simplitig_spss(&small_bomb, 64, 100, 0x00);

    // 2) Exact F220-M1 repro: 40 MB valid-SHA-256 k = 64 all-A simplitig
    //    (160,000,000 bases, 159,999,937 k-mers -> 40,000,098 bytes on disk).
    let huge_bomb = dir.path().join("bomb_160m_k64.spss");
    write_crafted_single_simplitig_spss(&huge_bomb, 64, 160_000_000, 0x00);
    assert_eq!(fs::metadata(&huge_bomb).unwrap().len(), 40_000_098);

    // 3) Valid-SHA-256 k = 64 period-2 ACAC... simplitig (4,000,000 bases;
    //    packed byte 0b01_00_01_00 = 0x44 repeats A,C,A,C).
    let periodic_bomb = dir.path().join("bomb_periodic_k64.spss");
    write_crafted_single_simplitig_spss(&periodic_bomb, 64, 4_000_000, 0x44);

    for (label, bomb) in [
        ("small_all_a", &small_bomb),
        ("huge_160m_all_a", &huge_bomb),
        ("periodic_ac_4m", &periodic_bomb),
    ] {
        let t0 = Instant::now();
        let err = expand_spss_keys::<u128>(bomb).unwrap_err();
        let dt = t0.elapsed();
        assert!(
            format!("{err:#}").contains("duplicate k-mer"),
            "{label}: expected duplicate k-mer error from expand_spss_keys, got: {err:#}"
        );
        assert!(
            dt.as_secs_f64() < 1.0,
            "{label}: expand_spss_keys took {:.3}s (expected < 1.0s)",
            dt.as_secs_f64()
        );

        let t0 = Instant::now();
        let err = verify_spss(bomb).unwrap_err();
        let dt = t0.elapsed();
        assert!(
            format!("{err:#}").contains("duplicate k-mer"),
            "{label}: expected duplicate k-mer error from verify_spss, got: {err:#}"
        );
        assert!(
            dt.as_secs_f64() < 1.0,
            "{label}: verify_spss took {:.3}s (expected < 1.0s)",
            dt.as_secs_f64()
        );

        let out_grk = dir.path().join(format!("{label}.grk"));
        let t0 = Instant::now();
        let out = grm_bin()
            .args([
                "kcount",
                "expand",
                "--input",
                bomb.to_str().unwrap(),
                "--out",
                out_grk.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        let dt = t0.elapsed();
        assert_eq!(
            out.status.code(),
            Some(1),
            "{label}: expand CLI must exit cleanly with status 1 (not signal), got {:?}",
            out.status
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("duplicate k-mer"),
            "{label}: expand stderr missing duplicate k-mer: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            !out_grk.exists(),
            "{label}: expand must not leave output file"
        );
        assert!(
            dt.as_secs_f64() < 1.0,
            "{label}: expand CLI took {:.3}s (expected < 1.0s)",
            dt.as_secs_f64()
        );

        let t0 = Instant::now();
        let out = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                bomb.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        let dt = t0.elapsed();
        assert_eq!(
            out.status.code(),
            Some(1),
            "{label}: inspect --verify must exit cleanly with status 1, got {:?}",
            out.status
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("duplicate k-mer"),
            "{label}: inspect --verify stderr missing duplicate k-mer: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            dt.as_secs_f64() < 1.0,
            "{label}: inspect --verify took {:.3}s (expected < 1.0s)",
            dt.as_secs_f64()
        );
    }
}

// ---------------------------------------------------------------------------
// 8. Follow-up regressions (F220-F1, F220-F2, F220-F4):
//    - `grm kcount archive` rejects non-`.spss` output extensions
//    - `grm kcount inspect file.spss --sketch <S>` without `--verify` verifies
//      SHA-256 and returns the exact sketch with `verified: false`, while
//      header-only `inspect` compares no digest and returns `verified: false`
//    - non-presence_only `.ktab` with all counts == 1 still triggers the
//      header `--drop-counts` guard
// ---------------------------------------------------------------------------

#[test]
fn cli_archive_extension_non_po_ktab_guard_and_inspect_sketch_parity() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let space = KmerSpace::new(k);
    let mut rng = ChaCha8Rng::seed_from_u64(220_021);
    let seq = rand_dna(&mut rng, 1_500);

    let fna = dir.path().join("sample.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    let (values, _) = kset::count_file(&fna, &space, 1).unwrap();

    // 1) F220-F1: archive refuses non-.spss extensions both via CLI and library.
    for bad_name in ["wrong.kset", "wrong.grk", "wrong.ktab", "no_extension"] {
        let bad_out = dir.path().join(bad_name);
        let out = grm_bin()
            .args([
                "kcount",
                "archive",
                "--input",
                fna.to_str().unwrap(),
                "--out",
                bad_out.to_str().unwrap(),
                "--k",
                "21",
            ])
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "archive CLI must refuse non-.spss output {bad_name}"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("disagrees") && stderr.contains(".spss"),
            "archive bad-extension stderr for {bad_name} unexpected: {stderr}"
        );
        assert!(!bad_out.exists(), "archive must not create {bad_name}");
    }
    assert!(
        write_spss_from_mixed::<u64>(
            &dir.path().join("lib_bad.kset"),
            "sample",
            k,
            InputModality::Assembly,
            &values,
        )
        .is_err()
    );

    // 2) F220-F2: inspect .spss --sketch <S> without --verify matches .grk sketch
    //    with verified: false, rejects 1-byte-flipped .spss, while header-only
    //    inspect compares no digest and returns verified: false.
    let spss = dir.path().join("valid.spss");
    archive_from_fasta(&fna, &spss, k, "sample", InputModality::Assembly).unwrap();
    let grk = dir.path().join("valid.grk");
    expand_to_gr(&spss, &grk).unwrap();

    let grk_sketch_out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            grk.to_str().unwrap(),
            "--sketch",
            "8",
        ])
        .output()
        .unwrap();
    assert!(grk_sketch_out.status.success());
    let grk_j: serde_json::Value = serde_json::from_slice(&grk_sketch_out.stdout).unwrap();
    assert_eq!(grk_j["verified"], false);

    let spss_sketch_out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            spss.to_str().unwrap(),
            "--sketch",
            "8",
        ])
        .output()
        .unwrap();
    assert!(
        spss_sketch_out.status.success(),
        "inspect .spss --sketch failed: {}",
        String::from_utf8_lossy(&spss_sketch_out.stderr)
    );
    let spss_j: serde_json::Value = serde_json::from_slice(&spss_sketch_out.stdout).unwrap();
    assert_eq!(spss_j["verified"], false);
    assert!(spss_j["fnv64"].is_null());
    assert!(spss_j["keys_sha256"].is_null());
    assert_eq!(spss_j["sketch_hex"], grk_j["sketch_hex"]);
    assert_eq!(spss_j["sketch_hex"].as_array().unwrap().len(), 8);

    // Flip 1 packed-base byte in the body:
    // - header-only `inspect` compares no digest -> succeeds with verified: false
    // - `inspect --sketch 8` verifies SHA-256 -> fails cleanly
    // - `inspect --verify` verifies SHA-256 -> fails cleanly
    let mut body_flipped = fs::read(&spss).unwrap();
    let last = body_flipped.len() - 1;
    body_flipped[last] ^= 0x01;
    let body_flipped_path = dir.path().join("body_flipped.spss");
    fs::write(&body_flipped_path, &body_flipped).unwrap();

    let header_only = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            body_flipped_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        header_only.status.success(),
        "header-only inspect should read header without comparing body digest"
    );
    let ho_j: serde_json::Value = serde_json::from_slice(&header_only.stdout).unwrap();
    assert_eq!(ho_j["verified"], false);
    assert!(ho_j["sketch_hex"].is_null());
    assert!(ho_j["fnv64"].is_null());
    assert!(ho_j["keys_sha256"].is_null());

    let flipped_sketch = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            body_flipped_path.to_str().unwrap(),
            "--sketch",
            "8",
        ])
        .output()
        .unwrap();
    assert!(
        !flipped_sketch.status.success(),
        "inspect --sketch must reject 1-byte-flipped .spss"
    );

    // 3) F220-F4: non-presence_only .ktab whose decoded counts are all 1
    //    must still be refused by the header --drop-counts guard (kills M220-05).
    let mut bucket_counts = [0u32; BUCKETS];
    let mut key_payloads = vec![Vec::new(); BUCKETS];
    let mut count_payloads = vec![Vec::new(); BUCKETS];
    let mut i = 0usize;
    for b in 0..BUCKETS {
        let start = i;
        while i < values.len() && values[i].bucket_of(k, BUCKET_BITS) == b {
            i += 1;
        }
        let slice = &values[start..i];
        bucket_counts[b] = slice.len() as u32;
        encode_bucket_keys(k, b, slice, &mut key_payloads[b]);
        let ones = vec![1u32; slice.len()];
        encode_bucket_counts(&ones, &mut count_payloads[b]);
    }
    let non_po_tab = dir.path().join("non_po_all_ones.ktab");
    let meta = KtabWriteMeta {
        name: "sample",
        k,
        modality: InputModality::Reads,
        min_count: 1,
        max_count_observed: 1,
        saturated_counts: 0,
        presence_only: false,
    };
    write_ktab_from_buckets(
        &non_po_tab,
        &meta,
        &bucket_counts,
        &key_payloads,
        &count_payloads,
    )
    .unwrap();
    let r = KtabReader::open(&non_po_tab).unwrap();
    assert!(!r.presence_only);
    assert_eq!(r.max_count_observed, 1);

    let refused = archive_from_table(
        &non_po_tab,
        &dir.path().join("non_po_refused.spss"),
        "sample",
        None,
        false,
        false,
    );
    assert!(
        refused.is_err(),
        "non-presence_only .ktab with all-1 counts must require --drop-counts"
    );
    assert!(format!("{:#}", refused.unwrap_err()).contains("--drop-counts"));

    let allowed = archive_from_table(
        &non_po_tab,
        &dir.path().join("non_po_allowed.spss"),
        "sample",
        None,
        true,
        false,
    )
    .unwrap();
    assert!(!allowed.counts_dropped);
    assert_eq!(allowed.n_kmers as usize, values.len());
}

#[test]
fn cli_inspect_sketch_zero_and_expand_deferred_parent_dir() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(220_099);
    let seq = rand_dna(&mut rng, 1_000);
    let fna = dir.path().join("sample.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss = dir.path().join("valid.spss");
    let arch = archive_from_fasta(&fna, &spss, 31, "sample", InputModality::Assembly).unwrap();

    // 1) `inspect --sketch 0` without `--verify`: verified: false, empty sketch_hex,
    //    exact archive_bytes reported as file_bytes.
    let out0 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            spss.to_str().unwrap(),
            "--sketch",
            "0",
        ])
        .output()
        .unwrap();
    assert!(
        out0.status.success(),
        "inspect --sketch 0 failed: {}",
        String::from_utf8_lossy(&out0.stderr)
    );
    let j0: serde_json::Value = serde_json::from_slice(&out0.stdout).unwrap();
    assert_eq!(j0["verified"], false);
    assert_eq!(j0["file_bytes"], arch.archive_bytes);
    assert_eq!(j0["sketch_hex"].as_array().unwrap().len(), 0);
    assert!(j0["fnv64"].is_null());
    assert!(j0["keys_sha256"].is_null());

    // 2) Corrupted body fails `inspect --sketch 0` and fails `expand` to `.grk`/`.ktab`/`.kset`
    //    without creating missing output parent directories (F220-F2).
    let mut bad = fs::read(&spss).unwrap();
    let last = bad.len() - 1;
    bad[last] ^= 0x01;
    let bad_spss = dir.path().join("bad.spss");
    fs::write(&bad_spss, &bad).unwrap();

    let bad_sk0 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            bad_spss.to_str().unwrap(),
            "--sketch",
            "0",
        ])
        .output()
        .unwrap();
    assert!(
        !bad_sk0.status.success(),
        "inspect --sketch 0 must reject body-corrupted .spss"
    );

    for (subdir, file) in [
        ("no_grk_dir", "out.grk"),
        ("no_ktab_dir", "out.ktab"),
        ("no_v1_dir", "out.kset"),
    ] {
        let out_path = dir.path().join(subdir).join("nested").join(file);
        let res = grm_bin()
            .args([
                "kcount",
                "expand",
                "--input",
                bad_spss.to_str().unwrap(),
                "--out",
                out_path.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "expand CLI must reject corrupted .spss for {file}"
        );
        assert!(
            !dir.path().join(subdir).exists(),
            "expand CLI must not create parent dir {subdir} on invalid .spss"
        );
    }
}

// ---------------------------------------------------------------------------
// 9. Ruling 125 fault-killing and code-fix integration tests:
//    - S13: extra length byte with valid fnv64 AND valid SHA-256
//    - S20: separated duplicate k-mer in the same bucket with valid fnv64 & SHA-256
//    - S24: per-bucket count==2 guard when header lies max_count_observed==1
//    - S25 + Fix 1: .kset v1 requires --allow-unchecked-kset and validates all keys
//    - S26: archive rejects disagreeing --k on table inputs
//    - S29: inspect --sketch clamped to n_kmers without OOM
//    - Fix 3: CLI archive rejects mixed FASTA/FASTQ in all orders and handles multi-member .gz
// ---------------------------------------------------------------------------

fn write_raw_kset_v1(path: &Path, k: usize, name: &str, bucket_gaps: &[(usize, Vec<u64>)]) {
    let mut per_bucket: Vec<Vec<u64>> = vec![Vec::new(); BUCKETS];
    for (b, gaps) in bucket_gaps {
        per_bucket[*b].extend_from_slice(gaps);
    }
    let mut offsets = vec![0u64; BUCKETS + 1];
    let mut counts = vec![0u32; BUCKETS];
    let mut data = Vec::new();
    let mut n_kmers = 0u64;
    for b in 0..BUCKETS {
        offsets[b] = data.len() as u64;
        counts[b] = per_bucket[b].len() as u32;
        n_kmers += per_bucket[b].len() as u64;
        for &g in &per_bucket[b] {
            put_uleb_test(&mut data, g);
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
    for o in &offsets {
        raw.extend_from_slice(&o.to_le_bytes());
    }
    for c in &counts {
        raw.extend_from_slice(&c.to_le_bytes());
    }
    raw.extend_from_slice(&data);
    fs::write(path, raw).unwrap();
}

#[test]
fn rehashed_spss_extra_length_byte_with_valid_fnv64_and_sha256_fails() {
    let dir = tempfile::tempdir().unwrap();
    let space5 = KmerSpace64::new(5);
    let m_a = space5.mix(space5.canonical("AAAAA").unwrap());
    let valid_fnv = u64::from_str_radix(&kset::digest(&[m_a]), 16).unwrap();

    // Valid k = 5 archive for AAAAA, valid fnv64, valid zero-padded bases,
    // valid rehashed SHA-256, but lengths_byte_len = 2 with an extra trailing
    // byte [0, 0] after the single excess-length byte.
    let mut bad = Vec::new();
    bad.extend_from_slice(MAGIC_SPSS1);
    bad.push(5); // k
    bad.push(InputModality::Assembly.as_byte());
    bad.extend_from_slice(&[0, 0]);
    bad.extend_from_slice(&2u32.to_le_bytes()); // name "ok"
    bad.extend_from_slice(&1u64.to_le_bytes()); // n_kmers = 1
    bad.extend_from_slice(&1u64.to_le_bytes()); // n_simplitigs = 1
    bad.extend_from_slice(&5u64.to_le_bytes()); // total_bases = 5
    bad.extend_from_slice(&valid_fnv.to_le_bytes()); // matching fnv64!
    bad.extend_from_slice(&[0u8; 32]); // digest placeholder
    bad.extend_from_slice(b"ok");
    bad.extend_from_slice(&2u64.to_le_bytes()); // lengths_byte_len = 2 (1 extra byte)
    bad.extend_from_slice(&[0u8, 0u8]);
    bad.extend_from_slice(&[0u8, 0u8]); // 5 'A' bases + 0 padding
    rehash_spss(&mut bad);

    let p = dir.path().join("extra_len_byte_valid_fnv.spss");
    fs::write(&p, &bad).unwrap();
    assert!(read_spss_header(&p).is_ok());
    assert!(expand_spss_keys::<u64>(&p).is_err());
    assert!(verify_spss(&p).is_err());

    let exp_out = dir.path().join("should_not_expand.grk");
    let exp = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            p.to_str().unwrap(),
            "--out",
            exp_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(exp.status.code(), Some(1));
    assert!(!exp_out.exists());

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
    assert_eq!(insp.status.code(), Some(1));
}

#[test]
fn rehashed_spss_separated_same_bucket_duplicate_with_valid_fnv64_fails() {
    let dir = tempfile::tempdir().unwrap();
    let k = 7usize;
    let space7 = KmerSpace64::new(k);

    // Find two distinct canonical k = 7 k-mers landing in the SAME bucket b.
    let mut by_bucket: Vec<Vec<(u64, u64)>> = vec![Vec::new(); BUCKETS];
    let mut pair = None;
    for raw in 0u64..(1u64 << (2 * k)) {
        if raw <= space7.reverse_complement(raw) {
            let m = space7.mix(raw);
            let b = m.bucket_of(k, BUCKET_BITS);
            by_bucket[b].push((raw, m));
            if by_bucket[b].len() == 2 {
                pair = Some((by_bucket[b][0], by_bucket[b][1]));
                break;
            }
        }
    }
    let ((raw_a, m_a), (raw_b, m_b)) = pair.expect("expected two canonical k=7 keys in one bucket");
    assert_ne!(raw_a, raw_b);
    assert_eq!(m_a.bucket_of(k, BUCKET_BITS), m_b.bucket_of(k, BUCKET_BITS));

    // Encode three length-7 simplitigs [raw_a, raw_b, raw_a]:
    // neither prev_canon nor bucket.last() catches the duplicate raw_a because
    // raw_b lands in the SAME bucket between the two occurrences of raw_a!
    let mut sorted_dup = vec![m_a, m_b, m_a];
    sorted_dup.sort_unstable();
    let valid_fnv = u64::from_str_radix(&kset::digest(&sorted_dup), 16).unwrap();

    let mut packed = Vec::new();
    let mut blen = 0usize;
    for raw in [raw_a, raw_b, raw_a] {
        for i in (0..k).rev() {
            let c = ((raw >> (2 * i)) & 3) as u8;
            let shift = (blen & 3) * 2;
            if shift == 0 {
                packed.push(c);
            } else if let Some(last) = packed.last_mut() {
                *last |= c << shift;
            }
            blen += 1;
        }
    }
    assert_eq!(blen, 21);
    assert_eq!(packed.len(), 6);

    let mut dup = Vec::new();
    dup.extend_from_slice(MAGIC_SPSS1);
    dup.push(k as u8);
    dup.push(InputModality::Assembly.as_byte());
    dup.extend_from_slice(&[0, 0]);
    dup.extend_from_slice(&2u32.to_le_bytes()); // name "ok"
    dup.extend_from_slice(&3u64.to_le_bytes()); // n_kmers = 3
    dup.extend_from_slice(&3u64.to_le_bytes()); // n_simplitigs = 3
    dup.extend_from_slice(&21u64.to_le_bytes()); // total_bases = 3 + 6*3 = 21
    dup.extend_from_slice(&valid_fnv.to_le_bytes()); // matching fnv64 over multiset!
    dup.extend_from_slice(&[0u8; 32]); // digest placeholder
    dup.extend_from_slice(b"ok");
    dup.extend_from_slice(&3u64.to_le_bytes()); // lengths_byte_len = 3
    dup.extend_from_slice(&[0u8, 0u8, 0u8]); // three length-7 simplitigs
    dup.extend_from_slice(&packed);
    rehash_spss(&mut dup);

    let p = dir.path().join("separated_bucket_dup.spss");
    fs::write(&p, &dup).unwrap();
    assert!(read_spss_header(&p).is_ok());

    let err = expand_spss_keys::<u64>(&p).unwrap_err();
    assert!(
        format!("{err:#}").contains("duplicate k-mer"),
        "expected duplicate k-mer error, got: {err:#}"
    );
    assert!(verify_spss(&p).is_err());

    let exp_out = dir.path().join("dup_out.grk");
    let exp = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            p.to_str().unwrap(),
            "--out",
            exp_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(exp.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&exp.stderr).contains("duplicate k-mer"));
    assert!(!exp_out.exists());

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
    assert_eq!(insp.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&insp.stderr).contains("duplicate k-mer"));
}

#[test]
fn archive_bucket_count_guard_catches_count_two_with_lying_header_max_one() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(125_024);

    // Helper: patch GRMKTB1 header max_count_observed ([20..24]) to 1 and rehash
    // the 32-byte SHA-256 digest slot ([48..80]) over [..48] || [80..].
    let lie_max_count_to_one = |path: &Path| {
        let mut raw = fs::read(path).unwrap();
        raw[20..24].copy_from_slice(&1u32.to_le_bytes());
        let mut sha = Sha256Context::new(&SHA256);
        sha.update(&raw[..48]);
        sha.update(&raw[80..]);
        raw[48..80].copy_from_slice(sha.finish().as_ref());
        fs::write(path, raw).unwrap();
        let r = KtabReader::open(path).unwrap();
        assert!(!r.presence_only);
        assert_eq!(r.max_count_observed, 1);
    };

    // 1) u64 path (k = 31): craft a non-presence-only .ktab whose header claims
    //    max_count_observed = 1, while actual bucket counts contain 1 and 2.
    let seq31 = rand_dna(&mut rng, 120);
    let space31 = KmerSpace64::new(31);
    let mut keys31 = Vec::new();
    space31.for_each_canonical(&seq31, |x| keys31.push(space31.mix(x)));
    keys31.sort_unstable();
    keys31.dedup();
    keys31.truncate(12);
    let entries31: Vec<(u64, u32)> = keys31
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, if i % 2 == 1 { 2 } else { 1 }))
        .collect();
    let lying31 = dir.path().join("lying_max1_k31.ktab");
    write_ktab(
        &lying31,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &entries31,
    )
    .unwrap();
    lie_max_count_to_one(&lying31);

    // Without --drop-counts: CLI and library must refuse.
    let refused31 = dir.path().join("refused31.spss");
    let out_no = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            lying31.to_str().unwrap(),
            "--out",
            refused31.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!out_no.status.success());
    assert!(String::from_utf8_lossy(&out_no.stderr).contains("--drop-counts"));
    assert!(!refused31.exists());
    assert!(archive_from_table(&lying31, &refused31, "sample", None, false, false).is_err());

    // With --drop-counts: CLI and library must succeed AND report counts_dropped = true
    // (proving the per-bucket `c > 1` check caught count 2 despite header max_count_observed == 1).
    let ok31 = dir.path().join("dropped31.spss");
    let out_yes = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            lying31.to_str().unwrap(),
            "--out",
            ok31.to_str().unwrap(),
            "--drop-counts",
        ])
        .output()
        .unwrap();
    assert!(
        out_yes.status.success(),
        "archive --drop-counts failed: {}",
        String::from_utf8_lossy(&out_yes.stderr)
    );
    let j31: serde_json::Value = serde_json::from_slice(&out_yes.stdout).unwrap();
    assert_eq!(
        j31["counts_dropped"], true,
        "bucket guard must detect count 2 even when header max_count_observed == 1"
    );

    // 2) u128 path (k = 61): same check on wide keys.
    let seq61 = rand_dna(&mut rng, 150);
    let space61 = KmerSpace128::new(61);
    let mut keys61 = Vec::new();
    space61.for_each_canonical(&seq61, |x| keys61.push(space61.mix(x)));
    keys61.sort_unstable();
    keys61.dedup();
    keys61.truncate(12);
    let entries61: Vec<(u128, u32)> = keys61
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, if i % 2 == 1 { 2 } else { 1 }))
        .collect();
    let lying61 = dir.path().join("lying_max1_k61.ktab");
    write_ktab(
        &lying61,
        "sample",
        61,
        InputModality::Reads,
        1,
        0,
        &entries61,
    )
    .unwrap();
    lie_max_count_to_one(&lying61);

    let ok61 = dir.path().join("dropped61.spss");
    let sum61 = archive_from_table(&lying61, &ok61, "sample", None, true, false).unwrap();
    assert!(
        sum61.counts_dropped,
        "u128 bucket guard must detect count 2 even when header max_count_observed == 1"
    );
}

#[test]
fn cli_archive_unchecked_kset_v1_flag_validation_and_round_trip() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let space = KmerSpace::new(k);
    let mut rng = ChaCha8Rng::seed_from_u64(125_025);
    let seq = rand_dna(&mut rng, 1_500);
    let fna = dir.path().join("v1_src.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let (values, _) = kset::count_file(&fna, &space, 1).unwrap();
    let v1_path = dir.path().join("valid_v1.kset");
    kset::write(&v1_path, DEFAULT_SAMPLE_NAME, &space, &values).unwrap();
    let want_v1_bytes = fs::read(&v1_path).unwrap();

    // 1) Refused WITHOUT --allow-unchecked-kset (CLI, archive_auto, archive_from_table).
    let refused = dir.path().join("v1_refused.spss");
    let out_no = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            v1_path.to_str().unwrap(),
            "--out",
            refused.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(out_no.status.code(), Some(1));
    let stderr_no = String::from_utf8_lossy(&out_no.stderr);
    assert!(
        stderr_no.contains("--allow-unchecked-kset") && stderr_no.contains("checksum"),
        "expected unchecked kset refusal error, got: {stderr_no}"
    );
    assert!(!refused.exists());
    assert!(archive_auto(&v1_path, &refused, None, "sample", None, false, false).is_err());
    assert!(archive_from_table(&v1_path, &refused, "sample", None, false, false).is_err());

    // 2) Accepted WITH --allow-unchecked-kset via CLI (also kills S25: .kset v1 taken as table)
    //    and expands back byte-for-byte to the original .kset v1.
    let ok_spss = dir.path().join("v1_ok.spss");
    let out_yes = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            v1_path.to_str().unwrap(),
            "--out",
            ok_spss.to_str().unwrap(),
            "--allow-unchecked-kset",
        ])
        .output()
        .unwrap();
    assert!(
        out_yes.status.success(),
        "archive --allow-unchecked-kset failed: {}",
        String::from_utf8_lossy(&out_yes.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&out_yes.stdout).unwrap();
    assert_eq!(j["k"], k);
    assert_eq!(j["n_kmers"], values.len() as u64);
    assert_eq!(j["fnv64"], kset::digest(&values));

    let rebuilt = dir.path().join("v1_rebuilt.kset");
    let exp = grm_bin()
        .args([
            "kcount",
            "expand",
            "--input",
            ok_spss.to_str().unwrap(),
            "--out",
            rebuilt.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(exp.status.success());
    assert_eq!(fs::read(&rebuilt).unwrap(), want_v1_bytes);

    // 3) Damaged .kset v1 files MUST be rejected even WITH --allow-unchecked-kset:
    //    (a) non-canonical key, (b) >= 4^k key, (c) wrong-bucket key, (d) unsorted/duplicate key.
    let space21 = KmerSpace64::new(k);

    let nc_mixed = space21.mix(space21.mask()); // T...T is non-canonical
    let nc_b = nc_mixed.bucket_of(k, BUCKET_BITS);
    let nc_gap = nc_mixed - u64::bucket_floor(nc_b, k, BUCKET_BITS);
    let bad_nc = dir.path().join("bad_noncanon.kset");
    write_raw_kset_v1(&bad_nc, k, "sample", &[(nc_b, vec![nc_gap])]);

    let bucket_span = 1u64 << (2 * k as u32 - BUCKET_BITS);
    let bad_oob = dir.path().join("bad_oob.kset");
    write_raw_kset_v1(&bad_oob, k, "sample", &[(BUCKETS - 1, vec![bucket_span])]);

    let bad_bucket = dir.path().join("bad_wrong_bucket.kset");
    write_raw_kset_v1(&bad_bucket, k, "sample", &[(0, vec![bucket_span])]);

    let c0_mixed = space21.mix(0); // A...A is canonical
    let c0_b = c0_mixed.bucket_of(k, BUCKET_BITS);
    let c0_gap = c0_mixed - u64::bucket_floor(c0_b, k, BUCKET_BITS);
    let bad_unsorted = dir.path().join("bad_unsorted.kset");
    write_raw_kset_v1(&bad_unsorted, k, "sample", &[(c0_b, vec![c0_gap, 0])]);

    for (label, bad_path, expect_substrs) in [
        (
            "non_canonical",
            &bad_nc,
            &["unchecked .kset v1", "non-canonical"][..],
        ),
        ("oob_ge_4k", &bad_oob, &[][..]),
        ("wrong_bucket", &bad_bucket, &[][..]),
        ("unsorted_dup", &bad_unsorted, &[][..]),
    ] {
        let out_spss = dir.path().join(format!("{label}.spss"));
        let res = grm_bin()
            .args([
                "kcount",
                "archive",
                "--input",
                bad_path.to_str().unwrap(),
                "--out",
                out_spss.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "damaged .kset v1 ({label}) must fail even with --allow-unchecked-kset"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        for &sub in expect_substrs {
            assert!(
                stderr.contains(sub),
                "{label}: expected {sub:?} in stderr, got: {stderr}"
            );
        }
        assert!(!out_spss.exists());
        let lib_err =
            archive_from_table(bad_path, &out_spss, "sample", None, false, true).unwrap_err();
        let lib_msg = format!("{lib_err:#}");
        for &sub in expect_substrs {
            assert!(
                lib_msg.contains(sub),
                "{label}: expected {sub:?} in library err, got: {lib_msg}"
            );
        }
    }
}

#[test]
fn cli_archive_unchecked_kset_v1_accepts_even_k_palindrome() {
    use grm::kcount::key::reverse_complement_u64;

    let dir = tempfile::tempdir().unwrap();
    for k in [6usize, 8usize] {
        let space = KmerSpace::new(k);
        let space64 = KmerSpace64::new(k);
        let half_bits = k as u32;
        let half_mask = (1u64 << half_bits) - 1;
        let half = 0x1b_u64 & half_mask;
        let pal_raw = (half << half_bits) | reverse_complement_u64(half, k / 2);
        assert_eq!(pal_raw, space64.reverse_complement(pal_raw));

        let mut mixed = vec![space64.mix(0u64), space64.mix(pal_raw)];
        mixed.sort_unstable();
        mixed.dedup();

        let v1_path = dir.path().join(format!("pal_k{k}.kset"));
        kset::write(&v1_path, DEFAULT_SAMPLE_NAME, &space, &mixed).unwrap();
        let want_v1_bytes = fs::read(&v1_path).unwrap();

        let out_spss = dir.path().join(format!("pal_k{k}.spss"));
        let res = grm_bin()
            .args([
                "kcount",
                "archive",
                "--input",
                v1_path.to_str().unwrap(),
                "--out",
                out_spss.to_str().unwrap(),
                "--allow-unchecked-kset",
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "even-k={k} palindrome .kset v1 archive failed: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        let j: serde_json::Value = serde_json::from_slice(&res.stdout).unwrap();
        assert_eq!(j["k"], k);
        assert_eq!(j["n_kmers"], mixed.len() as u64);
        assert_eq!(j["fnv64"], kset::digest(&mixed));

        let rebuilt = dir.path().join(format!("pal_k{k}_rebuilt.kset"));
        let exp = grm_bin()
            .args([
                "kcount",
                "expand",
                "--input",
                out_spss.to_str().unwrap(),
                "--out",
                rebuilt.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(exp.status.success());
        assert_eq!(fs::read(&rebuilt).unwrap(), want_v1_bytes);

        let lib_spss = dir.path().join(format!("pal_k{k}_lib.spss"));
        archive_from_table(&v1_path, &lib_spss, "sample", None, false, true).unwrap();
        let (_, got) = expand_spss_keys::<u64>(&lib_spss).unwrap();
        assert_eq!(got, mixed);
    }
}

#[test]
fn cli_archive_refuses_output_and_part_same_file_as_input() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let seq = [
        b"ACGT".as_slice(),
        b"CCGG",
        b"TTAA",
        b"GGCC",
        b"ACGT",
        b"TGCA",
        b"AACC",
        b"GGTT",
        b"CCAA",
    ]
    .concat(); // 36 bp
    let fasta_bytes = [b">c1\n".as_slice(), &seq, b"\n"].concat();

    // Also build a valid .grk table to exercise the table-input archive path.
    let space21 = KmerSpace64::new(21);
    let mut keys21 = Vec::new();
    space21.for_each_canonical(&seq, |x| keys21.push(space21.mix(x)));
    keys21.sort_unstable();
    keys21.dedup();
    let grk_seed = dir.path().join("seed.grk");
    write_gr_kset(&grk_seed, "sample", 21, InputModality::Assembly, &keys21).unwrap();
    let grk_bytes = fs::read(&grk_seed).unwrap();

    for (kind, payload, is_table) in [
        ("fasta", fasta_bytes.as_slice(), false),
        ("grk", grk_bytes.as_slice(), true),
    ] {
        let root = dir.path().join(kind);
        fs::create_dir_all(&root).unwrap();

        // 1) Same path: x.spss -> x.spss
        let c1 = root.join("c1_same");
        fs::create_dir_all(&c1).unwrap();
        let f1 = c1.join("x.spss");
        fs::write(&f1, payload).unwrap();

        // 2) ./x: x.spss -> ./x.spss
        let c2 = root.join("c2_dot");
        fs::create_dir_all(&c2).unwrap();
        let f2 = c2.join("x.spss");
        fs::write(&f2, payload).unwrap();

        // 3) sub/..: x.spss -> sub/../x.spss
        let c3 = root.join("c3_sub_dotdot");
        fs::create_dir_all(c3.join("sub")).unwrap();
        let f3 = c3.join("x.spss");
        fs::write(&f3, payload).unwrap();

        // 4) Linked directory then ..: real/x.spss -> link/../x.spss where link -> real/child
        let c4 = root.join("c4_link_dotdot");
        fs::create_dir_all(c4.join("real/child")).unwrap();
        let f4 = c4.join("real/x.spss");
        fs::write(&f4, payload).unwrap();
        symlink(c4.join("real/child"), c4.join("link")).unwrap();

        // 5) Input that links to output path: in_link -> x.spss with --input in_link --out x.spss
        let c5 = root.join("c5_in_link");
        fs::create_dir_all(&c5).unwrap();
        let f5 = c5.join("x.spss");
        fs::write(&f5, payload).unwrap();
        symlink(&f5, c5.join("in_link")).unwrap();

        // 6) Input named x.spss.part: --input x.spss.part --out x.spss
        let c6 = root.join("c6_part");
        fs::create_dir_all(&c6).unwrap();
        let f6 = c6.join("x.spss.part");
        fs::write(&f6, payload).unwrap();

        struct SameFileCase<'a> {
            label: &'a str,
            workdir: &'a Path,
            inp_arg: &'a str,
            out_arg: &'a str,
            backing_file: &'a Path,
            absent_out: Option<&'a Path>,
        }

        let out6 = c6.join("x.spss");
        let cases = [
            SameFileCase {
                label: "same_path",
                workdir: &c1,
                inp_arg: "x.spss",
                out_arg: "x.spss",
                backing_file: &f1,
                absent_out: None,
            },
            SameFileCase {
                label: "dot_slash",
                workdir: &c2,
                inp_arg: "x.spss",
                out_arg: "./x.spss",
                backing_file: &f2,
                absent_out: None,
            },
            SameFileCase {
                label: "sub_dotdot",
                workdir: &c3,
                inp_arg: "x.spss",
                out_arg: "sub/../x.spss",
                backing_file: &f3,
                absent_out: None,
            },
            SameFileCase {
                label: "link_dotdot",
                workdir: &c4,
                inp_arg: "real/x.spss",
                out_arg: "link/../x.spss",
                backing_file: &f4,
                absent_out: None,
            },
            SameFileCase {
                label: "in_link",
                workdir: &c5,
                inp_arg: "in_link",
                out_arg: "x.spss",
                backing_file: &f5,
                absent_out: None,
            },
            SameFileCase {
                label: "part_input",
                workdir: &c6,
                inp_arg: "x.spss.part",
                out_arg: "x.spss",
                backing_file: &f6,
                absent_out: Some(&out6),
            },
        ];

        for SameFileCase {
            label,
            workdir,
            inp_arg,
            out_arg,
            backing_file,
            absent_out,
        } in cases
        {
            let mut cmd = grm_bin();
            cmd.current_dir(workdir)
                .args(["kcount", "archive", "--input", inp_arg, "--out", out_arg]);
            if !is_table {
                cmd.args(["--k", "21"]);
            }
            let res = cmd.output().unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "{kind}/{label}: CLI archive must refuse same-file collision"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("same file"),
                "{kind}/{label}: expected same-file message, got: {stderr}"
            );
            assert_eq!(
                fs::read(backing_file).unwrap(),
                payload,
                "{kind}/{label}: input bytes must remain untouched"
            );
            if let Some(out_path) = absent_out {
                assert!(
                    !out_path.exists(),
                    "{kind}/{label}: output must not be created"
                );
            }

            // Exercise library entry points directly with absolute paths too.
            let abs_in = workdir.join(inp_arg);
            let abs_out = workdir.join(out_arg);
            let err_auto = archive_auto(&abs_in, &abs_out, Some(21), "sample", None, false, false)
                .unwrap_err();
            assert!(
                format!("{err_auto:#}").contains("same file"),
                "{kind}/{label} archive_auto unexpected err: {err_auto:#}"
            );
            let err_direct = if is_table {
                archive_from_table(&abs_in, &abs_out, "sample", None, false, false).unwrap_err()
            } else {
                archive_from_fasta(&abs_in, &abs_out, 21, "sample", InputModality::Assembly)
                    .unwrap_err()
            };
            assert!(
                format!("{err_direct:#}").contains("same file"),
                "{kind}/{label} direct archive unexpected err: {err_direct:#}"
            );
            assert_eq!(
                fs::read(backing_file).unwrap(),
                payload,
                "{kind}/{label}: input bytes must remain untouched after library calls"
            );
            if let Some(out_path) = absent_out {
                assert!(
                    !out_path.exists(),
                    "{kind}/{label}: output must not be created after library calls"
                );
            }
        }
    }
}

#[test]
fn cli_archive_rejects_disagreeing_k_on_table() {
    let dir = tempfile::tempdir().unwrap();
    let space31 = KmerSpace::new(31);
    let mut rng = ChaCha8Rng::seed_from_u64(125_026);
    let seq = rand_dna(&mut rng, 500);
    let fna = dir.path().join("k31.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    let (values, _) = kset::count_file(&fna, &space31, 1).unwrap();

    let grk31 = dir.path().join("table31.grk");
    write_gr_kset(&grk31, "sample", 31, InputModality::Assembly, &values).unwrap();

    let out_spss = dir.path().join("mismatch_k.spss");
    let res = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            grk31.to_str().unwrap(),
            "--out",
            out_spss.to_str().unwrap(),
            "--k",
            "21",
        ])
        .output()
        .unwrap();
    assert_eq!(
        res.status.code(),
        Some(1),
        "archive --k 21 on k=31 table must exit 1"
    );
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(
        stderr.contains("disagrees"),
        "expected disagreeing --k message, got: {stderr}"
    );
    assert!(!out_spss.exists());
    assert!(archive_auto(&grk31, &out_spss, Some(21), "sample", None, false, false).is_err());
}

#[test]
fn inspect_spss_huge_sketch_clamped_to_n_kmers_without_oom() {
    let dir = tempfile::tempdir().unwrap();
    let space5 = KmerSpace64::new(5);
    let mut mixed = vec![
        space5.mix(space5.canonical("AAAAA").unwrap()),
        space5.mix(space5.canonical("CCCCC").unwrap()),
    ];
    mixed.sort_unstable();

    let tiny = dir.path().join("tiny_sketch.spss");
    write_spss_from_mixed(&tiny, "sample", 5, InputModality::Assembly, &mixed).unwrap();

    // Library path: usize::MAX / 8 overflows capacity if unclamped by n_kmers.
    let res = verify_spss_with_digests(&tiny, Some(usize::MAX / 8)).unwrap();
    assert_eq!(res.sketch_hex.as_ref().map(Vec::len), Some(2));

    // CLI path: 10^18 overflows Vec<String>::try_reserve_exact if unclamped.
    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            tiny.to_str().unwrap(),
            "--sketch",
            "1000000000000000000",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "inspect --sketch 1e18 on tiny .spss failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j["verified"], false);
    assert_eq!(j["n_kmers"], 2);
    assert_eq!(j["sketch_hex"].as_array().unwrap().len(), 2);
}

#[test]
fn cli_archive_rejects_mixed_fasta_fastq_in_all_orders() {
    let dir = tempfile::tempdir().unwrap();
    let seq = [
        b"ACGT".as_slice(),
        b"CCGG",
        b"TTAA",
        b"GGCC",
        b"ACGT",
        b"TGCA",
        b"AACC",
        b"GGTT",
        b"CCAA",
    ]
    .concat();
    let qual = vec![b'I'; seq.len()];

    let mixed_files = [
        (
            "cli_fa_then_fq.seq",
            [
                b">c1\n".as_slice(),
                &seq,
                b"\n@r1\n",
                &seq,
                b"\n+\n",
                &qual,
                b"\n",
            ]
            .concat(),
        ),
        (
            "cli_empty_fa_then_fq.seq",
            [b">empty\n@r1\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat(),
        ),
        (
            "cli_fq_then_fa.seq",
            [
                b"@r1\n".as_slice(),
                &seq,
                b"\n+\n",
                &qual,
                b"\n>c1\n",
                &seq,
                b"\n",
            ]
            .concat(),
        ),
    ];

    for (name, bytes) in &mixed_files {
        let src = dir.path().join(name);
        fs::write(&src, bytes).unwrap();
        for k_arg in ["5", "33"] {
            let dst = dir.path().join(format!("{name}_k{k_arg}.spss"));
            let res = grm_bin()
                .args([
                    "kcount",
                    "archive",
                    "--input",
                    src.to_str().unwrap(),
                    "--out",
                    dst.to_str().unwrap(),
                    "--k",
                    k_arg,
                ])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "archive CLI must reject mixed file {name} at k={k_arg}"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("mixed FASTA and FASTQ"),
                "{name} k={k_arg}: unexpected stderr {stderr}"
            );
            assert!(!dst.exists());
        }
    }

    // Positive sanity via CLI: plain FASTQ and multi-member .gz FASTQ succeed.
    let m1 = [b"@r1\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat();
    let m2 = [b"@r2\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat();
    let fq_plain = dir.path().join("cli_valid.fq");
    fs::write(&fq_plain, [m1.as_slice(), m2.as_slice()].concat()).unwrap();

    let mut mgz_bytes = Vec::new();
    for member in [&m1, &m2] {
        let mut enc = GzEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(member).unwrap();
        mgz_bytes.extend_from_slice(&enc.finish().unwrap());
    }
    let fq_mgz = dir.path().join("cli_valid_multi.fq.gz");
    fs::write(&fq_mgz, &mgz_bytes).unwrap();

    let out_plain = dir.path().join("cli_fq_plain.spss");
    let out_mgz = dir.path().join("cli_fq_mgz.spss");
    for (src, dst) in [(&fq_plain, &out_plain), (&fq_mgz, &out_mgz)] {
        let res = grm_bin()
            .args([
                "kcount",
                "archive",
                "--input",
                src.to_str().unwrap(),
                "--out",
                dst.to_str().unwrap(),
                "--k",
                "31",
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "archive CLI failed on valid {}: {}",
            src.display(),
            String::from_utf8_lossy(&res.stderr)
        );
    }
    assert_eq!(fs::read(&out_plain).unwrap(), fs::read(&out_mgz).unwrap());
}

// ---------------------------------------------------------------------------
// 10. Ruling 139 regression tests:
//     - `expand` refuses same-file and `.part` collisions (CLI + library)
//     - `archive` with absent parent + `..` (`new/../x.spss`) refuses on FASTA
//       and tables at k=21 (u64) and k=40 (u128) and rolls back `new/`
//     - Case-only output difference succeeds on Unix (G10)
//     - Absent nested parent directory succeeds on archive and expand (G13)
// ---------------------------------------------------------------------------

#[test]
fn cli_expand_refuses_output_and_part_same_file_as_input() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(139_001);
    let seq = rand_dna(&mut rng, 180);
    let fna = dir.path().join("seed.fna");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss21_path = dir.path().join("seed21.spss");
    archive_from_fasta(&fna, &spss21_path, 21, "sample", InputModality::Assembly).unwrap();
    let spss21 = fs::read(&spss21_path).unwrap();

    let spss40_path = dir.path().join("seed40.spss");
    archive_from_fasta(&fna, &spss40_path, 40, "sample", InputModality::Assembly).unwrap();
    let spss40 = fs::read(&spss40_path).unwrap();

    for (tag, ext, payload, k_val) in [
        ("grk_k21", "grk", spss21.as_slice(), 21usize),
        ("grk_k40", "grk", spss40.as_slice(), 40usize),
        ("ktab_k21", "ktab", spss21.as_slice(), 21usize),
        ("ktab_k40", "ktab", spss40.as_slice(), 40usize),
        ("kset_k21", "kset", spss21.as_slice(), 21usize),
    ] {
        let root = dir.path().join(tag);
        fs::create_dir_all(&root).unwrap();
        let file_name = format!("x.{ext}");
        let part_name = format!("x.{ext}.part");

        // 1) Same path: x.<ext> -> x.<ext>
        let c1 = root.join("c1_same");
        fs::create_dir_all(&c1).unwrap();
        let f1 = c1.join(&file_name);
        fs::write(&f1, payload).unwrap();

        // 2) ./x.<ext>
        let c2 = root.join("c2_dot");
        fs::create_dir_all(&c2).unwrap();
        let f2 = c2.join(&file_name);
        fs::write(&f2, payload).unwrap();

        // 3) Pre-existing sub/..: sub must remain intact after refusal
        let c3 = root.join("c3_sub_dotdot");
        let c3_sub = c3.join("sub");
        fs::create_dir_all(&c3_sub).unwrap();
        let f3 = c3.join(&file_name);
        fs::write(&f3, payload).unwrap();

        // 4) Linked dir then ..
        let c4 = root.join("c4_link_dotdot");
        fs::create_dir_all(c4.join("real/child")).unwrap();
        let f4 = c4.join("real").join(&file_name);
        fs::write(&f4, payload).unwrap();
        symlink(c4.join("real/child"), c4.join("link")).unwrap();

        // 5) Input symlink to output path
        let c5 = root.join("c5_in_link");
        fs::create_dir_all(&c5).unwrap();
        let f5 = c5.join(&file_name);
        fs::write(&f5, payload).unwrap();
        symlink(&f5, c5.join("in_link")).unwrap();

        // 6) Input named x.<ext>.part with output x.<ext>
        let c6 = root.join("c6_part");
        fs::create_dir_all(&c6).unwrap();
        let f6 = c6.join(&part_name);
        fs::write(&f6, payload).unwrap();
        let out6 = c6.join(&file_name);

        // 7) Absent parent + ..: new/../x.<ext> with new absent
        let c7 = root.join("c7_absent_parent");
        fs::create_dir_all(&c7).unwrap();
        let f7 = c7.join(&file_name);
        fs::write(&f7, payload).unwrap();
        let c7_new = c7.join("new");

        // 8) Absent parent + .. on .part input: x.<ext>.part -> new/../x.<ext>
        let c8 = root.join("c8_absent_parent_part");
        fs::create_dir_all(&c8).unwrap();
        let f8 = c8.join(&part_name);
        fs::write(&f8, payload).unwrap();
        let out8 = c8.join(&file_name);
        let c8_new = c8.join("new");

        struct ExpandCase<'a> {
            label: &'a str,
            workdir: &'a Path,
            inp_arg: String,
            out_arg: String,
            backing_file: &'a Path,
            absent_out: Option<&'a Path>,
            absent_dir: Option<&'a Path>,
            keep_dir: Option<&'a Path>,
        }

        let cases = [
            ExpandCase {
                label: "same_path",
                workdir: &c1,
                inp_arg: file_name.clone(),
                out_arg: file_name.clone(),
                backing_file: &f1,
                absent_out: None,
                absent_dir: None,
                keep_dir: None,
            },
            ExpandCase {
                label: "dot_slash",
                workdir: &c2,
                inp_arg: file_name.clone(),
                out_arg: format!("./{file_name}"),
                backing_file: &f2,
                absent_out: None,
                absent_dir: None,
                keep_dir: None,
            },
            ExpandCase {
                label: "sub_dotdot",
                workdir: &c3,
                inp_arg: file_name.clone(),
                out_arg: format!("sub/../{file_name}"),
                backing_file: &f3,
                absent_out: None,
                absent_dir: None,
                keep_dir: Some(&c3_sub),
            },
            ExpandCase {
                label: "link_dotdot",
                workdir: &c4,
                inp_arg: format!("real/{file_name}"),
                out_arg: format!("link/../{file_name}"),
                backing_file: &f4,
                absent_out: None,
                absent_dir: None,
                keep_dir: None,
            },
            ExpandCase {
                label: "in_link",
                workdir: &c5,
                inp_arg: "in_link".to_string(),
                out_arg: file_name.clone(),
                backing_file: &f5,
                absent_out: None,
                absent_dir: None,
                keep_dir: None,
            },
            ExpandCase {
                label: "part_input",
                workdir: &c6,
                inp_arg: part_name.clone(),
                out_arg: file_name.clone(),
                backing_file: &f6,
                absent_out: Some(&out6),
                absent_dir: None,
                keep_dir: None,
            },
            ExpandCase {
                label: "absent_parent_dotdot",
                workdir: &c7,
                inp_arg: file_name.clone(),
                out_arg: format!("new/../{file_name}"),
                backing_file: &f7,
                absent_out: None,
                absent_dir: Some(&c7_new),
                keep_dir: None,
            },
            ExpandCase {
                label: "absent_parent_dotdot_part",
                workdir: &c8,
                inp_arg: part_name.clone(),
                out_arg: format!("new/../{file_name}"),
                backing_file: &f8,
                absent_out: Some(&out8),
                absent_dir: Some(&c8_new),
                keep_dir: None,
            },
        ];

        for ExpandCase {
            label,
            workdir,
            inp_arg,
            out_arg,
            backing_file,
            absent_out,
            absent_dir,
            keep_dir,
        } in cases
        {
            let res = grm_bin()
                .current_dir(workdir)
                .args(["kcount", "expand", "--input", &inp_arg, "--out", &out_arg])
                .output()
                .unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "{tag}/{label} (k={k_val}): CLI expand must refuse same-file collision"
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("same file"),
                "{tag}/{label}: expected same-file message, got: {stderr}"
            );
            assert_eq!(
                fs::read(backing_file).unwrap(),
                payload,
                "{tag}/{label}: input bytes must remain untouched"
            );
            if let Some(p) = absent_out {
                assert!(!p.exists(), "{tag}/{label}: output must not be created");
            }
            if let Some(d) = absent_dir {
                assert!(
                    !d.exists(),
                    "{tag}/{label}: newly created parent dir must be rolled back"
                );
            }
            if let Some(d) = keep_dir {
                assert!(
                    d.is_dir(),
                    "{tag}/{label}: pre-existing dir must remain after refusal"
                );
            }

            // Exercise library entry points directly as well.
            let abs_in = workdir.join(&inp_arg);
            let abs_out = workdir.join(&out_arg);
            let lib_err = match ext {
                "grk" => expand_to_gr(&abs_in, &abs_out).unwrap_err(),
                "ktab" => expand_to_ktab(&abs_in, &abs_out).unwrap_err(),
                "kset" => expand_to_kset_v1(&abs_in, &abs_out).unwrap_err(),
                _ => unreachable!(),
            };
            assert!(
                format!("{lib_err:#}").contains("same file"),
                "{tag}/{label} library expand unexpected err: {lib_err:#}"
            );
            assert_eq!(
                fs::read(backing_file).unwrap(),
                payload,
                "{tag}/{label}: input bytes must remain untouched after library expand"
            );
            if let Some(p) = absent_out {
                assert!(
                    !p.exists(),
                    "{tag}/{label}: output must not be created after library expand"
                );
            }
            if let Some(d) = absent_dir {
                assert!(
                    !d.exists(),
                    "{tag}/{label}: newly created parent dir must be rolled back after library expand"
                );
            }
            if let Some(d) = keep_dir {
                assert!(
                    d.is_dir(),
                    "{tag}/{label}: pre-existing dir must remain after library refusal"
                );
            }
        }
    }
}

#[test]
fn cli_archive_absent_parent_dotdot_refuses_and_rolls_back_dir() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(139_002);
    let seq = rand_dna(&mut rng, 180);
    let fasta_bytes = [b">c1\n".as_slice(), &seq, b"\n"].concat();

    // Build valid k=21 (u64) and k=40 (u128) .grk tables.
    let space21 = KmerSpace64::new(21);
    let mut keys21 = Vec::new();
    space21.for_each_canonical(&seq, |x| keys21.push(space21.mix(x)));
    keys21.sort_unstable();
    keys21.dedup();
    let grk21_seed = dir.path().join("seed21.grk");
    write_gr_kset(&grk21_seed, "sample", 21, InputModality::Assembly, &keys21).unwrap();
    let grk21_bytes = fs::read(&grk21_seed).unwrap();

    let space40 = KmerSpace128::new(40);
    let mut keys40 = Vec::new();
    space40.for_each_canonical(&seq, |x| keys40.push(space40.mix(x)));
    keys40.sort_unstable();
    keys40.dedup();
    let grk40_seed = dir.path().join("seed40.grk");
    write_gr_kset(&grk40_seed, "sample", 40, InputModality::Assembly, &keys40).unwrap();
    let grk40_bytes = fs::read(&grk40_seed).unwrap();

    for (tag, payload, is_table, k_val) in [
        ("fasta_k21", fasta_bytes.as_slice(), false, 21usize),
        ("fasta_k40", fasta_bytes.as_slice(), false, 40usize),
        ("grk_k21", grk21_bytes.as_slice(), true, 21usize),
        ("grk_k40", grk40_bytes.as_slice(), true, 40usize),
    ] {
        // 1) Single absent parent: new/../x.spss
        let c1 = dir.path().join(format!("{tag}_single"));
        fs::create_dir_all(&c1).unwrap();
        let inp1 = c1.join("x.spss");
        fs::write(&inp1, payload).unwrap();
        let new1 = c1.join("new");
        assert!(!new1.exists());

        let mut cmd = grm_bin();
        cmd.current_dir(&c1).args([
            "kcount",
            "archive",
            "--input",
            "x.spss",
            "--out",
            "new/../x.spss",
        ]);
        if !is_table {
            cmd.args(["--k", &k_val.to_string()]);
        }
        let res = cmd.output().unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "{tag}: CLI archive --out new/../x.spss must exit 1"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("same file"),
            "{tag}: expected same-file error, got: {stderr}"
        );
        assert_eq!(
            fs::read(&inp1).unwrap(),
            payload,
            "{tag}: input bytes must remain untouched"
        );
        assert!(
            !new1.exists(),
            "{tag}: newly created dir `new` must be removed before refusal"
        );

        // Library entry points: archive_auto + archive_from_fasta / archive_from_table.
        let abs_out1 = c1.join("new/../x.spss");
        let err_auto =
            archive_auto(&inp1, &abs_out1, Some(k_val), "sample", None, false, false).unwrap_err();
        assert!(
            format!("{err_auto:#}").contains("same file"),
            "{tag} archive_auto unexpected err: {err_auto:#}"
        );
        assert_eq!(fs::read(&inp1).unwrap(), payload);
        assert!(!new1.exists());

        let err_direct = if is_table {
            archive_from_table(&inp1, &abs_out1, "sample", None, false, false).unwrap_err()
        } else {
            archive_from_fasta(&inp1, &abs_out1, k_val, "sample", InputModality::Assembly)
                .unwrap_err()
        };
        assert!(
            format!("{err_direct:#}").contains("same file"),
            "{tag} direct archive unexpected err: {err_direct:#}"
        );
        assert_eq!(fs::read(&inp1).unwrap(), payload);
        assert!(!new1.exists());

        // 2) Nested absent parents: new/sub/../../x.spss
        let c2 = dir.path().join(format!("{tag}_nested"));
        fs::create_dir_all(&c2).unwrap();
        let inp2 = c2.join("x.spss");
        fs::write(&inp2, payload).unwrap();
        let new2 = c2.join("new");
        let mut cmd2 = grm_bin();
        cmd2.current_dir(&c2).args([
            "kcount",
            "archive",
            "--input",
            "x.spss",
            "--out",
            "new/sub/../../x.spss",
        ]);
        if !is_table {
            cmd2.args(["--k", &k_val.to_string()]);
        }
        let res2 = cmd2.output().unwrap();
        assert_eq!(res2.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&res2.stderr).contains("same file"));
        assert_eq!(fs::read(&inp2).unwrap(), payload);
        assert!(
            !new2.exists(),
            "{tag}: nested newly created dirs must all be removed before refusal"
        );

        // 3) Absent parent + .. colliding with <out>.part input:
        //    --input x.spss.part --out new/../x.spss
        let c3 = dir.path().join(format!("{tag}_part"));
        fs::create_dir_all(&c3).unwrap();
        let inp3 = c3.join("x.spss.part");
        fs::write(&inp3, payload).unwrap();
        let out3 = c3.join("x.spss");
        let new3 = c3.join("new");
        let mut cmd3 = grm_bin();
        cmd3.current_dir(&c3).args([
            "kcount",
            "archive",
            "--input",
            "x.spss.part",
            "--out",
            "new/../x.spss",
        ]);
        if !is_table {
            cmd3.args(["--k", &k_val.to_string()]);
        }
        let res3 = cmd3.output().unwrap();
        assert_eq!(res3.status.code(), Some(1));
        assert!(String::from_utf8_lossy(&res3.stderr).contains("same file"));
        assert_eq!(fs::read(&inp3).unwrap(), payload);
        assert!(!out3.exists());
        assert!(!new3.exists());

        // 4) Pre-existing directory must NOT be removed on refusal.
        let c4 = dir.path().join(format!("{tag}_existing"));
        let keep_dir = c4.join("existing_sub");
        fs::create_dir_all(&keep_dir).unwrap();
        let inp4 = c4.join("x.spss");
        fs::write(&inp4, payload).unwrap();
        let mut cmd4 = grm_bin();
        cmd4.current_dir(&c4).args([
            "kcount",
            "archive",
            "--input",
            "x.spss",
            "--out",
            "existing_sub/../x.spss",
        ]);
        if !is_table {
            cmd4.args(["--k", &k_val.to_string()]);
        }
        let res4 = cmd4.output().unwrap();
        assert_eq!(res4.status.code(), Some(1));
        assert_eq!(fs::read(&inp4).unwrap(), payload);
        assert!(
            keep_dir.is_dir(),
            "{tag}: pre-existing directory must remain untouched after refusal"
        );
    }
}

#[cfg(unix)]
#[test]
fn cli_archive_and_expand_case_only_difference_succeeds() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(139_010);
    let seq = rand_dna(&mut rng, 180);
    let fasta_bytes = [b">c1\n".as_slice(), &seq, b"\n"].concat();

    // 1) archive FASTA: sample.spss -> SAMPLE.spss (differing only in ASCII case)
    let in_fa = dir.path().join("sample.spss");
    let out_fa = dir.path().join("SAMPLE.spss");
    fs::write(&in_fa, &fasta_bytes).unwrap();
    let res_fa = grm_bin()
        .current_dir(dir.path())
        .args([
            "kcount",
            "archive",
            "--input",
            "sample.spss",
            "--out",
            "SAMPLE.spss",
            "--k",
            "21",
        ])
        .output()
        .unwrap();
    assert!(
        res_fa.status.success(),
        "archive with case-only output difference failed: {}",
        String::from_utf8_lossy(&res_fa.stderr)
    );
    assert_eq!(
        fs::read(&in_fa).unwrap(),
        fasta_bytes,
        "original lowercase input must remain untouched"
    );
    let hdr_fa = verify_spss(&out_fa).unwrap();
    assert_eq!(hdr_fa.k, 21);
    assert!(hdr_fa.n_kmers > 0);

    // 2) archive .grk table: table.spss -> TABLE.spss
    let space21 = KmerSpace64::new(21);
    let mut keys21 = Vec::new();
    space21.for_each_canonical(&seq, |x| keys21.push(space21.mix(x)));
    keys21.sort_unstable();
    keys21.dedup();
    let in_tbl = dir.path().join("table.spss");
    let out_tbl = dir.path().join("TABLE.spss");
    write_gr_kset(&in_tbl, "sample", 21, InputModality::Assembly, &keys21).unwrap();
    let tbl_bytes = fs::read(&in_tbl).unwrap();
    let res_tbl = grm_bin()
        .current_dir(dir.path())
        .args([
            "kcount",
            "archive",
            "--input",
            "table.spss",
            "--out",
            "TABLE.spss",
        ])
        .output()
        .unwrap();
    assert!(
        res_tbl.status.success(),
        "table archive with case-only output difference failed: {}",
        String::from_utf8_lossy(&res_tbl.stderr)
    );
    assert_eq!(fs::read(&in_tbl).unwrap(), tbl_bytes);
    let hdr_tbl = verify_spss(&out_tbl).unwrap();
    assert_eq!(hdr_tbl.n_kmers as usize, keys21.len());

    // 3) expand .spss: exp.grk -> EXP.grk
    let spss_bytes = fs::read(&out_tbl).unwrap();
    let in_exp = dir.path().join("exp.grk");
    let out_exp = dir.path().join("EXP.grk");
    fs::write(&in_exp, &spss_bytes).unwrap();
    let res_exp = grm_bin()
        .current_dir(dir.path())
        .args(["kcount", "expand", "--input", "exp.grk", "--out", "EXP.grk"])
        .output()
        .unwrap();
    assert!(
        res_exp.status.success(),
        "expand with case-only output difference failed: {}",
        String::from_utf8_lossy(&res_exp.stderr)
    );
    assert_eq!(fs::read(&in_exp).unwrap(), spss_bytes);
    let gr = GrKsetReader::open(&out_exp).unwrap();
    assert_eq!(gr.n_kmers as usize, keys21.len());
}

#[test]
fn cli_archive_and_expand_into_absent_nested_parent_dir_succeeds() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(139_013);
    let seq = rand_dna(&mut rng, 180);
    let fna = dir.path().join("in.fa");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let created_root = dir.path().join("created_dir");
    let out_spss = created_root.join("sub/out.spss");
    assert!(!created_root.exists());

    let res = grm_bin()
        .current_dir(dir.path())
        .args([
            "kcount",
            "archive",
            "--input",
            "in.fa",
            "--out",
            "created_dir/sub/out.spss",
            "--k",
            "21",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "archive into absent nested parent dir failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(out_spss.is_file());

    let insp = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            out_spss.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        insp.status.success(),
        "inspect --verify failed: {}",
        String::from_utf8_lossy(&insp.stderr)
    );
    let j: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
    assert_eq!(j["verified"], true);
    assert_eq!(j["k"], 21);

    // Expanding into an absent nested parent directory also succeeds and verifies.
    let exp_root = dir.path().join("expanded_dir");
    let out_grk = exp_root.join("sub/out.grk");
    assert!(!exp_root.exists());

    let res_exp = grm_bin()
        .current_dir(dir.path())
        .args([
            "kcount",
            "expand",
            "--input",
            "created_dir/sub/out.spss",
            "--out",
            "expanded_dir/sub/out.grk",
        ])
        .output()
        .unwrap();
    assert!(
        res_exp.status.success(),
        "expand into absent nested parent dir failed: {}",
        String::from_utf8_lossy(&res_exp.stderr)
    );
    assert!(out_grk.is_file());

    let insp_grk = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            out_grk.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        insp_grk.status.success(),
        "inspect --verify on expanded .grk failed: {}",
        String::from_utf8_lossy(&insp_grk.stderr)
    );
    let j_grk: serde_json::Value = serde_json::from_slice(&insp_grk.stdout).unwrap();
    assert_eq!(j_grk["verified"], true);
    assert_eq!(j_grk["n_kmers"], j["n_kmers"]);
}

// ---------------------------------------------------------------------------
// 11. Ruling 143 regression tests (all inputs are synthetic):
//     - `..` and symlinked parent directory traversal on archive and expand
//       (R14, R15)
//     - Older pre-existing empty directory preserved on refusal (R04)
//     - Rollback on every create_missing_parents failure path (R06..R09)
//     - Rollback on target symlink/dir, .part symlink/dir/ro-file, and
//       ensure_expand_parent_dir post-parent same-file refusal across .spss,
//       .kset, .grk (k=21/40), and .ktab (k=21/40) (R10, R11, R16, R17,
//       kset::write_checked)
//     - Full-disk (ENOSPC) write failure rollback removing .part and newly
//       created directories on small tmpfs via unshare -rm (R12, R16, R17,
//       kset::write_checked)
// ---------------------------------------------------------------------------

/// Restores directory permissions on drop so tempdir cleanup always succeeds.
struct RestoreModeGuard {
    path: std::path::PathBuf,
    mode: u32,
}

impl Drop for RestoreModeGuard {
    fn drop(&mut self) {
        use std::os::unix::fs::PermissionsExt;
        let _ = fs::set_permissions(&self.path, fs::Permissions::from_mode(self.mode));
    }
}

/// Returns true when `chmod 0o555` actually blocks directory/file mutations
/// (i.e. process is not bypassing discretionary read-only mode bits).
fn readonly_mode_enforced(root: &Path) -> bool {
    use std::os::unix::fs::PermissionsExt;
    let probe = root.join("_ro_mode_probe");
    fs::create_dir(&probe).unwrap();
    fs::set_permissions(&probe, fs::Permissions::from_mode(0o555)).unwrap();
    let _guard = RestoreModeGuard {
        path: probe.clone(),
        mode: 0o755,
    };
    let blocked = fs::create_dir(probe.join("child")).is_err();
    if !blocked {
        let _ = fs::remove_dir(probe.join("child"));
    }
    blocked
}

/// Runs `script` with `sh -c` in a new user and mount namespace, passing `args`
/// as `$1`, `$2`, ... after `sh`. Where `unshare` is missing, user namespaces
/// are barred, or the script prints a `skip-` line, it prints a skip line and
/// returns `None`. Otherwise it returns `(success, combined_output)`.
fn in_mount_namespace(args: &[&std::ffi::OsStr], script: &str) -> Option<(bool, String)> {
    let mut cmd = Command::new("unshare");
    cmd.args(["-rm", "sh", "-c", script, "sh"]);
    for arg in args {
        cmd.arg(arg);
    }
    let res = match cmd.output() {
        Ok(r) => r,
        Err(_) => {
            let _ = writeln!(
                std::io::stderr(),
                "skip: unshare is missing, so the mount-namespace case runs by hand"
            );
            return None;
        }
    };
    let stdout = String::from_utf8_lossy(&res.stdout);
    let stderr = String::from_utf8_lossy(&res.stderr);
    // Exit codes 3..=7 come from the script itself; other non-zero codes are unshare's.
    if !matches!(res.status.code(), Some(0 | 3 | 4 | 5 | 6 | 7)) {
        let _ = writeln!(
            std::io::stderr(),
            "skip: no user namespace here ({}), so the mount-namespace case runs by hand",
            stderr.trim()
        );
        return None;
    }
    if stdout.contains("skip-") {
        let _ = writeln!(std::io::stderr(), "skip: {}", stdout.trim());
        return None;
    }
    Some((res.status.success(), format!("{stdout}{stderr}")))
}

#[cfg(unix)]
#[test]
fn cli_archive_and_expand_dotdot_and_symlinked_parent_succeed() {
    use std::os::unix::fs::symlink;

    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(143_001);
    let seq = rand_dna(&mut rng, 200);
    let fna = dir.path().join("in.fa");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss21 = dir.path().join("in21.spss");
    let sum21 = archive_from_fasta(&fna, &spss21, 21, "sample", InputModality::Assembly).unwrap();
    let spss40 = dir.path().join("in40.spss");
    let sum40 = archive_from_fasta(&fna, &spss40, 40, "sample", InputModality::Assembly).unwrap();

    // Helper verifying produced output according to extension.
    let verify_output = |out: &Path, ext: &str, want_k: usize, want_kmers: u64| {
        assert!(out.is_file(), "expected output file at {}", out.display());
        if ext == "kset" {
            let reader = kset::KsetReader::open(out).unwrap();
            let values = reader.read_all().unwrap();
            assert_eq!(reader.name, "sample");
            assert_eq!(reader.k, want_k);
            assert_eq!(values.len() as u64, want_kmers);
        } else {
            let insp = grm_bin()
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
                insp.status.success(),
                "inspect --verify failed on {}: {}",
                out.display(),
                String::from_utf8_lossy(&insp.stderr)
            );
            let j: serde_json::Value = serde_json::from_slice(&insp.stdout).unwrap();
            assert_eq!(j["verified"], true);
            assert_eq!(j["k"], want_k);
            assert_eq!(j["n_kmers"], want_kmers);
        }
    };

    enum Op<'a> {
        Archive(&'a Path, usize, u64),
        Expand(&'a Path, usize, u64),
    }

    let ops = [
        ("archive_k21", "spss", Op::Archive(&fna, 21, sum21.n_kmers)),
        (
            "expand_kset_k21",
            "kset",
            Op::Expand(&spss21, 21, sum21.n_kmers),
        ),
        (
            "expand_grk_k21",
            "grk",
            Op::Expand(&spss21, 21, sum21.n_kmers),
        ),
        (
            "expand_grk_k40",
            "grk",
            Op::Expand(&spss40, 40, sum40.n_kmers),
        ),
        (
            "expand_ktab_k21",
            "ktab",
            Op::Expand(&spss21, 21, sum21.n_kmers),
        ),
        (
            "expand_ktab_k40",
            "ktab",
            Op::Expand(&spss40, 40, sum40.n_kmers),
        ),
    ];

    for (tag, ext, op) in &ops {
        // Part 1 (R14): `a/../b/o.<ext>` with both pre-existing `a` and absent `a_new`,
        // where `b` / `b_new` are absent. Output must land in `b`, NOT `a/b`.
        for (sub_label, precreate_a, a_name, b_name) in [
            ("existing_a", true, "a", "b"),
            ("absent_a", false, "a_new", "b_new"),
        ] {
            let work = dir.path().join(format!("{tag}_{sub_label}"));
            fs::create_dir_all(&work).unwrap();
            if precreate_a {
                fs::create_dir(work.join(a_name)).unwrap();
            }
            let rel_out = format!("{a_name}/../{b_name}/o.{ext}");
            let res = match op {
                Op::Archive(src, k, _) => grm_bin()
                    .current_dir(&work)
                    .args([
                        "kcount",
                        "archive",
                        "--input",
                        src.to_str().unwrap(),
                        "--out",
                        &rel_out,
                        "--k",
                        &k.to_string(),
                    ])
                    .output()
                    .unwrap(),
                Op::Expand(src, _, _) => grm_bin()
                    .current_dir(&work)
                    .args([
                        "kcount",
                        "expand",
                        "--input",
                        src.to_str().unwrap(),
                        "--out",
                        &rel_out,
                    ])
                    .output()
                    .unwrap(),
            };
            assert!(
                res.status.success(),
                "{tag}/{sub_label}: command failed: {}",
                String::from_utf8_lossy(&res.stderr)
            );
            let expected_out = work.join(b_name).join(format!("o.{ext}"));
            let wrong_out = work.join(a_name).join(b_name).join(format!("o.{ext}"));
            assert!(
                !wrong_out.exists(),
                "{tag}/{sub_label}: output must not land at {}",
                wrong_out.display()
            );
            let (want_k, want_kmers) = match op {
                Op::Archive(_, k, n) | Op::Expand(_, k, n) => (*k, *n),
            };
            verify_output(&expected_out, ext, want_k, want_kmers);
        }

        // Part 2 (R15): symlinked parent directory `link_parent -> real_dir` for
        // both direct `link_parent/o.<ext>` and nested `link_parent/new_sub/o.<ext>`.
        let link_work = dir.path().join(format!("{tag}_link_parent"));
        let real_dir = link_work.join("real_dir");
        fs::create_dir_all(&real_dir).unwrap();
        symlink(&real_dir, link_work.join("link_parent")).unwrap();

        for (case_label, rel_out, real_rel) in [
            ("direct", format!("link_parent/o.{ext}"), format!("o.{ext}")),
            (
                "nested",
                format!("link_parent/new_sub/o.{ext}"),
                format!("new_sub/o.{ext}"),
            ),
        ] {
            let res = match op {
                Op::Archive(src, k, _) => grm_bin()
                    .current_dir(&link_work)
                    .args([
                        "kcount",
                        "archive",
                        "--input",
                        src.to_str().unwrap(),
                        "--out",
                        &rel_out,
                        "--k",
                        &k.to_string(),
                    ])
                    .output()
                    .unwrap(),
                Op::Expand(src, _, _) => grm_bin()
                    .current_dir(&link_work)
                    .args([
                        "kcount",
                        "expand",
                        "--input",
                        src.to_str().unwrap(),
                        "--out",
                        &rel_out,
                    ])
                    .output()
                    .unwrap(),
            };
            assert!(
                res.status.success(),
                "{tag}/link_parent/{case_label}: command failed: {}",
                String::from_utf8_lossy(&res.stderr)
            );
            let (want_k, want_kmers) = match op {
                Op::Archive(_, k, n) | Op::Expand(_, k, n) => (*k, *n),
            };
            verify_output(&real_dir.join(real_rel), ext, want_k, want_kmers);
        }
    }
}

#[test]
fn cli_archive_and_expand_refusal_preserves_older_empty_dir() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(143_004);
    let seq = rand_dna(&mut rng, 180);
    let fasta_bytes = [b">c1\n".as_slice(), &seq, b"\n"].concat();

    let fna_seed = dir.path().join("seed.fna");
    fs::write(&fna_seed, &fasta_bytes).unwrap();
    let spss21_seed = dir.path().join("seed21.spss");
    archive_from_fasta(
        &fna_seed,
        &spss21_seed,
        21,
        "sample",
        InputModality::Assembly,
    )
    .unwrap();
    let spss21_bytes = fs::read(&spss21_seed).unwrap();
    let spss40_seed = dir.path().join("seed40.spss");
    archive_from_fasta(
        &fna_seed,
        &spss40_seed,
        40,
        "sample",
        InputModality::Assembly,
    )
    .unwrap();
    let spss40_bytes = fs::read(&spss40_seed).unwrap();

    // Test archive (FASTA k=21) and expand (.kset k=21, .grk k=21/40, .ktab k=21/40)
    // through e/a/b/../../../x.<ext> where e is an older pre-existing empty dir
    // and a, b are absent.
    for (tag, is_archive, ext, payload) in [
        ("archive_k21", true, "spss", fasta_bytes.as_slice()),
        ("expand_kset_k21", false, "kset", spss21_bytes.as_slice()),
        ("expand_grk_k21", false, "grk", spss21_bytes.as_slice()),
        ("expand_grk_k40", false, "grk", spss40_bytes.as_slice()),
        ("expand_ktab_k21", false, "ktab", spss21_bytes.as_slice()),
        ("expand_ktab_k40", false, "ktab", spss40_bytes.as_slice()),
    ] {
        let work = dir.path().join(tag);
        let older_empty = work.join("e");
        fs::create_dir_all(&older_empty).unwrap();
        let file_name = format!("x.{ext}");
        let inp = work.join(&file_name);
        fs::write(&inp, payload).unwrap();
        let out_arg = format!("e/a/b/../../../{file_name}");

        let mut cmd = grm_bin();
        cmd.current_dir(&work);
        if is_archive {
            cmd.args([
                "kcount", "archive", "--input", &file_name, "--out", &out_arg, "--k", "21",
            ]);
        } else {
            cmd.args(["kcount", "expand", "--input", &file_name, "--out", &out_arg]);
        }
        let res = cmd.output().unwrap();
        assert_eq!(
            res.status.code(),
            Some(1),
            "{tag}: expected same-file refusal"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("same file"),
            "{tag}: expected same-file message, got: {stderr}"
        );
        assert!(
            !older_empty.join("a/b").exists(),
            "{tag}: newly created e/a/b must be removed"
        );
        assert!(
            !older_empty.join("a").exists(),
            "{tag}: newly created e/a must be removed"
        );
        assert!(
            older_empty.is_dir(),
            "{tag}: older pre-existing empty directory e must remain untouched"
        );
        assert_eq!(
            fs::read(&inp).unwrap(),
            payload,
            "{tag}: input file bytes must remain untouched"
        );
    }
}

#[cfg(unix)]
#[test]
fn cli_archive_and_expand_create_parents_error_rolls_back_dirs() {
    use std::os::unix::fs::{PermissionsExt, symlink};

    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(143_006);
    let seq = rand_dna(&mut rng, 180);
    let fna = dir.path().join("in.fa");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
    let spss21 = dir.path().join("in21.spss");
    archive_from_fasta(&fna, &spss21, 21, "sample", InputModality::Assembly).unwrap();

    let ro_enforced = readonly_mode_enforced(dir.path());
    let long_name = "a".repeat(300);

    for (tag, is_archive, src, ext) in [
        ("archive_spss", true, fna.as_path(), "spss"),
        ("expand_kset", false, spss21.as_path(), "kset"),
        ("expand_grk", false, spss21.as_path(), "grk"),
        ("expand_ktab", false, spss21.as_path(), "ktab"),
    ] {
        let run_fail = |work: &Path, out_arg: &str| {
            let mut cmd = grm_bin();
            cmd.current_dir(work);
            if is_archive {
                cmd.args([
                    "kcount",
                    "archive",
                    "--input",
                    src.to_str().unwrap(),
                    "--out",
                    out_arg,
                    "--k",
                    "21",
                ]);
            } else {
                cmd.args([
                    "kcount",
                    "expand",
                    "--input",
                    src.to_str().unwrap(),
                    "--out",
                    out_arg,
                ]);
            }
            cmd.output().unwrap()
        };

        // R06: file parent (`spss.rs` create_missing_parents Ok(_) non-dir branch)
        {
            let work = dir.path().join(format!("{tag}_file_parent"));
            fs::create_dir_all(&work).unwrap();
            let plain = work.join("plain_file");
            fs::write(&plain, b"not-a-dir").unwrap();
            let new_dir = work.join("new_dir");
            let res = run_fail(
                &work,
                &format!("new_dir/nested/../../plain_file/sub/out.{ext}"),
            );
            assert_eq!(res.status.code(), Some(1), "{tag}/R06: expected failure");
            assert!(!new_dir.exists(), "{tag}/R06: new_dir must be rolled back");
            assert_eq!(fs::read(&plain).unwrap(), b"not-a-dir");
        }

        // R07: failed mkdir (`spss.rs` create_missing_parents create_dir Err branch)
        if ro_enforced {
            let work = dir.path().join(format!("{tag}_ro_mkdir"));
            let ro_dir = work.join("ro_dir");
            fs::create_dir_all(&ro_dir).unwrap();
            fs::set_permissions(&ro_dir, fs::Permissions::from_mode(0o555)).unwrap();
            let _guard = RestoreModeGuard {
                path: ro_dir.clone(),
                mode: 0o755,
            };
            let new_dir = work.join("new_dir");
            let res = run_fail(
                &work,
                &format!("new_dir/nested/../../ro_dir/cant_make/out.{ext}"),
            );
            assert_eq!(res.status.code(), Some(1), "{tag}/R07: expected failure");
            assert!(!new_dir.exists(), "{tag}/R07: new_dir must be rolled back");
            assert!(!ro_dir.join("cant_make").exists());
        } else {
            let _ = writeln!(
                std::io::stderr(),
                "skip: chmod 0o555 is not enforced here, so the read-only directory case runs by hand"
            );
        }

        // R08: failed lstat via 300-byte component (`spss.rs` symlink_metadata Err branch)
        {
            let work = dir.path().join(format!("{tag}_lstat_nametoolong"));
            fs::create_dir_all(&work).unwrap();
            let new_dir = work.join("new_dir");
            let res = run_fail(
                &work,
                &format!("new_dir/nested/../../{long_name}/out.{ext}"),
            );
            assert_eq!(res.status.code(), Some(1), "{tag}/R08: expected failure");
            assert!(!new_dir.exists(), "{tag}/R08: new_dir must be rolled back");
        }

        // R09: dangling symlink parent (`spss.rs` create_missing_parents fs::metadata Err branch)
        {
            let work = dir.path().join(format!("{tag}_dangling_parent"));
            fs::create_dir_all(&work).unwrap();
            let dangling = work.join("dangling_link");
            symlink(work.join("no_such_target"), &dangling).unwrap();
            let new_dir = work.join("new_dir");
            let res = run_fail(
                &work,
                &format!("new_dir/nested/../../dangling_link/sub/out.{ext}"),
            );
            assert_eq!(res.status.code(), Some(1), "{tag}/R09: expected failure");
            assert!(!new_dir.exists(), "{tag}/R09: new_dir must be rolled back");
            assert!(dangling.is_symlink());
        }
    }

    // Also cover R07 via a read-only tmpfs mount inside unshare -rm so failed
    // mkdir rollback is verified even when running as uid 0.
    let ro_ns_dir = dir.path().join("ro_mount_ns");
    fs::create_dir_all(&ro_ns_dir).unwrap();
    let script = r#"set -u
work="$1"
grm="$2"
fna="$3"
spss="$4"
mkdir -p "$work/ro" || exit 3
mount -t tmpfs -o ro,size=32k none "$work/ro" || { echo skip-mount; exit 0; }
cd "$work" || exit 3
if "$grm" kcount archive --input "$fna" --k 21 --out "new_dir/nested/../../ro/cant_make/out.spss" >/dev/null 2>&1; then
    echo "FAIL archive succeeded on ro mount"; exit 4
fi
if [ -e "$work/new_dir" ]; then
    echo "FAIL archive left new_dir behind"; exit 5
fi
if "$grm" kcount expand --input "$spss" --out "new_dir/nested/../../ro/cant_make/out.kset" >/dev/null 2>&1; then
    echo "FAIL expand succeeded on ro mount"; exit 4
fi
if [ -e "$work/new_dir" ]; then
    echo "FAIL expand left new_dir behind"; exit 5
fi
echo "ro-mount-ok"
"#;
    let grm_path = std::path::Path::new(env!("CARGO_BIN_EXE_grm"));
    if let Some((passed, text)) = in_mount_namespace(
        &[
            ro_ns_dir.as_os_str(),
            grm_path.as_os_str(),
            fna.as_os_str(),
            spss21.as_os_str(),
        ],
        script,
    ) {
        assert!(passed && text.contains("ro-mount-ok"), "{text}");
    }
}

#[cfg(unix)]
#[test]
fn cli_archive_and_expand_target_and_part_refusal_rolls_back_dirs() {
    use std::os::unix::fs::{PermissionsExt, symlink};

    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(143_010);
    let seq = rand_dna(&mut rng, 180);
    let fna = dir.path().join("in.fa");
    fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();

    let spss21 = dir.path().join("in21.spss");
    archive_from_fasta(&fna, &spss21, 21, "sample", InputModality::Assembly).unwrap();
    let spss21_bytes = fs::read(&spss21).unwrap();
    let spss40 = dir.path().join("in40.spss");
    archive_from_fasta(&fna, &spss40, 40, "sample", InputModality::Assembly).unwrap();
    let spss40_bytes = fs::read(&spss40).unwrap();

    let ro_enforced = readonly_mode_enforced(dir.path());

    // Cover archive (.spss) and all five expand target/width branches:
    // .kset (k=21), .grk (k=21 u64 & k=40 u128), .ktab (k=21 u64 & k=40 u128).
    for (tag, is_archive, src, ext) in [
        ("archive_spss", true, fna.as_path(), "spss"),
        ("expand_kset_k21", false, spss21.as_path(), "kset"),
        ("expand_grk_k21", false, spss21.as_path(), "grk"),
        ("expand_grk_k40", false, spss40.as_path(), "grk"),
        ("expand_ktab_k21", false, spss21.as_path(), "ktab"),
        ("expand_ktab_k40", false, spss40.as_path(), "ktab"),
    ] {
        let run_cmd = |work: &Path, inp: &Path, out_arg: &str| {
            let mut cmd = grm_bin();
            cmd.current_dir(work);
            if is_archive {
                cmd.args([
                    "kcount",
                    "archive",
                    "--input",
                    inp.to_str().unwrap(),
                    "--out",
                    out_arg,
                    "--k",
                    "21",
                ]);
            } else {
                cmd.args([
                    "kcount",
                    "expand",
                    "--input",
                    inp.to_str().unwrap(),
                    "--out",
                    out_arg,
                ]);
            }
            cmd.output().unwrap()
        };

        // (a) --out is a symlink to a victim file (kills R10, R16-Kset, R17-Gr/Ktab u64/u128)
        {
            let work = dir.path().join(format!("{tag}_out_symlink"));
            fs::create_dir_all(&work).unwrap();
            let victim = work.join("victim.txt");
            fs::write(&victim, b"victim-bytes-untouched").unwrap();
            let out_link = work.join(format!("out_link.{ext}"));
            symlink(&victim, &out_link).unwrap();
            let new_dir = work.join("new_dir");

            let res = run_cmd(&work, src, &format!("new_dir/nested/../../out_link.{ext}"));
            assert_eq!(res.status.code(), Some(1), "{tag}/out_symlink: must fail");
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("symlink"),
                "{tag}/out_symlink: expected symlink refusal, got: {stderr}"
            );
            assert_eq!(fs::read(&victim).unwrap(), b"victim-bytes-untouched");
            assert!(out_link.is_symlink());
            assert!(
                !new_dir.exists(),
                "{tag}/out_symlink: newly created dir must be rolled back"
            );
        }

        // (b) --out is an existing directory (kills R10, R16-Kset, R17-Gr/Ktab u64/u128)
        {
            let work = dir.path().join(format!("{tag}_out_dir"));
            let out_dir = work.join(format!("out_dir.{ext}"));
            fs::create_dir_all(&out_dir).unwrap();
            let new_dir = work.join("new_dir");

            let res = run_cmd(&work, src, &format!("new_dir/nested/../../out_dir.{ext}"));
            assert_eq!(res.status.code(), Some(1), "{tag}/out_dir: must fail");
            assert!(out_dir.is_dir());
            assert!(
                !new_dir.exists(),
                "{tag}/out_dir: newly created dir must be rolled back"
            );
        }

        // (c) <out>.part is a symlink to a victim file
        //     (kills R11, Code-Kset-Write, R16-Kset, R17-Gr/Ktab u64/u128)
        {
            let work = dir.path().join(format!("{tag}_part_symlink"));
            fs::create_dir_all(&work).unwrap();
            let victim = work.join("part_victim.txt");
            fs::write(&victim, b"part-victim-untouched").unwrap();
            let part_link = work.join(format!("out.{ext}.part"));
            symlink(&victim, &part_link).unwrap();
            let out_path = work.join(format!("out.{ext}"));
            let new_dir = work.join("new_dir");

            let res = run_cmd(&work, src, &format!("new_dir/nested/../../out.{ext}"));
            assert_eq!(res.status.code(), Some(1), "{tag}/part_symlink: must fail");
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("symlink"),
                "{tag}/part_symlink: expected symlink refusal, got: {stderr}"
            );
            assert_eq!(
                fs::read(&victim).unwrap(),
                b"part-victim-untouched",
                "{tag}/part_symlink: victim file must remain untouched"
            );
            assert!(
                part_link.is_symlink(),
                "{tag}/part_symlink: .part must remain a symlink"
            );
            assert!(
                !out_path.exists(),
                "{tag}/part_symlink: final output must not exist"
            );
            assert!(
                !new_dir.exists(),
                "{tag}/part_symlink: newly created dir must be rolled back"
            );
        }

        // (d) <out>.part is an existing directory (kills R11, R16-Kset, R17-Gr/Ktab u64/u128)
        {
            let work = dir.path().join(format!("{tag}_part_dir"));
            let part_dir = work.join(format!("out.{ext}.part"));
            fs::create_dir_all(&part_dir).unwrap();
            let out_path = work.join(format!("out.{ext}"));
            let new_dir = work.join("new_dir");

            let res = run_cmd(&work, src, &format!("new_dir/nested/../../out.{ext}"));
            assert_eq!(res.status.code(), Some(1), "{tag}/part_dir: must fail");
            assert!(part_dir.is_dir());
            assert!(!out_path.exists());
            assert!(
                !new_dir.exists(),
                "{tag}/part_dir: newly created dir must be rolled back"
            );
        }

        // (e) <out>.part is an existing regular file inside a read-only directory
        //     (cannot be removed/replaced by create_part)
        if ro_enforced {
            let work = dir.path().join(format!("{tag}_part_ro_file"));
            let ro_out = work.join("ro_out");
            fs::create_dir_all(&ro_out).unwrap();
            let part_file = ro_out.join(format!("out.{ext}.part"));
            fs::write(&part_file, b"stale-part-readonly").unwrap();
            fs::set_permissions(&ro_out, fs::Permissions::from_mode(0o555)).unwrap();
            let _guard = RestoreModeGuard {
                path: ro_out.clone(),
                mode: 0o755,
            };
            let new_dir = work.join("new_dir");

            let res = run_cmd(
                &work,
                src,
                &format!("new_dir/nested/../../ro_out/out.{ext}"),
            );
            assert_eq!(res.status.code(), Some(1), "{tag}/part_ro_file: must fail");
            assert_eq!(fs::read(&part_file).unwrap(), b"stale-part-readonly");
            assert!(!ro_out.join(format!("out.{ext}")).exists());
            assert!(
                !new_dir.exists(),
                "{tag}/part_ro_file: newly created dir must be rolled back"
            );
        } else {
            let _ = writeln!(
                std::io::stderr(),
                "skip: chmod 0o555 is not enforced here, so the read-only directory case runs by hand"
            );
        }
    }

    // (f) ensure_expand_parent_dir post-parent same-file rollback (kills R16-Expand-SameFile)
    //     across .kset, .grk (k=21/40), and .ktab (k=21/40).
    for (tag, ext, payload) in [
        ("same_kset_k21", "kset", spss21_bytes.as_slice()),
        ("same_grk_k21", "grk", spss21_bytes.as_slice()),
        ("same_grk_k40", "grk", spss40_bytes.as_slice()),
        ("same_ktab_k21", "ktab", spss21_bytes.as_slice()),
        ("same_ktab_k40", "ktab", spss40_bytes.as_slice()),
    ] {
        let work = dir.path().join(tag);
        fs::create_dir_all(&work).unwrap();
        let file_name = format!("x.{ext}");
        let inp = work.join(&file_name);
        fs::write(&inp, payload).unwrap();
        let new_dir = work.join("new_dir");

        let res = grm_bin()
            .current_dir(&work)
            .args([
                "kcount",
                "expand",
                "--input",
                &file_name,
                "--out",
                &format!("new_dir/nested/../../{file_name}"),
            ])
            .output()
            .unwrap();
        assert_eq!(res.status.code(), Some(1), "{tag}: must fail");
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("same file"),
            "{tag}: expected same-file error, got: {stderr}"
        );
        assert!(
            !new_dir.exists(),
            "{tag}: ensure_expand_parent_dir must roll back new_dir"
        );
        assert_eq!(fs::read(&inp).unwrap(), payload);
    }
}

#[cfg(unix)]
#[test]
fn cli_archive_and_expand_full_disk_rolls_back_part_and_dirs() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(143_012);

    // 260,000 bp random synthetic FASTA -> ~65 KiB .spss (> 32 KiB tmpfs).
    let big_seq = rand_dna(&mut rng, 260_000);
    let big_fna = dir.path().join("big.fna");
    fs::write(&big_fna, [b">c1\n".as_slice(), &big_seq, b"\n"].concat()).unwrap();

    // 24,000 bp random synthetic FASTA -> .spss expands to > 120 KiB for each
    // of .kset, .grk (k=21 & k=40), and .ktab (k=21 & k=40) (> 32 KiB tmpfs).
    let med_seq = rand_dna(&mut rng, 24_000);
    let med_fna = dir.path().join("med.fna");
    fs::write(&med_fna, [b">c1\n".as_slice(), &med_seq, b"\n"].concat()).unwrap();

    let med21_spss = dir.path().join("med21.spss");
    archive_from_fasta(&med_fna, &med21_spss, 21, "sample", InputModality::Assembly).unwrap();
    let med40_spss = dir.path().join("med40.spss");
    archive_from_fasta(&med_fna, &med40_spss, 40, "sample", InputModality::Assembly).unwrap();

    let mnt = dir.path().join("mnt");
    fs::create_dir(&mnt).unwrap();
    let err_log = dir.path().join("err.log");

    let script = r#"set -u
mnt="$1"
grm="$2"
big_fna="$3"
med21="$4"
med40="$5"
err="$6"

mount -t tmpfs -o size=32k none "$mnt" || { echo skip-mount; exit 0; }

check_empty() {
    label="$1"
    if [ -n "$(ls -A "$mnt")" ]; then
        echo "FAIL $label left entries in tmpfs:"
        ls -laR "$mnt"
        echo "stderr:"
        cat "$err"
        exit 5
    fi
    if ! grep -Eiq 'no space|space left|os error 28' "$err"; then
        echo "FAIL $label did not hit ENOSPC; stderr was:"
        cat "$err"
        exit 6
    fi
}

if "$grm" kcount archive --input "$big_fna" --k 21 --out "$mnt/full/a/out.spss" >/dev/null 2>"$err"; then
    echo "FAIL archive_spss unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty archive_spss

if "$grm" kcount expand --input "$med21" --out "$mnt/full/a/out.kset" >/dev/null 2>"$err"; then
    echo "FAIL expand_kset unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty expand_kset

if "$grm" kcount expand --input "$med21" --out "$mnt/full/a/out.grk" >/dev/null 2>"$err"; then
    echo "FAIL expand_grk_k21 unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty expand_grk_k21

if "$grm" kcount expand --input "$med40" --out "$mnt/full/a/out.grk" >/dev/null 2>"$err"; then
    echo "FAIL expand_grk_k40 unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty expand_grk_k40

if "$grm" kcount expand --input "$med21" --out "$mnt/full/a/out.ktab" >/dev/null 2>"$err"; then
    echo "FAIL expand_ktab_k21 unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty expand_ktab_k21

if "$grm" kcount expand --input "$med40" --out "$mnt/full/a/out.ktab" >/dev/null 2>"$err"; then
    echo "FAIL expand_ktab_k40 unexpectedly succeeded on 32k tmpfs"; exit 4
fi
check_empty expand_ktab_k40

echo "full-disk-rollback-ok"
"#;

    let grm_path = Path::new(env!("CARGO_BIN_EXE_grm"));
    if let Some((passed, text)) = in_mount_namespace(
        &[
            mnt.as_os_str(),
            grm_path.as_os_str(),
            big_fna.as_os_str(),
            med21_spss.as_os_str(),
            med40_spss.as_os_str(),
            err_log.as_os_str(),
        ],
        script,
    ) {
        assert!(passed && text.contains("full-disk-rollback-ok"), "{text}");
    }
}

// ---------------------------------------------------------------------------
// 12. Ruling 146 regression test (all inputs are synthetic):
//     - Small tmpfs sweep for `grm kcount expand` to `.kset` v1 (`k = 21`)
//       running 8 pairs of size and disk inside `unshare -rm` (500 synthetic
//       bases at 8, 12, 16, and 24 KiB; 1,000 synthetic bases at 12 and
//       16 KiB; 1,500 synthetic bases at 12 and 16 KiB; not 12 pairs): every
//       run must either exit 0 with an intact `.kset` that passes
//       `inspect --verify` and decodes back to the exact expected k-mer set
//       (with no `.part` left behind), or exit 1 leaving the tmpfs completely
//       empty (kills K12: dropping `w.flush()?` in `kset::write_checked`).
// ---------------------------------------------------------------------------

#[cfg(unix)]
#[test]
fn cli_expand_kset_small_tmpfs_sweep_either_reads_back_or_leaves_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(146_012);

    let mut make_archive = |label: &str, bases: usize| -> (std::path::PathBuf, Vec<u64>) {
        let seq = rand_dna(&mut rng, bases);
        let fna = dir.path().join(format!("{label}.fna"));
        fs::write(&fna, [b">c1\n".as_slice(), &seq, b"\n"].concat()).unwrap();
        let spss = dir.path().join(format!("{label}.spss"));
        let summary =
            archive_from_fasta(&fna, &spss, 21, "sample", InputModality::Assembly).unwrap();
        let (hdr, keys) = expand_spss_keys::<u64>(&spss).unwrap();
        assert_eq!(hdr.k, 21);
        assert_eq!(hdr.n_kmers, summary.n_kmers);
        assert_eq!(keys.len() as u64, summary.n_kmers);
        (spss, keys)
    };

    let (spss_500, keys_500) = make_archive("synth_500", 500);
    let (spss_1000, keys_1000) = make_archive("synth_1000", 1_000);
    let (spss_1500, keys_1500) = make_archive("synth_1500", 1_500);

    let mnt = dir.path().join("mnt");
    fs::create_dir(&mnt).unwrap();
    let work = dir.path().join("work");
    fs::create_dir(&work).unwrap();

    let script = r#"set -u
mnt="$1"
grm="$2"
work="$3"
s500="$4"
s1000="$5"
s1500="$6"
err="$work/err.log"

run_case() {
    tag="$1"
    spss="$2"
    size_k="$3"

    mount -t tmpfs -o "size=${size_k}k" none "$mnt" || { echo skip-mount; exit 0; }

    "$grm" kcount expand --input "$spss" --out "$mnt/full/a/out.kset" >/dev/null 2>"$err"
    rc=$?

    if [ "$rc" -eq 0 ]; then
        if [ ! -f "$mnt/full/a/out.kset" ]; then
            echo "FAIL $tag exit 0 without output file"
            umount "$mnt"
            exit 4
        fi
        if [ -e "$mnt/full/a/out.kset.part" ]; then
            echo "FAIL $tag exit 0 left .part file behind"
            ls -la "$mnt/full/a"
            umount "$mnt"
            exit 4
        fi
        if ! cp "$mnt/full/a/out.kset" "$work/${tag}.kset"; then
            echo "FAIL $tag could not copy exit-0 kset out of tmpfs"
            umount "$mnt"
            exit 7
        fi
        if ! "$grm" kcount inspect --input "$mnt/full/a/out.kset" --verify >/dev/null 2>"$err"; then
            echo "FAIL $tag exit 0 produced unreadable or truncated .kset:"
            ls -la "$mnt/full/a"
            cat "$err"
            umount "$mnt"
            exit 4
        fi
    elif [ "$rc" -eq 1 ]; then
        if [ -n "$(ls -A "$mnt")" ]; then
            echo "FAIL $tag exit 1 left entries in tmpfs:"
            ls -laR "$mnt"
            echo "stderr:"
            cat "$err"
            umount "$mnt"
            exit 5
        fi
    else
        echo "FAIL $tag unexpected exit code $rc:"
        cat "$err"
        umount "$mnt"
        exit 6
    fi

    umount "$mnt" || { echo "FAIL $tag umount failed"; exit 3; }
}

run_case b500_8k "$s500" 8
run_case b500_12k "$s500" 12
run_case b500_16k "$s500" 16
run_case b500_24k "$s500" 24
run_case b1000_12k "$s1000" 12
run_case b1000_16k "$s1000" 16
run_case b1500_12k "$s1500" 12
run_case b1500_16k "$s1500" 16

echo "kset-small-tmpfs-sweep-ok"
"#;

    let grm_path = Path::new(env!("CARGO_BIN_EXE_grm"));
    if let Some((passed, text)) = in_mount_namespace(
        &[
            mnt.as_os_str(),
            grm_path.as_os_str(),
            work.as_os_str(),
            spss_500.as_os_str(),
            spss_1000.as_os_str(),
            spss_1500.as_os_str(),
        ],
        script,
    ) {
        assert!(
            passed && text.contains("kset-small-tmpfs-sweep-ok"),
            "{text}"
        );

        let expected_by_tag: [(&str, &[u64]); 8] = [
            ("b500_8k", &keys_500),
            ("b500_12k", &keys_500),
            ("b500_16k", &keys_500),
            ("b500_24k", &keys_500),
            ("b1000_12k", &keys_1000),
            ("b1000_16k", &keys_1000),
            ("b1500_12k", &keys_1500),
            ("b1500_16k", &keys_1500),
        ];
        let mut verified_readbacks = 0usize;
        for (tag, want_keys) in expected_by_tag {
            let copied = work.join(format!("{tag}.kset"));
            if copied.exists() {
                let reader = kset::KsetReader::open(&copied).unwrap_or_else(|e| {
                    panic!("{tag}: exit-0 kset failed KsetReader::open: {e:#}")
                });
                assert_eq!(reader.k, 21, "{tag}: wrong k");
                assert_eq!(reader.name, "sample", "{tag}: wrong sample name");
                assert_eq!(
                    reader.n_kmers as usize,
                    want_keys.len(),
                    "{tag}: wrong n_kmers"
                );
                assert_eq!(
                    reader.read_all().unwrap(),
                    want_keys,
                    "{tag}: decoded k-mer set mismatch"
                );
                verified_readbacks += 1;
            }
        }
        assert!(
            verified_readbacks >= 1,
            "expected at least one tmpfs size in sweep to fit and verify full kset readback"
        );
    }
}

// ---------------------------------------------------------------------------
// 13. Ruling 151 regression tests (all inputs are synthetic):
//     - `grm kcount preflight` missing-parent same-file refusal across all 6
//       shapes with clean directory rollback (no stray `new/` left behind).
//     - `grm kcount preflight --out new/sub/o.json` creating missing nested
//       parent directories inside `write_json_atomic`.
//     - `grm kcount count --keep-record-ids` vs default anonymized labels in
//       `.prof.bin`.
//     - `grm kcount count --min-qual 20` vs default `min_qual = 0` filtering
//       low-quality FASTQ bases in `.ktab`.
// ---------------------------------------------------------------------------

#[test]
fn cli_preflight_refuses_missing_parent_same_file_in_five_shapes() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(151_001);
    let seq_a = rand_dna(&mut rng, 90);
    let seq_b = rand_dna(&mut rng, 90);
    let fa_a = [b">synth_a\n".as_slice(), &seq_a, b"\n"].concat();
    let fa_b = [b">synth_b\n".as_slice(), &seq_b, b"\n"].concat();

    struct ShapeCase<'a> {
        label: &'a str,
        files: &'a [(&'a str, &'a [u8])],
        input_args: &'a [&'a str],
        out_arg: &'a str,
        expect_part_msg: bool,
        absent_out: Option<&'a str>,
    }

    let cases = [
        ShapeCase {
            label: "shape1_single_missing_parent",
            files: &[("in.fna", &fa_a)],
            input_args: &["in.fna"],
            out_arg: "new/../in.fna",
            expect_part_msg: false,
            absent_out: None,
        },
        ShapeCase {
            label: "shape2_nested_missing_parents",
            files: &[("in.fna", &fa_a)],
            input_args: &["in.fna"],
            out_arg: "new/sub/../../in.fna",
            expect_part_msg: false,
            absent_out: None,
        },
        ShapeCase {
            label: "shape3_dot_slash_input",
            files: &[("in.fna", &fa_a)],
            input_args: &["./in.fna"],
            out_arg: "new/../in.fna",
            expect_part_msg: false,
            absent_out: None,
        },
        ShapeCase {
            label: "shape4_multi_input_second_collides",
            files: &[("a.fna", &fa_a), ("b.fna", &fa_b)],
            input_args: &["a.fna", "b.fna"],
            out_arg: "new/../b.fna",
            expect_part_msg: false,
            absent_out: None,
        },
        ShapeCase {
            label: "shape5_part_collision_with_missing_parent",
            files: &[("o.json.part", &fa_a)],
            input_args: &["o.json.part"],
            out_arg: "new/../o.json",
            expect_part_msg: true,
            absent_out: Some("o.json"),
        },
        ShapeCase {
            label: "shape6_multi_input_first_collides",
            files: &[("in.fna", &fa_a), ("b.fna", &fa_b)],
            input_args: &["in.fna", "b.fna"],
            out_arg: "new/../in.fna",
            expect_part_msg: false,
            absent_out: None,
        },
    ];

    for case in cases {
        let case_dir = dir.path().join(case.label);
        fs::create_dir_all(&case_dir).unwrap();
        for &(name, bytes) in case.files {
            fs::write(case_dir.join(name), bytes).unwrap();
        }
        assert!(
            !case_dir.join("new").exists(),
            "{}: new/ must be absent before command",
            case.label
        );

        let mut cmd = grm_bin();
        cmd.current_dir(&case_dir).args(["kcount", "preflight"]);
        for &inp in case.input_args {
            cmd.args(["--input", inp]);
        }
        cmd.args(["--k", "21", "--out", case.out_arg]);

        let output = cmd.output().unwrap();
        assert_eq!(
            output.status.code(),
            Some(1),
            "{}: expected exit code 1, stdout={}, stderr={}",
            case.label,
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains("refusing to write"),
            "{}: stderr must contain 'refusing to write', got: {stderr}",
            case.label
        );
        if case.expect_part_msg {
            assert!(
                stderr.contains("temporary .part output"),
                "{}: stderr must contain 'temporary .part output', got: {stderr}",
                case.label
            );
        }
        for &(name, want_bytes) in case.files {
            assert_eq!(
                fs::read(case_dir.join(name)).unwrap(),
                want_bytes,
                "{}: input {name} must remain byte-for-byte unchanged",
                case.label
            );
        }
        assert!(
            !case_dir.join("new").exists(),
            "{}: newly created new/ directory must be rolled back",
            case.label
        );
        if let Some(absent) = case.absent_out {
            assert!(
                !case_dir.join(absent).exists(),
                "{}: {absent} must not be created",
                case.label
            );
        }
    }

    // Verify pre-existing parent directories and pre-existing files used as a
    // parent component are never removed on rollback or failure.
    let keep_dir = dir.path().join("preserve_preexisting");
    let existing_dir = keep_dir.join("existing_dir");
    fs::create_dir_all(&existing_dir).unwrap();
    let in_fna = keep_dir.join("in.fna");
    fs::write(&in_fna, &fa_a).unwrap();
    let existing_file = keep_dir.join("existing_file");
    fs::write(&existing_file, b"preexisting-file-bytes").unwrap();

    let out_keep = grm_bin()
        .current_dir(&keep_dir)
        .args([
            "kcount",
            "preflight",
            "--input",
            "in.fna",
            "--k",
            "21",
            "--out",
            "existing_dir/new/../../in.fna",
        ])
        .output()
        .unwrap();
    assert_eq!(out_keep.status.code(), Some(1));
    assert!(existing_dir.is_dir(), "pre-existing directory must remain");
    assert!(
        !existing_dir.join("new").exists(),
        "newly created child directory must be rolled back"
    );
    assert_eq!(fs::read(&in_fna).unwrap(), fa_a);

    let out_file_parent = grm_bin()
        .current_dir(&keep_dir)
        .args([
            "kcount",
            "preflight",
            "--input",
            "in.fna",
            "--k",
            "21",
            "--out",
            "existing_file/o.json",
        ])
        .output()
        .unwrap();
    assert_eq!(out_file_parent.status.code(), Some(1));
    assert_eq!(
        fs::read(&existing_file).unwrap(),
        b"preexisting-file-bytes",
        "pre-existing file used as parent component must remain untouched"
    );
}

#[test]
fn cli_preflight_creates_missing_nested_parents_and_writes_report() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(151_003);
    let seq = rand_dna(&mut rng, 120);
    let fa_bytes = [b">synth_nested\n".as_slice(), &seq, b"\n"].concat();
    let in_path = dir.path().join("in.fna");
    fs::write(&in_path, &fa_bytes).unwrap();

    let space = KmerSpace::new(21);
    let (expected_vals, _) = kset::count_file(&in_path, &space, 1).unwrap();
    let expected_f0 = expected_vals.len() as u64;
    assert!(expected_f0 > 0);

    assert!(!dir.path().join("new").exists());
    let output = grm_bin()
        .current_dir(dir.path())
        .args([
            "kcount",
            "preflight",
            "--input",
            "in.fna",
            "--k",
            "21",
            "--out",
            "new/sub/o.json",
        ])
        .output()
        .unwrap();
    assert_eq!(
        output.status.code(),
        Some(0),
        "preflight --out new/sub/o.json failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let out_file = dir.path().join("new/sub/o.json");
    let part_file = dir.path().join("new/sub/o.json.part");
    assert!(out_file.is_file(), "new/sub/o.json must be created");
    assert!(!part_file.exists(), "new/sub/o.json.part must not remain");
    assert_eq!(fs::read(&in_path).unwrap(), fa_bytes);

    let report: serde_json::Value = serde_json::from_slice(&fs::read(&out_file).unwrap()).unwrap();
    assert_eq!(report["k"].as_u64(), Some(21));
    assert_eq!(report["sample"].as_str(), Some(DEFAULT_SAMPLE_NAME));
    assert_eq!(report["f0_est"].as_u64(), Some(expected_f0));
    assert_eq!(
        report["total_kmer_occurrences"].as_u64(),
        Some((seq.len() - 21 + 1) as u64)
    );
}

#[test]
fn cli_count_keep_record_ids_writes_record_names_in_profile() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(151_004);
    let seq_alpha = rand_dna(&mut rng, 60);
    let seq_beta = rand_dna(&mut rng, 60);

    let fa_bytes = [
        b">synth_rec_alpha\n".as_slice(),
        &seq_alpha,
        b"\n>synth_rec_beta\n",
        &seq_beta,
        b"\n",
    ]
    .concat();
    let in_path = dir.path().join("synth.fna");
    fs::write(&in_path, &fa_bytes).unwrap();

    let kept_tab = dir.path().join("kept.ktab");
    let kept_prof = dir.path().join("kept.prof.bin");
    let out_kept = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            in_path.to_str().unwrap(),
            "--k",
            "21",
            "--out",
            kept_tab.to_str().unwrap(),
            "--profile-out",
            kept_prof.to_str().unwrap(),
            "--keep-record-ids",
        ])
        .output()
        .unwrap();
    assert_eq!(
        out_kept.status.code(),
        Some(0),
        "kcount count --keep-record-ids failed: {}",
        String::from_utf8_lossy(&out_kept.stderr)
    );
    let (kept_hdr, kept_profiles) = read_profiles_verified(&kept_prof).unwrap();
    assert_eq!(kept_hdr.k, 21);
    let kept_names: Vec<&str> = kept_profiles.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(kept_names, vec!["synth_rec_alpha", "synth_rec_beta"]);
    for prof in &kept_profiles {
        assert_eq!(prof.seq_len, 60);
        assert_eq!(prof.counts.len(), 60 - 21 + 1);
        assert!(prof.counts.iter().all(|&c| c >= 1));
    }

    let anon_tab = dir.path().join("anon.ktab");
    let anon_prof = dir.path().join("anon.prof.bin");
    let out_anon = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            in_path.to_str().unwrap(),
            "--k",
            "21",
            "--out",
            anon_tab.to_str().unwrap(),
            "--profile-out",
            anon_prof.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        out_anon.status.code(),
        Some(0),
        "kcount count without --keep-record-ids failed: {}",
        String::from_utf8_lossy(&out_anon.stderr)
    );
    let (anon_hdr, anon_profiles) = read_profiles_verified(&anon_prof).unwrap();
    assert_eq!(anon_hdr.k, 21);
    let anon_names: Vec<&str> = anon_profiles.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(anon_names, vec!["r000001", "r000002"]);
    assert!(!anon_names.contains(&"synth_rec_alpha"));
    assert!(!anon_names.contains(&"synth_rec_beta"));
}

#[test]
fn cli_count_min_qual_20_filters_low_quality_fastq_in_table() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21usize;
    let mut rng = ChaCha8Rng::seed_from_u64(151_005);

    // Three synthetic 40-bp reads:
    // - read_q20: all bases at boundary Phred 20 ('5' = ASCII 53) -> all 20 k-mers kept at --min-qual 20.
    // - read_q19: index 19 at Phred 19 ('4' = ASCII 52), rest Phred 30 ('?') -> split into 19 bp + 20 bp (< 21), 0 k-mers at --min-qual 20.
    // - read_q5:  index 20 at Phred 5  ('&' = ASCII 38), rest Phred 30 ('?') -> split into 20 bp + 19 bp (< 21), 0 k-mers at --min-qual 20.
    let read_q20 = rand_dna(&mut rng, 40);
    let read_q19 = rand_dna(&mut rng, 40);
    let read_q5 = rand_dna(&mut rng, 40);

    let qual_q20 = vec![b'5'; 40];
    let mut qual_q19 = vec![b'?'; 40];
    qual_q19[19] = b'4';
    let mut qual_q5 = vec![b'?'; 40];
    qual_q5[20] = b'&';

    let mut fq = Vec::new();
    for (name, seq, qual) in [
        (b"@synth_hi_q20\n".as_slice(), &read_q20, &qual_q20),
        (b"@synth_lo_q19\n".as_slice(), &read_q19, &qual_q19),
        (b"@synth_lo_q5\n".as_slice(), &read_q5, &qual_q5),
    ] {
        fq.extend_from_slice(name);
        fq.extend_from_slice(seq);
        fq.extend_from_slice(b"\n+\n");
        fq.extend_from_slice(qual);
        fq.push(b'\n');
    }
    let fq_path = dir.path().join("synth.fq");
    fs::write(&fq_path, &fq).unwrap();

    let space = KmerSpace64::new(k);
    let collect_expected = |seqs: &[&[u8]]| -> Vec<(u64, u32)> {
        let mut counts: BTreeMap<u64, u32> = BTreeMap::new();
        for &seq in seqs {
            for win in seq.windows(k) {
                let canon = space.canonical(std::str::from_utf8(win).unwrap()).unwrap();
                let mixed = space.mix(canon);
                *counts.entry(mixed).or_insert(0) += 1;
            }
        }
        counts.into_iter().collect()
    };
    let expected_q0 = collect_expected(&[&read_q20, &read_q19, &read_q5]);
    let expected_q20 = collect_expected(&[&read_q20]);
    assert!(
        expected_q20.len() < expected_q0.len(),
        "expected filtered k-mer set to be strictly smaller than unfiltered set"
    );

    let q0_tab = dir.path().join("q0.ktab");
    let out_q0 = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fq_path.to_str().unwrap(),
            "--k",
            "21",
            "--out",
            q0_tab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        out_q0.status.code(),
        Some(0),
        "kcount count (default min_qual=0) failed: {}",
        String::from_utf8_lossy(&out_q0.stderr)
    );
    let q0_summary: serde_json::Value = serde_json::from_slice(&out_q0.stdout).unwrap();
    assert_eq!(q0_summary["qc"]["min_qual_applied"].as_u64(), Some(0));
    let q0_entries = KtabReader::open_verified(&q0_tab)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(q0_entries, expected_q0);

    let q20_tab = dir.path().join("q20.ktab");
    let out_q20 = grm_bin()
        .args([
            "kcount",
            "count",
            "--input",
            fq_path.to_str().unwrap(),
            "--k",
            "21",
            "--min-qual",
            "20",
            "--out",
            q20_tab.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert_eq!(
        out_q20.status.code(),
        Some(0),
        "kcount count --min-qual 20 failed: {}",
        String::from_utf8_lossy(&out_q20.stderr)
    );
    let q20_summary: serde_json::Value = serde_json::from_slice(&out_q20.stdout).unwrap();
    assert_eq!(q20_summary["qc"]["min_qual_applied"].as_u64(), Some(20));
    let q20_entries = KtabReader::open_verified(&q20_tab)
        .unwrap()
        .read_all::<u64>()
        .unwrap();
    assert_eq!(q20_entries, expected_q20);
    assert!(
        q20_entries.len() < q0_entries.len(),
        "q20 table ({}) must have strictly fewer distinct k-mers than q0 table ({})",
        q20_entries.len(),
        q0_entries.len()
    );
}

#[test]
fn spss_reads_pre_fix_cli_archives_with_unchanged_digest() {
    // Exact synthetic .spss bytes written by pre-fix CLI at commit 1aa91af2.
    const PRE_FIX_K21_BYTES: [u8; 113] = [
        0x47, 0x52, 0x4d, 0x53, 0x50, 0x53, 0x31, 0x00, 0x15, 0x01, 0x00, 0x00, 0x0b, 0x00, 0x00,
        0x00, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x30, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0xef, 0xdd, 0x00, 0xdc,
        0x9a, 0x2e, 0xe0, 0x26, 0x6f, 0xf6, 0x04, 0x13, 0x16, 0x4f, 0xb9, 0xb5, 0x5a, 0xcc, 0x48,
        0xb4, 0xec, 0xef, 0xe2, 0xba, 0x01, 0x75, 0x9f, 0xfc, 0x4e, 0x70, 0x25, 0xf6, 0xe3, 0xe5,
        0x04, 0x0d, 0x1c, 0x03, 0xcd, 0x70, 0x72, 0x65, 0x5f, 0x66, 0x69, 0x78, 0x5f, 0x6b, 0x32,
        0x31, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x03, 0x3a, 0xc5, 0x90, 0x6f,
        0x72, 0x78, 0xe4, 0x29, 0x5f, 0xa0, 0x27, 0x8d,
    ];
    const PRE_FIX_K21_FNV64: u64 = 0xe02e_9adc_00dd_ef03;
    const PRE_FIX_K21_SHA256: &str =
        "266ff60413164fb9b55acc48b4ecefe2ba01759ffc4e7025f6e3e5040d1c03cd";

    const PRE_FIX_K33_BYTES: [u8; 109] = [
        0x47, 0x52, 0x4d, 0x53, 0x50, 0x53, 0x31, 0x00, 0x21, 0x01, 0x00, 0x00, 0x0b, 0x00, 0x00,
        0x00, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x24, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xe1, 0x98, 0x9f, 0x66, 0xb3,
        0x04, 0x04, 0x6a, 0x4f, 0xde, 0x5a, 0xe7, 0xcc, 0x4d, 0xfc, 0x24, 0xfa, 0x1f, 0x6c, 0xf2,
        0x45, 0xed, 0xb2, 0x88, 0x58, 0x49, 0xee, 0xf6, 0x2c, 0xeb, 0x26, 0xe0, 0x4b, 0xe0, 0x4f,
        0xdd, 0x80, 0x2a, 0x4f, 0xf8, 0x70, 0x72, 0x65, 0x5f, 0x66, 0x69, 0x78, 0x5f, 0x6b, 0x33,
        0x33, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x4b, 0x39, 0x9c, 0xf1, 0x63,
        0xac, 0x0d, 0x5b, 0xe4,
    ];
    const PRE_FIX_K33_FNV64: u64 = 0x6a04_04b3_669f_98e1;
    const PRE_FIX_K33_SHA256: &str =
        "4fde5ae7cc4dfc24fa1f6cf245edb2885849eef62ceb26e04be04fdd802a4ff8";

    let to_hex =
        |bytes: &[u8]| -> String { bytes.iter().map(|b| format!("{b:02x}")).collect::<String>() };

    let dir = tempfile::tempdir().unwrap();
    let pre21_path = dir.path().join("pre_fix_k21.spss");
    let pre33_path = dir.path().join("pre_fix_k33.spss");
    fs::write(&pre21_path, PRE_FIX_K21_BYTES).unwrap();
    fs::write(&pre33_path, PRE_FIX_K33_BYTES).unwrap();

    // 1) Verify both pre-fix archives keep exact fnv64 and digest_sha256.
    let v21 = verify_spss_with_digests(&pre21_path, None).unwrap();
    assert_eq!(v21.header.k, 21);
    assert_eq!(v21.header.name, "pre_fix_k21");
    assert_eq!(v21.header.n_kmers, 8);
    assert_eq!(v21.header.fnv64_digest, PRE_FIX_K21_FNV64);
    assert_eq!(to_hex(&v21.header.digest_sha256), PRE_FIX_K21_SHA256);

    let v33 = verify_spss_with_digests(&pre33_path, None).unwrap();
    assert_eq!(v33.header.k, 33);
    assert_eq!(v33.header.name, "pre_fix_k33");
    assert_eq!(v33.header.n_kmers, 4);
    assert_eq!(v33.header.fnv64_digest, PRE_FIX_K33_FNV64);
    assert_eq!(to_hex(&v33.header.digest_sha256), PRE_FIX_K33_SHA256);

    // 2) Pre-fix k = 21 archive expands identically as BOTH u64 and u128,
    //    and pre-fix k = 33 archive expands cleanly as u128.
    let (h21_64, keys21_64) = expand_spss_keys::<u64>(&pre21_path).unwrap();
    let (h21_128, keys21_128) = expand_spss_keys::<u128>(&pre21_path).unwrap();
    assert_eq!(h21_64, h21_128);
    assert_eq!(keys21_64.len(), 8);
    assert_eq!(
        keys21_128,
        keys21_64
            .iter()
            .copied()
            .map(u128::from)
            .collect::<Vec<_>>()
    );

    let (h33_128, keys33_128) = expand_spss_keys::<u128>(&pre33_path).unwrap();
    assert_eq!(h33_128.k, 33);
    assert_eq!(h33_128.fnv64_digest, PRE_FIX_K33_FNV64);
    assert_eq!(keys33_128.len(), 4);

    // 3) Post-fix CLI produces byte-for-byte identical archives, fnv64, and header_sha256.
    let k21_fa = dir.path().join("k21.fna");
    let k21_seq1 = [
        b"ACGT".as_slice(),
        b"CGGA",
        b"TTCC",
        b"AAGG",
        b"TCGA",
        b"CTAG",
    ]
    .concat();
    let k21_seq2 = [
        b"GGTA".as_slice(),
        b"CCAT",
        b"AACG",
        b"TTGC",
        b"GATC",
        b"AGTC",
    ]
    .concat();
    fs::write(
        &k21_fa,
        [b">c1\n".as_slice(), &k21_seq1, b"\n>c2\n", &k21_seq2, b"\n"].concat(),
    )
    .unwrap();

    let post21_path = dir.path().join("post_fix_k21.spss");
    let out21 = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            k21_fa.to_str().unwrap(),
            "--out",
            post21_path.to_str().unwrap(),
            "--k",
            "21",
            "--name",
            "pre_fix_k21",
            "--modality",
            "assembly",
        ])
        .output()
        .unwrap();
    assert!(
        out21.status.success(),
        "post-fix archive k=21 failed: {}",
        String::from_utf8_lossy(&out21.stderr)
    );
    let j21: serde_json::Value = serde_json::from_slice(&out21.stdout).unwrap();
    assert_eq!(j21["fnv64"], format!("{PRE_FIX_K21_FNV64:016x}"));
    assert_eq!(j21["header_sha256"], PRE_FIX_K21_SHA256);
    assert_eq!(fs::read(&post21_path).unwrap(), PRE_FIX_K21_BYTES);

    let k33_fa = dir.path().join("k33.fna");
    let k33_seq = [
        b"ACGT".as_slice(),
        b"GGCA",
        b"TTAG",
        b"CCAT",
        b"GCTA",
        b"AATG",
        b"CGAT",
        b"TACG",
        b"GTCA",
    ]
    .concat();
    fs::write(&k33_fa, [b">c1\n".as_slice(), &k33_seq, b"\n"].concat()).unwrap();

    let post33_path = dir.path().join("post_fix_k33.spss");
    let out33 = grm_bin()
        .args([
            "kcount",
            "archive",
            "--input",
            k33_fa.to_str().unwrap(),
            "--out",
            post33_path.to_str().unwrap(),
            "--k",
            "33",
            "--name",
            "pre_fix_k33",
            "--modality",
            "assembly",
        ])
        .output()
        .unwrap();
    assert!(
        out33.status.success(),
        "post-fix archive k=33 failed: {}",
        String::from_utf8_lossy(&out33.stderr)
    );
    let j33: serde_json::Value = serde_json::from_slice(&out33.stdout).unwrap();
    assert_eq!(j33["fnv64"], format!("{PRE_FIX_K33_FNV64:016x}"));
    assert_eq!(j33["header_sha256"], PRE_FIX_K33_SHA256);
    assert_eq!(fs::read(&post33_path).unwrap(), PRE_FIX_K33_BYTES);
}
