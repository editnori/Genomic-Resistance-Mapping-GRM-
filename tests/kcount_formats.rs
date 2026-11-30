//! Format integrity, damaged-file resilience, count-encoding boundary,
//! fixed-size regression, modality header, and end-to-end CLI tests for
//! `grm::kcount::format` and `grm kcount convert-v1` / `inspect`.

use grm::dna::KmerSpace;
use grm::kcount::format::{
    AnyTableReader, DEFAULT_SAMPLE_NAME, GrKsetReader, InputModality, KtabReader, KtabWriteMeta,
    MAX_COUNT, MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE, MAX_PROFILE_RUN, ProfileWriteMeta,
    SequenceProfile, TableFormat, check_output_extension, convert_to_gr, convert_to_ktab,
    convert_to_v1, decode_bucket_counts, decode_bucket_keys, decode_profile_runs,
    encode_bucket_counts, encode_bucket_keys, encode_profile_runs, hex_bytes, read_grk_header,
    read_ktab_header, read_profile_header, read_profiles, read_profiles_verified, write_gr_kset,
    write_gr_kset_from_buckets, write_ktab, write_ktab_from_buckets, write_profiles,
    write_profiles_with_meta,
};
use grm::kcount::key::{KmerKey, KmerSpace128};
use grm::kset::{self, BUCKET_BITS, BUCKETS, KsetReader};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use ring::digest::{Context as Sha256Context, SHA256};
use std::fs;
use std::path::Path;
use std::process::Command;

const GRK_DIGEST_START: usize = 40;
const GRK_DIGEST_END: usize = 72;
const KTAB_DIGEST_START: usize = 48;
const KTAB_DIGEST_END: usize = 80;
const PROF_DIGEST_START: usize = 40;
const PROF_DIGEST_END: usize = 72;

fn rehash_slot(bytes: &mut [u8], slot_start: usize, slot_end: usize) {
    let mut sha = Sha256Context::new(&SHA256);
    sha.update(&bytes[..slot_start]);
    sha.update(&bytes[slot_end..]);
    let digest = sha.finish();
    bytes[slot_start..slot_end].copy_from_slice(digest.as_ref());
}

fn sorted_u64_keys(seed: u64, k: usize, n: usize) -> Vec<u64> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let mut vals: Vec<u64> = (0..n).map(|_| rng.random::<u64>() & mask).collect();
    vals.sort_unstable();
    vals.dedup();
    vals
}

fn sorted_u128_keys(seed: u64, k: usize, n: usize) -> Vec<u128> {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mask = if k == 64 {
        u128::MAX
    } else {
        (1u128 << (2 * k)) - 1
    };
    let mut vals: Vec<u128> = (0..n)
        .map(|_| (((rng.random::<u64>() as u128) << 64) | (rng.random::<u64>() as u128)) & mask)
        .collect();
    vals.sort_unstable();
    vals.dedup();
    vals
}

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn write_and_verify_grk_fails(dir: &Path, tag: &str, bytes: &[u8]) {
    let p = dir.join(format!("{tag}.grk"));
    fs::write(&p, bytes).unwrap();
    let res = GrKsetReader::open(&p).and_then(|r| r.read_all::<u64>());
    assert!(res.is_err(), "expected damaged grk {tag} to fail");
}

fn write_and_verify_ktab_fails(dir: &Path, tag: &str, bytes: &[u8]) {
    let p = dir.join(format!("{tag}.ktab"));
    fs::write(&p, bytes).unwrap();
    let res = KtabReader::open(&p).and_then(|r| r.read_all::<u64>());
    assert!(res.is_err(), "expected damaged ktab {tag} to fail");
}

fn write_and_verify_prof_fails(dir: &Path, tag: &str, bytes: &[u8]) {
    let p = dir.join(format!("{tag}.prof.bin"));
    fs::write(&p, bytes).unwrap();
    assert!(
        read_profiles(&p).is_err(),
        "expected damaged prof {tag} to fail"
    );
}

// ---------------------------------------------------------------------------
// 1. Every single-byte flip anywhere in .grk, .ktab, or .prof.bin is caught
// ---------------------------------------------------------------------------

#[test]
fn grk_ktab_and_prof_reject_every_single_byte_flip() {
    let dir = tempfile::tempdir().unwrap();

    // Build compact valid .grk, .ktab (counted), and .prof.bin files.
    let keys31 = sorted_u64_keys(1001, 31, 200);
    let grk_path = dir.path().join("intact.grk");
    write_gr_kset(&grk_path, "sample", 31, InputModality::Assembly, &keys31).unwrap();
    let grk_bytes = fs::read(&grk_path).unwrap();

    let entries31: Vec<(u64, u32)> = keys31
        .iter()
        .enumerate()
        .map(|(i, &k)| {
            let c = match i % 5 {
                0 => 1,
                1 => 255,
                2 => 65_535,
                3 => 65_536,
                _ => u32::MAX,
            };
            (k, c)
        })
        .collect();
    let sat = entries31.iter().filter(|&&(_, c)| c == u32::MAX).count() as u64;
    let ktab_path = dir.path().join("intact.ktab");
    write_ktab(
        &ktab_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        sat,
        &entries31,
    )
    .unwrap();
    let ktab_bytes = fs::read(&ktab_path).unwrap();

    let profs = vec![
        SequenceProfile {
            name: "seq_a".to_string(),
            seq_len: 80,
            counts: vec![1, 1, 2, 2, 2, 0, 0, 300, 65_535, 65_536, u32::MAX, 1],
        },
        SequenceProfile {
            name: "seq_b".to_string(),
            seq_len: 40,
            counts: vec![5, 5, 5, 5],
        },
    ];
    let prof_path = dir.path().join("intact.prof.bin");
    write_profiles(&prof_path, 31, &profs).unwrap();
    let prof_bytes = fs::read(&prof_path).unwrap();

    // Flip EVERY single byte of .prof.bin (header + digest + body).
    let flip_prof = dir.path().join("flip.prof.bin");
    for pos in 0..prof_bytes.len() {
        let mut bad = prof_bytes.clone();
        bad[pos] ^= 0x01;
        fs::write(&flip_prof, &bad).unwrap();
        assert!(
            read_profiles(&flip_prof).is_err(),
            "prof.bin byte flip at offset {pos} of {} went undetected",
            prof_bytes.len()
        );
    }

    // Flip EVERY header/digest/name byte, EVERY payload byte, and sampled
    // bucket-table positions in .grk.
    let grk_data_start = 72 + "sample".len() + (BUCKETS + 1) * 8 + BUCKETS * 4;
    let flip_grk = dir.path().join("flip.grk");
    let mut grk_flips = 0usize;
    for pos in 0..grk_bytes.len() {
        if pos >= 72 + "sample".len() && pos < grk_data_start && pos % 37 != 0 {
            continue;
        }
        let mut bad = grk_bytes.clone();
        bad[pos] ^= 0x01;
        fs::write(&flip_grk, &bad).unwrap();
        let res = GrKsetReader::open(&flip_grk).and_then(|r| r.read_all::<u64>());
        assert!(
            res.is_err(),
            "grk byte flip at offset {pos} of {} went undetected",
            grk_bytes.len()
        );
        grk_flips += 1;
    }
    assert!(
        grk_flips > 1_000,
        "expected >1000 grk flip checks, got {grk_flips}"
    );

    // Flip EVERY header/digest/name byte, EVERY key+count payload byte, and
    // sampled bucket-table positions in .ktab.
    let ktab_data_start = 80 + "sample".len() + 2 * (BUCKETS + 1) * 8 + BUCKETS * 4;
    let flip_ktab = dir.path().join("flip.ktab");
    let mut ktab_flips = 0usize;
    for pos in 0..ktab_bytes.len() {
        if pos >= 80 + "sample".len() && pos < ktab_data_start && pos % 41 != 0 {
            continue;
        }
        let mut bad = ktab_bytes.clone();
        bad[pos] ^= 0x01;
        fs::write(&flip_ktab, &bad).unwrap();
        let res = KtabReader::open(&flip_ktab).and_then(|r| r.read_all::<u64>());
        assert!(
            res.is_err(),
            "ktab byte flip at offset {pos} of {} went undetected",
            ktab_bytes.len()
        );
        ktab_flips += 1;
    }
    assert!(
        ktab_flips > 1_500,
        "expected >1500 ktab flip checks, got {ktab_flips}"
    );
}

// ---------------------------------------------------------------------------
// 2. Damaged-file stress test (900+ damaged files across .grk, .ktab, .prof.bin):
//    truncations, flips, wrong magic, huge lengths (u32::MAX, u64::MAX,
//    1 << 31, 1 << 63) both raw and rehashed -> 0 panics, 100% Err(...)
// ---------------------------------------------------------------------------

#[test]
fn damaged_files_stress_zero_panics_across_grk_ktab_and_prof() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(20261127);

    let keys = sorted_u64_keys(77, 31, 150);
    let grk_path = dir.path().join("base.grk");
    write_gr_kset(&grk_path, "sample", 31, InputModality::Assembly, &keys).unwrap();
    let grk_base = fs::read(&grk_path).unwrap();

    let entries: Vec<(u64, u32)> = keys
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, (i % 500 + 1) as u32))
        .collect();
    let ktab_path = dir.path().join("base.ktab");
    write_ktab(
        &ktab_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &entries,
    )
    .unwrap();
    let ktab_base = fs::read(&ktab_path).unwrap();

    let profs = vec![
        SequenceProfile {
            name: "c1".to_string(),
            seq_len: 120,
            counts: vec![1, 1, 2, 2, 10, 10, 0, 0, 500, 70_000],
        },
        SequenceProfile {
            name: "c2".to_string(),
            seq_len: 50,
            counts: vec![3, 3, 3],
        },
    ];
    let prof_path = dir.path().join("base.prof.bin");
    write_profiles(&prof_path, 31, &profs).unwrap();
    let prof_base = fs::read(&prof_path).unwrap();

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

    // --- .grk damaged cases (300+) ---
    // Truncations
    let mut grk_cuts = vec![0usize, 1, 7, 8, 39, 40, 71, 72, 73, 100, grk_base.len() - 1];
    for _ in 0..80 {
        grk_cuts.push(rng.random_range(0..grk_base.len()));
    }
    for (i, cut) in grk_cuts.into_iter().enumerate() {
        write_and_verify_grk_fails(dir.path(), &format!("trunc_{i}"), &grk_base[..cut]);
        total_cases += 1;
    }
    // Wrong magic & random flips & multi-byte corruption
    for i in 0..160 {
        let mut bad = grk_base.clone();
        if i < 40 {
            let at = i % 8;
            bad[at] ^= 0x55;
        } else {
            let n_flips = rng.random_range(1..=4);
            for _ in 0..n_flips {
                let at = rng.random_range(0..bad.len());
                bad[at] ^= rng.random_range(1u8..=255);
            }
        }
        write_and_verify_grk_fails(dir.path(), &format!("mut_{i}"), &bad);
        total_cases += 1;
    }
    // Huge lengths (both raw and rehashed!) on name_len, n_kmers, bucket offsets, bucket counts
    let grk_table_off = 72 + "sample".len();
    let grk_counts_off = grk_table_off + (BUCKETS + 1) * 8;
    for (idx, &v32) in huge_u32s.iter().enumerate() {
        for rehash in [false, true] {
            // Huge name_len
            let mut bad = grk_base.clone();
            bad[24..28].copy_from_slice(&v32.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, GRK_DIGEST_START, GRK_DIGEST_END);
            }
            write_and_verify_grk_fails(dir.path(), &format!("hname_{idx}_{rehash}"), &bad);
            total_cases += 1;

            // Huge bucket_count[0] + raised n_kmers (exact Finding 1 repro!)
            let mut bad = grk_base.clone();
            let old_c0 =
                u32::from_le_bytes(bad[grk_counts_off..grk_counts_off + 4].try_into().unwrap());
            let old_n = u64::from_le_bytes(bad[16..24].try_into().unwrap());
            let new_n = old_n - (old_c0 as u64) + (v32 as u64);
            bad[grk_counts_off..grk_counts_off + 4].copy_from_slice(&v32.to_le_bytes());
            bad[16..24].copy_from_slice(&new_n.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, GRK_DIGEST_START, GRK_DIGEST_END);
            }
            write_and_verify_grk_fails(dir.path(), &format!("hcnt_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }
    for (idx, &v64) in huge_u64s.iter().enumerate() {
        for rehash in [false, true] {
            // Huge n_kmers
            let mut bad = grk_base.clone();
            bad[16..24].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, GRK_DIGEST_START, GRK_DIGEST_END);
            }
            write_and_verify_grk_fails(dir.path(), &format!("hnk_{idx}_{rehash}"), &bad);
            total_cases += 1;

            // Huge bucket offset
            let mut bad = grk_base.clone();
            bad[grk_table_off + 8..grk_table_off + 16].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, GRK_DIGEST_START, GRK_DIGEST_END);
            }
            write_and_verify_grk_fails(dir.path(), &format!("hoff_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }

    // --- .ktab damaged cases (300+) ---
    let mut ktab_cuts = vec![
        0usize,
        1,
        7,
        8,
        47,
        48,
        79,
        80,
        81,
        120,
        ktab_base.len() - 1,
    ];
    for _ in 0..80 {
        ktab_cuts.push(rng.random_range(0..ktab_base.len()));
    }
    for (i, cut) in ktab_cuts.into_iter().enumerate() {
        write_and_verify_ktab_fails(dir.path(), &format!("trunc_{i}"), &ktab_base[..cut]);
        total_cases += 1;
    }
    for i in 0..160 {
        let mut bad = ktab_base.clone();
        if i < 40 {
            let at = i % 8;
            bad[at] ^= 0xaa;
        } else {
            let n_flips = rng.random_range(1..=4);
            for _ in 0..n_flips {
                let at = rng.random_range(0..bad.len());
                bad[at] ^= rng.random_range(1u8..=255);
            }
        }
        write_and_verify_ktab_fails(dir.path(), &format!("mut_{i}"), &bad);
        total_cases += 1;
    }
    let ktab_table_off = 80 + "sample".len();
    let ktab_counts_off = ktab_table_off + 2 * (BUCKETS + 1) * 8;
    for (idx, &v32) in huge_u32s.iter().enumerate() {
        for rehash in [false, true] {
            let mut bad = ktab_base.clone();
            bad[40..44].copy_from_slice(&v32.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, KTAB_DIGEST_START, KTAB_DIGEST_END);
            }
            write_and_verify_ktab_fails(dir.path(), &format!("hname_{idx}_{rehash}"), &bad);
            total_cases += 1;

            let mut bad = ktab_base.clone();
            let old_c0 = u32::from_le_bytes(
                bad[ktab_counts_off..ktab_counts_off + 4]
                    .try_into()
                    .unwrap(),
            );
            let old_n = u64::from_le_bytes(bad[24..32].try_into().unwrap());
            let new_n = old_n - (old_c0 as u64) + (v32 as u64);
            bad[ktab_counts_off..ktab_counts_off + 4].copy_from_slice(&v32.to_le_bytes());
            bad[24..32].copy_from_slice(&new_n.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, KTAB_DIGEST_START, KTAB_DIGEST_END);
            }
            write_and_verify_ktab_fails(dir.path(), &format!("hcnt_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }
    for (idx, &v64) in huge_u64s.iter().enumerate() {
        for rehash in [false, true] {
            let mut bad = ktab_base.clone();
            bad[24..32].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, KTAB_DIGEST_START, KTAB_DIGEST_END);
            }
            write_and_verify_ktab_fails(dir.path(), &format!("hnk_{idx}_{rehash}"), &bad);
            total_cases += 1;

            let mut bad = ktab_base.clone();
            bad[ktab_table_off + 8..ktab_table_off + 16].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, KTAB_DIGEST_START, KTAB_DIGEST_END);
            }
            write_and_verify_ktab_fails(dir.path(), &format!("hoff_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }

    // --- .prof.bin damaged cases (300+) ---
    for cut in 0..prof_base.len() {
        write_and_verify_prof_fails(dir.path(), &format!("trunc_{cut}"), &prof_base[..cut]);
        total_cases += 1;
    }
    for i in 0..160 {
        let mut bad = prof_base.clone();
        if i < 40 {
            let at = i % 8;
            bad[at] ^= 0xff;
        } else {
            let n_flips = rng.random_range(1..=4);
            for _ in 0..n_flips {
                let at = rng.random_range(0..bad.len());
                bad[at] ^= rng.random_range(1u8..=255);
            }
        }
        write_and_verify_prof_fails(dir.path(), &format!("mut_{i}"), &bad);
        total_cases += 1;
    }
    // Huge lengths inside .prof.bin header and record 0 (both raw and rehashed!)
    let rec0 = 72usize;
    let rec0_meta = rec0 + 4 + "c1".len();
    for (idx, &v32) in huge_u32s.iter().enumerate() {
        for rehash in [false, true] {
            let mut bad = prof_base.clone();
            bad[rec0..rec0 + 4].copy_from_slice(&v32.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
            }
            write_and_verify_prof_fails(dir.path(), &format!("hname_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }
    for (idx, &v64) in huge_u64s.iter().enumerate() {
        for rehash in [false, true] {
            // Huge n_sequences
            let mut bad = prof_base.clone();
            bad[16..24].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
            }
            write_and_verify_prof_fails(dir.path(), &format!("hnseq_{idx}_{rehash}"), &bad);
            total_cases += 1;

            // Huge seq_len (would overflow total_bases sum if unchecked!)
            let mut bad = prof_base.clone();
            bad[rec0_meta..rec0_meta + 8].copy_from_slice(&v64.to_le_bytes());
            bad[24..32].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
            }
            write_and_verify_prof_fails(dir.path(), &format!("hseqlen_{idx}_{rehash}"), &bad);
            total_cases += 1;

            // Huge n_positions (with huge seq_len so n_pos <= seq_len still checked!)
            let mut bad = prof_base.clone();
            bad[rec0_meta..rec0_meta + 8].copy_from_slice(&v64.to_le_bytes());
            bad[rec0_meta + 8..rec0_meta + 16].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
            }
            write_and_verify_prof_fails(dir.path(), &format!("hnpos_{idx}_{rehash}"), &bad);
            total_cases += 1;

            // Huge payload_len
            let mut bad = prof_base.clone();
            bad[rec0_meta + 16..rec0_meta + 24].copy_from_slice(&v64.to_le_bytes());
            if rehash {
                rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
            }
            write_and_verify_prof_fails(dir.path(), &format!("hpay_{idx}_{rehash}"), &bad);
            total_cases += 1;
        }
    }

    assert!(
        total_cases >= 900,
        "expected >= 900 damaged-file cases, ran {total_cases}"
    );
}

// ---------------------------------------------------------------------------
// 3. Exact 65,535 / 65,536 / u32::MAX counts across BOTH tiered and u16-escape
//    modes (covers encode_bucket_counts and decode_bucket_counts boundaries)
// ---------------------------------------------------------------------------

#[test]
fn ktab_exact_65535_65536_u32_max_and_both_count_modes() {
    let dir = tempfile::tempdir().unwrap();

    // Bucket A: majority in 254..65534 -> forces COUNT_MODE_U16_ESC (mode byte = 2)
    // AND includes exact boundaries 65_534, 65_535 (0xFFFF), 65_536, u32::MAX!
    let mut u16_counts: Vec<u32> = (0..30).map(|i| 300 + i * 100).collect();
    u16_counts.extend_from_slice(&[254, 255, 65_534, 65_535, 65_536, 70_000, u32::MAX]);
    let mut u16_enc = Vec::new();
    encode_bucket_counts(&u16_counts, &mut u16_enc);
    assert_eq!(u16_enc[0], 2, "expected COUNT_MODE_U16_ESC (2)");
    let mut u16_dec = Vec::new();
    decode_bucket_counts(0, u16_counts.len() as u32, false, &u16_enc, &mut u16_dec).unwrap();
    assert_eq!(u16_dec, u16_counts);

    // Bucket B: majority < 254 -> forces COUNT_MODE_TIERED (mode byte = 1)
    // AND includes exact boundaries 253, 254, 255, 65_534, 65_535, 65_536, u32::MAX!
    let mut tiered_counts: Vec<u32> = (1..=30).collect();
    tiered_counts.extend_from_slice(&[253, 254, 255, 65_534, 65_535, 65_536, u32::MAX]);
    let mut tiered_enc = Vec::new();
    encode_bucket_counts(&tiered_counts, &mut tiered_enc);
    assert_eq!(tiered_enc[0], 1, "expected COUNT_MODE_TIERED (1)");
    let mut tiered_dec = Vec::new();
    decode_bucket_counts(
        1,
        tiered_counts.len() as u32,
        false,
        &tiered_enc,
        &mut tiered_dec,
    )
    .unwrap();
    assert_eq!(tiered_dec, tiered_counts);

    // Bucket C: all ones -> forces COUNT_MODE_ALL_ONE (mode byte = 0).
    let ones_counts = vec![1u32; 25];
    let mut ones_enc = Vec::new();
    encode_bucket_counts(&ones_counts, &mut ones_enc);
    assert_eq!(ones_enc, vec![0u8]);
    let mut ones_dec = Vec::new();
    decode_bucket_counts(2, ones_counts.len() as u32, false, &ones_enc, &mut ones_dec).unwrap();
    assert_eq!(ones_dec, ones_counts);

    // Full .ktab file containing all three bucket modes in buckets 0, 1, 2.
    let k = 31usize;
    let mut entries: Vec<(u64, u32)> = Vec::new();
    for (i, &c) in u16_counts.iter().enumerate() {
        entries.push((u64::bucket_floor(0, k, BUCKET_BITS) + (i as u64) * 10, c));
    }
    for (i, &c) in tiered_counts.iter().enumerate() {
        entries.push((u64::bucket_floor(1, k, BUCKET_BITS) + (i as u64) * 10, c));
    }
    for (i, &c) in ones_counts.iter().enumerate() {
        entries.push((u64::bucket_floor(2, k, BUCKET_BITS) + (i as u64) * 10, c));
    }
    let p = dir.path().join("all_modes.ktab");
    write_ktab(&p, "sample", k, InputModality::Reads, 1, 2, &entries).unwrap();
    let r = KtabReader::open_verified(&p).unwrap();
    assert!(!r.presence_only);
    assert_eq!(r.saturated_counts, 2);
    assert_eq!(r.max_count_observed, u32::MAX);
    assert_eq!(r.read_all::<u64>().unwrap(), entries);
}

// ---------------------------------------------------------------------------
// 4. Every reader and decoder validation check tested directly & via rehashed
//    malformed files (covers decode_bucket_keys, BitReader::verify_exhausted,
//    and all header checks)
// ---------------------------------------------------------------------------

#[test]
fn rehashed_reader_validation_checks_reject_every_malformed_field() {
    let dir = tempfile::tempdir().unwrap();

    // --- Direct decode_bucket_keys checks ---
    let mut out64 = Vec::new();
    // Empty bucket with trailing data
    assert!(decode_bucket_keys::<u64>(31, 0, 0, &[0], &mut out64).is_err());
    // Non-empty bucket with empty payload
    assert!(decode_bucket_keys::<u64>(31, 0, 1, &[], &mut out64).is_err());
    // r > low_bits in decode_bucket_keys: for k=31, low_bits = 52 -> r = 53 must fail
    // (7 zero payload bytes hold 54 bits with 2 zero padding bits, so no other fault fires).
    assert!(decode_bucket_keys::<u64>(31, 0, 1, &[53, 0, 0, 0, 0, 0, 0, 0], &mut out64).is_err());
    // Decoded key exceeds bucket upper bound max_val in decode_bucket_keys:
    // k = 5 has low_bits = 0, so floor == max_val; gap = 1 (unary 1 = 0b01) exceeds max_val!
    assert!(decode_bucket_keys::<u64>(5, 0, 1, &[0, 0b0000_0001], &mut out64).is_err());
    // Trailing non-zero padding bits in last byte (BitReader::verify_exhausted):
    let mut valid_b0 = Vec::new();
    encode_bucket_keys::<u64>(31, 0, &[0, 5, 19], &mut valid_b0);
    out64.clear();
    decode_bucket_keys::<u64>(31, 0, 3, &valid_b0, &mut out64).unwrap();
    assert_eq!(out64, vec![0, 5, 19]);
    let mut with_extra_byte = valid_b0.clone();
    with_extra_byte.push(0);
    out64.clear();
    assert!(decode_bucket_keys::<u64>(31, 0, 3, &with_extra_byte, &mut out64).is_err());
    // Single key at k=5 uses 1 bit (0) in byte 1; setting bit 1 leaves non-zero trailing bit.
    let mut bad_pad = vec![0u8, 0b0000_0010];
    out64.clear();
    assert!(decode_bucket_keys::<u64>(5, 0, 1, &bad_pad, &mut out64).is_err());
    bad_pad[1] = 0;
    out64.clear();
    decode_bucket_keys::<u64>(5, 0, 1, &bad_pad, &mut out64).unwrap();
    assert_eq!(out64, vec![0]);
    // Truncated unary / truncated remainder
    assert!(decode_bucket_keys::<u64>(31, 0, 1, &[8, 0xff, 0xff], &mut out64).is_err());
    assert!(decode_bucket_keys::<u64>(31, 0, 1, &[16, 0x00], &mut out64).is_err());

    // --- Direct decode_bucket_counts checks ---
    let mut cout = Vec::new();
    assert!(decode_bucket_counts(0, 0, false, &[0], &mut cout).is_err());
    assert!(decode_bucket_counts(0, 1, true, &[0], &mut cout).is_err());
    assert!(decode_bucket_counts(0, 1, false, &[], &mut cout).is_err());
    assert!(decode_bucket_counts(0, 1, false, &[0, 0], &mut cout).is_err()); // all-one trailing
    assert!(decode_bucket_counts(0, 1, false, &[99], &mut cout).is_err()); // unknown mode
    assert!(decode_bucket_counts(0, 1, false, &[1, 254, 1], &mut cout).is_err()); // tiered trunc u16
    assert!(decode_bucket_counts(0, 1, false, &[1, 255, 1, 2], &mut cout).is_err()); // tiered trunc u32
    assert!(decode_bucket_counts(0, 1, false, &[1, 5, 0], &mut cout).is_err()); // tiered trailing
    assert!(decode_bucket_counts(0, 1, false, &[2, 0xff, 0xff, 1, 2], &mut cout).is_err()); // u16 trunc u32
    assert!(decode_bucket_counts(0, 1, false, &[2, 5, 0, 99], &mut cout).is_err()); // u16 trailing

    // --- Direct decode_profile_runs checks ---
    assert!(decode_profile_runs(&[0], 0).is_err());
    assert!(decode_profile_runs(&[], 1).is_err());
    // Negative decoded count (delta = -1 from prev = 0 -> zigzag 1)
    assert!(decode_profile_runs(&[1, 0], 1).is_err());
    // Too many positions (delta 0, run = 5 when n_positions = 3)
    assert!(decode_profile_runs(&[0, 4], 3).is_err());
    // Too few positions (delta 0, run = 2 when n_positions = 3)
    assert!(decode_profile_runs(&[0, 1], 3).is_err());
    // Truncated varint
    assert!(decode_profile_runs(&[0x80], 1).is_err());
    // Varint overflow (10 continuation bytes)
    assert!(decode_profile_runs(&[0x80; 11], 1).is_err());

    // --- Rehashed .grk header/table checks ---
    let keys = sorted_u64_keys(909, 31, 64);
    let grk_path = dir.path().join("ok.grk");
    write_gr_kset(&grk_path, "ok", 31, InputModality::Assembly, &keys).unwrap();
    let grk_ok = fs::read(&grk_path).unwrap();

    type Mutator = (&'static str, fn(&mut Vec<u8>));

    let grk_cases: &[Mutator] = &[
        ("bad_magic", |b| b[0] = b'X'),
        ("bad_k_low", |b| b[8] = 4),
        ("bad_k_high", |b| b[8] = 65),
        ("bad_bucket_bits", |b| b[9] = 9),
        ("bad_key_width", |b| b[10] = 16),
        ("bad_modality", |b| b[11] = 3),
        ("nonzero_reserved0", |b| b[12] = 1),
        ("nonzero_reserved1", |b| b[28] = 1),
        ("bad_utf8_name", |b| b[72] = 0xff),
        ("offsets0_nonzero", |b| b[74] = 1),
        ("trailing_byte", |b| b.push(0)),
    ];
    for &(label, mutate) in grk_cases {
        let mut bad = grk_ok.clone();
        mutate(&mut bad);
        rehash_slot(&mut bad, GRK_DIGEST_START, GRK_DIGEST_END);
        write_and_verify_grk_fails(dir.path(), &format!("rehash_grk_{label}"), &bad);
    }

    // --- Rehashed .ktab header/table checks ---
    let entries: Vec<(u64, u32)> = keys.iter().map(|&k| (k, 5)).collect();
    let ktab_path = dir.path().join("ok.ktab");
    write_ktab(&ktab_path, "ok", 31, InputModality::Reads, 1, 0, &entries).unwrap();
    let ktab_ok = fs::read(&ktab_path).unwrap();

    let ktab_cases: &[Mutator] = &[
        ("bad_magic", |b| b[0] = b'X'),
        ("bad_k", |b| b[8] = 0),
        ("bad_bucket_bits", |b| b[9] = 11),
        ("bad_key_width", |b| b[10] = 16),
        ("bad_flags", |b| b[11] = 0x04),
        ("bad_modality", |b| b[12] = 7),
        ("nonzero_reserved0", |b| b[13] = 1),
        ("nonzero_reserved1", |b| b[44] = 1),
        ("sat_flag_without_count", |b| b[11] |= 0x02),
        ("sat_count_without_flag", |b| {
            b[32..40].copy_from_slice(&1u64.to_le_bytes());
        }),
        ("wrong_max_count", |b| {
            b[20..24].copy_from_slice(&99u32.to_le_bytes());
        }),
        ("bad_utf8_name", |b| b[80] = 0xff),
        ("trailing_byte", |b| b.push(0)),
    ];
    for &(label, mutate) in ktab_cases {
        let mut bad = ktab_ok.clone();
        mutate(&mut bad);
        rehash_slot(&mut bad, KTAB_DIGEST_START, KTAB_DIGEST_END);
        write_and_verify_ktab_fails(dir.path(), &format!("rehash_ktab_{label}"), &bad);
    }

    // --- Rehashed .prof.bin header/body checks ---
    let profs = vec![SequenceProfile {
        name: "s1".to_string(),
        seq_len: 50,
        counts: vec![1, 2, 3, 4],
    }];
    let prof_path = dir.path().join("ok.prof.bin");
    write_profiles(&prof_path, 31, &profs).unwrap();
    let prof_ok = fs::read(&prof_path).unwrap();

    let prof_cases: &[Mutator] = &[
        ("bad_magic", |b| b[0] = b'Z'),
        ("bad_k", |b| b[8] = 65),
        ("bad_modality", |b| b[9] = 3),
        ("bad_flags", |b| b[10] = 0x02),
        ("sat_flag_without_count", |b| b[10] = 0x01),
        ("nonzero_reserved", |b| b[11] = 1),
        ("sat_count_without_flag", |b| b[32] = 1),
        ("wrong_max_count", |b| {
            b[12..16].copy_from_slice(&99u32.to_le_bytes());
        }),
        ("wrong_total_bases", |b| {
            b[24..32].copy_from_slice(&51u64.to_le_bytes());
        }),
        ("bad_utf8_seq_name", |b| b[76] = 0xff),
        ("trailing_byte", |b| b.push(0)),
    ];
    for &(label, mutate) in prof_cases {
        let mut bad = prof_ok.clone();
        mutate(&mut bad);
        rehash_slot(&mut bad, PROF_DIGEST_START, PROF_DIGEST_END);
        write_and_verify_prof_fails(dir.path(), &format!("rehash_prof_{label}"), &bad);
    }
}

// ---------------------------------------------------------------------------
// 5. Fixed-size regression test on deterministic synthetic k=31 and k=61 sets
//    (covers encode_bucket_keys Golomb-Rice parameter choice)
// ---------------------------------------------------------------------------

#[test]
fn fixed_size_regression_on_synthetic_k31_and_k61_sets() {
    let dir = tempfile::tempdir().unwrap();

    // Deterministic synthetic k=31 set (20,000 mixed keys).
    let keys31 = sorted_u64_keys(314_159, 31, 20_000);
    assert_eq!(keys31.len(), 20_000);
    let space31 = KmerSpace::new(31);

    let v1_path = dir.path().join("fixed31.kset");
    kset::write(&v1_path, DEFAULT_SAMPLE_NAME, &space31, &keys31).unwrap();
    let v1_bytes = fs::metadata(&v1_path).unwrap().len();

    let grk31_path = dir.path().join("fixed31.grk");
    write_gr_kset(
        &grk31_path,
        DEFAULT_SAMPLE_NAME,
        31,
        InputModality::Assembly,
        &keys31,
    )
    .unwrap();
    let grk31_bytes = fs::metadata(&grk31_path).unwrap().len();

    let ones31: Vec<(u64, u32)> = keys31.iter().map(|&k| (k, 1)).collect();
    let ktab31_ones = dir.path().join("fixed31_ones.ktab");
    write_ktab(
        &ktab31_ones,
        DEFAULT_SAMPLE_NAME,
        31,
        InputModality::Assembly,
        1,
        0,
        &ones31,
    )
    .unwrap();
    let ktab31_ones_bytes = fs::metadata(&ktab31_ones).unwrap().len();

    let counted31: Vec<(u64, u32)> = keys31
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, ((i % 20) + 1) as u32))
        .collect();
    let ktab31_cnt = dir.path().join("fixed31_cnt.ktab");
    write_ktab(
        &ktab31_cnt,
        DEFAULT_SAMPLE_NAME,
        31,
        InputModality::Reads,
        1,
        0,
        &counted31,
    )
    .unwrap();
    let ktab31_cnt_bytes = fs::metadata(&ktab31_cnt).unwrap().len();

    // Deterministic synthetic k=61 set (10,000 mixed keys).
    let keys61 = sorted_u128_keys(616_161, 61, 10_000);
    assert_eq!(keys61.len(), 10_000);
    let grk61_path = dir.path().join("fixed61.grk");
    write_gr_kset(
        &grk61_path,
        DEFAULT_SAMPLE_NAME,
        61,
        InputModality::Reads,
        &keys61,
    )
    .unwrap();
    let grk61_bytes = fs::metadata(&grk61_path).unwrap().len();

    // Exact pinned byte sizes: any Golomb-Rice parameter regression (+2.1% etc.)
    // immediately fails these exact equality assertions.
    assert_eq!(ktab31_ones_bytes, grk31_bytes + 8_208);
    assert!(
        grk31_bytes < v1_bytes,
        "grk ({grk31_bytes}) must be smaller than kset v1 ({v1_bytes})"
    );
    assert_eq!(grk31_bytes, 136_483, "fixed k=31 .grk byte size changed");
    assert_eq!(
        ktab31_ones_bytes, 144_691,
        "fixed k=31 presence-only .ktab byte size changed"
    );
    assert_eq!(
        ktab31_cnt_bytes, 165_715,
        "fixed k=31 counted .ktab byte size changed"
    );
    assert_eq!(grk61_bytes, 151_338, "fixed k=61 .grk byte size changed");
}

// ---------------------------------------------------------------------------
// 6. Modality header round-trip & .kset v1 interop across k = 5..=64
// ---------------------------------------------------------------------------

#[test]
fn modality_header_round_trip_and_v1_interop() {
    let dir = tempfile::tempdir().unwrap();

    for modality in [
        InputModality::Unknown,
        InputModality::Assembly,
        InputModality::Reads,
    ] {
        for k in [5usize, 21, 31, 32] {
            let space = KmerSpace::new(k);
            let keys = sorted_u64_keys(100 + k as u64, k, 500);
            let v1 = dir.path().join(format!("m{}_{k}.kset", modality.as_byte()));
            kset::write(&v1, "sample", &space, &keys).unwrap();

            let gr = dir.path().join(format!("m{}_{k}.grk", modality.as_byte()));
            let out_gr = convert_to_gr(&v1, &gr, "sample", Some(modality)).unwrap();
            assert_eq!(out_gr.format, TableFormat::GrKset);
            assert_eq!(out_gr.modality, Some(modality));
            assert_eq!(out_gr.n_kmers as usize, keys.len());
            assert!(!out_gr.counts_dropped);

            let tab = dir.path().join(format!("m{}_{k}.ktab", modality.as_byte()));
            let out_tab = convert_to_ktab(&gr, &tab, "sample", None).unwrap();
            assert_eq!(out_tab.modality, Some(modality));

            // Round-trip back to .kset v1 must be byte-for-byte identical.
            let v1_back = dir
                .path()
                .join(format!("m{}_{k}_back.kset", modality.as_byte()));
            convert_to_v1(&tab, &v1_back, "sample").unwrap();
            assert_eq!(fs::read(&v1).unwrap(), fs::read(&v1_back).unwrap());

            // Unified AnyTableReader agrees across all three formats.
            let rv1 = AnyTableReader::open(&v1).unwrap();
            let rgr = AnyTableReader::open(&gr).unwrap();
            let rtab = AnyTableReader::open(&tab).unwrap();
            assert_eq!(rv1.modality(), None);
            assert_eq!(rgr.modality(), Some(modality));
            assert_eq!(rtab.modality(), Some(modality));
            assert!(!rv1.verify_integrity().unwrap());
            assert!(rgr.verify_integrity().unwrap());
            assert!(rtab.verify_integrity().unwrap());
            assert_eq!(
                rv1.sketch::<u64>(20).unwrap(),
                rgr.sketch::<u64>(20).unwrap()
            );
            assert_eq!(
                rv1.sketch::<u64>(20).unwrap(),
                rtab.sketch::<u64>(20).unwrap()
            );
        }
    }

    // Wide u128 tables (k = 33, 61, 64) preserve modality and convert .grk <-> .ktab.
    for k in [33usize, 61, 64] {
        let space = KmerSpace128::new(k);
        let keys = sorted_u128_keys(200 + k as u64, k, 300);
        assert!(keys.iter().all(|&x| x <= space.mask()));
        let gr = dir.path().join(format!("wide_{k}.grk"));
        write_gr_kset(&gr, "sample", k, InputModality::Reads, &keys).unwrap();
        let tab = dir.path().join(format!("wide_{k}.ktab"));
        let out = convert_to_ktab(&gr, &tab, "sample", None).unwrap();
        assert_eq!(out.modality, Some(InputModality::Reads));
        let r = KtabReader::open_verified(&tab).unwrap();
        assert_eq!(r.modality, InputModality::Reads);
        assert_eq!(
            r.read_all::<u128>()
                .unwrap()
                .into_iter()
                .map(|(key, _)| key)
                .collect::<Vec<_>>(),
            keys
        );
        // Converting k > 32 to .kset v1 must fail cleanly.
        assert!(convert_to_v1(&gr, &dir.path().join("bad.kset"), "sample").is_err());
    }

    // Extension guard rejects mismatches.
    assert!(check_output_extension(Path::new("a.ktab"), TableFormat::GrKset).is_err());
    assert!(check_output_extension(Path::new("a.grk"), TableFormat::KsetV1).is_err());
    assert!(check_output_extension(Path::new("a.kset"), TableFormat::Ktab).is_err());
    assert!(check_output_extension(Path::new("no_ext"), TableFormat::GrKset).is_err());

    // write_ktab_from_buckets rejects inconsistent metadata cleanly.
    let empty_counts = [0u32; BUCKETS];
    let empty_payloads = vec![Vec::new(); BUCKETS];
    let bad_meta = KtabWriteMeta {
        name: "sample",
        k: 31,
        modality: InputModality::Unknown,
        min_count: 1,
        max_count_observed: 5,
        saturated_counts: 0,
        presence_only: false,
    };
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("bad_empty.ktab"),
            &bad_meta,
            &empty_counts,
            &empty_payloads,
            &empty_payloads,
        )
        .is_err()
    );
}

// ---------------------------------------------------------------------------
// 7. End-to-end CLI tests for `grm kcount convert-v1` and `grm kcount inspect`
// ---------------------------------------------------------------------------

#[test]
fn cli_convert_v1_and_inspect_end_to_end() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let space = KmerSpace::new(k);
    let keys = sorted_u64_keys(4242, k, 1_200);
    let want_fnv = kset::digest(&keys);

    // Intentionally distinct input filename stem to verify Finding 25:
    // omitted `--name` defaults to `"sample"` and NEVER leaks the input filename.
    let secret_stem = "arbitrary_input_stem_98765";
    let v1_in = dir.path().join(format!("{secret_stem}.kset"));
    kset::write(&v1_in, secret_stem, &space, &keys).unwrap();
    let v1_orig_reader = KsetReader::open(&v1_in).unwrap();
    assert_eq!(v1_orig_reader.name, secret_stem);

    // 1) convert-v1 .kset -> .grk WITHOUT --name (must default to "sample"!).
    let gr_out = dir.path().join("converted.grk");
    let out = grm_bin()
        .args([
            "kcount",
            "convert-v1",
            "--input",
            v1_in.to_str().unwrap(),
            "--out",
            gr_out.to_str().unwrap(),
            "--modality",
            "assembly",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "convert-v1 failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(
        !stdout.contains(secret_stem),
        "convert-v1 stdout leaked input filename stem"
    );
    let conv_json: serde_json::Value = serde_json::from_str(&stdout).unwrap();
    assert_eq!(conv_json["format"], "GRMKGR1");
    assert_eq!(conv_json["k"], k);
    assert_eq!(conv_json["sample"], DEFAULT_SAMPLE_NAME);
    assert_eq!(conv_json["modality"], "assembly");
    assert_eq!(conv_json["n_kmers"], keys.len() as u64);
    assert_eq!(conv_json["counts_dropped"], false);
    assert_eq!(GrKsetReader::open_verified(&gr_out).unwrap().name, "sample");

    // 2) convert-v1 .kset -> .ktab WITH explicit --name and --modality.
    let tab_out = dir.path().join("named.ktab");
    let out = grm_bin()
        .args([
            "kcount",
            "convert-v1",
            "--input",
            v1_in.to_str().unwrap(),
            "--out",
            tab_out.to_str().unwrap(),
            "--name",
            "custom_tag",
            "--modality",
            "reads",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let tab_reader = KtabReader::open_verified(&tab_out).unwrap();
    assert_eq!(tab_reader.name, "custom_tag");
    assert_eq!(tab_reader.modality, InputModality::Reads);
    assert!(tab_reader.presence_only);

    // 3) Extension mismatch refusals (Finding 24).
    for bad_args in [
        vec![
            "kcount",
            "convert-v1",
            "--input",
            v1_in.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.ktab").to_str().unwrap(),
            "--direction",
            "to-gr",
        ],
        vec![
            "kcount",
            "convert-v1",
            "--input",
            gr_out.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.grk").to_str().unwrap(),
            "--direction",
            "to-v1",
        ],
        vec![
            "kcount",
            "convert-v1",
            "--input",
            v1_in.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.kset").to_str().unwrap(),
            "--direction",
            "to-ktab",
        ],
        vec![
            "kcount",
            "convert-v1",
            "--input",
            v1_in.to_str().unwrap(),
            "--out",
            dir.path().join("wrong.bin").to_str().unwrap(),
        ],
    ] {
        let res = grm_bin().args(&bad_args).output().unwrap();
        assert!(
            !res.status.success(),
            "expected extension mismatch to fail for {bad_args:?}"
        );
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("disagrees"),
            "expected clear extension mismatch error, got: {stderr}"
        );
    }

    // 4) Counted .ktab -> .kset v1 reports counts_dropped: true.
    let counted_entries: Vec<(u64, u32)> = keys
        .iter()
        .enumerate()
        .map(|(i, &key)| (key, if i == 0 { 65_535 } else { 2 }))
        .collect();
    let counted_tab = dir.path().join("counted.ktab");
    write_ktab(
        &counted_tab,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &counted_entries,
    )
    .unwrap();
    let v1_out = dir.path().join("from_counted.kset");
    let out = grm_bin()
        .args([
            "kcount",
            "convert-v1",
            "--input",
            counted_tab.to_str().unwrap(),
            "--out",
            v1_out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let conv_cnt: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(conv_cnt["format"], "GRMKSET1");
    assert_eq!(conv_cnt["sample"], "sample");
    assert_eq!(conv_cnt["counts_dropped"], true);

    // 5) Build a .prof.bin for inspect tests.
    let prof_path = dir.path().join("sample.prof.bin");
    let profs = vec![SequenceProfile {
        name: "contig1".to_string(),
        seq_len: 100,
        counts: vec![1, 1, 5, 65_535, 65_536],
    }];
    write_profiles(&prof_path, k, &profs).unwrap();
    let (prof_hdr, _) = read_profiles_verified(&prof_path).unwrap();
    assert_eq!(read_profile_header(&prof_path).unwrap(), prof_hdr);

    // 6) inspect WITHOUT --verify MUST report verified: false on ALL FOUR formats!
    for (path, want_fmt) in [
        (&v1_out, "kset-v1 (GRMKSET1)"),
        (&gr_out, "gr-kset (GRMKGR1)"),
        (&counted_tab, "ktab (GRMKTB1)"),
        (&prof_path, "profile (GRMPRF1)"),
    ] {
        let out = grm_bin()
            .args(["kcount", "inspect", "--input", path.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["format"], want_fmt);
        assert_eq!(j["k"], k);
        assert_eq!(
            j["verified"], false,
            "inspect without --verify must set verified=false for {want_fmt}"
        );
        assert!(j["fnv64"].is_null());
        assert!(j["keys_sha256"].is_null());
        assert!(j.get("path").is_none(), "inspect must not echo input path");
    }

    // 7) inspect --verify on intact .grk, .ktab, .prof.bin -> verified: true;
    //    on .kset v1 -> verified: false (no stored digest) with exact fnv64.
    let insp_gr_file = dir.path().join("insp_gr.json");
    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            gr_out.to_str().unwrap(),
            "--verify",
            "--sketch",
            "16",
            "--out",
            insp_gr_file.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let j_gr: serde_json::Value =
        serde_json::from_slice(&fs::read(&insp_gr_file).unwrap()).unwrap();
    assert_eq!(j_gr["format"], "gr-kset (GRMKGR1)");
    assert_eq!(j_gr["verified"], true);
    assert_eq!(j_gr["sample"], "sample");
    assert_eq!(j_gr["modality"], "assembly");
    assert_eq!(j_gr["n_kmers"], keys.len() as u64);
    assert_eq!(j_gr["fnv64"], want_fnv);
    assert_eq!(j_gr["header_sha256"].as_str().unwrap().len(), 64);
    assert_eq!(j_gr["keys_sha256"].as_str().unwrap().len(), 64);
    assert_eq!(j_gr["sketch_hex"].as_array().unwrap().len(), 16);

    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            counted_tab.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let j_tab: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j_tab["format"], "ktab (GRMKTB1)");
    assert_eq!(j_tab["verified"], true);
    assert_eq!(j_tab["modality"], "reads");
    assert_eq!(j_tab["presence_only"], false);
    assert_eq!(j_tab["max_count_observed"], 65_535);
    assert_eq!(j_tab["saturated_counts"], 0);
    assert_eq!(j_tab["fnv64"], want_fnv);

    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            prof_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let j_prof: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j_prof["format"], "profile (GRMPRF1)");
    assert_eq!(j_prof["verified"], true);
    assert_eq!(j_prof["n_sequences"], 1);
    assert_eq!(j_prof["total_bases"], 100);
    assert_eq!(j_prof["max_count_observed"], 65_536);
    assert_eq!(j_prof["header_sha256"].as_str().unwrap().len(), 64);

    let out = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            v1_out.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let j_v1: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(j_v1["format"], "kset-v1 (GRMKSET1)");
    assert_eq!(j_v1["verified"], false);
    assert!(j_v1["header_sha256"].is_null());
    assert_eq!(j_v1["fnv64"], want_fnv);
    assert_eq!(j_v1["keys_sha256"], j_gr["keys_sha256"]);

    // 8) Flipping 1 byte in .grk, .ktab, or .prof.bin MUST fail `inspect --verify`
    //    and `convert-v1` with non-zero exit!
    for (src, ext) in [
        (&gr_out, "grk"),
        (&counted_tab, "ktab"),
        (&prof_path, "prof.bin"),
    ] {
        let mut flipped = fs::read(src).unwrap();
        let last = flipped.len() - 1;
        flipped[last] ^= 0x01;
        let bad = dir.path().join(format!("flipped.{ext}"));
        fs::write(&bad, &flipped).unwrap();

        let insp = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                bad.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(
            !insp.status.success(),
            "inspect --verify must reject 1-byte-flipped .{ext}"
        );

        if ext != "prof.bin" {
            let conv = grm_bin()
                .args([
                    "kcount",
                    "convert-v1",
                    "--input",
                    bad.to_str().unwrap(),
                    "--out",
                    dir.path().join(format!("bad_{ext}.kset")).to_str().unwrap(),
                ])
                .output()
                .unwrap();
            assert!(
                !conv.status.success(),
                "convert-v1 must reject 1-byte-flipped .{ext}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// 8. Golomb-Rice encoder/decoder edge tests (F04, F06, F08, F09)
// ---------------------------------------------------------------------------

#[test]
fn golomb_rice_decoder_and_encoder_edge_checks() {
    // F04: payload cut 1 bit short inside the last remainder must return a clean
    // truncation error without underflowing BitReader::bits.
    // k = 31, r = 8, count = 1, 2 data bytes (16 bits >= min_bits = 9):
    // q = 8 consumes 9 bits (8 ones + 1 zero), leaving 7 bits for an 8-bit remainder.
    let mut out64 = Vec::new();
    let err = decode_bucket_keys::<u64>(31, 0, 1, &[8, 0xff, 0x00], &mut out64).unwrap_err();
    assert!(
        err.to_string().contains("truncated Golomb-Rice bitstream"),
        "unexpected F04 (u64) error: {err}"
    );
    // Wide u128 path: k = 61, r = 70, count = 1, 9 data bytes (72 bits >= min_bits = 71):
    // q = 2 consumes 3 bits (0b011), read_u64(64) consumes 64 bits, leaving 5 bits for 6-bit high remainder.
    let mut out128 = Vec::new();
    let err = decode_bucket_keys::<u128>(
        61,
        0,
        1,
        &[70, 0b0000_0011, 0, 0, 0, 0, 0, 0, 0, 0],
        &mut out128,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("truncated Golomb-Rice bitstream"),
        "unexpected F04 (u128) error: {err}"
    );

    // F06: dense bucket where subtracting (n - 1) from (last - floor) yields
    // span/n = 2.04 (base_r = 0 -> searches r in 0..=1 -> picks r = 1),
    // whereas dropping (n - 1) raises span/n to 3.03 (base_r = 1 -> picks r = 2).
    let dense_keys: Vec<u64> = (0..100u64).map(|i| 6 + 3 * i).collect();
    let mut enc = Vec::new();
    encode_bucket_keys(31, 0, &dense_keys, &mut enc);
    assert_eq!(enc[0], 1, "expected best_r == 1 for dense bucket");

    // Pin exact encoded bytes for r = 1: gap[0] = 6 (1110 + 0 = 5 bits),
    // followed by 99 gaps of 2 (10 + 0 = 3 bits each) => 302 bits = 38 bytes + 1 header byte.
    let mut want_bits = Vec::new();
    want_bits.extend_from_slice(&[1u8, 1, 1, 0, 0]);
    for _ in 1..100 {
        want_bits.extend_from_slice(&[1u8, 0, 0]);
    }
    assert_eq!(want_bits.len(), 302);
    let mut want_bytes = vec![1u8];
    for chunk in want_bits.chunks(8) {
        let mut byte = 0u8;
        for (bit_idx, &bit) in chunk.iter().enumerate() {
            byte |= bit << bit_idx;
        }
        want_bytes.push(byte);
    }
    assert_eq!(enc.len(), 39);
    assert_eq!(enc, want_bytes);
    out64.clear();
    decode_bucket_keys(31, 0, 100, &enc, &mut out64).unwrap();
    assert_eq!(out64, dense_keys);

    // F08: bucket coded at r == low_bits + 1 with zero spare-bit error must fail
    // specifically on the r <= low_bits check.
    out64.clear();
    let err =
        decode_bucket_keys::<u64>(31, 0, 1, &[53, 0, 0, 0, 0, 0, 0, 0], &mut out64).unwrap_err();
    assert!(
        err.to_string().contains("exceeds low width"),
        "unexpected F08 (k=31) error: {err}"
    );
    out64.clear();
    let err = decode_bucket_keys::<u64>(5, 0, 1, &[1, 0], &mut out64).unwrap_err();
    assert!(
        err.to_string().contains("exceeds low width"),
        "unexpected F08 (k=5) error: {err}"
    );

    // F09: r == 0 with count > 8 * payload_bytes must fail before allocating out.
    let mut fresh: Vec<u64> = Vec::new();
    let err = decode_bucket_keys::<u64>(31, 0, 9, &[0, 0], &mut fresh).unwrap_err();
    assert!(
        err.to_string().contains("cannot hold"),
        "unexpected F09 (count=9) error: {err}"
    );
    assert_eq!(fresh.capacity(), 0, "F09 must refuse before reserving out");

    let mut fresh_huge: Vec<u64> = Vec::new();
    let err = decode_bucket_keys::<u64>(31, 0, u32::MAX, &[0, 0], &mut fresh_huge).unwrap_err();
    assert!(
        err.to_string().contains("cannot hold"),
        "unexpected F09 (count=u32::MAX) error: {err}"
    );
    assert_eq!(
        fresh_huge.capacity(),
        0,
        "F09 must refuse huge count before reserving out"
    );
}

// ---------------------------------------------------------------------------
// 9. Writer and rehashed reader invariants (F17, F21, F22, F24, F26, F28, F31,
//    plus Finding 22 saturated_counts <= counts_at_cap)
// ---------------------------------------------------------------------------

#[test]
fn writer_and_rehashed_header_invariants_for_grk_ktab_and_prof() {
    let dir = tempfile::tempdir().unwrap();

    // F17: write_ktab must reject saturated_counts > n_kmers with "exceeds n_kmers".
    let two_cap: Vec<(u64, u32)> = vec![(10, MAX_COUNT), (20, MAX_COUNT)];
    let err = write_ktab(
        &dir.path().join("f17.ktab"),
        "sample",
        31,
        InputModality::Reads,
        1,
        3,
        &two_cap,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("exceeds n_kmers"),
        "unexpected F17 error: {err}"
    );

    // Finding 22: writer must reject saturated_counts > counts at u32::MAX,
    // and KtabReader::read_all + CLI inspect --verify must reject rehashed files
    // whose header saturated_counts exceeds decoded counts at u32::MAX.
    let one_cap: Vec<(u64, u32)> = vec![(10, 5), (20, 6), (30, MAX_COUNT)];
    for bad_sat in [2u64, 3u64] {
        let err = write_ktab(
            &dir.path().join(format!("sat_bad_{bad_sat}.ktab")),
            "sample",
            31,
            InputModality::Reads,
            1,
            bad_sat,
            &one_cap,
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("exceeds counts at u32::MAX"),
            "unexpected Finding 22 writer error: {err}"
        );
    }
    let valid_sat_path = dir.path().join("sat_ok.ktab");
    write_ktab(
        &valid_sat_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        1,
        &one_cap,
    )
    .unwrap();
    let mut bad_sat_bytes = fs::read(&valid_sat_path).unwrap();
    bad_sat_bytes[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut bad_sat_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let bad_sat_path = dir.path().join("sat_rehashed_bad.ktab");
    fs::write(&bad_sat_path, &bad_sat_bytes).unwrap();
    let r_bad_sat = KtabReader::open(&bad_sat_path).unwrap();
    let err = r_bad_sat.read_all::<u64>().unwrap_err();
    assert!(
        err.to_string()
            .contains("exceeds decoded counts at u32::MAX"),
        "unexpected Finding 22 read_all error: {err}"
    );
    let cli_bad_sat = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            bad_sat_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !cli_bad_sat.status.success(),
        "inspect --verify must reject ktab with saturated_counts > counts_at_cap"
    );
    assert!(
        String::from_utf8_lossy(&cli_bad_sat.stderr).contains("exceeds decoded counts at u32::MAX")
    );

    // F21: rehashed .grk with non-empty bucket 0 and offsets[0] == 1 must fail on open and header read.
    let f21_path = dir.path().join("f21_base.grk");
    write_gr_kset(
        &f21_path,
        "ok",
        31,
        InputModality::Assembly,
        &[1_000_000u64],
    )
    .unwrap();
    let mut f21_bytes = fs::read(&f21_path).unwrap();
    let off0_pos = 72 + "ok".len();
    f21_bytes[off0_pos..off0_pos + 8].copy_from_slice(&1u64.to_le_bytes());
    rehash_slot(&mut f21_bytes, GRK_DIGEST_START, GRK_DIGEST_END);
    let f21_bad = dir.path().join("f21_bad.grk");
    fs::write(&f21_bad, &f21_bytes).unwrap();
    assert!(
        GrKsetReader::open(&f21_bad).is_err(),
        "F21: open must refuse offsets[0] == 1"
    );
    assert!(
        read_grk_header(&f21_bad).is_err(),
        "F21: read_grk_header must refuse offsets[0] == 1"
    );

    // F22: rehashed .grk with header n_kmers == sum_counts - 1 must fail on open and header read.
    let keys10 = sorted_u64_keys(2201, 31, 10);
    let f22_path = dir.path().join("f22_base.grk");
    write_gr_kset(&f22_path, "ok", 31, InputModality::Assembly, &keys10).unwrap();
    let mut f22_bytes = fs::read(&f22_path).unwrap();
    let reduced_n = (keys10.len() as u64) - 1;
    f22_bytes[16..24].copy_from_slice(&reduced_n.to_le_bytes());
    rehash_slot(&mut f22_bytes, GRK_DIGEST_START, GRK_DIGEST_END);
    let f22_bad = dir.path().join("f22_bad.grk");
    fs::write(&f22_bad, &f22_bytes).unwrap();
    assert!(
        GrKsetReader::open(&f22_bad).is_err(),
        "F22: open must refuse header n_kmers < sum_counts"
    );
    assert!(
        read_grk_header(&f22_bad).is_err(),
        "F22: read_grk_header must refuse header n_kmers < sum_counts"
    );

    // F24: rehashed presence-only .ktab with max_count_observed == 2 must fail on open and header read.
    let ones5: Vec<(u64, u32)> = keys10[..5].iter().map(|&k| (k, 1)).collect();
    let f24_path = dir.path().join("f24_base.ktab");
    write_ktab(&f24_path, "ok", 31, InputModality::Assembly, 1, 0, &ones5).unwrap();
    let mut f24_bytes = fs::read(&f24_path).unwrap();
    f24_bytes[20..24].copy_from_slice(&2u32.to_le_bytes());
    rehash_slot(&mut f24_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let f24_bad = dir.path().join("f24_bad.ktab");
    fs::write(&f24_bad, &f24_bytes).unwrap();
    assert!(
        KtabReader::open(&f24_bad).is_err(),
        "F24: open must refuse presence-only ktab with max_count_observed == 2"
    );
    assert!(
        read_ktab_header(&f24_bad).is_err(),
        "F24: read_ktab_header must refuse presence-only ktab with max_count_observed == 2"
    );

    // F26: converting a .ktab with max_count_observed == 2 must set counts_dropped == true
    // for both convert_to_gr (u64 and u128) and convert_to_v1.
    let max2_31: Vec<(u64, u32)> = keys10
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, if i == 0 { 2 } else { 1 }))
        .collect();
    let tab_max2_31 = dir.path().join("max2_31.ktab");
    write_ktab(
        &tab_max2_31,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &max2_31,
    )
    .unwrap();
    let out_gr31 = convert_to_gr(
        &tab_max2_31,
        &dir.path().join("max2_31.grk"),
        "sample",
        None,
    )
    .unwrap();
    assert!(
        out_gr31.counts_dropped,
        "F26: convert_to_gr (k=31) must report counts_dropped=true for max count 2"
    );
    let out_v1 = convert_to_v1(&tab_max2_31, &dir.path().join("max2_31.kset"), "sample").unwrap();
    assert!(
        out_v1.counts_dropped,
        "F26: convert_to_v1 must report counts_dropped=true for max count 2"
    );
    let keys61 = sorted_u128_keys(2601, 61, 10);
    let max2_61: Vec<(u128, u32)> = keys61
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, if i == 0 { 2 } else { 1 }))
        .collect();
    let tab_max2_61 = dir.path().join("max2_61.ktab");
    write_ktab(
        &tab_max2_61,
        "sample",
        61,
        InputModality::Reads,
        1,
        0,
        &max2_61,
    )
    .unwrap();
    let out_gr61 = convert_to_gr(
        &tab_max2_61,
        &dir.path().join("max2_61.grk"),
        "sample",
        None,
    )
    .unwrap();
    assert!(
        out_gr61.counts_dropped,
        "F26: convert_to_gr (k=61) must report counts_dropped=true for max count 2"
    );

    // F28: 10-byte ULEB128 varints ending in 0x02 or 0x03 must fail with "varint overflow".
    for last_byte in [0x02u8, 0x03u8] {
        let payload = [
            0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, last_byte, 0x00,
        ];
        let err = decode_profile_runs(&payload, 1).unwrap_err();
        assert!(
            err.to_string().contains("varint overflow"),
            "F28: last byte {last_byte:#04x} expected varint overflow, got: {err}"
        );
    }

    // F31: write_profiles must refuse counts.len() == seq_len + 1.
    let bad_prof = vec![SequenceProfile {
        name: "too_many".to_string(),
        seq_len: 5,
        counts: vec![1; 6],
    }];
    assert!(
        write_profiles(&dir.path().join("f31.prof.bin"), 31, &bad_prof).is_err(),
        "F31: write_profiles must refuse counts.len() == seq_len + 1"
    );
}

// ---------------------------------------------------------------------------
// 10. Finding 1: SHA-256 verified on open and inspect --sketch; header-only
//     inspect compares no digest and prints verified: false
// ---------------------------------------------------------------------------

#[test]
fn finding_1_sha256_verified_on_open_and_inspect_sketch() {
    let dir = tempfile::tempdir().unwrap();
    let keys = sorted_u64_keys(1101, 31, 200);
    let grk_path = dir.path().join("intact.grk");
    write_gr_kset(&grk_path, "sample", 31, InputModality::Assembly, &keys).unwrap();

    let entries: Vec<(u64, u32)> = keys
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, (i % 17 + 1) as u32))
        .collect();
    let ktab_path = dir.path().join("intact.ktab");
    write_ktab(
        &ktab_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &entries,
    )
    .unwrap();

    // Flip 1 bit in .grk payload without rehashing.
    let mut bad_grk_bytes = fs::read(&grk_path).unwrap();
    let grk_flip_idx = bad_grk_bytes.len() - 3;
    bad_grk_bytes[grk_flip_idx] ^= 0x01;
    let bad_grk = dir.path().join("flipped_payload.grk");
    fs::write(&bad_grk, &bad_grk_bytes).unwrap();

    // Flip 1 bit in .ktab key payload and another in .ktab count payload without rehashing.
    let ktab_orig = fs::read(&ktab_path).unwrap();
    let ktab_header_and_tables = 80 + "sample".len() + 2 * (BUCKETS + 1) * 8 + BUCKETS * 4;
    let mut bad_ktab_key_bytes = ktab_orig.clone();
    bad_ktab_key_bytes[ktab_header_and_tables + 2] ^= 0x01;
    let bad_ktab_key = dir.path().join("flipped_key.ktab");
    fs::write(&bad_ktab_key, &bad_ktab_key_bytes).unwrap();

    let mut bad_ktab_cnt_bytes = ktab_orig.clone();
    let ktab_last = bad_ktab_cnt_bytes.len() - 1;
    bad_ktab_cnt_bytes[ktab_last] ^= 0x01;
    let bad_ktab_cnt = dir.path().join("flipped_cnt.ktab");
    fs::write(&bad_ktab_cnt, &bad_ktab_cnt_bytes).unwrap();

    // Library open MUST reject all three immediately on SHA-256 mismatch.
    let err = GrKsetReader::open(&bad_grk).err().unwrap();
    assert!(err.to_string().contains("SHA-256"), "got: {err}");
    let err = KtabReader::open(&bad_ktab_key).err().unwrap();
    assert!(err.to_string().contains("SHA-256"), "got: {err}");
    let err = KtabReader::open(&bad_ktab_cnt).err().unwrap();
    assert!(err.to_string().contains("SHA-256"), "got: {err}");
    assert!(AnyTableReader::open(&bad_grk).is_err());
    assert!(AnyTableReader::open(&bad_ktab_key).is_err());
    assert!(AnyTableReader::open(&bad_ktab_cnt).is_err());

    // CLI inspect --sketch MUST reject corrupted .grk and .ktab with SHA-256 error.
    for bad_path in [&bad_grk, &bad_ktab_key, &bad_ktab_cnt] {
        let res = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                bad_path.to_str().unwrap(),
                "--sketch",
                "8",
            ])
            .output()
            .unwrap();
        assert!(
            !res.status.success(),
            "inspect --sketch must fail on corrupted {}",
            bad_path.display()
        );
        assert!(
            String::from_utf8_lossy(&res.stderr).contains("SHA-256"),
            "expected SHA-256 error in stderr: {}",
            String::from_utf8_lossy(&res.stderr)
        );
    }

    // Header-only read on intact files succeeds with verified: false;
    // inspect --sketch on intact files also keeps verified: false (only --verify sets true).
    for intact in [&grk_path, &ktab_path] {
        let out_hdr = grm_bin()
            .args(["kcount", "inspect", "--input", intact.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(out_hdr.status.success());
        let j_hdr: serde_json::Value = serde_json::from_slice(&out_hdr.stdout).unwrap();
        assert_eq!(j_hdr["verified"], false);
        assert!(j_hdr["sketch_hex"].is_null());

        let out_sk = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                intact.to_str().unwrap(),
                "--sketch",
                "8",
            ])
            .output()
            .unwrap();
        assert!(out_sk.status.success());
        let j_sk: serde_json::Value = serde_json::from_slice(&out_sk.stdout).unwrap();
        assert_eq!(j_sk["verified"], false);
        assert_eq!(j_sk["sketch_hex"].as_array().unwrap().len(), 8);
    }
}

// ---------------------------------------------------------------------------
// 11. Finding 2 (bounded .prof.bin RLE runs) and Finding 23 (.prof.bin
//     modality and saturated_counts header fields)
// ---------------------------------------------------------------------------

#[test]
fn finding_2_and_23_profile_rle_bound_and_metadata_headers() {
    let dir = tempfile::tempdir().unwrap();

    // Finding 2: craft exact 107-byte rehashed .prof.bin claiming 2^29 positions
    // from a 6-byte RLE payload; both library and CLI must refuse before allocating.
    let n_pos_bomb = 1u64 << 29;
    let bomb_payload: [u8; 6] = [0x00, 0xff, 0xff, 0xff, 0xff, 0x01];
    let mut bomb = Vec::with_capacity(107);
    bomb.extend_from_slice(b"GRMPRF1\0");
    bomb.push(31); // k
    bomb.push(0); // modality = unknown
    bomb.push(0); // flags = 0
    bomb.push(0); // reserved = 0
    bomb.extend_from_slice(&0u32.to_le_bytes()); // max_count_observed
    bomb.extend_from_slice(&1u64.to_le_bytes()); // n_sequences
    bomb.extend_from_slice(&n_pos_bomb.to_le_bytes()); // total_bases
    bomb.extend_from_slice(&0u64.to_le_bytes()); // saturated_counts
    bomb.extend_from_slice(&[0u8; 32]); // digest slot
    bomb.extend_from_slice(&1u32.to_le_bytes()); // name_len = 1
    bomb.push(b'x'); // name = "x"
    bomb.extend_from_slice(&n_pos_bomb.to_le_bytes()); // seq_len
    bomb.extend_from_slice(&n_pos_bomb.to_le_bytes()); // n_positions
    bomb.extend_from_slice(&(bomb_payload.len() as u64).to_le_bytes()); // payload_len
    bomb.extend_from_slice(&bomb_payload);
    assert_eq!(bomb.len(), 107);
    rehash_slot(&mut bomb, PROF_DIGEST_START, PROF_DIGEST_END);

    let bomb_path = dir.path().join("bomb_107b.prof.bin");
    fs::write(&bomb_path, &bomb).unwrap();
    assert!(
        read_profiles_verified(&bomb_path).is_err(),
        "Finding 2: read_profiles_verified must reject 107-byte 2^29-position bomb"
    );
    let cli_bomb = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            bomb_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !cli_bomb.status.success(),
        "Finding 2: inspect --verify must reject 107-byte 2^29-position bomb"
    );
    assert!(decode_profile_runs(&bomb_payload, n_pos_bomb as usize).is_err());

    // Direct run-cap check: single run of MAX_PROFILE_RUN + 1 (257) fits within
    // 3 * 86 = 258 positions, so it specifically hits the run <= MAX_PROFILE_RUN check.
    let over_cap_run = [0x00u8, 0x80, 0x02]; // delta = 0, run - 1 = 256 => run = 257
    let err = decode_profile_runs(&over_cap_run, (MAX_PROFILE_RUN + 1) as usize).unwrap_err();
    assert!(
        err.to_string().contains("exceeds maximum"),
        "expected MAX_PROFILE_RUN refusal, got: {err}"
    );

    // Valid long constant run of 1,000 positions (> MAX_PROFILE_RUN = 256) splits
    // cleanly into 4 chunks (256, 256, 256, 232) and round-trips through file I/O.
    let long_counts = vec![7u32; 1_000];
    let mut enc = Vec::new();
    encode_profile_runs(&long_counts, &mut enc);
    assert_eq!(enc.len(), 12);
    assert!(1_000u64 <= (enc.len() as u64) * MAX_PROFILE_POSITIONS_PER_PAYLOAD_BYTE);
    assert_eq!(decode_profile_runs(&enc, 1_000).unwrap(), long_counts);
    let long_prof = vec![SequenceProfile {
        name: "long_run".to_string(),
        seq_len: 1_050,
        counts: long_counts.clone(),
    }];
    let long_path = dir.path().join("long_run.prof.bin");
    write_profiles(&long_path, 31, &long_prof).unwrap();
    let (_, got_long) = read_profiles_verified(&long_path).unwrap();
    assert_eq!(got_long, long_prof);

    // Finding 23: .prof.bin modality and saturated_counts round-trip, CLI reporting,
    // writer bounds, and rehashed reader validation.
    let sat_profs = vec![SequenceProfile {
        name: "read_seq".to_string(),
        seq_len: 100,
        counts: vec![1, 5, MAX_COUNT, 2],
    }];
    // Writer must refuse saturated_counts > counts at u32::MAX.
    assert!(
        write_profiles_with_meta(
            &dir.path().join("bad_prof_sat.prof.bin"),
            31,
            &sat_profs,
            ProfileWriteMeta {
                modality: InputModality::Reads,
                saturated_counts: 2,
            },
        )
        .is_err()
    );
    assert!(
        write_profiles_with_meta(
            &dir.path().join("bad_prof_nocap.prof.bin"),
            31,
            &[SequenceProfile {
                name: "s".to_string(),
                seq_len: 20,
                counts: vec![1, 2, 3],
            }],
            ProfileWriteMeta {
                modality: InputModality::Assembly,
                saturated_counts: 1,
            },
        )
        .is_err()
    );

    let meta_path = dir.path().join("meta.prof.bin");
    write_profiles_with_meta(
        &meta_path,
        31,
        &sat_profs,
        ProfileWriteMeta {
            modality: InputModality::Reads,
            saturated_counts: 1,
        },
    )
    .unwrap();
    let hdr = read_profile_header(&meta_path).unwrap();
    assert_eq!(hdr.modality, InputModality::Reads);
    assert_eq!(hdr.saturated_counts, 1);
    let (vhdr, vprofs) = read_profiles_verified(&meta_path).unwrap();
    assert_eq!(vhdr, hdr);
    assert_eq!(vprofs, sat_profs);

    for verify_flag in [false, true] {
        let mut args = vec!["kcount", "inspect", "--input", meta_path.to_str().unwrap()];
        if verify_flag {
            args.push("--verify");
        }
        let out = grm_bin().args(&args).output().unwrap();
        assert!(out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["modality"], "reads");
        assert_eq!(j["saturated_counts"], 1);
        assert_eq!(j["verified"], verify_flag);
    }

    // Rehashed .prof.bin with saturated_counts = 2 when only 1 count is at u32::MAX
    // must be refused by read_profiles_verified and CLI inspect --verify.
    let mut bad_prof_sat = fs::read(&meta_path).unwrap();
    bad_prof_sat[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut bad_prof_sat, PROF_DIGEST_START, PROF_DIGEST_END);
    let bad_prof_sat_path = dir.path().join("rehashed_bad_sat.prof.bin");
    fs::write(&bad_prof_sat_path, &bad_prof_sat).unwrap();
    let err = read_profiles_verified(&bad_prof_sat_path).unwrap_err();
    assert!(
        err.to_string()
            .contains("exceeds decoded counts at u32::MAX"),
        "unexpected Finding 23 reader error: {err}"
    );
    let cli_bad = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            bad_prof_sat_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(!cli_bad.status.success());
}

// ---------------------------------------------------------------------------
// 12. CLI inspect and convert-v1 field precision (M08, M09, M10, M11, M18,
//     M20, M25)
// ---------------------------------------------------------------------------

#[test]
fn cli_inspect_and_convert_v1_field_precision() {
    let dir = tempfile::tempdir().unwrap();

    // M08: inspect WITHOUT --verify on .prof.bin must report exact non-zero total_bases.
    let prof_path = dir.path().join("m08.prof.bin");
    let profs = vec![
        SequenceProfile {
            name: "s1".to_string(),
            seq_len: 100,
            counts: vec![1, 2, 3],
        },
        SequenceProfile {
            name: "s2".to_string(),
            seq_len: 45,
            counts: vec![4, 5],
        },
    ];
    write_profiles(&prof_path, 31, &profs).unwrap();
    let out_m08 = grm_bin()
        .args(["kcount", "inspect", "--input", prof_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out_m08.status.success());
    let j_m08: serde_json::Value = serde_json::from_slice(&out_m08.stdout).unwrap();
    assert_eq!(j_m08["verified"], false);
    assert_eq!(j_m08["total_bases"], 145);

    // M09: inspect on empty .grk and empty .kset must report max_count_observed == 0.
    let empty_grk = dir.path().join("empty.grk");
    write_gr_kset::<u64>(&empty_grk, "sample", 31, InputModality::Assembly, &[]).unwrap();
    let empty_kset = dir.path().join("empty.kset");
    kset::write(&empty_kset, "sample", &KmerSpace::new(31), &[]).unwrap();
    for p in [&empty_grk, &empty_kset] {
        let out = grm_bin()
            .args(["kcount", "inspect", "--input", p.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["n_kmers"], 0);
        assert_eq!(j["max_count_observed"], 0);
    }

    // M10 & M20 & M25: bytes_per_kmer exact ratio, keys_sha256 exact digest,
    // and convert-v1 output_bytes == file metadata length.
    let keys31 = sorted_u64_keys(1020, 31, 250);
    let kset_in = dir.path().join("in31.kset");
    kset::write(&kset_in, "sample", &KmerSpace::new(31), &keys31).unwrap();
    let grk_out = dir.path().join("out31.grk");
    let conv_out = grm_bin()
        .args([
            "kcount",
            "convert-v1",
            "--input",
            kset_in.to_str().unwrap(),
            "--out",
            grk_out.to_str().unwrap(),
            "--modality",
            "assembly",
        ])
        .output()
        .unwrap();
    assert!(conv_out.status.success());
    let conv_j: serde_json::Value = serde_json::from_slice(&conv_out.stdout).unwrap();
    let grk_file_len = fs::metadata(&grk_out).unwrap().len();
    assert!(grk_file_len > 0);
    assert_eq!(
        conv_j["output_bytes"].as_u64().unwrap(),
        grk_file_len,
        "M25: convert-v1 output_bytes must equal actual file size"
    );

    let mut sha31 = Sha256Context::new(&SHA256);
    for &key in &keys31 {
        sha31.update(&key.to_le_bytes());
    }
    let want_sha31 = hex_bytes(sha31.finish().as_ref());

    let insp31 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            grk_out.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(insp31.status.success());
    let j31: serde_json::Value = serde_json::from_slice(&insp31.stdout).unwrap();
    let want_bpk = grk_file_len as f64 / keys31.len() as f64;
    let got_bpk = j31["bytes_per_kmer"].as_f64().unwrap();
    assert!(
        (got_bpk - want_bpk).abs() < 1e-9,
        "M10: bytes_per_kmer got {got_bpk}, expected {want_bpk}"
    );
    assert_eq!(
        j31["keys_sha256"].as_str().unwrap(),
        want_sha31,
        "M20: keys_sha256 mismatch at k=31"
    );

    // Also pin keys_sha256 on wide u128 path (k = 61).
    let keys61 = sorted_u128_keys(6120, 61, 80);
    let grk61 = dir.path().join("out61.grk");
    write_gr_kset(&grk61, "sample", 61, InputModality::Reads, &keys61).unwrap();
    let mut sha61 = Sha256Context::new(&SHA256);
    for &key in &keys61 {
        sha61.update(&key.to_le_bytes());
    }
    let want_sha61 = hex_bytes(sha61.finish().as_ref());
    let insp61 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            grk61.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(insp61.status.success());
    let j61: serde_json::Value = serde_json::from_slice(&insp61.stdout).unwrap();
    assert_eq!(j61["keys_sha256"].as_str().unwrap(), want_sha61);

    // M11: inspect --sketch at k = 32 must take u64 path and print exact 16-hex-char values.
    let keys32 = sorted_u64_keys(3211, 32, 40);
    let grk32 = dir.path().join("k32.grk");
    write_gr_kset(&grk32, "sample", 32, InputModality::Assembly, &keys32).unwrap();
    let insp32 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            grk32.to_str().unwrap(),
            "--sketch",
            "5",
        ])
        .output()
        .unwrap();
    assert!(insp32.status.success());
    let j32: serde_json::Value = serde_json::from_slice(&insp32.stdout).unwrap();
    let want_sketch32: Vec<String> = keys32[..5].iter().map(|v| format!("{v:016x}")).collect();
    let got_sketch32: Vec<String> = j32["sketch_hex"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap().to_string())
        .collect();
    assert_eq!(got_sketch32, want_sketch32);
    assert!(got_sketch32.iter().all(|s| s.len() == 16));

    // M18: CLI inspect --verify must reject a rehashed .ktab whose header
    // max_count_observed is lower than the actual decoded maximum count.
    let entries_m18: Vec<(u64, u32)> = vec![(10, 1), (20, 5), (30, 10)];
    let m18_base = dir.path().join("m18_base.ktab");
    write_ktab(
        &m18_base,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &entries_m18,
    )
    .unwrap();
    let mut m18_bytes = fs::read(&m18_base).unwrap();
    m18_bytes[20..24].copy_from_slice(&5u32.to_le_bytes()); // lower than decoded max 10
    rehash_slot(&mut m18_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let m18_bad = dir.path().join("m18_low_max.ktab");
    fs::write(&m18_bad, &m18_bytes).unwrap();
    let insp_m18 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            m18_bad.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !insp_m18.status.success(),
        "M18: inspect --verify must fail when header max_count_observed < decoded max"
    );
}

// ---------------------------------------------------------------------------
// 13. Finding 1 (Option A): per-bucket SHA-256 integrity detects post-open
//     1-byte on-disk mutations (TOCTOU) across .grk, presence-only .ktab,
//     and counted .ktab (both key and count payloads) on every read path
// ---------------------------------------------------------------------------

fn flip_one_byte_in_place(path: &Path, offset: u64) {
    use std::fs::OpenOptions;
    use std::os::unix::fs::FileExt;
    let f = OpenOptions::new()
        .read(true)
        .write(true)
        .open(path)
        .unwrap();
    let mut b = [0u8; 1];
    f.read_exact_at(&mut b, offset).unwrap();
    b[0] ^= 0x01;
    f.write_all_at(&b, offset).unwrap();
    f.sync_data().unwrap();
}

#[test]
fn finding_1_post_open_bucket_mutation_detected_on_all_read_paths() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;

    // Ensure bucket 0 AND bucket 512 are non-empty, plus a wide bucket > 64 KiB
    // to exercise multi-chunk open-time bucket hashing.
    let mut keys: Vec<u64> = Vec::new();
    let b0_floor = u64::bucket_floor(0, k, BUCKET_BITS);
    for i in 0..20u64 {
        keys.push(b0_floor + i * 100);
    }
    let b512_floor = u64::bucket_floor(512, k, BUCKET_BITS);
    for i in 0..25_000u64 {
        keys.push(b512_floor + i * 10_000_003);
    }
    keys.sort_unstable();
    keys.dedup();

    // --- 1) .grk: flip 1 byte in bucket 0 after open ---
    let grk_path = dir.path().join("toctou.grk");
    write_gr_kset(&grk_path, "sample", k, InputModality::Assembly, &keys).unwrap();
    let grk_data_start = (72 + "sample".len() + (BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
    // Confirm bucket 512 spans > 64 KiB so multi-chunk hashing is exercised.
    assert!(
        fs::metadata(&grk_path).unwrap().len() - grk_data_start > 70_000,
        "expected multi-chunk (>64 KiB) .grk payload"
    );

    let r_grk = GrKsetReader::open(&grk_path).unwrap();
    let any_grk = AnyTableReader::open(&grk_path).unwrap();
    // Sanity: intact reads work before mutation.
    assert_eq!(r_grk.read_all::<u64>().unwrap(), keys);
    assert_eq!(r_grk.sketch::<u64>(5).unwrap(), &keys[..5]);

    flip_one_byte_in_place(&grk_path, grk_data_start + 1);
    let mut buf = Vec::new();
    let mut out_k: Vec<u64> = Vec::new();
    let err = r_grk
        .read_bucket::<u64>(0, &mut buf, &mut out_k)
        .unwrap_err();
    assert!(
        err.to_string().contains("SHA-256"),
        "grk read_bucket: {err}"
    );
    assert!(out_k.is_empty(), "must not decode any key on hash mismatch");
    let err = r_grk.read_all::<u64>().unwrap_err();
    assert!(err.to_string().contains("SHA-256"), "grk read_all: {err}");
    let err = r_grk.sketch::<u64>(5).unwrap_err();
    assert!(err.to_string().contains("SHA-256"), "grk sketch: {err}");
    assert!(r_grk.verify_integrity().is_err());

    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut out_c = Vec::new();
    let err = any_grk
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(
        err.to_string().contains("SHA-256"),
        "any grk read_bucket: {err}"
    );
    assert!(out_k.is_empty() && out_c.is_empty());
    let err = any_grk.sketch::<u64>(5).unwrap_err();
    assert!(err.to_string().contains("SHA-256"), "any grk sketch: {err}");
    assert!(any_grk.verify_integrity().is_err());

    // Corrupted file-wide digest must fail open immediately.
    assert!(GrKsetReader::open(&grk_path).is_err());

    // Also test a 1-byte flip inside the multi-chunk bucket 512 (near EOF).
    let grk_b512 = dir.path().join("toctou_b512.grk");
    write_gr_kset(&grk_b512, "sample", k, InputModality::Assembly, &keys).unwrap();
    let r_b512 = GrKsetReader::open(&grk_b512).unwrap();
    let b512_len = fs::metadata(&grk_b512).unwrap().len();
    flip_one_byte_in_place(&grk_b512, b512_len - 2);
    out_k.clear();
    let err = r_b512
        .read_bucket::<u64>(512, &mut buf, &mut out_k)
        .unwrap_err();
    assert!(
        err.to_string().contains("SHA-256"),
        "grk b512 read_bucket: {err}"
    );
    assert!(out_k.is_empty());
    assert!(r_b512.read_all::<u64>().is_err());

    // --- 2) Presence-only .ktab: flip 1 byte in bucket 0 key payload after open ---
    let po_entries: Vec<(u64, u32)> = keys.iter().map(|&v| (v, 1)).collect();
    let po_path = dir.path().join("toctou_po.ktab");
    write_ktab(
        &po_path,
        "sample",
        k,
        InputModality::Assembly,
        1,
        0,
        &po_entries,
    )
    .unwrap();
    let ktab_key_start = (80 + "sample".len() + 2 * (BUCKETS + 1) * 8 + BUCKETS * 4) as u64;
    let r_po = KtabReader::open(&po_path).unwrap();
    let any_po = AnyTableReader::open(&po_path).unwrap();
    assert!(r_po.presence_only);
    assert_eq!(r_po.read_all::<u64>().unwrap(), po_entries);

    flip_one_byte_in_place(&po_path, ktab_key_start + 1);
    out_k.clear();
    out_c.clear();
    let err = r_po
        .read_bucket_keys::<u64>(0, &mut kbuf, &mut out_k)
        .unwrap_err();
    assert!(
        err.to_string().contains("SHA-256"),
        "po read_bucket_keys: {err}"
    );
    assert!(out_k.is_empty());
    let err = r_po
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(err.to_string().contains("SHA-256"), "po read_bucket: {err}");
    assert!(out_k.is_empty() && out_c.is_empty());
    assert!(r_po.read_all::<u64>().is_err());
    assert!(r_po.sketch::<u64>(5).is_err());
    assert!(r_po.verify_integrity().is_err());
    assert!(
        any_po
            .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
            .is_err()
    );
    assert!(any_po.sketch::<u64>(5).is_err());
    assert!(any_po.verify_integrity().is_err());
    assert!(KtabReader::open(&po_path).is_err());

    // --- 3) Counted .ktab: flip 1 byte in bucket 0 KEY payload after open ---
    let cnt_entries: Vec<(u64, u32)> = keys
        .iter()
        .enumerate()
        .map(|(i, &v)| (v, ((i % 300) + 1) as u32))
        .collect();
    let cnt_key_path = dir.path().join("toctou_cnt_key.ktab");
    write_ktab(
        &cnt_key_path,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &cnt_entries,
    )
    .unwrap();
    let r_cnt_k = KtabReader::open(&cnt_key_path).unwrap();
    let any_cnt_k = AnyTableReader::open(&cnt_key_path).unwrap();
    assert!(!r_cnt_k.presence_only);
    assert_eq!(r_cnt_k.read_all::<u64>().unwrap(), cnt_entries);

    flip_one_byte_in_place(&cnt_key_path, ktab_key_start + 1);
    out_k.clear();
    out_c.clear();
    let err = r_cnt_k
        .read_bucket_keys::<u64>(0, &mut kbuf, &mut out_k)
        .unwrap_err();
    assert!(
        err.to_string().contains("key bucket 0 SHA-256"),
        "got: {err}"
    );
    assert!(out_k.is_empty());
    let err = r_cnt_k
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(
        err.to_string().contains("key bucket 0 SHA-256"),
        "got: {err}"
    );
    assert!(out_k.is_empty() && out_c.is_empty());
    assert!(r_cnt_k.read_all::<u64>().is_err());
    assert!(r_cnt_k.sketch::<u64>(5).is_err());
    assert!(r_cnt_k.verify_integrity().is_err());
    assert!(
        any_cnt_k
            .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
            .is_err()
    );
    assert!(any_cnt_k.sketch::<u64>(5).is_err());
    assert!(any_cnt_k.verify_integrity().is_err());
    assert!(KtabReader::open(&cnt_key_path).is_err());

    // --- 4) Counted .ktab: flip 1 byte in bucket 0 COUNT payload after open ---
    let cnt_val_path = dir.path().join("toctou_cnt_val.ktab");
    write_ktab(
        &cnt_val_path,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &cnt_entries,
    )
    .unwrap();
    let raw_cnt = fs::read(&cnt_val_path).unwrap();
    let key_total_off = 80 + "sample".len() + BUCKETS * 8;
    let key_data_len = u64::from_le_bytes(
        raw_cnt[key_total_off..key_total_off + 8]
            .try_into()
            .unwrap(),
    );
    let count_data_start = ktab_key_start + key_data_len;

    let r_cnt_c = KtabReader::open(&cnt_val_path).unwrap();
    let any_cnt_c = AnyTableReader::open(&cnt_val_path).unwrap();

    flip_one_byte_in_place(&cnt_val_path, count_data_start + 1);
    out_k.clear();
    out_c.clear();
    let err = r_cnt_c
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(
        err.to_string().contains("count bucket 0 SHA-256"),
        "expected count bucket hash failure, got: {err}"
    );
    assert!(
        out_k.is_empty() && out_c.is_empty(),
        "must not decode keys or counts when count bucket hash fails"
    );
    let err = r_cnt_c.read_all::<u64>().unwrap_err();
    assert!(
        err.to_string().contains("count bucket 0 SHA-256"),
        "got: {err}"
    );
    assert!(r_cnt_c.verify_integrity().is_err());
    let err = any_cnt_c
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(
        err.to_string().contains("count bucket 0 SHA-256"),
        "got: {err}"
    );
    assert!(out_k.is_empty() && out_c.is_empty());
    assert!(any_cnt_c.verify_integrity().is_err());
    assert!(KtabReader::open(&cnt_val_path).is_err());

    // --- 5) Wide k = 61 (u128) .grk and counted .ktab post-open 1-byte flips ---
    let k61 = 61usize;
    let b0_61 = u128::bucket_floor(0, k61, BUCKET_BITS);
    let keys61: Vec<u128> = (0..16u128).map(|i| b0_61 + i * 1_000).collect();
    let grk61_path = dir.path().join("toctou_k61.grk");
    write_gr_kset(&grk61_path, "sample", k61, InputModality::Reads, &keys61).unwrap();
    let r_grk61 = GrKsetReader::open(&grk61_path).unwrap();
    let any_grk61 = AnyTableReader::open(&grk61_path).unwrap();
    flip_one_byte_in_place(&grk61_path, grk_data_start + 1);
    let mut out_k128: Vec<u128> = Vec::new();
    assert!(
        r_grk61
            .read_bucket::<u128>(0, &mut buf, &mut out_k128)
            .is_err()
    );
    assert!(out_k128.is_empty());
    assert!(r_grk61.read_all::<u128>().is_err());
    assert!(r_grk61.sketch::<u128>(4).is_err());
    assert!(any_grk61.sketch::<u128>(4).is_err());

    let entries61: Vec<(u128, u32)> = keys61
        .iter()
        .enumerate()
        .map(|(i, &v)| (v, (i + 2) as u32))
        .collect();
    let ktab61_path = dir.path().join("toctou_k61.ktab");
    write_ktab(
        &ktab61_path,
        "sample",
        k61,
        InputModality::Reads,
        1,
        0,
        &entries61,
    )
    .unwrap();
    let raw61 = fs::read(&ktab61_path).unwrap();
    let k61_len = u64::from_le_bytes(raw61[key_total_off..key_total_off + 8].try_into().unwrap());
    let r_tab61 = KtabReader::open(&ktab61_path).unwrap();
    let any_tab61 = AnyTableReader::open(&ktab61_path).unwrap();
    flip_one_byte_in_place(&ktab61_path, ktab_key_start + k61_len + 1);
    out_k128.clear();
    out_c.clear();
    assert!(
        r_tab61
            .read_bucket::<u128>(0, &mut kbuf, &mut cbuf, &mut out_k128, &mut out_c)
            .is_err()
    );
    assert!(out_k128.is_empty() && out_c.is_empty());
    assert!(r_tab61.read_all::<u128>().is_err());
    assert!(
        any_tab61
            .read_bucket::<u128>(0, &mut kbuf, &mut cbuf, &mut out_k128, &mut out_c)
            .is_err()
    );
}

// ---------------------------------------------------------------------------
// 14. Finding 34: .ktab min_count validation in writer, header open,
//     read_bucket, read_all, convert-v1, and inspect --verify
// ---------------------------------------------------------------------------

#[test]
fn finding_34_ktab_min_count_validated_in_writer_and_readers() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);
    let entries_1_to_5: Vec<(u64, u32)> =
        (0..5u64).map(|i| (b0 + i * 10, (i + 1) as u32)).collect();

    // Writer must refuse min_count above the smallest stored count (2, 6, u32::MAX).
    for bad_min in [2u32, 6u32, MAX_COUNT] {
        let err = write_ktab(
            &dir.path().join(format!("bad_min_{bad_min}.ktab")),
            "sample",
            k,
            InputModality::Reads,
            bad_min,
            0,
            &entries_1_to_5,
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("min_count"),
            "writer bad_min={bad_min} unexpected err: {err}"
        );
    }

    // Writer must also refuse min_count = 2 on a non-empty presence-only .ktab.
    let ones: Vec<(u64, u32)> = (0..4u64).map(|i| (b0 + i * 10, 1)).collect();
    let err = write_ktab(
        &dir.path().join("bad_po_min.ktab"),
        "sample",
        k,
        InputModality::Assembly,
        2,
        0,
        &ones,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("min_count"),
        "presence-only writer bad_min=2 unexpected err: {err}"
    );

    // Valid min_count = 2 over counts 2..=5 round-trips cleanly.
    let entries_2_to_5: Vec<(u64, u32)> =
        (0..4u64).map(|i| (b0 + i * 10, (i + 2) as u32)).collect();
    let ok_min2 = dir.path().join("ok_min2.ktab");
    write_ktab(
        &ok_min2,
        "sample",
        k,
        InputModality::Reads,
        2,
        0,
        &entries_2_to_5,
    )
    .unwrap();
    assert_eq!(read_ktab_header(&ok_min2).unwrap().min_count, 2);
    let r_ok = KtabReader::open(&ok_min2).unwrap();
    assert_eq!(r_ok.min_count, 2);
    assert_eq!(r_ok.read_all::<u64>().unwrap(), entries_2_to_5);

    // Empty .ktab with min_count = 2 is valid (vacuously no stored count < 2).
    let empty_min2 = dir.path().join("empty_min2.ktab");
    write_ktab::<u64>(&empty_min2, "sample", k, InputModality::Reads, 2, 0, &[]).unwrap();
    assert_eq!(
        KtabReader::open(&empty_min2)
            .unwrap()
            .read_all::<u64>()
            .unwrap(),
        vec![]
    );

    // Rehashed .ktab with counts 1..=5 and header min_count patched to 2
    // (passes header open since 2 <= 5, must fail read_bucket, read_all, inspect --verify).
    let base_path = dir.path().join("base_1_to_5.ktab");
    write_ktab(
        &base_path,
        "sample",
        k,
        InputModality::Reads,
        1,
        0,
        &entries_1_to_5,
    )
    .unwrap();
    let base_bytes = fs::read(&base_path).unwrap();

    let mut min2_bytes = base_bytes.clone();
    min2_bytes[16..20].copy_from_slice(&2u32.to_le_bytes());
    rehash_slot(&mut min2_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let rehashed_min2 = dir.path().join("rehashed_min2.ktab");
    fs::write(&rehashed_min2, &min2_bytes).unwrap();

    let r_bad = KtabReader::open(&rehashed_min2).unwrap();
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut out_k: Vec<u64> = Vec::new();
    let mut out_c = Vec::new();
    let err = r_bad
        .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_k, &mut out_c)
        .unwrap_err();
    assert!(err.to_string().contains("min_count"), "read_bucket: {err}");
    assert!(out_k.is_empty() && out_c.is_empty());

    let err = r_bad.read_all::<u64>().unwrap_err();
    assert!(err.to_string().contains("min_count"), "read_all: {err}");

    let cli_bad = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            rehashed_min2.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !cli_bad.status.success(),
        "inspect --verify must reject ktab with min_count > decoded min"
    );
    assert!(
        String::from_utf8_lossy(&cli_bad.stderr).contains("min_count"),
        "stderr: {}",
        String::from_utf8_lossy(&cli_bad.stderr)
    );
    assert!(
        convert_to_ktab(
            &rehashed_min2,
            &dir.path().join("conv_bad.ktab"),
            "sample",
            None
        )
        .is_err()
    );

    // Rehashed .ktab with min_count = u32::MAX (> max_count_observed = 5) fails immediately on open.
    let mut min_max_bytes = base_bytes;
    min_max_bytes[16..20].copy_from_slice(&MAX_COUNT.to_le_bytes());
    rehash_slot(&mut min_max_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let rehashed_max = dir.path().join("rehashed_min_max.ktab");
    fs::write(&rehashed_max, &min_max_bytes).unwrap();
    assert!(read_ktab_header(&rehashed_max).is_err());
    assert!(KtabReader::open(&rehashed_max).is_err());
    let cli_max = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            rehashed_max.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(!cli_max.status.success());

    // Rehashed presence-only .ktab with min_count = 2 fails immediately on open and header read.
    let po_ok = dir.path().join("po_ok.ktab");
    write_ktab(&po_ok, "sample", k, InputModality::Assembly, 1, 0, &ones).unwrap();
    let mut po_bad_bytes = fs::read(&po_ok).unwrap();
    po_bad_bytes[16..20].copy_from_slice(&2u32.to_le_bytes());
    rehash_slot(&mut po_bad_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let po_bad = dir.path().join("po_rehashed_min2.ktab");
    fs::write(&po_bad, &po_bad_bytes).unwrap();
    assert!(read_ktab_header(&po_bad).is_err());
    assert!(KtabReader::open(&po_bad).is_err());
}

// ---------------------------------------------------------------------------
// 15. Planted-fault coverage: .ktab saturation cap & header-only field checks
//     (FN03, FN04, FN05, FN07, FN08, FN10, FN11, FN12, FN13, FN16)
// ---------------------------------------------------------------------------

#[test]
fn ktab_saturation_cap_and_header_only_field_checks() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);

    // Helper to build 1-bucket key/count payloads for write_ktab_from_buckets.
    let build_single_bucket = |entries: &[(u64, u32)]| {
        let mut bucket_counts = [0u32; BUCKETS];
        let mut key_payloads = vec![Vec::new(); BUCKETS];
        let mut count_payloads = vec![Vec::new(); BUCKETS];
        let keys: Vec<u64> = entries.iter().map(|&(v, _)| v).collect();
        let counts: Vec<u32> = entries.iter().map(|&(_, c)| c).collect();
        bucket_counts[0] = entries.len() as u32;
        encode_bucket_keys(k, 0, &keys, &mut key_payloads[0]);
        encode_bucket_counts(&counts, &mut count_payloads[0]);
        (bucket_counts, key_payloads, count_payloads)
    };

    // FN03: saturated_counts = 1 with max_count_observed = u32::MAX - 1 must fail
    // even when the underlying count payload contains u32::MAX.
    let (bc_cap, kp_cap, cp_cap) = build_single_bucket(&[(b0 + 10, MAX_COUNT)]);
    let err = write_ktab_from_buckets(
        &dir.path().join("fn03_buckets.ktab"),
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: MAX_COUNT - 1,
            saturated_counts: 1,
            presence_only: false,
        },
        &bc_cap,
        &kp_cap,
        &cp_cap,
    )
    .unwrap_err();
    assert!(
        err.to_string()
            .contains("requires max_count_observed == u32::MAX"),
        "FN03 write_ktab_from_buckets unexpected error: {err}"
    );
    let err = write_ktab(
        &dir.path().join("fn03_direct.ktab"),
        "sample",
        k,
        InputModality::Reads,
        1,
        1,
        &[(b0 + 10, MAX_COUNT - 1)],
    )
    .unwrap_err();
    assert!(
        err.to_string()
            .contains("requires max_count_observed == u32::MAX"),
        "FN03 write_ktab unexpected error: {err}"
    );

    // FN04: saturated_counts = 1 over counts strictly below u32::MAX must fail the
    // decoded at-cap check even when meta.max_count_observed == u32::MAX.
    let (bc_low, kp_low, cp_low) = build_single_bucket(&[(b0 + 10, 5), (b0 + 20, 7)]);
    let err = write_ktab_from_buckets(
        &dir.path().join("fn04.ktab"),
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: MAX_COUNT,
            saturated_counts: 1,
            presence_only: false,
        },
        &bc_low,
        &kp_low,
        &cp_low,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("exceeds counts at u32::MAX (0)"),
        "FN04 unexpected error: {err}"
    );

    // FN05: write_ktab must count only exact u32::MAX, not u32::MAX - 1.
    let near_and_cap = [(b0 + 10, MAX_COUNT - 1), (b0 + 20, MAX_COUNT)];
    let err = write_ktab(
        &dir.path().join("fn05.ktab"),
        "sample",
        k,
        InputModality::Reads,
        1,
        2,
        &near_and_cap,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("exceeds counts at u32::MAX (1)"),
        "FN05 unexpected error: {err}"
    );

    // FN07 & FN08: header-only read_grk_header preserves modality and exact n_kmers.
    let grk_keys: Vec<u64> = (0..5u64).map(|i| b0 + i * 10).collect();
    let grk_path = dir.path().join("hdr_reads.grk");
    write_gr_kset(&grk_path, "sample", k, InputModality::Reads, &grk_keys).unwrap();
    let grk_r = GrKsetReader::open(&grk_path).unwrap();
    let grk_hdr = read_grk_header(&grk_path).unwrap();
    assert_eq!(grk_hdr.k, k);
    assert_eq!(grk_hdr.key_width, 8);
    assert_eq!(grk_hdr.modality, InputModality::Reads);
    assert_eq!(grk_hdr.name, "sample");
    assert_eq!(grk_hdr.n_kmers, 5);
    assert_eq!(grk_hdr.digest_sha256, grk_r.digest_sha256);

    // FN10, FN11, FN12, FN13: header-only read_ktab_header preserves presence_only,
    // min_count, max_count_observed, and saturated_counts.
    let ktab_entries = [(b0 + 10, 2), (b0 + 20, 5), (b0 + 30, MAX_COUNT)];
    let ktab_path = dir.path().join("hdr_clamped.ktab");
    write_ktab(
        &ktab_path,
        "sample",
        k,
        InputModality::Reads,
        2,
        1,
        &ktab_entries,
    )
    .unwrap();
    let ktab_r = KtabReader::open(&ktab_path).unwrap();
    let ktab_hdr = read_ktab_header(&ktab_path).unwrap();
    assert_eq!(ktab_hdr.k, k);
    assert_eq!(ktab_hdr.key_width, 8);
    assert_eq!(ktab_hdr.modality, InputModality::Reads);
    assert!(!ktab_hdr.presence_only);
    assert_eq!(ktab_hdr.min_count, 2);
    assert_eq!(ktab_hdr.max_count_observed, MAX_COUNT);
    assert_eq!(ktab_hdr.saturated_counts, 1);
    assert_eq!(ktab_hdr.name, "sample");
    assert_eq!(ktab_hdr.n_kmers, 3);
    assert_eq!(ktab_hdr.digest_sha256, ktab_r.digest_sha256);

    // FN16: KtabReader::read_all must refuse a rehashed .ktab with counts
    // [u32::MAX - 1, u32::MAX] and saturated_counts = 2.
    let fn16_base = dir.path().join("fn16_base.ktab");
    write_ktab(
        &fn16_base,
        "sample",
        k,
        InputModality::Reads,
        1,
        1,
        &near_and_cap,
    )
    .unwrap();
    let mut fn16_bytes = fs::read(&fn16_base).unwrap();
    fn16_bytes[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut fn16_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let fn16_bad = dir.path().join("fn16_bad.ktab");
    fs::write(&fn16_bad, &fn16_bytes).unwrap();
    let err = KtabReader::open(&fn16_bad)
        .unwrap()
        .read_all::<u64>()
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("exceeds decoded counts at u32::MAX (1)"),
        "FN16 unexpected error: {err}"
    );
}

// ---------------------------------------------------------------------------
// 16. Planted-fault coverage: .prof.bin bounds, multi-record max, and
//     saturation checks (FN02, FN19, FN21, FN22, FN23, FN33, FN34, FN35,
//     FN37, FN38, FN39)
// ---------------------------------------------------------------------------

#[test]
fn profile_bounds_multirecord_max_and_saturation_checks() {
    let dir = tempfile::tempdir().unwrap();

    // FN02 & FN19: direct decode_profile_runs with 87 positions per payload byte
    // (174 positions over 2 bytes: > 2 * 86 = 172, <= 2 * 344 = 688) must fail
    // specifically at the decoder's positions-per-byte bound.
    let err = decode_profile_runs(&[0x00, 0x00], 174).unwrap_err();
    assert!(
        err.to_string()
            .contains("profile declares 174 positions, exceeding 172 allowed for 2 payload bytes"),
        "FN02/FN19 unexpected decode_profile_runs error: {err}"
    );

    // FN02 & FN37: valid-digest .prof.bin declaring 87 positions per payload byte
    // (174 over 2 bytes) must fail specifically at read_profiles_verified's
    // pre-allocation bound before reaching decode_profile_runs.
    let mut prof87 = Vec::new();
    prof87.extend_from_slice(b"GRMPRF1\0");
    prof87.push(31); // k
    prof87.push(0); // modality
    prof87.push(0); // flags
    prof87.push(0); // reserved
    prof87.extend_from_slice(&0u32.to_le_bytes()); // max_count_observed
    prof87.extend_from_slice(&1u64.to_le_bytes()); // n_sequences
    prof87.extend_from_slice(&174u64.to_le_bytes()); // total_bases
    prof87.extend_from_slice(&0u64.to_le_bytes()); // saturated_counts
    prof87.extend_from_slice(&[0u8; 32]); // digest slot
    prof87.extend_from_slice(&1u32.to_le_bytes()); // name_len = 1
    prof87.push(b's'); // name = "s"
    prof87.extend_from_slice(&174u64.to_le_bytes()); // seq_len
    prof87.extend_from_slice(&174u64.to_le_bytes()); // n_positions
    prof87.extend_from_slice(&2u64.to_le_bytes()); // payload_len = 2
    prof87.extend_from_slice(&[0x00, 0x00]); // payload
    rehash_slot(&mut prof87, PROF_DIGEST_START, PROF_DIGEST_END);
    let prof87_path = dir.path().join("bound87.prof.bin");
    fs::write(&prof87_path, &prof87).unwrap();
    let err = read_profiles_verified(&prof87_path).unwrap_err();
    assert!(
        err.to_string()
            .contains("sequence 0 n_positions (174) exceeds 172 allowed for 2 payload bytes"),
        "FN02/FN37 unexpected read_profiles_verified error: {err}"
    );

    // FN21 & FN38: 2-record .prof.bin where record 0 holds the higher max count (10)
    // and record 1 holds a lower non-empty max count (3) must keep max == 10.
    let two_recs = vec![
        SequenceProfile {
            name: "first_higher".to_string(),
            seq_len: 50,
            counts: vec![10, 5, 2],
        },
        SequenceProfile {
            name: "second_lower".to_string(),
            seq_len: 40,
            counts: vec![3, 1],
        },
    ];
    let two_recs_path = dir.path().join("two_recs.prof.bin");
    write_profiles(&two_recs_path, 31, &two_recs).unwrap();
    assert_eq!(
        read_profile_header(&two_recs_path)
            .unwrap()
            .max_count_observed,
        10
    );
    let (hdr_two, got_two) = read_profiles_verified(&two_recs_path).unwrap();
    assert_eq!(hdr_two.max_count_observed, 10);
    assert_eq!(got_two, two_recs);

    // FN22: write_profiles_with_meta counts only exact u32::MAX, not u32::MAX - 1.
    let near_cap_prof = vec![SequenceProfile {
        name: "cap".to_string(),
        seq_len: 50,
        counts: vec![MAX_COUNT - 1, MAX_COUNT],
    }];
    let err = write_profiles_with_meta(
        &dir.path().join("fn22.prof.bin"),
        31,
        &near_cap_prof,
        ProfileWriteMeta {
            modality: InputModality::Reads,
            saturated_counts: 2,
        },
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("exceeds counts at u32::MAX (1)"),
        "FN22 unexpected error: {err}"
    );

    // FN23: write_profiles_with_meta with saturated_counts = 1 over counts strictly
    // below u32::MAX must fail specifically on the max_count_observed check.
    let below_cap_prof = vec![SequenceProfile {
        name: "low".to_string(),
        seq_len: 20,
        counts: vec![1, 2, 3],
    }];
    let err = write_profiles_with_meta(
        &dir.path().join("fn23.prof.bin"),
        31,
        &below_cap_prof,
        ProfileWriteMeta {
            modality: InputModality::Reads,
            saturated_counts: 1,
        },
    )
    .unwrap_err();
    assert!(
        err.to_string()
            .contains("requires max_count_observed == u32::MAX"),
        "FN23 unexpected error: {err}"
    );

    // FN33: rehashed .prof.bin header with saturated_counts = 1 and
    // max_count_observed = u32::MAX - 1 must fail header parsing itself.
    let cap_ok_path = dir.path().join("cap_ok.prof.bin");
    write_profiles_with_meta(
        &cap_ok_path,
        31,
        &near_cap_prof,
        ProfileWriteMeta {
            modality: InputModality::Reads,
            saturated_counts: 1,
        },
    )
    .unwrap();
    let cap_ok_bytes = fs::read(&cap_ok_path).unwrap();
    let mut fn33_bytes = cap_ok_bytes.clone();
    fn33_bytes[12..16].copy_from_slice(&(MAX_COUNT - 1).to_le_bytes());
    rehash_slot(&mut fn33_bytes, PROF_DIGEST_START, PROF_DIGEST_END);
    let fn33_path = dir.path().join("fn33.prof.bin");
    fs::write(&fn33_path, &fn33_bytes).unwrap();
    let err = read_profile_header(&fn33_path).unwrap_err();
    assert!(
        err.to_string()
            .contains("requires max_count_observed == u32::MAX"),
        "FN33 header unexpected error: {err}"
    );
    assert!(read_profiles_verified(&fn33_path).is_err());

    // FN34: rehashed .prof.bin header declaring (body_bytes / 28) + 1 sequences
    // (still well under body_bytes / 2) must fail header parsing itself.
    let body_bytes = (cap_ok_bytes.len() - 72) as u64;
    let too_many_seqs = (body_bytes / 28) + 1;
    assert!(too_many_seqs <= body_bytes / 2);
    let mut fn34_bytes = cap_ok_bytes.clone();
    fn34_bytes[16..24].copy_from_slice(&too_many_seqs.to_le_bytes());
    rehash_slot(&mut fn34_bytes, PROF_DIGEST_START, PROF_DIGEST_END);
    let fn34_path = dir.path().join("fn34.prof.bin");
    fs::write(&fn34_path, &fn34_bytes).unwrap();
    let err = read_profile_header(&fn34_path).unwrap_err();
    assert!(
        err.to_string().contains("header declares"),
        "FN34 header unexpected error: {err}"
    );
    assert!(read_profiles_verified(&fn34_path).is_err());

    // FN35: rehashed empty .prof.bin (n_sequences = 0, total_bases = 0) with 1
    // trailing payload byte after the 72-byte header must fail header parsing itself.
    let empty_prof_path = dir.path().join("empty_ok.prof.bin");
    write_profiles(&empty_prof_path, 31, &[]).unwrap();
    let mut fn35_bytes = fs::read(&empty_prof_path).unwrap();
    assert_eq!(fn35_bytes.len(), 72);
    fn35_bytes.push(0x00);
    rehash_slot(&mut fn35_bytes, PROF_DIGEST_START, PROF_DIGEST_END);
    let fn35_path = dir.path().join("fn35.prof.bin");
    fs::write(&fn35_path, &fn35_bytes).unwrap();
    let err = read_profile_header(&fn35_path).unwrap_err();
    assert!(
        err.to_string()
            .contains("empty profile file has inconsistent header or trailing bytes"),
        "FN35 header unexpected error: {err}"
    );
    assert!(read_profiles_verified(&fn35_path).is_err());

    // FN39: rehashed .prof.bin with counts [u32::MAX - 1, u32::MAX] and
    // saturated_counts = 2 must be refused by read_profiles_verified / read_profiles.
    let mut fn39_bytes = cap_ok_bytes;
    fn39_bytes[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut fn39_bytes, PROF_DIGEST_START, PROF_DIGEST_END);
    let fn39_path = dir.path().join("fn39.prof.bin");
    fs::write(&fn39_path, &fn39_bytes).unwrap();
    let err = read_profiles_verified(&fn39_path).unwrap_err();
    assert!(
        err.to_string()
            .contains("exceeds decoded counts at u32::MAX (1)"),
        "FN39 unexpected error: {err}"
    );
    assert!(read_profiles(&fn39_path).is_err());
}

// ---------------------------------------------------------------------------
// 17. Planted-fault coverage: CLI inspect header-only fields, null saturation
//     for .grk/.kset, k=32 --verify digests, near-cap refusal, empty profile
//     (MN08, MN09, MN10, MN11, MN12, MN13, MN17, MN20, MN27, MN29)
// ---------------------------------------------------------------------------

#[test]
fn cli_inspect_header_only_k32_verify_and_empty_profile_checks() {
    let dir = tempfile::tempdir().unwrap();
    let b0 = u64::bucket_floor(0, 31, BUCKET_BITS);

    // MN08, MN09, MN10, MN17: header-only inspect of .grk (Reads) reports
    // modality == "reads", exact n_kmers, exact header_sha256, verified == false,
    // and saturated_counts == null (also null with --verify and for .kset).
    let grk_keys: Vec<u64> = (0..5u64).map(|i| b0 + i * 10).collect();
    let grk_path = dir.path().join("cli_hdr.grk");
    write_gr_kset(&grk_path, "sample", 31, InputModality::Reads, &grk_keys).unwrap();
    let grk_hdr = read_grk_header(&grk_path).unwrap();
    let out_grk_hdr = grm_bin()
        .args(["kcount", "inspect", "--input", grk_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out_grk_hdr.status.success());
    let j_grk_hdr: serde_json::Value = serde_json::from_slice(&out_grk_hdr.stdout).unwrap();
    assert_eq!(j_grk_hdr["verified"], false);
    assert_eq!(j_grk_hdr["modality"], "reads");
    assert_eq!(j_grk_hdr["n_kmers"], 5);
    assert_eq!(
        j_grk_hdr["header_sha256"],
        hex_bytes(&grk_hdr.digest_sha256)
    );
    assert!(
        j_grk_hdr["saturated_counts"].is_null(),
        "MN17: header-only .grk inspect must print null saturated_counts"
    );

    let out_grk_ver = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            grk_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(out_grk_ver.status.success());
    let j_grk_ver: serde_json::Value = serde_json::from_slice(&out_grk_ver.stdout).unwrap();
    assert_eq!(j_grk_ver["verified"], true);
    assert!(
        j_grk_ver["saturated_counts"].is_null(),
        "MN17: verified .grk inspect must print null saturated_counts"
    );

    let kset_path = dir.path().join("cli_hdr.kset");
    kset::write(&kset_path, "sample", &KmerSpace::new(31), &grk_keys).unwrap();
    let out_kset = grm_bin()
        .args(["kcount", "inspect", "--input", kset_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out_kset.status.success());
    let j_kset: serde_json::Value = serde_json::from_slice(&out_kset.stdout).unwrap();
    assert!(j_kset["saturated_counts"].is_null());

    // MN11, MN12, MN13: header-only inspect of clamped .ktab (Reads, sat == 1)
    // reports modality == "reads", saturated_counts == 1, exact header_sha256,
    // and verified == false.
    let clamped_entries = [(b0 + 10, 2), (b0 + 20, MAX_COUNT - 1), (b0 + 30, MAX_COUNT)];
    let ktab_path = dir.path().join("cli_clamped.ktab");
    write_ktab(
        &ktab_path,
        "sample",
        31,
        InputModality::Reads,
        1,
        1,
        &clamped_entries,
    )
    .unwrap();
    let ktab_hdr = read_ktab_header(&ktab_path).unwrap();
    let out_ktab_hdr = grm_bin()
        .args(["kcount", "inspect", "--input", ktab_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(out_ktab_hdr.status.success());
    let j_ktab_hdr: serde_json::Value = serde_json::from_slice(&out_ktab_hdr.stdout).unwrap();
    assert_eq!(j_ktab_hdr["verified"], false);
    assert_eq!(j_ktab_hdr["modality"], "reads");
    assert_eq!(j_ktab_hdr["saturated_counts"], 1);
    assert_eq!(
        j_ktab_hdr["header_sha256"],
        hex_bytes(&ktab_hdr.digest_sha256)
    );
    assert_eq!(j_ktab_hdr["presence_only"], false);
    assert_eq!(j_ktab_hdr["max_count_observed"], MAX_COUNT);
    assert_eq!(j_ktab_hdr["n_kmers"], 3);

    // MN20: inspect --verify at k = 32 must take the u64 (8-byte LE) path and
    // produce exact fnv64 and keys_sha256 for both .grk and .ktab.
    let keys32 = sorted_u64_keys(3220, 32, 30);
    let want_fnv32 = kset::digest(&keys32);
    let mut sha32 = Sha256Context::new(&SHA256);
    for &v in &keys32 {
        sha32.update(&v.to_le_bytes());
    }
    let want_sha32 = hex_bytes(sha32.finish().as_ref());

    let grk32 = dir.path().join("mn20_k32.grk");
    write_gr_kset(&grk32, "sample", 32, InputModality::Assembly, &keys32).unwrap();
    let entries32: Vec<(u64, u32)> = keys32.iter().map(|&v| (v, 2)).collect();
    let ktab32 = dir.path().join("mn20_k32.ktab");
    write_ktab(
        &ktab32,
        "sample",
        32,
        InputModality::Reads,
        1,
        0,
        &entries32,
    )
    .unwrap();
    for p in [&grk32, &ktab32] {
        let out = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                p.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["verified"], true);
        assert_eq!(j["fnv64"], want_fnv32, "MN20 fnv64 mismatch at k=32");
        assert_eq!(
            j["keys_sha256"], want_sha32,
            "MN20 keys_sha256 mismatch at k=32"
        );
    }

    // MN27: inspect --verify must reject a rehashed .ktab with counts
    // [u32::MAX - 1, u32::MAX] and saturated_counts = 2.
    let mut mn27_bytes = fs::read(&ktab_path).unwrap();
    mn27_bytes[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut mn27_bytes, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let mn27_bad = dir.path().join("mn27_bad.ktab");
    fs::write(&mn27_bad, &mn27_bytes).unwrap();
    let out_mn27 = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            mn27_bad.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(
        !out_mn27.status.success(),
        "MN27: inspect --verify must reject near-cap saturated_counts = 2"
    );
    assert!(
        String::from_utf8_lossy(&out_mn27.stderr)
            .contains("exceeds decoded counts at u32::MAX (1)"),
        "MN27 stderr: {}",
        String::from_utf8_lossy(&out_mn27.stderr)
    );

    // MN29: inspect --verify on an empty .prof.bin (0 sequences or 0 counts)
    // must report max_count_observed == 0 (not 1).
    let empty_prof = dir.path().join("mn29_empty.prof.bin");
    write_profiles(&empty_prof, 31, &[]).unwrap();
    let empty_counts_prof = dir.path().join("mn29_zero_counts.prof.bin");
    write_profiles(
        &empty_counts_prof,
        31,
        &[SequenceProfile {
            name: "short".to_string(),
            seq_len: 10,
            counts: Vec::new(),
        }],
    )
    .unwrap();
    for p in [&empty_prof, &empty_counts_prof] {
        let out = grm_bin()
            .args([
                "kcount",
                "inspect",
                "--input",
                p.to_str().unwrap(),
                "--verify",
            ])
            .output()
            .unwrap();
        assert!(out.status.success());
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["verified"], true);
        assert_eq!(
            j["max_count_observed"], 0,
            "MN29: empty profile max_count_observed must be 0"
        );
    }
}

// ---------------------------------------------------------------------------
// 18. Ruling 83: 3-chunk .prof.bin round-trip (NF47, NF48) and
//     `inspect --sketch` refusal on .prof.bin (F23)
// ---------------------------------------------------------------------------

#[test]
fn ruling_83_profile_three_chunk_round_trip_and_inspect_sketch_refusal() {
    let dir = tempfile::tempdir().unwrap();

    // Build a 3-chunk .prof.bin (body > 131,072 bytes = 2 * 64 KiB) with
    // distinct per-position counts across multiple sequences so chunks 0, 1,
    // and 2 all carry unique payloads.
    let counts_a: Vec<u32> = (0..50_000u32)
        .map(|i| ((i.wrapping_mul(37).wrapping_add(13)) % 997) + 1)
        .collect();
    let counts_b: Vec<u32> = (0..45_000u32)
        .map(|i| ((i.wrapping_mul(53).wrapping_add(7)) % 1_201) + 2)
        .collect();
    let profs = vec![
        SequenceProfile {
            name: "chunk_seq_alpha".to_string(),
            seq_len: counts_a.len() as u64 + 30,
            counts: counts_a,
        },
        SequenceProfile {
            name: "chunk_seq_beta".to_string(),
            seq_len: counts_b.len() as u64 + 30,
            counts: counts_b,
        },
    ];
    let prof_path = dir.path().join("three_chunk_rt.prof.bin");
    write_profiles(&prof_path, 31, &profs).unwrap();
    let file_len = fs::metadata(&prof_path).unwrap().len();
    assert!(
        file_len > 72 + 2 * 65_536,
        "expected 3-chunk .prof.bin body > 131072 bytes, got {}",
        file_len - 72
    );

    // NF47 & NF48: round-trip through read_profiles_verified, read_profiles,
    // and CLI inspect --verify, comparing every sequence name and count.
    let (hdr, got_verified) = read_profiles_verified(&prof_path).unwrap();
    assert_eq!(hdr.k, 31);
    assert_eq!(hdr.n_sequences, 2);
    assert_eq!(got_verified.len(), profs.len());
    for (want, got) in profs.iter().zip(got_verified.iter()) {
        assert_eq!(got.name, want.name);
        assert_eq!(got.seq_len, want.seq_len);
        assert_eq!(got.counts, want.counts);
    }
    let (got_k, got_plain) = read_profiles(&prof_path).unwrap();
    assert_eq!(got_k, 31);
    assert_eq!(got_plain, profs);

    let ok_verify = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            prof_path.to_str().unwrap(),
            "--verify",
        ])
        .output()
        .unwrap();
    assert!(ok_verify.status.success());
    let j_ok: serde_json::Value = serde_json::from_slice(&ok_verify.stdout).unwrap();
    assert_eq!(j_ok["verified"], true);
    assert_eq!(j_ok["n_sequences"], 2);

    // Header-only inspect on .prof.bin still succeeds without --sketch.
    let ok_hdr = grm_bin()
        .args(["kcount", "inspect", "--input", prof_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(ok_hdr.status.success());
    let j_hdr: serde_json::Value = serde_json::from_slice(&ok_hdr.stdout).unwrap();
    assert_eq!(j_hdr["verified"], false);

    // F23 & HF36: inspect --sketch on .prof.bin MUST fail with exit 1 before
    // printing any JSON, for both --sketch 0 and --sketch 5, with and without
    // --verify.
    for sketch_arg in ["0", "5"] {
        for extra in [&[][..], &["--verify"][..]] {
            let mut cmd = grm_bin();
            cmd.args([
                "kcount",
                "inspect",
                "--input",
                prof_path.to_str().unwrap(),
                "--sketch",
                sketch_arg,
            ]);
            cmd.args(extra);
            let res = cmd.output().unwrap();
            assert_eq!(
                res.status.code(),
                Some(1),
                "inspect --sketch {sketch_arg} on .prof.bin must exit 1 (extra={extra:?})"
            );
            assert!(
                res.stdout.is_empty(),
                "inspect --sketch {sketch_arg} refusal must emit no JSON on stdout, got: {}",
                String::from_utf8_lossy(&res.stdout)
            );
            let stderr = String::from_utf8_lossy(&res.stderr);
            assert!(
                stderr.contains("--sketch is not supported for .prof.bin profile files"),
                "expected clear --sketch error message for --sketch {sketch_arg}, got: {stderr}"
            );
        }
    }

    // Confirm --sketch still works on .kset v1 alongside .grk and .ktab.
    let keys = sorted_u64_keys(8301, 31, 40);
    let kset_path = dir.path().join("sketch_ok.kset");
    kset::write(&kset_path, "sample", &KmerSpace::new(31), &keys).unwrap();
    let sk_kset = grm_bin()
        .args([
            "kcount",
            "inspect",
            "--input",
            kset_path.to_str().unwrap(),
            "--sketch",
            "5",
        ])
        .output()
        .unwrap();
    assert!(sk_kset.status.success());
    let j_sk: serde_json::Value = serde_json::from_slice(&sk_kset.stdout).unwrap();
    assert_eq!(j_sk["verified"], false);
    assert_eq!(j_sk["sketch_hex"].as_array().unwrap().len(), 5);
}

// ---------------------------------------------------------------------------
// 19. Ruling 83: verify_integrity post-open file growth (NF20, NF36) and
//     post-open digest-slot mutation detection on .grk and .ktab
// ---------------------------------------------------------------------------

#[test]
fn ruling_83_verify_integrity_growth_and_digest_slot_mutation_checks() {
    use std::fs::OpenOptions;
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let keys = sorted_u64_keys(8302, 31, 64);
    let entries: Vec<(u64, u32)> = keys
        .iter()
        .enumerate()
        .map(|(i, &k)| (k, (i % 15 + 1) as u32))
        .collect();

    // NF20: appending 1 byte to a .grk after open must fail verify_integrity.
    let grk_grow = dir.path().join("grow.grk");
    write_gr_kset(&grk_grow, "sample", 31, InputModality::Assembly, &keys).unwrap();
    let r_grk = GrKsetReader::open(&grk_grow).unwrap();
    let any_grk = AnyTableReader::open(&grk_grow).unwrap();
    assert!(r_grk.verify_integrity().is_ok());
    {
        let mut f = OpenOptions::new().append(true).open(&grk_grow).unwrap();
        f.write_all(&[0x00]).unwrap();
        f.sync_data().unwrap();
    }
    let err = r_grk.verify_integrity().unwrap_err();
    assert!(
        err.to_string().contains("file length changed"),
        "NF20 grk unexpected err: {err}"
    );
    assert!(any_grk.verify_integrity().is_err());

    // NF36: appending 1 byte to a .ktab after open must fail verify_integrity.
    let ktab_grow = dir.path().join("grow.ktab");
    write_ktab(
        &ktab_grow,
        "sample",
        31,
        InputModality::Reads,
        1,
        0,
        &entries,
    )
    .unwrap();
    let r_ktab = KtabReader::open(&ktab_grow).unwrap();
    let any_ktab = AnyTableReader::open(&ktab_grow).unwrap();
    assert!(r_ktab.verify_integrity().is_ok());
    {
        let mut f = OpenOptions::new().append(true).open(&ktab_grow).unwrap();
        f.write_all(&[0x00]).unwrap();
        f.sync_data().unwrap();
    }
    let err = r_ktab.verify_integrity().unwrap_err();
    assert!(
        err.to_string().contains("file length changed"),
        "NF36 ktab unexpected err: {err}"
    );
    assert!(any_ktab.verify_integrity().is_err());

    // Lead same-cycle item: flipping the first or last byte of the 32-byte
    // digest slot after open (40/71 on .grk, 48/79 on .ktab) must fail
    // verify_integrity on both the format reader and AnyTableReader.
    for slot_off in [40u64, 71u64] {
        let p = dir.path().join(format!("slot_{slot_off}.grk"));
        write_gr_kset(&p, "sample", 31, InputModality::Assembly, &keys).unwrap();
        let r = GrKsetReader::open(&p).unwrap();
        let any = AnyTableReader::open(&p).unwrap();
        flip_one_byte_in_place(&p, slot_off);
        let err = r.verify_integrity().unwrap_err();
        assert!(
            err.to_string().contains("digest slot"),
            "grk slot offset {slot_off} unexpected err: {err}"
        );
        assert!(any.verify_integrity().is_err());
    }

    for slot_off in [48u64, 79u64] {
        let p = dir.path().join(format!("slot_{slot_off}.ktab"));
        write_ktab(&p, "sample", 31, InputModality::Reads, 1, 0, &entries).unwrap();
        let r = KtabReader::open(&p).unwrap();
        let any = AnyTableReader::open(&p).unwrap();
        flip_one_byte_in_place(&p, slot_off);
        let err = r.verify_integrity().unwrap_err();
        assert!(
            err.to_string().contains("digest slot"),
            "ktab slot offset {slot_off} unexpected err: {err}"
        );
        assert!(any.verify_integrity().is_err());
    }
}

// ---------------------------------------------------------------------------
// 20. Ruling 83: .grk and .ktab open-time structural boundary checks
//     (NF13, NF16, NF17, NF22, NF23, NF25, NF26, NF29, NF30, NF31, NF32)
// ---------------------------------------------------------------------------

#[test]
fn ruling_83_grk_and_ktab_open_structural_boundary_checks() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);

    // Base 1-key .grk in bucket 0 with name "ok" (2 bytes).
    let grk_base_path = dir.path().join("base.grk");
    write_gr_kset(&grk_base_path, "ok", k, InputModality::Assembly, &[b0 + 10]).unwrap();
    let grk_base = fs::read(&grk_base_path).unwrap();
    let grk_off_table = 72 + "ok".len();
    let grk_data_start = grk_off_table + (BUCKETS + 1) * 8 + BUCKETS * 4;

    // NF13: .grk cut 4 bytes before payload start must fail with "is truncated".
    let nf13_path = dir.path().join("nf13_cut4.grk");
    fs::write(&nf13_path, &grk_base[..grk_data_start - 4]).unwrap();
    let err_open = GrKsetReader::open(&nf13_path).err().unwrap();
    assert!(
        err_open.to_string().contains("is truncated"),
        "NF13 open expected 'is truncated', got: {err_open}"
    );
    let err_hdr = read_grk_header(&nf13_path).err().unwrap();
    assert!(
        err_hdr.to_string().contains("is truncated"),
        "NF13 header expected 'is truncated', got: {err_hdr}"
    );

    // NF16: rehashed .grk with 1 payload byte in empty bucket 1 must fail open.
    let mut nf16 = grk_base.clone();
    nf16.push(0x00);
    for b in 2..=BUCKETS {
        let pos = grk_off_table + b * 8;
        let old = u64::from_le_bytes(nf16[pos..pos + 8].try_into().unwrap());
        nf16[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut nf16, GRK_DIGEST_START, GRK_DIGEST_END);
    let nf16_path = dir.path().join("nf16_empty_bucket_byte.grk");
    fs::write(&nf16_path, &nf16).unwrap();
    assert!(
        GrKsetReader::open(&nf16_path).is_err(),
        "NF16: open must refuse empty .grk bucket with 1 payload byte"
    );
    assert!(read_grk_header(&nf16_path).is_err());

    // NF17: rehashed .grk with bucket 0 payload 1 byte under min_plen (1 < 2)
    // must fail open.
    let mut nf17 = grk_base[..grk_data_start].to_vec();
    nf17.push(0x00);
    nf17[grk_off_table..grk_off_table + 8].copy_from_slice(&0u64.to_le_bytes());
    for b in 1..=BUCKETS {
        let pos = grk_off_table + b * 8;
        nf17[pos..pos + 8].copy_from_slice(&1u64.to_le_bytes());
    }
    rehash_slot(&mut nf17, GRK_DIGEST_START, GRK_DIGEST_END);
    let nf17_path = dir.path().join("nf17_short_bucket.grk");
    fs::write(&nf17_path, &nf17).unwrap();
    assert!(
        GrKsetReader::open(&nf17_path).is_err(),
        "NF17: open must refuse .grk bucket payload 1 byte under minimum"
    );
    assert!(read_grk_header(&nf17_path).is_err());

    // Base 1-key saturated .ktab (n_kmers = 1, saturated_counts = 1, flag 0x02).
    let sat_base_path = dir.path().join("sat_base.ktab");
    write_ktab(
        &sat_base_path,
        "ok",
        k,
        InputModality::Reads,
        1,
        1,
        &[(b0 + 10, MAX_COUNT)],
    )
    .unwrap();
    let sat_base = fs::read(&sat_base_path).unwrap();

    // NF22: rehashed .ktab with saturated flag clear (0) and saturated_counts == 1.
    let mut nf22 = sat_base.clone();
    nf22[11] = 0x00;
    rehash_slot(&mut nf22, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf22_path = dir.path().join("nf22_sat_flag_clear.ktab");
    fs::write(&nf22_path, &nf22).unwrap();
    assert!(
        KtabReader::open(&nf22_path).is_err(),
        "NF22: open must refuse saturated_counts == 1 with flag clear"
    );
    assert!(read_ktab_header(&nf22_path).is_err());

    // NF23: rehashed .ktab with saturated_counts == n_kmers + 1 (2 > 1).
    let mut nf23 = sat_base.clone();
    nf23[32..40].copy_from_slice(&2u64.to_le_bytes());
    rehash_slot(&mut nf23, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf23_path = dir.path().join("nf23_sat_over_nkmers.ktab");
    fs::write(&nf23_path, &nf23).unwrap();
    assert!(
        KtabReader::open(&nf23_path).is_err(),
        "NF23: open must refuse saturated_counts == n_kmers + 1"
    );
    assert!(read_ktab_header(&nf23_path).is_err());

    // NF25: rehashed .ktab with saturated_counts == 1 and max_count_observed == u32::MAX - 1.
    let mut nf25 = sat_base;
    nf25[20..24].copy_from_slice(&(MAX_COUNT - 1).to_le_bytes());
    rehash_slot(&mut nf25, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf25_path = dir.path().join("nf25_sat_max_minus_1.ktab");
    fs::write(&nf25_path, &nf25).unwrap();
    assert!(
        KtabReader::open(&nf25_path).is_err(),
        "NF25: open must refuse max_count_observed == u32::MAX - 1 with saturated_counts == 1"
    );
    assert!(read_ktab_header(&nf25_path).is_err());

    // NF26: rehashed empty .ktab (n_kmers = 0, flag = 0, min_count = 0) with
    // max_count_observed == 1 must fail open.
    let empty_ktab_path = dir.path().join("empty_base.ktab");
    write_ktab::<u64>(&empty_ktab_path, "ok", k, InputModality::Reads, 0, 0, &[]).unwrap();
    let mut nf26 = fs::read(&empty_ktab_path).unwrap();
    nf26[11] = 0x00;
    nf26[20..24].copy_from_slice(&1u32.to_le_bytes());
    rehash_slot(&mut nf26, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf26_path = dir.path().join("nf26_empty_max1.ktab");
    fs::write(&nf26_path, &nf26).unwrap();
    assert!(
        KtabReader::open(&nf26_path).is_err(),
        "NF26: open must refuse empty .ktab with max_count_observed == 1"
    );
    assert!(read_ktab_header(&nf26_path).is_err());

    // Base 1-key counted .ktab (bucket 0 has 1 key with count 5, name "ok").
    let cnt_base_path = dir.path().join("cnt_base.ktab");
    write_ktab(
        &cnt_base_path,
        "ok",
        k,
        InputModality::Reads,
        1,
        0,
        &[(b0 + 10, 5)],
    )
    .unwrap();
    let cnt_base = fs::read(&cnt_base_path).unwrap();
    let ktab_koff_table = 80 + "ok".len();
    let ktab_coff_table = ktab_koff_table + (BUCKETS + 1) * 8;
    let ktab_key_start = ktab_coff_table + (BUCKETS + 1) * 8 + BUCKETS * 4;
    let base_klen = u64::from_le_bytes(
        cnt_base[ktab_koff_table + BUCKETS * 8..ktab_koff_table + (BUCKETS + 1) * 8]
            .try_into()
            .unwrap(),
    ) as usize;

    // NF29: appending 1 byte to a sound .ktab WITHOUT rehashing must fail open.
    let mut nf29 = cnt_base.clone();
    nf29.push(0x00);
    let nf29_path = dir.path().join("nf29_trailing_unrehashed.ktab");
    fs::write(&nf29_path, &nf29).unwrap();
    assert!(
        KtabReader::open(&nf29_path).is_err(),
        "NF29: open must refuse .ktab with 1 trailing byte after count payload"
    );
    assert!(read_ktab_header(&nf29_path).is_err());

    // NF30: rehashed counted .ktab with 1 count byte in empty bucket 1.
    let mut nf30 = cnt_base.clone();
    nf30.push(0x00);
    for b in 2..=BUCKETS {
        let pos = ktab_coff_table + b * 8;
        let old = u64::from_le_bytes(nf30[pos..pos + 8].try_into().unwrap());
        nf30[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut nf30, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf30_path = dir.path().join("nf30_empty_bucket_count_byte.ktab");
    fs::write(&nf30_path, &nf30).unwrap();
    assert!(
        KtabReader::open(&nf30_path).is_err(),
        "NF30: open must refuse counted .ktab empty bucket with 1 count byte"
    );
    assert!(read_ktab_header(&nf30_path).is_err());

    // NF31: rehashed .ktab with bucket 0 key payload 1 byte under min_klen (1 < 2).
    let count_tail = cnt_base[ktab_key_start + base_klen..].to_vec();
    let mut nf31 = cnt_base[..ktab_key_start].to_vec();
    nf31.push(0x00);
    nf31.extend_from_slice(&count_tail);
    nf31[ktab_koff_table..ktab_koff_table + 8].copy_from_slice(&0u64.to_le_bytes());
    for b in 1..=BUCKETS {
        let pos = ktab_koff_table + b * 8;
        nf31[pos..pos + 8].copy_from_slice(&1u64.to_le_bytes());
    }
    rehash_slot(&mut nf31, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf31_path = dir.path().join("nf31_short_key_payload.ktab");
    fs::write(&nf31_path, &nf31).unwrap();
    assert!(
        KtabReader::open(&nf31_path).is_err(),
        "NF31: open must refuse .ktab key payload 1 byte under minimum"
    );
    assert!(read_ktab_header(&nf31_path).is_err());

    // NF32: rehashed counted .ktab with non-empty bucket 0 having clen == 0.
    let mut nf32 = cnt_base[..ktab_key_start + base_klen].to_vec();
    for b in 0..=BUCKETS {
        let pos = ktab_coff_table + b * 8;
        nf32[pos..pos + 8].copy_from_slice(&0u64.to_le_bytes());
    }
    rehash_slot(&mut nf32, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf32_path = dir.path().join("nf32_empty_counted_payload.ktab");
    fs::write(&nf32_path, &nf32).unwrap();
    assert!(
        KtabReader::open(&nf32_path).is_err(),
        "NF32: open must refuse non-empty counted .ktab bucket with 0 count bytes"
    );
    assert!(read_ktab_header(&nf32_path).is_err());
}

// ---------------------------------------------------------------------------
// 21. Ruling 83: KtabReader::read_bucket rollback on key/count decode failure
//     (NF39, NF40) and write_ktab_from_buckets min/max count invariants
//     (NF09, F20)
// ---------------------------------------------------------------------------

#[test]
fn ruling_83_ktab_read_bucket_rollback_and_writer_count_invariants() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);
    let b1 = u64::bucket_floor(1, k, BUCKET_BITS);

    // Base 2-key counted .ktab in bucket 0 for NF39 and NF40 rollback tests.
    let two_base_path = dir.path().join("two_base.ktab");
    write_ktab(
        &two_base_path,
        "ok",
        k,
        InputModality::Reads,
        1,
        0,
        &[(b0 + 10, 2), (b0 + 20, 3)],
    )
    .unwrap();
    let two_base = fs::read(&two_base_path).unwrap();
    let koff_table = 80 + "ok".len();
    let coff_table = koff_table + (BUCKETS + 1) * 8;
    let key_start = coff_table + (BUCKETS + 1) * 8 + BUCKETS * 4;
    let orig_klen = u64::from_le_bytes(
        two_base[koff_table + BUCKETS * 8..koff_table + (BUCKETS + 1) * 8]
            .try_into()
            .unwrap(),
    ) as usize;

    // NF39: insert 1 extra trailing byte into bucket 0's key payload so open
    // succeeds, decode_bucket_keys pushes both keys into out_keys and then
    // fails verify_exhausted; read_bucket must truncate out_keys back to its
    // pre-existing elements.
    let mut nf39 = two_base[..key_start + orig_klen].to_vec();
    nf39.push(0x00);
    nf39.extend_from_slice(&two_base[key_start + orig_klen..]);
    for b in 1..=BUCKETS {
        let pos = koff_table + b * 8;
        let old = u64::from_le_bytes(nf39[pos..pos + 8].try_into().unwrap());
        nf39[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut nf39, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf39_path = dir.path().join("nf39_key_decode_rollback.ktab");
    fs::write(&nf39_path, &nf39).unwrap();
    let r39 = KtabReader::open(&nf39_path).unwrap();
    let mut kbuf = Vec::new();
    let mut cbuf = Vec::new();
    let mut out_keys: Vec<u64> = vec![111, 222];
    let mut out_counts: Vec<u32> = vec![7, 8];
    assert!(
        r39.read_bucket(0, &mut kbuf, &mut cbuf, &mut out_keys, &mut out_counts)
            .is_err()
    );
    assert_eq!(
        out_keys,
        vec![111, 222],
        "NF39: read_bucket must restore out_keys after key decode failure"
    );
    assert_eq!(out_counts, vec![7, 8]);

    // NF40: replace bucket 0's count payload with a valid mode-1 first count
    // followed by a truncated u16 second count ([1, 2, 254, 0]) so open
    // succeeds, key decode pushes both keys, count decode pushes 1 count then
    // fails, and read_bucket must restore both out_keys and out_counts.
    let mut nf40 = two_base[..key_start + orig_klen].to_vec();
    nf40.extend_from_slice(&[1u8, 2u8, 254u8, 0u8]);
    nf40[coff_table..coff_table + 8].copy_from_slice(&0u64.to_le_bytes());
    for b in 1..=BUCKETS {
        let pos = coff_table + b * 8;
        nf40[pos..pos + 8].copy_from_slice(&4u64.to_le_bytes());
    }
    rehash_slot(&mut nf40, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let nf40_path = dir.path().join("nf40_count_decode_rollback.ktab");
    fs::write(&nf40_path, &nf40).unwrap();
    let r40 = KtabReader::open(&nf40_path).unwrap();
    let mut out_keys: Vec<u64> = vec![111, 222];
    let mut out_counts: Vec<u32> = vec![7, 8];
    assert!(
        r40.read_bucket(0, &mut kbuf, &mut cbuf, &mut out_keys, &mut out_counts)
            .is_err()
    );
    assert_eq!(
        out_keys,
        vec![111, 222],
        "NF40: read_bucket must restore out_keys after count decode failure"
    );
    assert_eq!(
        out_counts,
        vec![7, 8],
        "NF40: read_bucket must restore out_counts after count decode failure"
    );

    // Helper to build encoded 1,024-bucket tables from per-bucket entries.
    let build_buckets = |bucket_entries: &[(usize, &[(u64, u32)])], presence_only: bool| {
        let mut bc = [0u32; BUCKETS];
        let mut kp = vec![Vec::new(); BUCKETS];
        let mut cp = vec![Vec::new(); BUCKETS];
        for &(b, entries) in bucket_entries {
            let ks: Vec<u64> = entries.iter().map(|&(v, _)| v).collect();
            let cs: Vec<u32> = entries.iter().map(|&(_, c)| c).collect();
            bc[b] = entries.len() as u32;
            encode_bucket_keys(k, b, &ks, &mut kp[b]);
            if !presence_only {
                encode_bucket_counts(&cs, &mut cp[b]);
            }
        }
        (bc, kp, cp)
    };

    // NF09: write_ktab_from_buckets with min_count = 1 over a bucket holding
    // count 0 (and matching max_count_observed = 5) must fail.
    let (bc_z, kp_z, cp_z) = build_buckets(&[(0, &[(b0 + 10, 0), (b0 + 20, 5)])], false);
    let err = write_ktab_from_buckets(
        &dir.path().join("nf09_zero_count.ktab"),
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: 5,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_z,
        &kp_z,
        &cp_z,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("min_count"),
        "NF09 unexpected err: {err}"
    );

    // F20 (single-bucket): over counts 1..=5, refuse max_count_observed == 3
    // and max_count_observed == 9, and accept 5.
    let entries_1_to_5 = [
        (b0 + 10, 1),
        (b0 + 20, 2),
        (b0 + 30, 3),
        (b0 + 40, 4),
        (b0 + 50, 5),
    ];
    let (bc_15, kp_15, cp_15) = build_buckets(&[(0, &entries_1_to_5)], false);
    for bad_max in [3u32, 9u32] {
        let err = write_ktab_from_buckets(
            &dir.path().join(format!("f20_bad_max_{bad_max}.ktab")),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Reads,
                min_count: 1,
                max_count_observed: bad_max,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc_15,
            &kp_15,
            &cp_15,
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("max_count_observed"),
            "F20 bad_max={bad_max} unexpected err: {err}"
        );
    }
    let ok_15 = dir.path().join("f20_ok_max5.ktab");
    write_ktab_from_buckets(
        &ok_15,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: 5,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_15,
        &kp_15,
        &cp_15,
    )
    .unwrap();
    assert_eq!(
        KtabReader::open(&ok_15).unwrap().read_all::<u64>().unwrap(),
        entries_1_to_5
    );

    // F20 (multi-bucket max tracking): bucket 0 has max 5 and bucket 1 has max
    // 2; writer must accept max_count_observed == 5 and refuse 2.
    let mb_b0 = [(b0 + 10, 1), (b0 + 20, 5)];
    let mb_b1 = [(b1 + 10, 1), (b1 + 20, 2)];
    let (bc_mb, kp_mb, cp_mb) = build_buckets(&[(0, &mb_b0), (1, &mb_b1)], false);
    let mb_ok = dir.path().join("f20_multibucket_ok.ktab");
    write_ktab_from_buckets(
        &mb_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 1,
            max_count_observed: 5,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_mb,
        &kp_mb,
        &cp_mb,
    )
    .unwrap();
    let mut want_mb = mb_b0.to_vec();
    want_mb.extend_from_slice(&mb_b1);
    assert_eq!(
        KtabReader::open(&mb_ok).unwrap().read_all::<u64>().unwrap(),
        want_mb
    );
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("f20_multibucket_bad2.ktab"),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Reads,
                min_count: 1,
                max_count_observed: 2,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc_mb,
            &kp_mb,
            &cp_mb,
        )
        .is_err()
    );

    // F20 (presence-only invariants matching read_all): 1-key presence-only
    // must require max_count_observed == 1, min_count <= 1, saturated_counts == 0;
    // empty presence-only must require max_count_observed == 0.
    let one_key = [(b0 + 10, 1)];
    let (bc_po1, kp_po1, cp_po1) = build_buckets(&[(0, &one_key)], true);
    // max_count_observed = 0 on non-empty presence-only must be refused.
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("f20_po_max0.ktab"),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Assembly,
                min_count: 0,
                max_count_observed: 0,
                saturated_counts: 0,
                presence_only: true,
            },
            &bc_po1,
            &kp_po1,
            &cp_po1,
        )
        .is_err()
    );
    // max_count_observed = 2 on non-empty presence-only must be refused.
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("f20_po_max2.ktab"),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Assembly,
                min_count: 1,
                max_count_observed: 2,
                saturated_counts: 0,
                presence_only: true,
            },
            &bc_po1,
            &kp_po1,
            &cp_po1,
        )
        .is_err()
    );
    // min_count = 2 on 1-key presence-only must be refused.
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("f20_po1_min2.ktab"),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Assembly,
                min_count: 2,
                max_count_observed: 1,
                saturated_counts: 0,
                presence_only: true,
            },
            &bc_po1,
            &kp_po1,
            &cp_po1,
        )
        .is_err()
    );
    // saturated_counts = 1 on 1-key presence-only must fail with presence-only error.
    let err = write_ktab_from_buckets(
        &dir.path().join("f20_po1_sat1.ktab"),
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Assembly,
            min_count: 1,
            max_count_observed: 1,
            saturated_counts: 1,
            presence_only: true,
        },
        &bc_po1,
        &kp_po1,
        &cp_po1,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("presence-only"),
        "F20 po1_sat1 unexpected err: {err}"
    );
    // Valid 1-key presence-only with max_count_observed = 1 round-trips cleanly.
    let po1_ok = dir.path().join("f20_po1_ok.ktab");
    write_ktab_from_buckets(
        &po1_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Assembly,
            min_count: 1,
            max_count_observed: 1,
            saturated_counts: 0,
            presence_only: true,
        },
        &bc_po1,
        &kp_po1,
        &cp_po1,
    )
    .unwrap();
    assert_eq!(
        KtabReader::open(&po1_ok)
            .unwrap()
            .read_all::<u64>()
            .unwrap(),
        one_key
    );
    // Empty presence-only with max_count_observed = 1 must be refused.
    let (bc_emp, kp_emp, cp_emp) = build_buckets(&[], true);
    assert!(
        write_ktab_from_buckets(
            &dir.path().join("f20_po_empty_max1.ktab"),
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Assembly,
                min_count: 0,
                max_count_observed: 1,
                saturated_counts: 0,
                presence_only: true,
            },
            &bc_emp,
            &kp_emp,
            &cp_emp,
        )
        .is_err()
    );
}

// ---------------------------------------------------------------------------
// 22. Ruling 89 Finding 2: bucket writers decode and validate every bucket's
//     keys for both u64 (k = 31) and u128 (k = 61) before writing output
// ---------------------------------------------------------------------------

#[test]
fn ruling_89_bucket_writers_validate_key_payloads_u64_and_u128() {
    let dir = tempfile::tempdir().unwrap();

    // Helper: check that both writers refuse a malformed bucket set and leave
    // neither the target file nor a .part file behind.
    let assert_both_refuse = |tag: &str,
                              k: usize,
                              bc: &[u32; BUCKETS],
                              kp: &[Vec<u8>],
                              presence_only: bool| {
        let grk_out = dir.path().join(format!("{tag}_k{k}.grk"));
        let grk_part = dir.path().join(format!("{tag}_k{k}.grk.part"));
        assert!(
            write_gr_kset_from_buckets(&grk_out, "sample", k, InputModality::Assembly, bc, kp)
                .is_err(),
            "{tag} (k={k}): write_gr_kset_from_buckets must refuse malformed key payload"
        );
        assert!(
            !grk_out.exists() && !grk_part.exists(),
            "{tag} (k={k}): write_gr_kset_from_buckets left output file behind"
        );

        // Build matching count payloads so count validation passes and ONLY
        // key payload validation rejects the call.
        let mut cp = vec![Vec::new(); BUCKETS];
        let mut has_any = false;
        for (b, &cnt) in bc.iter().enumerate() {
            if cnt > 0 {
                has_any = true;
                if !presence_only {
                    let counts = vec![2u32; cnt as usize];
                    encode_bucket_counts(&counts, &mut cp[b]);
                }
            }
        }
        let expected_max = if !has_any {
            0
        } else if presence_only {
            1
        } else {
            2
        };
        let ktab_out = dir
            .path()
            .join(format!("{tag}_k{k}_po{presence_only}.ktab"));
        let ktab_part = dir
            .path()
            .join(format!("{tag}_k{k}_po{presence_only}.ktab.part"));
        let meta = KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: u32::from(has_any),
            max_count_observed: expected_max,
            saturated_counts: 0,
            presence_only,
        };
        assert!(
            write_ktab_from_buckets(&ktab_out, &meta, bc, kp, &cp).is_err(),
            "{tag} (k={k}, po={presence_only}): write_ktab_from_buckets must refuse malformed key payload"
        );
        assert!(
            !ktab_out.exists() && !ktab_part.exists(),
            "{tag} (k={k}, po={presence_only}): write_ktab_from_buckets left output file behind"
        );
    };

    // Build sound u64 (k = 31) and u128 (k = 61) bucket sets covering both
    // bucket 0 and the final bucket 1,023 (BUCKETS - 1).
    let last_b = BUCKETS - 1;
    let make_valid_k31 = || {
        let k = 31usize;
        let b0 = u64::bucket_floor(0, k, BUCKET_BITS);
        let b5 = u64::bucket_floor(5, k, BUCKET_BITS);
        let blast = u64::bucket_floor(last_b, k, BUCKET_BITS);
        let keys0 = [b0 + 10, b0 + 25, b0 + 40];
        let keys5 = [b5 + 7, b5 + 19];
        let keys_last = [blast + 10, blast + 25, blast + 40];
        let mut bc = [0u32; BUCKETS];
        let mut kp = vec![Vec::new(); BUCKETS];
        bc[0] = keys0.len() as u32;
        bc[5] = keys5.len() as u32;
        bc[last_b] = keys_last.len() as u32;
        encode_bucket_keys(k, 0, &keys0, &mut kp[0]);
        encode_bucket_keys(k, 5, &keys5, &mut kp[5]);
        encode_bucket_keys(k, last_b, &keys_last, &mut kp[last_b]);
        let mut all = keys0.to_vec();
        all.extend_from_slice(&keys5);
        all.extend_from_slice(&keys_last);
        (bc, kp, all)
    };

    let make_valid_k61 = || {
        let k = 61usize;
        let b0 = u128::bucket_floor(0, k, BUCKET_BITS);
        let b5 = u128::bucket_floor(5, k, BUCKET_BITS);
        let blast = u128::bucket_floor(last_b, k, BUCKET_BITS);
        let keys0 = [b0 + 10, b0 + 25, b0 + 40];
        let keys5 = [b5 + 7, b5 + 19];
        let keys_last = [blast + 10, blast + 25, blast + 40];
        let mut bc = [0u32; BUCKETS];
        let mut kp = vec![Vec::new(); BUCKETS];
        bc[0] = keys0.len() as u32;
        bc[5] = keys5.len() as u32;
        bc[last_b] = keys_last.len() as u32;
        encode_bucket_keys(k, 0, &keys0, &mut kp[0]);
        encode_bucket_keys(k, 5, &keys5, &mut kp[5]);
        encode_bucket_keys(k, last_b, &keys_last, &mut kp[last_b]);
        let mut all = keys0.to_vec();
        all.extend_from_slice(&keys5);
        all.extend_from_slice(&keys_last);
        (bc, kp, all)
    };

    // Sanity: valid k = 31 and k = 61 bucket sets succeed and round-trip cleanly.
    {
        let (bc31, kp31, all31) = make_valid_k31();
        let grk31 = dir.path().join("valid_k31.grk");
        write_gr_kset_from_buckets(&grk31, "sample", 31, InputModality::Assembly, &bc31, &kp31)
            .unwrap();
        assert_eq!(
            GrKsetReader::open(&grk31)
                .unwrap()
                .read_all::<u64>()
                .unwrap(),
            all31
        );
        let mut cp31 = vec![Vec::new(); BUCKETS];
        encode_bucket_counts(&[2, 2, 2], &mut cp31[0]);
        encode_bucket_counts(&[2, 2], &mut cp31[5]);
        encode_bucket_counts(&[2, 2, 2], &mut cp31[last_b]);
        let ktab31 = dir.path().join("valid_k31.ktab");
        write_ktab_from_buckets(
            &ktab31,
            &KtabWriteMeta {
                name: "sample",
                k: 31,
                modality: InputModality::Reads,
                min_count: 1,
                max_count_observed: 2,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc31,
            &kp31,
            &cp31,
        )
        .unwrap();
        let want31: Vec<(u64, u32)> = all31.iter().map(|&v| (v, 2)).collect();
        assert_eq!(
            KtabReader::open(&ktab31)
                .unwrap()
                .read_all::<u64>()
                .unwrap(),
            want31
        );

        let (bc61, kp61, all61) = make_valid_k61();
        let grk61 = dir.path().join("valid_k61.grk");
        write_gr_kset_from_buckets(&grk61, "sample", 61, InputModality::Assembly, &bc61, &kp61)
            .unwrap();
        assert_eq!(
            GrKsetReader::open(&grk61)
                .unwrap()
                .read_all::<u128>()
                .unwrap(),
            all61
        );
        let mut cp61 = vec![Vec::new(); BUCKETS];
        encode_bucket_counts(&[2, 2, 2], &mut cp61[0]);
        encode_bucket_counts(&[2, 2], &mut cp61[5]);
        encode_bucket_counts(&[2, 2, 2], &mut cp61[last_b]);
        let ktab61 = dir.path().join("valid_k61.ktab");
        write_ktab_from_buckets(
            &ktab61,
            &KtabWriteMeta {
                name: "sample",
                k: 61,
                modality: InputModality::Reads,
                min_count: 1,
                max_count_observed: 2,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc61,
            &kp61,
            &cp61,
        )
        .unwrap();
        let want61: Vec<(u128, u32)> = all61.iter().map(|&v| (v, 2)).collect();
        assert_eq!(
            KtabReader::open(&ktab61)
                .unwrap()
                .read_all::<u128>()
                .unwrap(),
            want61
        );
    }

    for k in [31usize, 61usize] {
        let base = if k == 31 {
            let (bc, kp, _) = make_valid_k31();
            (bc, kp)
        } else {
            let (bc, kp, _) = make_valid_k61();
            (bc, kp)
        };
        let low_bits = 2 * k as u32 - BUCKET_BITS;

        for presence_only in [false, true] {
            for target_b in [0usize, last_b] {
                // 1) Bucket count 1 over its encoded keys (count + 1).
                let (mut bc, kp) = base.clone();
                bc[target_b] += 1;
                assert_both_refuse(
                    &format!("count_plus_1_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 2) Bucket count 1 under its encoded keys (count - 1).
                let (mut bc, kp) = base.clone();
                bc[target_b] -= 1;
                assert_both_refuse(
                    &format!("count_minus_1_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 3) Trailing byte appended to a valid bucket payload.
                let (bc, mut kp) = base.clone();
                kp[target_b].push(0x00);
                assert_both_refuse(
                    &format!("trailing_byte_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 4) Truncated key payload bytes.
                let (bc, mut kp) = base.clone();
                kp[target_b].pop();
                assert_both_refuse(
                    &format!("truncated_payload_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 5) Corrupted Golomb-Rice parameter r > low_bits.
                let (bc, mut kp) = base.clone();
                kp[target_b][0] = (low_bits + 1) as u8;
                assert_both_refuse(
                    &format!("invalid_r_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 6) Out-of-bucket payload: 1 key with r = low_bits, q = 1, rem = 0
                //    decodes to floor + (1 << low_bits) > max_val.
                let (mut bc, mut kp) = base.clone();
                bc[target_b] = 1;
                let data_bytes = (low_bits as usize + 2).div_ceil(8);
                let mut oob = vec![0u8; 1 + data_bytes];
                oob[0] = low_bits as u8;
                oob[1] = 0x01; // unary q = 1 (bit0=1, bit1=0), followed by all-zero remainder
                kp[target_b] = oob;
                assert_both_refuse(
                    &format!("out_of_bucket_key_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );

                // 7) Non-monotonic / bucket-ceiling overflow: 2 keys where key 0 hits
                //    bucket max_val (q = 0, rem = all 1s) and key 1 adds prev + 1.
                let (mut bc, mut kp) = base.clone();
                bc[target_b] = 2;
                let total_bits = 2 * (low_bits as usize + 1);
                let mut wrap = vec![0u8; 1 + total_bits.div_ceil(8)];
                wrap[0] = low_bits as u8;
                // Bit 0 is 0 (q = 0 for key 0), bits 1..=low_bits are 1 (rem = max),
                // remaining bits are 0 (q = 0, rem = 0 for key 1 => max_val + 1).
                for bit in 1..=low_bits as usize {
                    wrap[1 + (bit / 8)] |= 1u8 << (bit % 8);
                }
                kp[target_b] = wrap;
                assert_both_refuse(
                    &format!("ceiling_wrap_second_key_b{target_b}"),
                    k,
                    &bc,
                    &kp,
                    presence_only,
                );
            }

            // 8) Empty bucket carrying non-empty key payload bytes (bucket 1 and bucket 1,023).
            let (bc, mut kp) = base.clone();
            kp[1].push(0x00);
            assert_both_refuse(
                "empty_bucket_nonempty_payload_b1",
                k,
                &bc,
                &kp,
                presence_only,
            );

            let (mut bc, mut kp) = base.clone();
            bc[last_b] = 0;
            kp[last_b] = vec![0x00];
            assert_both_refuse(
                "empty_bucket_nonempty_payload_b1023",
                k,
                &bc,
                &kp,
                presence_only,
            );
        }
    }
}

// ---------------------------------------------------------------------------
// 23. Ruling 89 Findings 3 & 4: HF17 (empty counted ktab and all-zero counts)
//     and HF28 (counted ktab at min_count = 7)
// ---------------------------------------------------------------------------

#[test]
fn ruling_89_ktab_writer_empty_zero_count_and_min_count_7_invariants() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);

    let build_counted = |entries: &[(u64, u32)]| {
        let mut bc = [0u32; BUCKETS];
        let mut kp = vec![Vec::new(); BUCKETS];
        let mut cp = vec![Vec::new(); BUCKETS];
        if !entries.is_empty() {
            let ks: Vec<u64> = entries.iter().map(|&(v, _)| v).collect();
            let cs: Vec<u32> = entries.iter().map(|&(_, c)| c).collect();
            bc[0] = entries.len() as u32;
            encode_bucket_keys(k, 0, &ks, &mut kp[0]);
            encode_bucket_counts(&cs, &mut cp[0]);
        }
        (bc, kp, cp)
    };

    // HF17 case 1: empty counted .ktab (n_kmers = 0, presence_only = false)
    // accepts max_count_observed = 0 (passing read_all) and refuses 1.
    let (bc_emp, kp_emp, cp_emp) = build_counted(&[]);
    let emp_ok = dir.path().join("hf17_empty_counted_ok.ktab");
    write_ktab_from_buckets(
        &emp_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 0,
            max_count_observed: 0,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_emp,
        &kp_emp,
        &cp_emp,
    )
    .unwrap();
    assert!(
        KtabReader::open(&emp_ok)
            .unwrap()
            .read_all::<u64>()
            .unwrap()
            .is_empty()
    );

    let emp_bad = dir.path().join("hf17_empty_counted_bad1.ktab");
    let err = write_ktab_from_buckets(
        &emp_bad,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 0,
            max_count_observed: 1,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_emp,
        &kp_emp,
        &cp_emp,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("max_count_observed"),
        "HF17 empty counted max=1 unexpected err: {err}"
    );
    assert!(!emp_bad.exists());

    // HF17 case 2: counted .ktab with all counts = 0 (min_count = 0)
    // accepts max_count_observed = 0 (passing read_all) and refuses 1.
    let zero_entries = [(b0 + 10, 0), (b0 + 20, 0)];
    let (bc_zero, kp_zero, cp_zero) = build_counted(&zero_entries);
    let zero_ok = dir.path().join("hf17_zero_counts_ok.ktab");
    write_ktab_from_buckets(
        &zero_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 0,
            max_count_observed: 0,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_zero,
        &kp_zero,
        &cp_zero,
    )
    .unwrap();
    assert_eq!(
        KtabReader::open(&zero_ok)
            .unwrap()
            .read_all::<u64>()
            .unwrap(),
        zero_entries
    );

    let zero_bad = dir.path().join("hf17_zero_counts_bad1.ktab");
    let err = write_ktab_from_buckets(
        &zero_bad,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 0,
            max_count_observed: 1,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_zero,
        &kp_zero,
        &cp_zero,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("max_count_observed"),
        "HF17 zero counts max=1 unexpected err: {err}"
    );
    assert!(!zero_bad.exists());

    // HF28: counted .ktab at min_count = 7 accepts exact max_count_observed = 7
    // (passing read_all) and refuses both 8 and 6.
    let min7_entries = [(b0 + 10, 7)];
    let (bc_m7, kp_m7, cp_m7) = build_counted(&min7_entries);
    let m7_ok = dir.path().join("hf28_min7_ok.ktab");
    write_ktab_from_buckets(
        &m7_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 7,
            max_count_observed: 7,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_m7,
        &kp_m7,
        &cp_m7,
    )
    .unwrap();
    assert_eq!(
        KtabReader::open(&m7_ok).unwrap().read_all::<u64>().unwrap(),
        min7_entries
    );

    let m7_bad8 = dir.path().join("hf28_min7_bad8.ktab");
    let err = write_ktab_from_buckets(
        &m7_bad8,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 7,
            max_count_observed: 8,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_m7,
        &kp_m7,
        &cp_m7,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("max_count_observed"),
        "HF28 min_count=7 max=8 unexpected err: {err}"
    );
    assert!(!m7_bad8.exists());

    let m7_bad6 = dir.path().join("hf28_min7_bad6.ktab");
    assert!(
        write_ktab_from_buckets(
            &m7_bad6,
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Reads,
                min_count: 7,
                max_count_observed: 6,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc_m7,
            &kp_m7,
            &cp_m7,
        )
        .is_err()
    );
    assert!(!m7_bad6.exists());

    // Also test min_count = 7 with counts [7, 9]: max = 9 accepted, 8 and 10 refused.
    let min7_9 = [(b0 + 10, 7), (b0 + 20, 9)];
    let (bc_m79, kp_m79, cp_m79) = build_counted(&min7_9);
    let m79_ok = dir.path().join("hf28_min7_max9_ok.ktab");
    write_ktab_from_buckets(
        &m79_ok,
        &KtabWriteMeta {
            name: "sample",
            k,
            modality: InputModality::Reads,
            min_count: 7,
            max_count_observed: 9,
            saturated_counts: 0,
            presence_only: false,
        },
        &bc_m79,
        &kp_m79,
        &cp_m79,
    )
    .unwrap();
    assert_eq!(
        KtabReader::open(&m79_ok)
            .unwrap()
            .read_all::<u64>()
            .unwrap(),
        min7_9
    );
    for bad_max in [8u32, 10u32] {
        let p_bad = dir.path().join(format!("hf28_min7_9_bad{bad_max}.ktab"));
        let err = write_ktab_from_buckets(
            &p_bad,
            &KtabWriteMeta {
                name: "sample",
                k,
                modality: InputModality::Reads,
                min_count: 7,
                max_count_observed: bad_max,
                saturated_counts: 0,
                presence_only: false,
            },
            &bc_m79,
            &kp_m79,
            &cp_m79,
        )
        .unwrap_err();
        assert!(
            err.to_string().contains("max_count_observed"),
            "HF28 min_count=7 counts=[7,9] max={bad_max} unexpected err: {err}"
        );
        assert!(!p_bad.exists());
    }
}

// ---------------------------------------------------------------------------
// 24. Ruling 89 Finding 7: output rollback on failed decode in
//     GrKsetReader::read_bucket, KtabReader::read_bucket_keys, and
//     AnyTableReader::read_bucket on .grk
// ---------------------------------------------------------------------------

#[test]
fn ruling_89_bucket_read_rollback_on_grk_ktab_keys_and_any_table() {
    let dir = tempfile::tempdir().unwrap();
    let k = 31usize;
    let b0 = u64::bucket_floor(0, k, BUCKET_BITS);
    let sentinels: Vec<u64> = vec![101, 202, 303];
    let sentinel_counts: Vec<u32> = vec![11, 22, 33];

    // 1) Damaged-but-rehashed .grk where bucket 0 has 2 valid keys followed by
    //    1 extra trailing byte: open succeeds, decode_bucket_keys pushes both
    //    keys and then fails verify_exhausted.
    let grk_base_path = dir.path().join("rb_base.grk");
    write_gr_kset(
        &grk_base_path,
        "ok",
        k,
        InputModality::Assembly,
        &[b0 + 10, b0 + 20],
    )
    .unwrap();
    let grk_base = fs::read(&grk_base_path).unwrap();
    let grk_off_table = 72 + "ok".len();
    let grk_count_table = grk_off_table + (BUCKETS + 1) * 8;

    let mut grk_trailing = grk_base.clone();
    grk_trailing.push(0x00);
    for b in 1..=BUCKETS {
        let pos = grk_off_table + b * 8;
        let old = u64::from_le_bytes(grk_trailing[pos..pos + 8].try_into().unwrap());
        grk_trailing[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut grk_trailing, GRK_DIGEST_START, GRK_DIGEST_END);
    let grk_trailing_path = dir.path().join("rb_trailing.grk");
    fs::write(&grk_trailing_path, &grk_trailing).unwrap();

    // Also construct a count+1 variant (bucket 0 declares 3 keys, payload has
    // 2 valid keys + 0xFF byte so open succeeds and decode pushes 2 keys then
    // fails unary decode on key 3).
    let mut grk_overcount = grk_base;
    grk_overcount[16..24].copy_from_slice(&3u64.to_le_bytes());
    grk_overcount[grk_count_table..grk_count_table + 4].copy_from_slice(&3u32.to_le_bytes());
    grk_overcount.push(0xFF);
    for b in 1..=BUCKETS {
        let pos = grk_off_table + b * 8;
        let old = u64::from_le_bytes(grk_overcount[pos..pos + 8].try_into().unwrap());
        grk_overcount[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut grk_overcount, GRK_DIGEST_START, GRK_DIGEST_END);
    let grk_overcount_path = dir.path().join("rb_overcount.grk");
    fs::write(&grk_overcount_path, &grk_overcount).unwrap();

    for (label, grk_path) in [
        ("trailing", &grk_trailing_path),
        ("overcount", &grk_overcount_path),
    ] {
        // GrKsetReader::read_bucket rollback
        let r_grk = GrKsetReader::open(grk_path).unwrap();
        let mut kbuf = Vec::new();
        let mut out_keys = sentinels.clone();
        assert!(
            r_grk.read_bucket(0, &mut kbuf, &mut out_keys).is_err(),
            "GrKsetReader::read_bucket ({label}) must fail decode"
        );
        assert_eq!(
            out_keys, sentinels,
            "GrKsetReader::read_bucket ({label}) must restore exact 3 sentinels"
        );

        // AnyTableReader::read_bucket on .grk rollback (keys and counts)
        let r_any = AnyTableReader::open(grk_path).unwrap();
        let mut cbuf = Vec::new();
        let mut out_keys = sentinels.clone();
        let mut out_counts = sentinel_counts.clone();
        assert!(
            r_any
                .read_bucket(0, &mut kbuf, &mut cbuf, &mut out_keys, &mut out_counts)
                .is_err(),
            "AnyTableReader::read_bucket on .grk ({label}) must fail decode"
        );
        assert_eq!(
            out_keys, sentinels,
            "AnyTableReader::read_bucket on .grk ({label}) must restore exact 3 key sentinels"
        );
        assert_eq!(
            out_counts, sentinel_counts,
            "AnyTableReader::read_bucket on .grk ({label}) must restore exact 3 count sentinels"
        );
    }

    // 2) Damaged-but-rehashed .ktab where bucket 0 key payload has 2 valid keys
    //    followed by 1 extra trailing byte: open succeeds, decode_bucket_keys
    //    pushes both keys then fails verify_exhausted.
    let ktab_base_path = dir.path().join("rb_base.ktab");
    write_ktab(
        &ktab_base_path,
        "ok",
        k,
        InputModality::Reads,
        1,
        0,
        &[(b0 + 10, 2), (b0 + 20, 3)],
    )
    .unwrap();
    let ktab_base = fs::read(&ktab_base_path).unwrap();
    let koff_table = 80 + "ok".len();
    let coff_table = koff_table + (BUCKETS + 1) * 8;
    let key_start = coff_table + (BUCKETS + 1) * 8 + BUCKETS * 4;
    let orig_klen = u64::from_le_bytes(
        ktab_base[koff_table + BUCKETS * 8..koff_table + (BUCKETS + 1) * 8]
            .try_into()
            .unwrap(),
    ) as usize;

    let mut ktab_trailing = ktab_base[..key_start + orig_klen].to_vec();
    ktab_trailing.push(0x00);
    ktab_trailing.extend_from_slice(&ktab_base[key_start + orig_klen..]);
    for b in 1..=BUCKETS {
        let pos = koff_table + b * 8;
        let old = u64::from_le_bytes(ktab_trailing[pos..pos + 8].try_into().unwrap());
        ktab_trailing[pos..pos + 8].copy_from_slice(&(old + 1).to_le_bytes());
    }
    rehash_slot(&mut ktab_trailing, KTAB_DIGEST_START, KTAB_DIGEST_END);
    let ktab_trailing_path = dir.path().join("rb_trailing.ktab");
    fs::write(&ktab_trailing_path, &ktab_trailing).unwrap();

    let r_ktab = KtabReader::open(&ktab_trailing_path).unwrap();
    let mut kbuf = Vec::new();
    let mut out_keys = sentinels.clone();
    assert!(
        r_ktab
            .read_bucket_keys(0, &mut kbuf, &mut out_keys)
            .is_err(),
        "KtabReader::read_bucket_keys must fail decode"
    );
    assert_eq!(
        out_keys, sentinels,
        "KtabReader::read_bucket_keys must restore exact 3 sentinels"
    );
}

// ---------------------------------------------------------------------------
// 25. Ruling 96 Finding 4: AnyTableReader::read_bucket rejects decoding wide
//     u128 (.grk and .ktab, k = 33 and k = 61) tables into u64 keys while
//     leaving pre-existing caller buffers untouched
// ---------------------------------------------------------------------------

#[test]
fn ruling_96_any_table_read_bucket_rejects_u64_for_u128_grk() {
    let dir = tempfile::tempdir().unwrap();
    let sentinels: Vec<u64> = vec![101, 202, 303];
    let sentinel_counts: Vec<u32> = vec![11, 22, 33];

    for k in [33usize, 61usize] {
        let b0 = u128::bucket_floor(0, k, BUCKET_BITS);
        let b5 = u128::bucket_floor(5, k, BUCKET_BITS);
        let b_last = u128::bucket_floor(BUCKETS - 1, k, BUCKET_BITS);
        let keys: Vec<u128> = vec![b0 + 13, b0 + 47, b5 + 19, b5 + 83, b_last + 23, b_last + 97];
        let grk_path = dir.path().join(format!("wide_k{k}.grk"));
        write_gr_kset(&grk_path, "sample", k, InputModality::Assembly, &keys).unwrap();

        let any_grk = AnyTableReader::open(&grk_path).unwrap();
        let mut kbuf = Vec::new();
        let mut cbuf = Vec::new();

        // Reading either non-empty (0, 5, 1023) or empty (1) buckets into u64
        // must fail cleanly and leave caller buffers untouched.
        for b in [0usize, 1, 5, BUCKETS - 1] {
            let mut out_keys = sentinels.clone();
            let mut out_counts = sentinel_counts.clone();
            let err = any_grk
                .read_bucket::<u64>(b, &mut kbuf, &mut cbuf, &mut out_keys, &mut out_counts)
                .unwrap_err();
            assert!(
                err.to_string()
                    .contains(&format!("cannot decode k={k} into 8-byte key")),
                "AnyTableReader::read_bucket::<u64> on k={k} .grk bucket {b} unexpected err: {err}"
            );
            assert_eq!(
                out_keys, sentinels,
                "AnyTableReader::read_bucket::<u64> on k={k} .grk bucket {b} mutated out_keys"
            );
            assert_eq!(
                out_counts, sentinel_counts,
                "AnyTableReader::read_bucket::<u64> on k={k} .grk bucket {b} mutated out_counts"
            );
        }

        // Reading the exact same .grk into u128 succeeds with all keys and count 1.
        let mut got_keys: Vec<u128> = Vec::new();
        let mut got_counts: Vec<u32> = Vec::new();
        for b in 0..BUCKETS {
            any_grk
                .read_bucket::<u128>(b, &mut kbuf, &mut cbuf, &mut got_keys, &mut got_counts)
                .unwrap();
        }
        assert_eq!(got_keys, keys);
        assert_eq!(got_counts, vec![1u32; keys.len()]);

        // Direct GrKsetReader and AnyTableReader on .ktab must refuse u64 identically.
        let r_grk = GrKsetReader::open(&grk_path).unwrap();
        let mut out_keys = sentinels.clone();
        let err = r_grk
            .read_bucket::<u64>(0, &mut kbuf, &mut out_keys)
            .unwrap_err();
        assert!(
            err.to_string()
                .contains(&format!("cannot decode k={k} into 8-byte key"))
        );
        assert_eq!(out_keys, sentinels);

        let entries: Vec<(u128, u32)> = keys.iter().map(|&v| (v, 3)).collect();
        let ktab_path = dir.path().join(format!("wide_k{k}.ktab"));
        write_ktab(
            &ktab_path,
            "sample",
            k,
            InputModality::Reads,
            1,
            0,
            &entries,
        )
        .unwrap();
        let any_ktab = AnyTableReader::open(&ktab_path).unwrap();
        let mut out_keys = sentinels.clone();
        let mut out_counts = sentinel_counts.clone();
        let err = any_ktab
            .read_bucket::<u64>(0, &mut kbuf, &mut cbuf, &mut out_keys, &mut out_counts)
            .unwrap_err();
        assert!(
            err.to_string()
                .contains(&format!("cannot decode k={k} into 8-byte key"))
        );
        assert_eq!(out_keys, sentinels);
        assert_eq!(out_counts, sentinel_counts);
    }
}
