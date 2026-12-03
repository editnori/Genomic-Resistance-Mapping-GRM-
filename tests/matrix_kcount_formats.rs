//! All test inputs in this file are made up (synthetic; no real genome).
//! Direct `.grk` and `.spss` ingestion parity, format guards, bounded-RAM
//! auto-routing, name/digest integrity, ambiguity refusal, and CLI tests for
//! `grm matrix` and `grm structure`.

use grm::bvbrc::fasta_path;
use grm::dna::KmerSpace;
use grm::fasta::SeqStats;
use grm::kcount::format::{
    DEFAULT_SAMPLE_NAME, InputModality, KtabWriteMeta, SequenceProfile, convert_to_gr, hex_bytes,
    write_gr_kset, write_ktab_from_buckets, write_profiles,
};
use grm::kcount::key::KmerSpace128;
use grm::kcount::spss::{archive_from_fasta, archive_from_table};
use grm::kset::{self, BUCKETS};
use grm::layout::Layout;
use grm::matrix::{self, REVIEWED_COLUMNS, SPSS_DIRECT_LIMIT};
use grm::species::{self, CountSummary, Counted, KmerInputFormat};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use ring::digest::{Context as Sha256Context, SHA256};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const SLUG: &str = "synth";
const MATRIX_FILES: [&str; 5] = [
    "matrix.json",
    "patterns.bin",
    "support.bin",
    "kmer_offsets.bin",
    "kmers.bin",
];

fn grm_bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_grm"))
}

fn sha256_file(path: &Path) -> String {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    let mut ctx = Sha256Context::new(&SHA256);
    ctx.update(&bytes);
    hex_bytes(ctx.finish().as_ref())
}

fn matrix_sha256s(layout: &Layout) -> [String; 5] {
    let mx = layout.matrix_dir(SLUG);
    MATRIX_FILES.map(|name| sha256_file(&mx.join(name)))
}

fn structure_sha256(layout: &Layout) -> String {
    sha256_file(&layout.species_dir(SLUG).join("structure.json"))
}

fn rand_dna(rng: &mut ChaCha8Rng, len: usize) -> String {
    (0..len)
        .map(|_| b"ACGT"[rng.random_range(0..4)] as char)
        .collect()
}

/// Builds a synthetic counted species cohort of `n` genomes at `k` with core,
/// lineage-group, and unique k-mers.
fn build_counted_cohort(root: &Path, n: usize, k: usize, seed: u64) -> (Layout, Vec<String>) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let core = rand_dna(&mut rng, 420);
    let groups = [
        rand_dna(&mut rng, 180),
        rand_dna(&mut rng, 180),
        rand_dna(&mut rng, 180),
    ];
    let layout = Layout::new(root);
    fs::create_dir_all(layout.fasta_dir()).unwrap();
    fs::create_dir_all(layout.species_dir(SLUG)).unwrap();
    let ids: Vec<String> = (0..n).map(|g| format!("g{g:03}")).collect();
    for (g, id) in ids.iter().enumerate() {
        let seq = format!("{core}N{}N{}", groups[g % 3], rand_dna(&mut rng, 80));
        fs::write(fasta_path(&layout.fasta_dir(), id), format!(">c\n{seq}\n")).unwrap();
    }
    fs::write(layout.species_dir(SLUG).join("genomes.txt"), ids.join("\n")).unwrap();
    species::count(&layout, SLUG, k, None).unwrap();
    (layout, ids)
}

/// Copies a counted species directory (without `ksets/`, `matrix/`,
/// `partials/`, or `structure.json`) into a fresh root so each format layout
/// can be built in complete isolation.
fn clone_species_metadata(src: &Layout, dst_root: &Path) -> Layout {
    let dst = Layout::new(dst_root);
    fs::create_dir_all(dst.kset_dir(SLUG)).unwrap();
    for name in ["genomes.txt", "counted.json"] {
        fs::copy(
            src.species_dir(SLUG).join(name),
            dst.species_dir(SLUG).join(name),
        )
        .unwrap();
    }
    dst
}

fn convert_kset_to_grk(src_kset: &Path, dst_grk: &Path, name: &str, modality: InputModality) {
    convert_to_gr(src_kset, dst_grk, name, Some(modality)).unwrap();
}

fn convert_kset_to_spss(src_kset: &Path, dst_spss: &Path, name: &str, modality: InputModality) {
    archive_from_table(src_kset, dst_spss, name, Some(modality), false, true).unwrap();
}

#[test]
fn matrix_and_structure_sha256_parity_small_direct_and_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 12, 31, 20261128);

    // Baseline .kset v1 matrix (direct + column-blocks) and structure.
    let base_struct = species::structure(&base, SLUG).unwrap();
    let want_struct_sha = structure_sha256(&base);
    let base_m2 = species::build_matrix(&base, SLUG, 2, None).unwrap();
    assert!(base_m2.n_patterns >= 3 && base_m2.kmers_kept > 0);
    let want_m2_sha = matrix_sha256s(&base);
    let base_m2_blocks = species::build_matrix(&base, SLUG, 2, Some(64)).unwrap();
    assert_eq!(base_m2_blocks.n_patterns, base_m2.n_patterns);
    assert_eq!(matrix_sha256s(&base), want_m2_sha);

    let base_m1 = species::build_matrix(&base, SLUG, 1, None).unwrap();
    assert!(base_m1.kmers_kept > base_m2.kmers_kept);
    let want_m1_sha = matrix_sha256s(&base);

    // (a) Pure .grk with InputModality::Unknown (as produced by convert-v1).
    let grk_unknown = clone_species_metadata(&base, &dir.path().join("grk_unknown"));
    for id in &ids {
        convert_kset_to_grk(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &grk_unknown.kset_dir(SLUG).join(format!("{id}.grk")),
            id,
            InputModality::Unknown,
        );
    }

    // (b) Pure .grk with InputModality::Assembly.
    let grk_asm = clone_species_metadata(&base, &dir.path().join("grk_asm"));
    for id in &ids {
        convert_kset_to_grk(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &grk_asm.kset_dir(SLUG).join(format!("{id}.grk")),
            id,
            InputModality::Assembly,
        );
    }

    // (c) Pure .spss with InputModality::Assembly.
    let spss_layout = clone_species_metadata(&base, &dir.path().join("spss"));
    for id in &ids {
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &spss_layout.kset_dir(SLUG).join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }

    // (d) Mixed .kset + .grk (Assembly, Unknown, Reads) + .spss.
    let mixed = clone_species_metadata(&base, &dir.path().join("mixed"));
    for (i, id) in ids.iter().enumerate() {
        let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
        match i % 3 {
            0 => {
                fs::copy(&src, mixed.kset_dir(SLUG).join(format!("{id}.kset"))).unwrap();
            }
            1 => {
                let modality = if i == 1 {
                    InputModality::Reads
                } else {
                    InputModality::Unknown
                };
                convert_kset_to_grk(
                    &src,
                    &mixed.kset_dir(SLUG).join(format!("{id}.grk")),
                    id,
                    modality,
                );
            }
            _ => {
                convert_kset_to_spss(
                    &src,
                    &mixed.kset_dir(SLUG).join(format!("{id}.spss")),
                    id,
                    InputModality::Assembly,
                );
            }
        }
    }

    for (label, layout, explicit_fmt) in [
        ("grk-unknown", &grk_unknown, KmerInputFormat::Grk),
        ("grk-assembly", &grk_asm, KmerInputFormat::Grk),
        ("spss", &spss_layout, KmerInputFormat::Spss),
        ("mixed", &mixed, KmerInputFormat::Auto),
    ] {
        let s = species::structure(layout, SLUG).unwrap();
        assert_eq!(s.genomes, base_struct.genomes, "{label}");
        assert_eq!(
            structure_sha256(layout),
            want_struct_sha,
            "{label} structure auto"
        );
        if explicit_fmt != KmerInputFormat::Auto {
            species::structure_with_format(layout, SLUG, explicit_fmt).unwrap();
            assert_eq!(
                structure_sha256(layout),
                want_struct_sha,
                "{label} structure explicit"
            );
        }

        for blocks in [None, Some(64)] {
            species::build_matrix_with_format(layout, SLUG, 2, blocks, KmerInputFormat::Auto)
                .unwrap();
            assert_eq!(
                matrix_sha256s(layout),
                want_m2_sha,
                "{label} auto blocks={blocks:?} min_support=2"
            );
            assert!(
                !layout.partials_dir(SLUG).exists(),
                "{label} partials cleaned"
            );

            if explicit_fmt != KmerInputFormat::Auto {
                species::build_matrix_with_format(layout, SLUG, 2, blocks, explicit_fmt).unwrap();
                assert_eq!(
                    matrix_sha256s(layout),
                    want_m2_sha,
                    "{label} explicit blocks={blocks:?} min_support=2"
                );
            }

            species::build_matrix_with_format(layout, SLUG, 1, blocks, KmerInputFormat::Auto)
                .unwrap();
            assert_eq!(
                matrix_sha256s(layout),
                want_m1_sha,
                "{label} auto blocks={blocks:?} min_support=1"
            );
        }
    }
}

#[test]
fn matrix_and_structure_sha256_parity_multiword_and_spss_auto_routing() {
    let dir = tempfile::tempdir().unwrap();
    // 130 genomes: 3 bitset words (64 + 64 + 2) and > SPSS_DIRECT_LIMIT (64).
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 130, 31, 90210);

    species::structure(&base, SLUG).unwrap();
    let want_struct_sha = structure_sha256(&base);
    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx_sha = matrix_sha256s(&base);
    species::build_matrix(&base, SLUG, 2, Some(64)).unwrap();
    assert_eq!(matrix_sha256s(&base), want_mx_sha);

    let grk = clone_species_metadata(&base, &dir.path().join("grk"));
    let spss = clone_species_metadata(&base, &dir.path().join("spss"));
    let mixed = clone_species_metadata(&base, &dir.path().join("mixed"));

    for (i, id) in ids.iter().enumerate() {
        let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
        let g_out = grk.kset_dir(SLUG).join(format!("{id}.grk"));
        let s_out = spss.kset_dir(SLUG).join(format!("{id}.spss"));
        convert_kset_to_grk(&src, &g_out, id, InputModality::Assembly);
        convert_kset_to_spss(&src, &s_out, id, InputModality::Assembly);
        match i % 3 {
            0 => {
                fs::copy(&src, mixed.kset_dir(SLUG).join(format!("{id}.kset"))).unwrap();
            }
            1 => {
                fs::copy(&g_out, mixed.kset_dir(SLUG).join(format!("{id}.grk"))).unwrap();
            }
            _ => {
                fs::copy(&s_out, mixed.kset_dir(SLUG).join(format!("{id}.spss"))).unwrap();
            }
        }
    }

    // Pure .grk (direct + blocks), pure .spss (auto-routed from None + explicit 64),
    // and mixed (auto-routed from None because .spss is present and n > 64 + explicit 64).
    for (label, layout) in [
        ("grk-130", &grk),
        ("spss-130", &spss),
        ("mixed-130", &mixed),
    ] {
        species::structure(layout, SLUG).unwrap();
        assert_eq!(
            structure_sha256(layout),
            want_struct_sha,
            "{label} structure"
        );
        for blocks in [None, Some(64)] {
            species::build_matrix(layout, SLUG, 2, blocks).unwrap();
            assert_eq!(
                matrix_sha256s(layout),
                want_mx_sha,
                "{label} blocks={blocks:?}"
            );
            assert!(
                !layout.partials_dir(SLUG).exists(),
                "{label} blocks={blocks:?}"
            );
        }
    }

    // Direct library call matrix::build must fail fast above SPSS_DIRECT_LIMIT (64).
    let spss_paths: Vec<PathBuf> = ids
        .iter()
        .map(|id| spss.kset_dir(SLUG).join(format!("{id}.spss")))
        .collect();
    assert_eq!(spss_paths.len(), 130);
    let err = matrix::build(&spss_paths, 2, 4).err().unwrap();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(&format!("{SPSS_DIRECT_LIMIT}-archive direct memory limit")),
        "{msg}"
    );
    assert!(msg.contains("--column-blocks 64"), "{msg}");

    // Explicit --column-blocks 128 on 130 .spss files must also fail fast on
    // block 0 (128 > 64) and leave no scratch partials behind.
    let err = species::build_matrix(&spss, SLUG, 2, Some(128))
        .err()
        .unwrap();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(&format!("{SPSS_DIRECT_LIMIT}-archive direct memory limit")),
        "{msg}"
    );
    assert!(!spss.partials_dir(SLUG).exists());
}

#[test]
fn auto_routed_spss_preserves_linked_partials_and_sparse_run_refusals() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 70, 31, 7711);
    let spss = clone_species_metadata(&base, &dir.path().join("spss"));
    for id in &ids {
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &spss.kset_dir(SLUG).join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }

    // 1. Symlinked partials directory is refused before writing or deleting.
    let target = dir.path().join("external-partials");
    fs::create_dir_all(&target).unwrap();
    fs::write(target.join("keep.txt"), "keep").unwrap();
    let partials = spss.partials_dir(SLUG);
    std::os::unix::fs::symlink(&target, &partials).unwrap();
    let err = species::build_matrix(&spss, SLUG, 2, None).err().unwrap();
    assert!(format!("{err:#}").contains("is a symbolic link"), "{err:#}");
    assert!(
        fs::symlink_metadata(&partials)
            .unwrap()
            .file_type()
            .is_symlink()
    );
    assert!(target.join("keep.txt").exists());
    fs::remove_file(&partials).unwrap();

    // 2. Existing disk-sparse run directory (64 lowercase hex digits) is refused.
    let sparse_dir = partials.join("0".repeat(64));
    fs::create_dir_all(&sparse_dir).unwrap();
    fs::write(sparse_dir.join("run.json"), "{}").unwrap();
    let err = species::build_matrix(&spss, SLUG, 2, None).err().unwrap();
    assert!(format!("{err:#}").contains("--disk-sparse"), "{err:#}");
    assert!(sparse_dir.join("run.json").exists());
}

#[test]
fn matrix_k32_parity_across_kset_grk_and_spss() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 8, 32, 3232);
    species::structure(&base, SLUG).unwrap();
    let want_struct = structure_sha256(&base);
    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx = matrix_sha256s(&base);

    let mixed = clone_species_metadata(&base, &dir.path().join("mixed_k32"));
    for (i, id) in ids.iter().enumerate() {
        let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
        match i % 3 {
            0 => {
                fs::copy(&src, mixed.kset_dir(SLUG).join(format!("{id}.kset"))).unwrap();
            }
            1 => {
                convert_kset_to_grk(
                    &src,
                    &mixed.kset_dir(SLUG).join(format!("{id}.grk")),
                    id,
                    InputModality::Assembly,
                );
            }
            _ => {
                convert_kset_to_spss(
                    &src,
                    &mixed.kset_dir(SLUG).join(format!("{id}.spss")),
                    id,
                    InputModality::Assembly,
                );
            }
        }
    }

    species::structure(&mixed, SLUG).unwrap();
    assert_eq!(structure_sha256(&mixed), want_struct);
    for blocks in [None, Some(64)] {
        species::build_matrix(&mixed, SLUG, 2, blocks).unwrap();
        assert_eq!(matrix_sha256s(&mixed), want_mx, "k=32 blocks={blocks:?}");
    }
}

#[test]
fn refuses_ktab_prof_and_k33_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 555);

    // Write a presence-only .ktab and a .prof.bin.
    let ktab_path = dir.path().join("g000.ktab");
    let meta = KtabWriteMeta {
        name: "g000",
        k: 31,
        modality: InputModality::Assembly,
        min_count: 1,
        max_count_observed: 0,
        saturated_counts: 0,
        presence_only: true,
    };
    write_ktab_from_buckets(
        &ktab_path,
        &meta,
        &[0u32; BUCKETS],
        &vec![Vec::new(); BUCKETS],
        &vec![Vec::new(); BUCKETS],
    )
    .unwrap();
    let err = matrix::build(std::slice::from_ref(&ktab_path), 1, 2)
        .err()
        .unwrap();
    assert!(format!("{err:#}").contains(".ktab"), "{err:#}");
    let err = matrix::sketch_file(&ktab_path, 100).unwrap_err();
    assert!(format!("{err:#}").contains(".ktab"), "{err:#}");

    let prof_path = dir.path().join("g000.prof.bin");
    write_profiles(
        &prof_path,
        31,
        &[SequenceProfile {
            name: "c1".to_string(),
            seq_len: 33,
            counts: vec![1, 1, 2],
        }],
    )
    .unwrap();
    let err = matrix::build(std::slice::from_ref(&prof_path), 1, 2)
        .err()
        .unwrap();
    assert!(format!("{err:#}").contains(".prof.bin"), "{err:#}");
    let err = matrix::sketch_file(&prof_path, 100).unwrap_err();
    assert!(format!("{err:#}").contains(".prof.bin"), "{err:#}");

    // Species directory with only .ktab files fails cleanly.
    let ktab_species = clone_species_metadata(&base, &dir.path().join("ktab_species"));
    for id in &ids {
        fs::copy(
            &ktab_path,
            ktab_species.kset_dir(SLUG).join(format!("{id}.ktab")),
        )
        .unwrap();
    }
    let err = species::build_matrix(&ktab_species, SLUG, 2, None)
        .err()
        .unwrap();
    assert!(format!("{err:#}").contains(".ktab"), "{err:#}");

    // Mislabelled file: .kset bytes stored under a .grk suffix.
    let mislabelled = clone_species_metadata(&base, &dir.path().join("mislabelled"));
    for id in &ids {
        fs::copy(
            base.kset_dir(SLUG).join(format!("{id}.kset")),
            mislabelled.kset_dir(SLUG).join(format!("{id}.grk")),
        )
        .unwrap();
    }
    let err = species::build_matrix(&mislabelled, SLUG, 2, None)
        .err()
        .unwrap();
    assert!(
        format!("{err:#}").contains("does not match .grk extension"),
        "{err:#}"
    );

    // k = 33 .grk and .spss must be refused cleanly before payload decode.
    let mut rng = ChaCha8Rng::seed_from_u64(3333);
    let seq = rand_dna(&mut rng, 400);
    let fna = dir.path().join("k33.fna");
    fs::write(&fna, format!(">c1\n{seq}\n")).unwrap();

    let sp33 = KmerSpace128::new(33);
    let mut vals = Vec::new();
    sp33.for_each_canonical(seq.as_bytes(), |x| vals.push(sp33.mix(x)));
    vals.sort_unstable();
    vals.dedup();
    let grk33 = dir.path().join("g000_k33.grk");
    write_gr_kset(&grk33, "g000", 33, InputModality::Assembly, &vals).unwrap();
    // Corrupt last payload byte to prove k=33 refusal fires BEFORE SHA-256 / payload decode.
    let mut grk33_bytes = fs::read(&grk33).unwrap();
    *grk33_bytes.last_mut().unwrap() ^= 0xff;
    fs::write(&grk33, &grk33_bytes).unwrap();
    let err = matrix::build(std::slice::from_ref(&grk33), 1, 2)
        .err()
        .unwrap();
    assert!(format!("{err:#}").contains("k=33"), "{err:#}");
    let err = matrix::sketch_file(&grk33, 100).unwrap_err();
    assert!(format!("{err:#}").contains("k=33"), "{err:#}");

    let spss33 = dir.path().join("g000_k33.spss");
    archive_from_fasta(&fna, &spss33, 33, "g000", InputModality::Assembly).unwrap();
    let mut spss33_bytes = fs::read(&spss33).unwrap();
    *spss33_bytes.last_mut().unwrap() ^= 0xff;
    fs::write(&spss33, &spss33_bytes).unwrap();
    let err = matrix::build(std::slice::from_ref(&spss33), 1, 2)
        .err()
        .unwrap();
    assert!(format!("{err:#}").contains("k=33"), "{err:#}");
    let err = matrix::sketch_file(&spss33, 100).unwrap_err();
    assert!(format!("{err:#}").contains("k=33"), "{err:#}");
}

#[test]
fn rejects_single_byte_bit_flips_in_grk_and_spss() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 8888);

    // 1-byte bit flip in .grk payload.
    let grk = clone_species_metadata(&base, &dir.path().join("grk"));
    for id in &ids {
        convert_kset_to_grk(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &grk.kset_dir(SLUG).join(format!("{id}.grk")),
            id,
            InputModality::Assembly,
        );
    }
    let bad_grk = grk.kset_dir(SLUG).join("g001.grk");
    let mut bytes = fs::read(&bad_grk).unwrap();
    let flip_at = bytes.len() - 1;
    bytes[flip_at] ^= 0x01;
    fs::write(&bad_grk, &bytes).unwrap();
    for blocks in [None, Some(64)] {
        let err = species::build_matrix(&grk, SLUG, 2, blocks).err().unwrap();
        assert!(
            format!("{err:#}").contains("SHA-256"),
            "{blocks:?}: {err:#}"
        );
    }
    let err = species::structure(&grk, SLUG).unwrap_err();
    assert!(format!("{err:#}").contains("SHA-256"), "{err:#}");
    let err = matrix::sketch_file(&bad_grk, 100).unwrap_err();
    assert!(format!("{err:#}").contains("SHA-256"), "{err:#}");

    // 1-byte bit flip in .spss payload.
    let spss = clone_species_metadata(&base, &dir.path().join("spss"));
    for id in &ids {
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &spss.kset_dir(SLUG).join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }
    let bad_spss = spss.kset_dir(SLUG).join("g002.spss");
    let mut bytes = fs::read(&bad_spss).unwrap();
    let flip_at = bytes.len() - 1;
    bytes[flip_at] ^= 0x01;
    fs::write(&bad_spss, &bytes).unwrap();
    for blocks in [None, Some(64)] {
        let err = species::build_matrix(&spss, SLUG, 2, blocks).err().unwrap();
        assert!(
            format!("{err:#}").contains("SHA-256"),
            "{blocks:?}: {err:#}"
        );
    }
    let err = species::structure(&spss, SLUG).unwrap_err();
    assert!(format!("{err:#}").contains("SHA-256"), "{err:#}");
    let err = matrix::sketch_file(&bad_spss, 100).unwrap_err();
    assert!(format!("{err:#}").contains("SHA-256"), "{err:#}");
}

#[test]
fn rejects_swapped_name_digest_and_default_sample_with_hint() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 6, 31, 4444);

    for fmt in ["grk", "spss"] {
        let make_file = |src_kset: &Path, dst: &Path, name: &str| {
            if fmt == "grk" {
                convert_kset_to_grk(src_kset, dst, name, InputModality::Assembly);
            } else {
                convert_kset_to_spss(src_kset, dst, name, InputModality::Assembly);
            }
        };

        // 1. Swapped genome files (g000 and g001 swapped): rejected by name mismatch.
        let swapped = clone_species_metadata(&base, &dir.path().join(format!("{fmt}_swapped")));
        for id in &ids {
            make_file(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &swapped.kset_dir(SLUG).join(format!("{id}.{fmt}")),
                id,
            );
        }
        let p0 = swapped.kset_dir(SLUG).join(format!("g000.{fmt}"));
        let p1 = swapped.kset_dir(SLUG).join(format!("g001.{fmt}"));
        let b0 = fs::read(&p0).unwrap();
        let b1 = fs::read(&p1).unwrap();
        fs::write(&p0, &b1).unwrap();
        fs::write(&p1, &b0).unwrap();
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&swapped, SLUG, 2, blocks)
                .err()
                .unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("column 0 expects genome g000, but its kset holds g001"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
        }
        let err = species::structure(&swapped, SLUG).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("expects genome g000, but its header holds g001")
                || msg.contains("expects genome g001, but its header holds g000"),
            "{fmt} structure swapped: {msg}"
        );
        assert!(!swapped.species_dir(SLUG).join("structure.json").exists());

        // 2. Right genome name, wrong k-mer contents (digest mismatch vs counted.json).
        let wrong_digest =
            clone_species_metadata(&base, &dir.path().join(format!("{fmt}_wrong_digest")));
        for id in &ids {
            let src_id = if id == "g002" { "g003" } else { id.as_str() };
            make_file(
                &base.kset_dir(SLUG).join(format!("{src_id}.kset")),
                &wrong_digest.kset_dir(SLUG).join(format!("{id}.{fmt}")),
                id,
            );
        }
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&wrong_digest, SLUG, 2, blocks)
                .err()
                .unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("the kset of g002 (column 2) has digest"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
        }
        let err = species::structure(&wrong_digest, SLUG).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("the kset of g002") && msg.contains("has digest"),
            "{fmt} structure wrong digest: {msg}"
        );
        assert!(
            !wrong_digest
                .species_dir(SLUG)
                .join("structure.json")
                .exists()
        );

        // 3. Duplicate default "sample" name rejected with actionable --name hint.
        let dup_sample =
            clone_species_metadata(&base, &dir.path().join(format!("{fmt}_dup_sample")));
        for id in &ids {
            make_file(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &dup_sample.kset_dir(SLUG).join(format!("{id}.{fmt}")),
                DEFAULT_SAMPLE_NAME,
            );
        }
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&dup_sample, SLUG, 2, blocks)
                .err()
                .unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("genome sample is in two columns"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
            assert!(
                msg.contains("--name <genome_id>"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
        }
        let err = species::structure(&dup_sample, SLUG).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("holds sample") && msg.contains("--name <genome_id>"),
            "{fmt} structure dup sample: {msg}"
        );
        assert!(!dup_sample.species_dir(SLUG).join("structure.json").exists());

        // 4. Single genome with default "sample" name (not duplicated) rejected
        // against counted.json with actionable --name hint.
        let one_sample =
            clone_species_metadata(&base, &dir.path().join(format!("{fmt}_one_sample")));
        for id in &ids {
            let header_name = if id == "g000" {
                DEFAULT_SAMPLE_NAME
            } else {
                id.as_str()
            };
            make_file(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &one_sample.kset_dir(SLUG).join(format!("{id}.{fmt}")),
                header_name,
            );
        }
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&one_sample, SLUG, 2, blocks)
                .err()
                .unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("column 0 expects genome g000, but its kset holds sample"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
            assert!(
                msg.contains("--name <genome_id>"),
                "{fmt} blocks={blocks:?}: {msg}"
            );
        }
        let err = species::structure(&one_sample, SLUG).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("expects genome g000, but its header holds sample")
                && msg.contains("--name <genome_id>"),
            "{fmt} structure one sample: {msg}"
        );
        assert!(!one_sample.species_dir(SLUG).join("structure.json").exists());

        // 5. Wrong k (k = 21 file in a k = 31 counted species).
        let wrong_k = clone_species_metadata(&base, &dir.path().join(format!("{fmt}_wrong_k")));
        let space21 = KmerSpace::new(21);
        for id in &ids {
            let fasta = fasta_path(&base.fasta_dir(), id);
            let (vals, _) = kset::count_file(&fasta, &space21, 1).unwrap();
            let tmp_v1 = dir.path().join(format!("tmp21_{fmt}_{id}.kset"));
            kset::write(&tmp_v1, id, &space21, &vals).unwrap();
            make_file(
                &tmp_v1,
                &wrong_k.kset_dir(SLUG).join(format!("{id}.{fmt}")),
                id,
            );
        }
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&wrong_k, SLUG, 2, blocks)
                .err()
                .unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("21-mers") && msg.contains("31-mers"),
                "{fmt} {blocks:?}: {msg}"
            );
        }
        let err = species::structure(&wrong_k, SLUG).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains("21-mers") && msg.contains("31-mers"),
            "{fmt}: {msg}"
        );
    }
}

#[test]
fn ambiguity_refusal_under_auto_and_explicit_input_format_cli() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 8, 31, 6161);

    species::structure(&base, SLUG).unwrap();
    let want_struct = structure_sha256(&base);
    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx = matrix_sha256s(&base);

    // Populate a directory with .kset, .grk, and .spss side by side.
    let ambig = clone_species_metadata(&base, &dir.path().join("ambig"));
    for id in &ids {
        let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
        fs::copy(&src, ambig.kset_dir(SLUG).join(format!("{id}.kset"))).unwrap();
        convert_kset_to_grk(
            &src,
            &ambig.kset_dir(SLUG).join(format!("{id}.grk")),
            id,
            InputModality::Assembly,
        );
        convert_kset_to_spss(
            &src,
            &ambig.kset_dir(SLUG).join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }

    // Auto mode must refuse immediately in both matrix and structure.
    let err = species::build_matrix(&ambig, SLUG, 2, None).err().unwrap();
    let msg = format!("{err:#}");
    assert!(msg.contains("ambiguous k-mer inputs"), "{msg}");
    assert!(msg.contains("--input-format"), "{msg}");

    let err = species::structure(&ambig, SLUG).unwrap_err();
    let msg = format!("{err:#}");
    assert!(msg.contains("ambiguous k-mer inputs"), "{msg}");
    assert!(msg.contains("--input-format"), "{msg}");

    // Explicit formats succeed and match baseline SHA-256.
    for fmt in [
        KmerInputFormat::Kset,
        KmerInputFormat::Grk,
        KmerInputFormat::Spss,
    ] {
        species::structure_with_format(&ambig, SLUG, fmt).unwrap();
        assert_eq!(structure_sha256(&ambig), want_struct, "{fmt:?}");
        species::build_matrix_with_format(&ambig, SLUG, 2, None, fmt).unwrap();
        assert_eq!(matrix_sha256s(&ambig), want_mx, "{fmt:?}");
    }

    // End-to-end CLI checks via the compiled `grm` binary.
    let ambig_root = dir.path().join("ambig");
    let out = grm_bin()
        .args([
            "--data",
            ambig_root.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("ambiguous k-mer inputs"), "{stderr}");

    let out = grm_bin()
        .args([
            "--data",
            ambig_root.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
            "--input-format",
            "grk",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(matrix_sha256s(&ambig), want_mx);

    let out = grm_bin()
        .args([
            "--data",
            ambig_root.to_str().unwrap(),
            "structure",
            "--species",
            SLUG,
            "--input-format",
            "spss",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(structure_sha256(&ambig), want_struct);

    // CLI parser must refuse `--disk-sparse --input-format grk`.
    let out = grm_bin()
        .args([
            "--data",
            ambig_root.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
            "--disk-sparse",
            "--input-format",
            "grk",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("cannot be used with") || stderr.contains("--disk-sparse"),
        "{stderr}"
    );
}

#[test]
fn reviewed_columns_cap_enforced_before_opening_or_expanding_any_source() {
    let dir = tempfile::tempdir().unwrap();
    let n = REVIEWED_COLUMNS + 1;

    // 1. Direct matrix::build enforces REVIEWED_COLUMNS before sniffing/opening.
    let fake_paths: Vec<PathBuf> = (0..n)
        .map(|g| dir.path().join(format!("missing_{g:04}.spss")))
        .collect();
    let err = matrix::build(&fake_paths, 2, 4).err().unwrap();
    let cap_msg = format!("{n} genomes exceed the {REVIEWED_COLUMNS} matrix columns");
    assert!(format!("{err:#}").contains(&cap_msg), "{err:#}");

    // 2. species::build_matrix_with_format enforces REVIEWED_COLUMNS before resolving paths.
    let layout = Layout::new(dir.path());
    fs::create_dir_all(layout.species_dir(SLUG)).unwrap();
    let counted = CountSummary {
        k: 31,
        genomes: (0..n)
            .map(|g| Counted {
                genome_id: format!("g{g:04}"),
                n_kmers: 1,
                stats: SeqStats::default(),
                catalog_version: String::new(),
                kset_digest: Some(format!("{g:016x}")),
                sketch: None,
                genes: Vec::new(),
            })
            .collect(),
        missing_fasta: Vec::new(),
        failed: Vec::new(),
        pending: Vec::new(),
    };
    fs::write(
        layout.species_dir(SLUG).join("counted.json"),
        serde_json::to_vec(&counted).unwrap(),
    )
    .unwrap();

    for fmt in [
        KmerInputFormat::Auto,
        KmerInputFormat::Grk,
        KmerInputFormat::Spss,
    ] {
        for blocks in [None, Some(64)] {
            let err = species::build_matrix_with_format(&layout, SLUG, 2, blocks, fmt)
                .err()
                .unwrap();
            assert!(
                format!("{err:#}").contains(&cap_msg),
                "{fmt:?} {blocks:?}: {err:#}"
            );
        }
    }
}

#[test]
fn rejects_damaged_and_truncated_grk_and_spss_headers_in_matrix_and_structure() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 223_010);

    for (fmt, explicit_fmt) in [
        ("grk", KmerInputFormat::Grk),
        ("spss", KmerInputFormat::Spss),
    ] {
        let make_cohort = |sub: &str| -> (Layout, PathBuf) {
            let lay = clone_species_metadata(&base, &dir.path().join(format!("{fmt}_{sub}")));
            for id in &ids {
                let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
                let dst = lay.kset_dir(SLUG).join(format!("{id}.{fmt}"));
                if fmt == "grk" {
                    convert_kset_to_grk(&src, &dst, id, InputModality::Assembly);
                } else {
                    convert_kset_to_spss(&src, &dst, id, InputModality::Assembly);
                }
            }
            let target = lay.kset_dir(SLUG).join(format!("g001.{fmt}"));
            (lay, target)
        };

        let check_all_entry_points = |lay: &Layout, target: &Path, want: &str, label: &str| {
            for mode in [KmerInputFormat::Auto, explicit_fmt] {
                for blocks in [None, Some(64)] {
                    let err = species::build_matrix_with_format(lay, SLUG, 2, blocks, mode)
                        .err()
                        .unwrap();
                    let msg = format!("{err:#}");
                    assert!(
                        msg.contains(want),
                        "{fmt} {label} matrix mode={mode:?} blocks={blocks:?}: {msg}"
                    );
                    assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists());
                }
                let err = species::structure_with_format(lay, SLUG, mode).unwrap_err();
                let msg = format!("{err:#}");
                assert!(
                    msg.contains(want),
                    "{fmt} {label} structure mode={mode:?}: {msg}"
                );
                assert!(!lay.species_dir(SLUG).join("structure.json").exists());
            }
            let err = matrix::build(&[target.to_path_buf()], 1, 2).err().unwrap();
            assert!(
                format!("{err:#}").contains(want),
                "{fmt} {label} matrix::build: {err:#}"
            );
            let err = matrix::sketch_file(target, 64).unwrap_err();
            assert!(
                format!("{err:#}").contains(want),
                "{fmt} {label} sketch_file: {err:#}"
            );
        };

        // 1) Truncated before 8-byte format magic (4 bytes).
        {
            let (lay, target) = make_cohort("trunc_magic");
            let orig = fs::read(&target).unwrap();
            fs::write(&target, &orig[..4]).unwrap();
            check_all_entry_points(&lay, &target, "truncated", "trunc_magic");
        }

        // 2) Truncated mid-header after valid 8-byte magic (24 bytes).
        {
            let (lay, target) = make_cohort("trunc_header");
            let orig = fs::read(&target).unwrap();
            fs::write(&target, &orig[..24]).unwrap();
            check_all_entry_points(&lay, &target, "truncated", "trunc_header");
        }

        // 3) Structurally damaged header: non-zero reserved header byte.
        {
            let (lay, target) = make_cohort("bad_reserved");
            let mut bytes = fs::read(&target).unwrap();
            let off = if fmt == "grk" { 12 } else { 10 };
            bytes[off] = 0x55;
            fs::write(&target, &bytes).unwrap();
            check_all_entry_points(&lay, &target, "reserved", "bad_reserved");
        }

        // 4) Structurally damaged header: out-of-range k = 4.
        {
            let (lay, target) = make_cohort("bad_k4");
            let mut bytes = fs::read(&target).unwrap();
            bytes[8] = 4;
            fs::write(&target, &bytes).unwrap();
            check_all_entry_points(&lay, &target, "unsupported", "bad_k4");
        }

        // 5) Format-specific header invariant corruption (key_width vs total_bases).
        {
            let (lay, target) = make_cohort("bad_invariant");
            let mut bytes = fs::read(&target).unwrap();
            let want = if fmt == "grk" {
                bytes[10] = 7;
                "key_width"
            } else {
                bytes[32] ^= 0x01;
                "corrupt SPSS counts"
            };
            fs::write(&target, &bytes).unwrap();
            check_all_entry_points(&lay, &target, want, "bad_invariant");
        }
    }
}

#[test]
fn structure_checks_spss_and_grk_k_and_name_before_body_sha256() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 223_020);
    let space21 = KmerSpace::new(21);

    for (fmt, explicit_fmt) in [
        ("spss", KmerInputFormat::Spss),
        ("grk", KmerInputFormat::Grk),
    ] {
        let write_fmt = |src_kset: &Path, dst: &Path, name: &str| {
            if fmt == "grk" {
                convert_kset_to_grk(src_kset, dst, name, InputModality::Assembly);
            } else {
                convert_kset_to_spss(src_kset, dst, name, InputModality::Assembly);
            }
        };

        // 1) Corrupt-body file with wrong k (k = 21 vs counted.k = 31) must fail
        //    with the k mismatch error BEFORE body SHA-256 verification.
        let wrong_k = clone_species_metadata(&base, &dir.path().join(format!("{fmt}_wrong_k")));
        for id in &ids {
            let dst = wrong_k.kset_dir(SLUG).join(format!("{id}.{fmt}"));
            if id == "g001" {
                let fasta = fasta_path(&base.fasta_dir(), id);
                let (vals21, _) = kset::count_file(&fasta, &space21, 1).unwrap();
                let tmp21 = dir.path().join(format!("tmp21_{fmt}_{id}.kset"));
                kset::write(&tmp21, id, &space21, &vals21).unwrap();
                write_fmt(&tmp21, &dst, id);
                // Flip the last body byte so SHA-256 will fail if reached.
                let mut raw = fs::read(&dst).unwrap();
                *raw.last_mut().unwrap() ^= 0xff;
                fs::write(&dst, &raw).unwrap();
            } else {
                write_fmt(&base.kset_dir(SLUG).join(format!("{id}.kset")), &dst, id);
            }
        }
        for mode in [KmerInputFormat::Auto, explicit_fmt] {
            let err = species::structure_with_format(&wrong_k, SLUG, mode).unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("21-mers") && msg.contains("31-mers") && !msg.contains("SHA-256"),
                "{fmt} wrong_k mode={mode:?}: {msg}"
            );
            assert!(!wrong_k.species_dir(SLUG).join("structure.json").exists());
        }

        // 2) Corrupt-body file with wrong genome name must fail with the name
        //    mismatch error BEFORE body SHA-256 verification.
        for (tag, bad_name, expect_hint) in [
            ("wrong_name", "other_genome", false),
            ("default_sample", DEFAULT_SAMPLE_NAME, true),
        ] {
            let lay = clone_species_metadata(&base, &dir.path().join(format!("{fmt}_{tag}")));
            for id in &ids {
                let dst = lay.kset_dir(SLUG).join(format!("{id}.{fmt}"));
                if id == "g002" {
                    write_fmt(
                        &base.kset_dir(SLUG).join(format!("{id}.kset")),
                        &dst,
                        bad_name,
                    );
                    let mut raw = fs::read(&dst).unwrap();
                    *raw.last_mut().unwrap() ^= 0xff;
                    fs::write(&dst, &raw).unwrap();
                } else {
                    write_fmt(&base.kset_dir(SLUG).join(format!("{id}.kset")), &dst, id);
                }
            }
            for mode in [KmerInputFormat::Auto, explicit_fmt] {
                let err = species::structure_with_format(&lay, SLUG, mode).unwrap_err();
                let msg = format!("{err:#}");
                let want = format!("expects genome g002, but its header holds {bad_name}");
                assert!(
                    msg.contains(&want) && !msg.contains("SHA-256"),
                    "{fmt} {tag} mode={mode:?}: {msg}"
                );
                if expect_hint {
                    assert!(
                        msg.contains("--name <genome_id>"),
                        "{fmt} {tag} mode={mode:?}: {msg}"
                    );
                }
                assert!(!lay.species_dir(SLUG).join("structure.json").exists());
            }
        }
    }
}

#[test]
fn structure_refuses_k33_grk_and_spss_before_body_sha256() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 223_030);

    let mut rng = ChaCha8Rng::seed_from_u64(33_223);
    let seq = rand_dna(&mut rng, 400);
    let fna33 = dir.path().join("k33.fna");
    fs::write(&fna33, format!(">c1\n{seq}\n")).unwrap();
    let sp33 = KmerSpace128::new(33);
    let mut vals33 = Vec::new();
    sp33.for_each_canonical(seq.as_bytes(), |x| vals33.push(sp33.mix(x)));
    vals33.sort_unstable();
    vals33.dedup();

    for (fmt, explicit_fmt, cli_fmt) in [
        ("grk", KmerInputFormat::Grk, "grk"),
        ("spss", KmerInputFormat::Spss, "spss"),
    ] {
        let lay_root = dir.path().join(format!("{fmt}_k33"));
        let lay = clone_species_metadata(&base, &lay_root);
        for id in &ids {
            let dst = lay.kset_dir(SLUG).join(format!("{id}.{fmt}"));
            if id == "g001" {
                if fmt == "grk" {
                    write_gr_kset(&dst, id, 33, InputModality::Assembly, &vals33).unwrap();
                } else {
                    archive_from_fasta(&fna33, &dst, 33, id, InputModality::Assembly).unwrap();
                }
                // Corrupt payload byte so SHA-256 fails if not refused upfront on k=33.
                let mut raw = fs::read(&dst).unwrap();
                *raw.last_mut().unwrap() ^= 0xff;
                fs::write(&dst, &raw).unwrap();
            } else {
                let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
                if fmt == "grk" {
                    convert_kset_to_grk(&src, &dst, id, InputModality::Assembly);
                } else {
                    convert_kset_to_spss(&src, &dst, id, InputModality::Assembly);
                }
            }
        }

        for mode in [KmerInputFormat::Auto, explicit_fmt] {
            let err = species::structure_with_format(&lay, SLUG, mode).unwrap_err();
            let msg = format!("{err:#}");
            assert!(
                msg.contains("k=33") && !msg.contains("SHA-256"),
                "{fmt} structure mode={mode:?}: {msg}"
            );
            assert!(!lay.species_dir(SLUG).join("structure.json").exists());
        }

        let out = grm_bin()
            .args([
                "--data",
                lay_root.to_str().unwrap(),
                "structure",
                "--species",
                SLUG,
                "--input-format",
                cli_fmt,
            ])
            .output()
            .unwrap();
        assert!(!out.status.success());
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("k=33") && !stderr.contains("SHA-256"),
            "{fmt} cli structure: {stderr}"
        );
        assert!(!lay.species_dir(SLUG).join("structure.json").exists());
    }
}

#[test]
fn matrix_refuses_mismatched_earlier_grk_or_spss_when_cohort_ends_in_kset() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 6, 31, 142_009);
    // Cohort layout: g000 = .grk, g001 = .spss, g002..g005 = .kset (ends in .kset).
    let build_mixed_ending_in_kset = |tag: &str,
                                      g0_src: &str,
                                      g0_name: &str,
                                      g1_src: &str,
                                      g1_name: &str|
     -> (PathBuf, Layout) {
        let root = dir.path().join(tag);
        let lay = clone_species_metadata(&base, &root);
        convert_kset_to_grk(
            &base.kset_dir(SLUG).join(format!("{g0_src}.kset")),
            &lay.kset_dir(SLUG).join("g000.grk"),
            g0_name,
            InputModality::Assembly,
        );
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{g1_src}.kset")),
            &lay.kset_dir(SLUG).join("g001.spss"),
            g1_name,
            InputModality::Assembly,
        );
        for id in &ids[2..] {
            fs::copy(
                base.kset_dir(SLUG).join(format!("{id}.kset")),
                lay.kset_dir(SLUG).join(format!("{id}.kset")),
            )
            .unwrap();
        }
        (root, lay)
    };

    let cases = [
        (
            "grk_wrong_name",
            "g000",
            "other_g000",
            "g001",
            "g001",
            "column 0 expects genome g000, but its kset holds other_g000",
        ),
        (
            "spss_wrong_name",
            "g000",
            "g000",
            "g001",
            "other_g001",
            "column 1 expects genome g001, but its kset holds other_g001",
        ),
        (
            "grk_wrong_digest",
            "g002",
            "g000",
            "g001",
            "g001",
            "the kset of g000 (column 0) has digest",
        ),
        (
            "spss_wrong_digest",
            "g000",
            "g000",
            "g003",
            "g001",
            "the kset of g001 (column 1) has digest",
        ),
    ];

    for (tag, g0_src, g0_name, g1_src, g1_name, want) in cases {
        let (root, lay) = build_mixed_ending_in_kset(tag, g0_src, g0_name, g1_src, g1_name);
        let err = species::build_matrix(&lay, SLUG, 2, None).err().unwrap();
        let msg = format!("{err:#}");
        assert!(msg.contains(want), "{tag} api: {msg}");
        assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists(), "{tag}");

        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "{tag} cli should refuse");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(want), "{tag} cli stderr: {stderr}");
        assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists(), "{tag}");
    }
}

#[test]
fn cli_structure_defaults_to_auto_for_grk_and_spss_cohorts() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 6, 31, 142_005);

    // Verify counted.json holds no cached sketches so structure must read from ksets/.
    let counted: CountSummary =
        serde_json::from_slice(&fs::read(base.species_dir(SLUG).join("counted.json")).unwrap())
            .unwrap();
    assert!(counted.genomes.iter().all(|g| g.sketch.is_none()));

    species::structure(&base, SLUG).unwrap();
    let want_struct = structure_sha256(&base);

    for fmt in ["grk", "spss"] {
        let root = dir.path().join(format!("{fmt}_only"));
        let lay = clone_species_metadata(&base, &root);
        for id in &ids {
            let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
            let dst = lay.kset_dir(SLUG).join(format!("{id}.{fmt}"));
            if fmt == "grk" {
                convert_kset_to_grk(&src, &dst, id, InputModality::Assembly);
            } else {
                convert_kset_to_spss(&src, &dst, id, InputModality::Assembly);
            }
        }
        // Run `grm structure` with NO `--input-format` flag so the CLI default is exercised.
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "structure",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{fmt} cli structure without --input-format failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(structure_sha256(&lay), want_struct, "{fmt}");
    }
}

#[test]
fn matrix_auto_routes_spss_cohorts_over_64_even_when_ending_in_grk_or_kset() {
    let dir = tempfile::tempdir().unwrap();
    // 66 genomes: 65 .spss followed by 1 trailing .grk or .kset (> SPSS_DIRECT_LIMIT = 64).
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 66, 31, 142_008);
    assert_eq!(ids.len(), SPSS_DIRECT_LIMIT + 2);

    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx = matrix_sha256s(&base);

    // Pre-archive the first 65 genomes once so both trailing-format layouts stay fast.
    let spss_cache = dir.path().join("spss_cache");
    fs::create_dir_all(&spss_cache).unwrap();
    for id in &ids[..65] {
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &spss_cache.join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }

    let last_id = ids.last().unwrap();
    for tail_fmt in ["grk", "kset"] {
        let root = dir.path().join(format!("spss65_tail_{tail_fmt}"));
        let lay = clone_species_metadata(&base, &root);
        for id in &ids[..65] {
            fs::copy(
                spss_cache.join(format!("{id}.spss")),
                lay.kset_dir(SLUG).join(format!("{id}.spss")),
            )
            .unwrap();
        }
        let last_src = base.kset_dir(SLUG).join(format!("{last_id}.kset"));
        if tail_fmt == "grk" {
            convert_kset_to_grk(
                &last_src,
                &lay.kset_dir(SLUG).join(format!("{last_id}.grk")),
                last_id,
                InputModality::Assembly,
            );
        } else {
            fs::copy(
                &last_src,
                lay.kset_dir(SLUG).join(format!("{last_id}.kset")),
            )
            .unwrap();
        }

        // Run without `--column-blocks` via the compiled `grm` binary.
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success(),
            "tail={tail_fmt} cli matrix failed: {stderr}"
        );
        assert!(
            stderr.contains(
                "genomes include .spss inputs (> 64 direct limit); routing through 64-genome column blocks"
            ),
            "tail={tail_fmt} missing routing line in stderr: {stderr}"
        );
        assert_eq!(matrix_sha256s(&lay), want_mx, "tail={tail_fmt} cli");
        assert!(
            !lay.partials_dir(SLUG).exists(),
            "tail={tail_fmt} partials cleaned"
        );

        // Also verify direct API auto-routing with `column_blocks = None`.
        species::build_matrix(&lay, SLUG, 2, None).unwrap();
        assert_eq!(matrix_sha256s(&lay), want_mx, "tail={tail_fmt} api");
        assert!(!lay.partials_dir(SLUG).exists());
    }
}

#[test]
fn structure_disk_sparse_reads_only_kset_ignoring_stray_grk_and_refusing_grk_only() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 6, 31, 142_006);
    species::structure(&base, SLUG).unwrap();
    let want_struct = structure_sha256(&base);

    // (a) Valid .kset files alongside a stray .grk for the same genome:
    //     structure_disk_sparse must succeed reading .kset (whereas Auto would
    //     refuse as ambiguous).
    let kset_with_stray = clone_species_metadata(&base, &dir.path().join("kset_with_stray"));
    for id in &ids {
        fs::copy(
            base.kset_dir(SLUG).join(format!("{id}.kset")),
            kset_with_stray.kset_dir(SLUG).join(format!("{id}.kset")),
        )
        .unwrap();
    }
    convert_kset_to_grk(
        &base.kset_dir(SLUG).join("g000.kset"),
        &kset_with_stray.kset_dir(SLUG).join("g000.grk"),
        "g000",
        InputModality::Assembly,
    );
    species::structure_disk_sparse(&kset_with_stray, SLUG, 0).unwrap();
    assert_eq!(structure_sha256(&kset_with_stray), want_struct);

    // (b) .grk-only directory (no .kset files, no cached sketches in counted.json):
    //     structure_disk_sparse must refuse (whereas Auto would succeed).
    let grk_only = clone_species_metadata(&base, &dir.path().join("grk_only"));
    for id in &ids {
        convert_kset_to_grk(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &grk_only.kset_dir(SLUG).join(format!("{id}.grk")),
            id,
            InputModality::Assembly,
        );
    }
    let err = species::structure_disk_sparse(&grk_only, SLUG, 0).unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.contains("no kset or cached sketch"),
        "expected disk-sparse refusal on .grk-only dir: {msg}"
    );
    assert!(!grk_only.species_dir(SLUG).join("structure.json").exists());
}

#[test]
fn explicit_input_format_refuses_extension_magic_mismatch_in_structure_and_matrix() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 4, 31, 142_004);

    // (a) Valid .spss bytes matching counted.json renamed to g001.grk under --input-format grk.
    // (b) Valid .grk bytes matching counted.json renamed to g001.spss under --input-format spss.
    for (tag, cli_fmt, api_fmt, ext, expected_magic) in [
        (
            "spss_as_grk",
            "grk",
            KmerInputFormat::Grk,
            "grk",
            "expected GRMKGR1",
        ),
        (
            "grk_as_spss",
            "spss",
            KmerInputFormat::Spss,
            "spss",
            "expected GRMSPS1",
        ),
    ] {
        let root = dir.path().join(tag);
        let lay = clone_species_metadata(&base, &root);
        for id in &ids {
            let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
            let dst = lay.kset_dir(SLUG).join(format!("{id}.{ext}"));
            let write_spss = (ext == "spss") ^ (id == "g001");
            if id == "g001" {
                let real_ext = if write_spss { "spss" } else { "grk" };
                let tmp = dir.path().join(format!("{tag}_{id}.{real_ext}"));
                if write_spss {
                    convert_kset_to_spss(&src, &tmp, id, InputModality::Assembly);
                } else {
                    convert_kset_to_grk(&src, &tmp, id, InputModality::Assembly);
                }
                fs::rename(&tmp, &dst).unwrap();
            } else if write_spss {
                convert_kset_to_spss(&src, &dst, id, InputModality::Assembly);
            } else {
                convert_kset_to_grk(&src, &dst, id, InputModality::Assembly);
            }
        }

        let err = species::structure_with_format(&lay, SLUG, api_fmt).unwrap_err();
        let msg = format!("{err:#}");
        assert!(
            msg.contains(&format!("does not match .{ext} extension"))
                && msg.contains(expected_magic),
            "{tag} structure api: {msg}"
        );
        assert!(!lay.species_dir(SLUG).join("structure.json").exists());

        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "structure",
                "--species",
                SLUG,
                "--input-format",
                cli_fmt,
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "{tag} cli structure should refuse");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(&format!("does not match .{ext} extension"))
                && stderr.contains(expected_magic),
            "{tag} cli structure stderr: {stderr}"
        );
        assert!(!lay.species_dir(SLUG).join("structure.json").exists());

        let err = species::build_matrix_with_format(&lay, SLUG, 2, None, api_fmt)
            .err()
            .unwrap();
        let msg = format!("{err:#}");
        assert!(
            msg.contains(&format!("does not match .{ext} extension"))
                && msg.contains(expected_magic),
            "{tag} matrix api: {msg}"
        );
        assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists());
    }
}

#[test]
fn sketch_file_accepts_k32_across_kset_grk_and_spss() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = ChaCha8Rng::seed_from_u64(142_032);
    let seq = rand_dna(&mut rng, 500);
    let fasta = dir.path().join("g000.fna");
    fs::write(&fasta, format!(">c1\n{seq}\n")).unwrap();

    let space32 = KmerSpace::new(32);
    let (vals, _) = kset::count_file(&fasta, &space32, 1).unwrap();
    assert!(vals.len() > 100);

    let kset_path = dir.path().join("g000.kset");
    let grk_path = dir.path().join("g000.grk");
    let spss_path = dir.path().join("g000.spss");
    kset::write(&kset_path, "g000", &space32, &vals).unwrap();
    convert_kset_to_grk(&kset_path, &grk_path, "g000", InputModality::Assembly);
    convert_kset_to_spss(&kset_path, &spss_path, "g000", InputModality::Assembly);

    let (k_v1, sk_v1) = matrix::sketch_file(&kset_path, 64).unwrap();
    let (k_grk, sk_grk) = matrix::sketch_file(&grk_path, 64).unwrap();
    let (k_spss, sk_spss) = matrix::sketch_file(&spss_path, 64).unwrap();
    assert_eq!(k_v1, 32);
    assert_eq!(k_grk, 32);
    assert_eq!(k_spss, 32);
    assert_eq!(sk_v1.len(), 64);
    assert_eq!(sk_grk, sk_v1);
    assert_eq!(sk_spss, sk_v1);

    // Also confirm s = 0 and s = usize::MAX succeed on k = 32 .spss.
    let (k0, sk0) = matrix::sketch_file(&spss_path, 0).unwrap();
    assert_eq!(k0, 32);
    assert!(sk0.is_empty());
    let (k_all, sk_all) = matrix::sketch_file(&spss_path, usize::MAX).unwrap();
    assert_eq!(k_all, 32);
    assert_eq!(sk_all, vals);
}

#[test]
fn cli_matrix_refuses_128_spss_with_column_blocks_128_and_succeeds_at_64() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 128, 31, 142_128);
    assert_eq!(ids.len(), 128);

    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx = matrix_sha256s(&base);

    let spss_root = dir.path().join("spss_128");
    let spss = clone_species_metadata(&base, &spss_root);
    for id in &ids {
        convert_kset_to_spss(
            &base.kset_dir(SLUG).join(format!("{id}.kset")),
            &spss.kset_dir(SLUG).join(format!("{id}.spss")),
            id,
            InputModality::Assembly,
        );
    }

    // CLI `--column-blocks 128` on 128 .spss genomes must refuse with the 64-archive message.
    let out = grm_bin()
        .args([
            "--data",
            spss_root.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
            "--column-blocks",
            "128",
        ])
        .output()
        .unwrap();
    assert!(
        !out.status.success(),
        "128 .spss genomes at --column-blocks 128 must refuse"
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains(&format!(
            "merging 128 .spss archives at once exceeds the {SPSS_DIRECT_LIMIT}-archive direct memory limit"
        )),
        "stderr: {stderr}"
    );
    assert!(stderr.contains("--column-blocks 64"), "stderr: {stderr}");
    assert!(
        stderr.contains(&format!(
            "at most {SPSS_DIRECT_LIMIT} .spss archives per block"
        )),
        "stderr: {stderr}"
    );
    assert!(!spss.partials_dir(SLUG).exists());
    assert!(!spss.matrix_dir(SLUG).join("matrix.json").exists());

    // Direct API call must fail with the same 64-archive message and leave no bad state.
    let err = species::build_matrix(&spss, SLUG, 2, Some(128))
        .err()
        .unwrap();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(&format!(
            "merging 128 .spss archives at once exceeds the {SPSS_DIRECT_LIMIT}-archive direct memory limit"
        )),
        "{msg}"
    );
    assert!(!spss.partials_dir(SLUG).exists());
    assert!(!spss.matrix_dir(SLUG).join("matrix.json").exists());

    // Following up with `--column-blocks 64` via CLI succeeds and matches baseline SHA-256.
    let out = grm_bin()
        .args([
            "--data",
            spss_root.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
            "--column-blocks",
            "64",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(matrix_sha256s(&spss), want_mx);
    assert!(!spss.partials_dir(SLUG).exists());
}

#[test]
fn structure_disk_sparse_refuses_k31_kset_in_k21_cohort_with_counted_k_message() {
    let dir = tempfile::tempdir().unwrap();
    let (base, _ids) = build_counted_cohort(dir.path().join("base21").as_path(), 4, 21, 148_003);

    // Replace g001.kset with a valid k = 31 .kset while counted.json records k = 21.
    let space31 = KmerSpace::new(31);
    let fasta = fasta_path(&base.fasta_dir(), "g001");
    let (vals31, _) = kset::count_file(&fasta, &space31, 1).unwrap();
    let dst = base.kset_dir(SLUG).join("g001.kset");
    kset::write(&dst, "g001", &space31, &vals31).unwrap();

    let err = species::structure_disk_sparse(&base, SLUG, 0).unwrap_err();
    let msg = format!("{err:#}");
    assert!(
        msg.contains("holds 31-mers, not the counted 21-mers"),
        "expected counted-k mismatch error: {msg}"
    );
    assert!(!base.species_dir(SLUG).join("structure.json").exists());
}

#[test]
fn matrix_refuses_wrong_k_and_k33_spss_with_exact_messages() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base31").as_path(), 4, 31, 148_006);

    // (a) k = 21 .spss in a k = 31 counted cohort: test both intact and
    //     corrupt-body archives so both the exact counted-k message and
    //     pre-decode refusal are enforced.
    let space21 = KmerSpace::new(21);
    let fasta_g1 = fasta_path(&base.fasta_dir(), "g001");
    let (vals21, _) = kset::count_file(&fasta_g1, &space21, 1).unwrap();
    let tmp21 = dir.path().join("g001_k21.kset");
    kset::write(&tmp21, "g001", &space21, &vals21).unwrap();

    for (tag, corrupt_body) in [("k21_valid_body", false), ("k21_corrupt_body", true)] {
        let root = dir.path().join(tag);
        let lay = clone_species_metadata(&base, &root);
        for id in &ids {
            let dst = lay.kset_dir(SLUG).join(format!("{id}.spss"));
            if id == "g001" {
                convert_kset_to_spss(&tmp21, &dst, id, InputModality::Assembly);
                if corrupt_body {
                    let mut raw = fs::read(&dst).unwrap();
                    *raw.last_mut().unwrap() ^= 0xff;
                    fs::write(&dst, &raw).unwrap();
                }
            } else {
                convert_kset_to_spss(
                    &base.kset_dir(SLUG).join(format!("{id}.kset")),
                    &dst,
                    id,
                    InputModality::Assembly,
                );
            }
        }

        let want = "holds 21-mers, but counted.json records 31-mers";
        for blocks in [None, Some(64)] {
            let err = species::build_matrix(&lay, SLUG, 2, blocks).err().unwrap();
            let msg = format!("{err:#}");
            assert!(
                msg.contains(want) && !msg.contains("SHA-256"),
                "{tag} blocks={blocks:?}: {msg}"
            );
            assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists());
        }

        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        assert!(!out.status.success(), "{tag} cli should refuse");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(want) && !stderr.contains("SHA-256"),
            "{tag} cli stderr: {stderr}"
        );
        assert!(!lay.matrix_dir(SLUG).join("matrix.json").exists());
    }

    // (b) k = 33 .spss in grm matrix must fail before payload decode with the
    //     exact k-range message.
    let mut rng = ChaCha8Rng::seed_from_u64(148_033);
    let seq33 = rand_dna(&mut rng, 400);
    let fna33 = dir.path().join("k33.fna");
    fs::write(&fna33, format!(">c1\n{seq33}\n")).unwrap();

    let root33 = dir.path().join("k33_spss");
    let lay33 = clone_species_metadata(&base, &root33);
    let mut spss33_path = PathBuf::new();
    for id in &ids {
        let dst = lay33.kset_dir(SLUG).join(format!("{id}.spss"));
        if id == "g001" {
            archive_from_fasta(&fna33, &dst, 33, id, InputModality::Assembly).unwrap();
            let mut raw = fs::read(&dst).unwrap();
            *raw.last_mut().unwrap() ^= 0xff;
            fs::write(&dst, &raw).unwrap();
            spss33_path = dst;
        } else {
            convert_kset_to_spss(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &dst,
                id,
                InputModality::Assembly,
            );
        }
    }

    let want33 = ".spss has k=33; grm matrix supports k in 5..=32 only";
    let err = matrix::build(std::slice::from_ref(&spss33_path), 1, 2)
        .err()
        .unwrap();
    let msg = format!("{err:#}");
    assert!(
        msg.contains(want33) && !msg.contains("SHA-256"),
        "matrix::build k=33: {msg}"
    );
    for blocks in [None, Some(64)] {
        let err = species::build_matrix(&lay33, SLUG, 2, blocks)
            .err()
            .unwrap();
        let msg = format!("{err:#}");
        assert!(
            msg.contains(want33) && !msg.contains("SHA-256"),
            "k33 blocks={blocks:?}: {msg}"
        );
        assert!(!lay33.matrix_dir(SLUG).join("matrix.json").exists());
    }

    let out = grm_bin()
        .args([
            "--data",
            root33.to_str().unwrap(),
            "matrix",
            "--species",
            SLUG,
        ])
        .output()
        .unwrap();
    assert!(!out.status.success(), "k33 cli should refuse");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains(want33) && !stderr.contains("SHA-256"),
        "k33 cli stderr: {stderr}"
    );
    assert!(!lay33.matrix_dir(SLUG).join("matrix.json").exists());
}

#[test]
fn cli_matrix_reads_modality_note_counts_one_and_stays_silent_with_none() {
    let dir = tempfile::tempdir().unwrap();
    let (base, ids) = build_counted_cohort(dir.path().join("base").as_path(), 6, 31, 148_007);
    species::build_matrix(&base, SLUG, 2, None).unwrap();
    let want_mx = matrix_sha256s(&base);

    // (a1) Exactly 1 modality=reads .grk input alongside assembly .grk inputs.
    {
        let root = dir.path().join("one_reads_grk");
        let lay = clone_species_metadata(&base, &root);
        for (i, id) in ids.iter().enumerate() {
            let modality = if i == 0 {
                InputModality::Reads
            } else {
                InputModality::Assembly
            };
            convert_kset_to_grk(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &lay.kset_dir(SLUG).join(format!("{id}.grk")),
                id,
                modality,
            );
        }
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "one_reads_grk failed: {stderr}");
        assert!(
            stderr.contains(
                "note: 1 input(s) record modality=reads; grm matrix merges presence-only k-mers without abundance filtering"
            ),
            "one_reads_grk missing reads note: {stderr}"
        );
        assert_eq!(matrix_sha256s(&lay), want_mx);
    }

    // (a2) Exactly 1 modality=reads .spss input alongside assembly .spss inputs.
    {
        let root = dir.path().join("one_reads_spss");
        let lay = clone_species_metadata(&base, &root);
        for (i, id) in ids.iter().enumerate() {
            let modality = if i == 0 {
                InputModality::Reads
            } else {
                InputModality::Assembly
            };
            convert_kset_to_spss(
                &base.kset_dir(SLUG).join(format!("{id}.kset")),
                &lay.kset_dir(SLUG).join(format!("{id}.spss")),
                id,
                modality,
            );
        }
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "one_reads_spss failed: {stderr}");
        assert!(
            stderr.contains(
                "note: 1 input(s) record modality=reads; grm matrix merges presence-only k-mers without abundance filtering"
            ),
            "one_reads_spss missing reads note: {stderr}"
        );
        assert_eq!(matrix_sha256s(&lay), want_mx);
    }

    // (b) 0 modality=reads inputs (all assembly .grk/.spss): stderr must not emit the reads note.
    {
        let root = dir.path().join("zero_reads");
        let lay = clone_species_metadata(&base, &root);
        for (i, id) in ids.iter().enumerate() {
            let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
            if i % 2 == 0 {
                convert_kset_to_grk(
                    &src,
                    &lay.kset_dir(SLUG).join(format!("{id}.grk")),
                    id,
                    InputModality::Assembly,
                );
            } else {
                convert_kset_to_spss(
                    &src,
                    &lay.kset_dir(SLUG).join(format!("{id}.spss")),
                    id,
                    InputModality::Assembly,
                );
            }
        }
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "zero_reads failed: {stderr}");
        assert!(
            !stderr.contains("record modality=reads"),
            "zero_reads must stay silent on reads modality: {stderr}"
        );
        assert_eq!(matrix_sha256s(&lay), want_mx);
    }

    // (c) 2 modality=reads inputs (1 .grk + 1 .spss) alongside assembly inputs: exact count 2.
    {
        let root = dir.path().join("two_reads");
        let lay = clone_species_metadata(&base, &root);
        for (i, id) in ids.iter().enumerate() {
            let src = base.kset_dir(SLUG).join(format!("{id}.kset"));
            let modality = if i < 2 {
                InputModality::Reads
            } else {
                InputModality::Assembly
            };
            if i % 2 == 0 {
                convert_kset_to_grk(
                    &src,
                    &lay.kset_dir(SLUG).join(format!("{id}.grk")),
                    id,
                    modality,
                );
            } else {
                convert_kset_to_spss(
                    &src,
                    &lay.kset_dir(SLUG).join(format!("{id}.spss")),
                    id,
                    modality,
                );
            }
        }
        let out = grm_bin()
            .args([
                "--data",
                root.to_str().unwrap(),
                "matrix",
                "--species",
                SLUG,
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "two_reads failed: {stderr}");
        assert!(
            stderr.contains(
                "note: 2 input(s) record modality=reads; grm matrix merges presence-only k-mers without abundance filtering"
            ),
            "two_reads missing exact count 2 note: {stderr}"
        );
        assert_eq!(matrix_sha256s(&lay), want_mx);
    }
}
