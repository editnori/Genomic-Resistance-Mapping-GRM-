//! Unsupervised streaming `build-kmer-cohort` builder.
//!
//! Streams real `.fa` / `.fa.gz` / `.contigs.fa.gz` genome assemblies via
//! `grm::kset::count_into` (`grm::fasta` + `grm::dna::KmerSpace`), filters
//! singleton and near-fixed k-mers strictly unsupervised (zero label peeking),
//! prepends optional concept features (`block=concept`), appends canonical
//! k-mer features (`block=residual`), and writes a complete `CohortBundle`
//! (`manifest.json`, `samples.tsv`, `features.tsv`, `matrix.coo.gz`).

use crate::bundle::{Feature, FeatureBlock, open_maybe_gz};
use anyhow::{Context, Result, bail, ensure};
use flate2::Compression;
use flate2::write::GzEncoder;
use grm::bits::{self, words_for};
use grm::dna::{KmerSpace, MAX_K, MIN_K};
use grm::kset::{self, BUCKETS, KsetReader};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::Serialize;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
pub struct BuildKmerCohortOpts {
    pub fasta_manifest: PathBuf,
    pub samples: PathBuf,
    pub concept_features: Option<PathBuf>,
    pub concept_coo: Option<PathBuf>,
    pub k: usize,
    pub min_support: u32,
    pub max_frac: f64,
    pub out_dir: PathBuf,
    pub species: String,
    pub drug: String,
    pub cohort_name: String,
    pub breakpoint_log2: Option<f64>,
    pub shift_breakpoints_log2: Vec<f64>,
    pub cv_scheme: Option<String>,
    pub tree: Option<PathBuf>,
    pub collapse_patterns: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct BuildKmerCohortSummary {
    pub n_samples: usize,
    pub concept_rows: usize,
    pub kmer_rows: usize,
    pub n_features: usize,
    pub kmers_distinct: u64,
    pub kmers_kept: u64,
    pub nnz: u64,
    pub out_dir: String,
}

struct TempDirGuard {
    path: PathBuf,
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

#[derive(Serialize)]
struct BuiltManifest<'a> {
    species: &'a str,
    drug: &'a str,
    cohort_name: &'a str,
    breakpoint_log2: Option<f64>,
    shift_breakpoints_log2: &'a [f64],
    concept_rows: usize,
    n_samples: usize,
    n_features: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    cv_scheme: Option<&'a str>,
    k: usize,
    min_support: u32,
    max_frac: f64,
    collapse_patterns: bool,
    kmers_distinct: u64,
    kmers_kept: u64,
    kmer_rows: usize,
    nnz: u64,
}

/// Executes `build-kmer-cohort` strictly unsupervised (never parses labels from `samples.tsv`).
pub fn run_build_kmer_cohort(opts: &BuildKmerCohortOpts) -> Result<BuildKmerCohortSummary> {
    ensure!(
        (MIN_K..=MAX_K).contains(&opts.k),
        "--k must be in {MIN_K}..={MAX_K}, got {}",
        opts.k
    );
    ensure!(opts.min_support >= 1, "--min-support must be >= 1");
    ensure!(
        opts.max_frac.is_finite() && opts.max_frac > 0.0 && opts.max_frac <= 1.0,
        "--max-frac must be in (0.0, 1.0], got {}",
        opts.max_frac
    );
    ensure!(
        opts.concept_features.is_some() == opts.concept_coo.is_some(),
        "--concept-features and --concept-coo must be provided together"
    );
    if let Some(bp) = opts.breakpoint_log2 {
        ensure!(bp.is_finite(), "--breakpoint-log2 must be finite");
    }
    for &bp in &opts.shift_breakpoints_log2 {
        ensure!(bp.is_finite(), "--shift-breakpoints must be finite");
    }

    // 1. Read ONLY sample_idx and sample_id from samples.tsv (zero label peeking!).
    let sample_ids = read_sample_ids_unsupervised(&opts.samples)?;
    let n_samples = sample_ids.len();
    ensure!(n_samples > 0, "samples.tsv contains 0 samples");

    // 2. Resolve assembly FASTA paths from --fasta-manifest.
    let fasta_map = read_fasta_manifest(&opts.fasta_manifest)?;
    let manifest_dir = opts
        .fasta_manifest
        .parent()
        .unwrap_or_else(|| Path::new("."));
    let mut fasta_paths: Vec<PathBuf> = Vec::with_capacity(n_samples);
    for (idx, sid) in sample_ids.iter().enumerate() {
        let raw_path = fasta_map.get(sid.as_str()).with_context(|| {
            format!(
                "sample_idx={idx} sample_id={sid:?} missing from fasta manifest {}",
                opts.fasta_manifest.display()
            )
        })?;
        let resolved = if raw_path.exists() {
            raw_path.clone()
        } else {
            let rel = manifest_dir.join(raw_path);
            ensure!(
                rel.exists(),
                "assembly path for sample_id={sid:?} not found at {} or {}",
                raw_path.display(),
                rel.display()
            );
            rel
        };
        fasta_paths.push(resolved);
    }

    // 3. Read optional concept features and COO entries.
    let (concept_feats, concept_entries) = match (&opts.concept_features, &opts.concept_coo) {
        (Some(feat_path), Some(coo_path)) => {
            let feats = read_concept_features_tsv(feat_path)?;
            let entries = read_concept_coo(coo_path, feats.len(), n_samples)?;
            (feats, entries)
        }
        _ => (Vec::new(), Vec::new()),
    };
    let concept_rows = concept_feats.len();

    // 4. Create output directory and scoped temporary kset directory.
    std::fs::create_dir_all(&opts.out_dir)
        .with_context(|| format!("create {}", opts.out_dir.display()))?;
    let tmp_dir = opts.out_dir.join(format!(
        ".v16-bench-kset-tmp-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos())
    ));
    std::fs::create_dir_all(&tmp_dir)
        .with_context(|| format!("create scratch {}", tmp_dir.display()))?;
    let _tmp_guard = TempDirGuard {
        path: tmp_dir.clone(),
    };

    // 5. Phase 1: Stream all assemblies into compact bucketed `.kset` files via grm::kset.
    let space = KmerSpace::new(opts.k);
    let kset_paths: Vec<PathBuf> = (0..n_samples)
        .map(|i| tmp_dir.join(format!("s{i:06}.kset")))
        .collect();

    (0..n_samples)
        .into_par_iter()
        .map_init(
            || (Vec::<u64>::new(), Vec::<u64>::new()),
            |(values, scratch), idx| -> Result<()> {
                let fasta_path = &fasta_paths[idx];
                kset::count_into(fasta_path, &space, 1, values, scratch).with_context(|| {
                    format!(
                        "count {}-mers in {} (sample_id={})",
                        opts.k,
                        fasta_path.display(),
                        sample_ids[idx]
                    )
                })?;
                kset::write(&kset_paths[idx], &sample_ids[idx], &space, values).with_context(
                    || format!("write temporary kset {}", kset_paths[idx].display()),
                )?;
                Ok(())
            },
        )
        .collect::<Result<Vec<()>>>()?;

    // 6. Phase 2: Merge all 1,024 buckets with bounded RAM and bounded open FDs.
    let n_words = words_for(n_samples);
    let max_support_f = opts.max_frac * (n_samples as f64) + 1e-12;
    let drop_all_present = opts.max_frac < 1.0;

    let mut kmers_distinct = 0u64;
    let mut kmers_kept = 0u64;
    let mut collapsed_patterns: FxHashMap<Vec<u64>, (u64, u32)> = FxHashMap::default();
    let mut uncollapsed_rows: Vec<(u64, Vec<u32>)> = Vec::new();

    let mut process_bucket = |entries: &mut Vec<(u64, u32)>| {
        entries.sort_unstable();
        let mut i = 0usize;
        while i < entries.len() {
            let mixed = entries[i].0;
            let mut j = i + 1;
            while j < entries.len() && entries[j].0 == mixed {
                j += 1;
            }
            kmers_distinct += 1;
            let support = (j - i) as u32;
            let keep = support >= opts.min_support
                && (support as f64) <= max_support_f
                && (!drop_all_present || (support as usize) < n_samples);
            if keep {
                kmers_kept += 1;
                let canon = space.unmix(mixed);
                if opts.collapse_patterns {
                    let mut words = vec![0u64; n_words];
                    for &(_, s_idx) in &entries[i..j] {
                        bits::set(&mut words, s_idx as usize);
                    }
                    collapsed_patterns
                        .entry(words)
                        .and_modify(|(min_c, cnt)| {
                            if canon < *min_c {
                                *min_c = canon;
                            }
                            *cnt += 1;
                        })
                        .or_insert((canon, 1));
                } else {
                    let samples: Vec<u32> = entries[i..j].iter().map(|&(_, s)| s).collect();
                    uncollapsed_rows.push((canon, samples));
                }
            }
            i = j;
        }
    };

    const MAX_OPEN_READERS: usize = 256;
    const BUCKET_BATCH: usize = 8;

    if n_samples <= MAX_OPEN_READERS {
        let readers: Vec<KsetReader> = kset_paths
            .iter()
            .map(|p| KsetReader::open(p))
            .collect::<Result<_>>()?;
        let mut bytes = Vec::new();
        let mut kbuf = Vec::new();
        let mut entries: Vec<(u64, u32)> = Vec::new();
        for b in 0..BUCKETS {
            entries.clear();
            for (s_idx, reader) in readers.iter().enumerate() {
                kbuf.clear();
                reader.read_bucket(b, &mut bytes, &mut kbuf)?;
                for &v in &kbuf {
                    entries.push((v, s_idx as u32));
                }
            }
            process_bucket(&mut entries);
        }
    } else {
        let mut bytes = Vec::new();
        let mut kbuf = Vec::new();
        for b_start in (0..BUCKETS).step_by(BUCKET_BATCH) {
            let b_end = (b_start + BUCKET_BATCH).min(BUCKETS);
            let batch_len = b_end - b_start;
            let mut batch_entries: Vec<Vec<(u64, u32)>> = vec![Vec::new(); batch_len];
            for s_start in (0..n_samples).step_by(MAX_OPEN_READERS) {
                let s_end = (s_start + MAX_OPEN_READERS).min(n_samples);
                for (s_idx, kset_path) in kset_paths.iter().enumerate().take(s_end).skip(s_start) {
                    let reader = KsetReader::open(kset_path)?;
                    for (local_b, bucket) in (b_start..b_end).enumerate() {
                        kbuf.clear();
                        reader.read_bucket(bucket, &mut bytes, &mut kbuf)?;
                        let dst = &mut batch_entries[local_b];
                        for &v in &kbuf {
                            dst.push((v, s_idx as u32));
                        }
                    }
                }
            }
            for entries in &mut batch_entries {
                process_bucket(entries);
            }
        }
    }

    // 7. Sort residual k-mer rows deterministically by canonical k-mer value.
    enum KmerRowStorage {
        Collapsed(Vec<(u64, u32, Vec<u64>)>),
        Uncollapsed(Vec<(u64, Vec<u32>)>),
    }
    let kmer_rows_data = if opts.collapse_patterns {
        let mut rows: Vec<(u64, u32, Vec<u64>)> = collapsed_patterns
            .into_iter()
            .map(|(words, (min_canon, cnt))| (min_canon, cnt, words))
            .collect();
        rows.sort_unstable_by_key(|(c, _, _)| *c);
        KmerRowStorage::Collapsed(rows)
    } else {
        uncollapsed_rows.sort_unstable_by_key(|(c, _)| *c);
        KmerRowStorage::Uncollapsed(uncollapsed_rows)
    };
    let kmer_rows = match &kmer_rows_data {
        KmerRowStorage::Collapsed(v) => v.len(),
        KmerRowStorage::Uncollapsed(v) => v.len(),
    };
    let n_features = concept_rows + kmer_rows;

    // 8. Phase 3: Write samples.tsv, features.tsv, matrix.coo.gz, manifest.json, and optional tree.nwk.
    let out_samples = opts.out_dir.join("samples.tsv");
    if opts.samples.canonicalize().ok() != out_samples.canonicalize().ok() {
        std::fs::copy(&opts.samples, &out_samples).with_context(|| {
            format!(
                "copy {} -> {}",
                opts.samples.display(),
                out_samples.display()
            )
        })?;
    }

    let out_features = opts.out_dir.join("features.tsv");
    {
        let mut w = BufWriter::new(
            File::create(&out_features)
                .with_context(|| format!("create {}", out_features.display()))?,
        );
        writeln!(
            w,
            "feature_idx\tname\tblock\tunit_name\tvariant_class\taa_state"
        )?;
        for (i, f) in concept_feats.iter().enumerate() {
            writeln!(
                w,
                "{i}\t{}\tconcept\t{}\t{}\t{}",
                f.name, f.unit_name, f.variant_class, f.aa_state
            )?;
        }
        let unit_tag = if opts.collapse_patterns {
            format!("k{}_pattern", opts.k)
        } else {
            format!("k{}", opts.k)
        };
        match &kmer_rows_data {
            KmerRowStorage::Collapsed(rows) => {
                for (j, (canon, cnt, _)) in rows.iter().enumerate() {
                    let f_idx = concept_rows + j;
                    writeln!(
                        w,
                        "{f_idx}\t{}\tresidual\t{unit_tag}\tkmer\tn_kmers={cnt}",
                        space.decode(*canon)
                    )?;
                }
            }
            KmerRowStorage::Uncollapsed(rows) => {
                for (j, (canon, _)) in rows.iter().enumerate() {
                    let f_idx = concept_rows + j;
                    writeln!(
                        w,
                        "{f_idx}\t{}\tresidual\t{unit_tag}\tkmer\tNA",
                        space.decode(*canon)
                    )?;
                }
            }
        }
        w.flush()?;
    }

    let out_coo = opts.out_dir.join("matrix.coo.gz");
    let mut nnz = 0u64;
    {
        let file =
            File::create(&out_coo).with_context(|| format!("create {}", out_coo.display()))?;
        let enc = GzEncoder::new(file, Compression::fast());
        let mut w = BufWriter::with_capacity(1 << 20, enc);
        for &(f_idx, s_idx) in &concept_entries {
            writeln!(w, "{f_idx}\t{s_idx}")?;
            nnz += 1;
        }
        match &kmer_rows_data {
            KmerRowStorage::Collapsed(rows) => {
                for (j, (_, _, words)) in rows.iter().enumerate() {
                    let f_idx = concept_rows + j;
                    for (wi, &word) in words.iter().enumerate() {
                        let mut bits_w = word;
                        while bits_w != 0 {
                            let s_idx = wi * 64 + bits_w.trailing_zeros() as usize;
                            if s_idx < n_samples {
                                writeln!(w, "{f_idx}\t{s_idx}")?;
                                nnz += 1;
                            }
                            bits_w &= bits_w - 1;
                        }
                    }
                }
            }
            KmerRowStorage::Uncollapsed(rows) => {
                for (j, (_, samples)) in rows.iter().enumerate() {
                    let f_idx = concept_rows + j;
                    for &s_idx in samples {
                        writeln!(w, "{f_idx}\t{s_idx}")?;
                        nnz += 1;
                    }
                }
            }
        }
        w.flush()?;
        let enc = w.into_inner()?;
        enc.finish()?;
    }

    if let Some(tree_src) = &opts.tree {
        let tree_dst = opts.out_dir.join("tree.nwk");
        if tree_src.canonicalize().ok() != tree_dst.canonicalize().ok() {
            std::fs::copy(tree_src, &tree_dst).with_context(|| {
                format!("copy {} -> {}", tree_src.display(), tree_dst.display())
            })?;
        }
    }

    let manifest = BuiltManifest {
        species: &opts.species,
        drug: &opts.drug,
        cohort_name: &opts.cohort_name,
        breakpoint_log2: opts.breakpoint_log2,
        shift_breakpoints_log2: &opts.shift_breakpoints_log2,
        concept_rows,
        n_samples,
        n_features,
        cv_scheme: opts.cv_scheme.as_deref(),
        k: opts.k,
        min_support: opts.min_support,
        max_frac: opts.max_frac,
        collapse_patterns: opts.collapse_patterns,
        kmers_distinct,
        kmers_kept,
        kmer_rows,
        nnz,
    };
    let out_manifest = opts.out_dir.join("manifest.json");
    let mut json = serde_json::to_string_pretty(&manifest)?;
    json.push('\n');
    std::fs::write(&out_manifest, json)
        .with_context(|| format!("write {}", out_manifest.display()))?;

    Ok(BuildKmerCohortSummary {
        n_samples,
        concept_rows,
        kmer_rows,
        n_features,
        kmers_distinct,
        kmers_kept,
        nnz,
        out_dir: opts.out_dir.display().to_string(),
    })
}

/// Reads ONLY `(sample_idx, sample_id)` from `samples.tsv`, strictly ignoring
/// all phenotype/label columns so k-mer extraction cannot peek at labels.
fn read_sample_ids_unsupervised(path: &Path) -> Result<Vec<String>> {
    let mut reader = open_maybe_gz(path)?;
    let mut header_line = String::new();
    let nread = reader.read_line(&mut header_line)?;
    ensure!(nread > 0, "{}: empty samples.tsv", path.display());
    let headers: Vec<String> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .map(|h| h.trim().to_string())
        .collect();
    let col_map: HashMap<&str, usize> = headers
        .iter()
        .enumerate()
        .map(|(i, h)| (h.as_str(), i))
        .collect();
    let c_idx = col_map
        .get("sample_idx")
        .copied()
        .with_context(|| format!("{}: missing sample_idx column", path.display()))?;
    let c_id = col_map
        .get("sample_id")
        .copied()
        .with_context(|| format!("{}: missing sample_id column", path.display()))?;

    let mut rows: Vec<(usize, String)> = Vec::new();
    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let idx: usize = cols
            .get(c_idx)
            .with_context(|| format!("{}:{line_no}: missing sample_idx", path.display()))?
            .trim()
            .parse()
            .with_context(|| format!("{}:{line_no}: invalid sample_idx", path.display()))?;
        let sid = cols
            .get(c_id)
            .with_context(|| format!("{}:{line_no}: missing sample_id", path.display()))?
            .trim()
            .to_string();
        ensure!(
            !sid.is_empty(),
            "{}:{line_no}: empty sample_id",
            path.display()
        );
        rows.push((idx, sid));
    }
    rows.sort_unstable_by_key(|(idx, _)| *idx);
    for (expected, (idx, _)) in rows.iter().enumerate() {
        ensure!(
            *idx == expected,
            "{}: sample_idx must be contiguous 0..{} (got {idx} at position {expected})",
            path.display(),
            rows.len()
        );
    }
    Ok(rows.into_iter().map(|(_, s)| s).collect())
}

/// Reads a tab-separated FASTA manifest mapping `sample_id` to assembly path.
fn read_fasta_manifest(path: &Path) -> Result<HashMap<String, PathBuf>> {
    let mut reader = open_maybe_gz(path)?;
    let mut header_line = String::new();
    let nread = reader.read_line(&mut header_line)?;
    ensure!(nread > 0, "{}: empty fasta manifest", path.display());
    let headers: Vec<String> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .map(|h| h.trim().to_string())
        .collect();
    let col_map: HashMap<String, usize> = headers
        .iter()
        .enumerate()
        .map(|(i, h)| (h.to_ascii_lowercase(), i))
        .collect();

    let c_id = ["sample_id", "genome_id", "id"]
        .iter()
        .find_map(|k| col_map.get(*k).copied())
        .with_context(|| {
            format!(
                "{}: fasta manifest needs a sample_id (or genome_id/id) column; got {:?}",
                path.display(),
                headers
            )
        })?;
    let c_path = [
        "fasta_path",
        "contigs_path",
        "assembly_path",
        "fasta",
        "path",
    ]
    .iter()
    .find_map(|k| col_map.get(*k).copied())
    .with_context(|| {
        format!(
            "{}: fasta manifest needs a fasta_path (or path/assembly_path/contigs_path/fasta) column; got {:?}",
            path.display(),
            headers
        )
    })?;

    let mut map = HashMap::new();
    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let sid = cols
            .get(c_id)
            .with_context(|| format!("{}:{line_no}: missing sample_id cell", path.display()))?
            .trim()
            .to_string();
        let p = cols
            .get(c_path)
            .with_context(|| format!("{}:{line_no}: missing fasta path cell", path.display()))?
            .trim();
        ensure!(
            !sid.is_empty() && !p.is_empty(),
            "{}:{line_no}: empty sample_id or fasta path",
            path.display()
        );
        if map.insert(sid.clone(), PathBuf::from(p)).is_some() {
            bail!(
                "{}:{line_no}: duplicate sample_id {sid:?} in fasta manifest",
                path.display()
            );
        }
    }
    Ok(map)
}

fn read_concept_features_tsv(path: &Path) -> Result<Vec<Feature>> {
    let mut reader = open_maybe_gz(path)?;
    let mut header_line = String::new();
    let nread = reader.read_line(&mut header_line)?;
    ensure!(nread > 0, "{}: empty concept features.tsv", path.display());
    let headers: Vec<String> = header_line
        .trim_end_matches(['\r', '\n'])
        .split('\t')
        .map(|h| h.trim().to_string())
        .collect();
    let col_map: HashMap<&str, usize> = headers
        .iter()
        .enumerate()
        .map(|(i, h)| (h.as_str(), i))
        .collect();

    let c_idx = col_map
        .get("feature_idx")
        .copied()
        .with_context(|| format!("{}: missing feature_idx column", path.display()))?;
    let c_name = col_map
        .get("name")
        .copied()
        .with_context(|| format!("{}: missing name column", path.display()))?;
    let c_unit = col_map.get("unit_name").copied();
    let c_vc = col_map.get("variant_class").copied();
    let c_aa = col_map.get("aa_state").copied();

    let mut feats: Vec<Feature> = Vec::new();
    let mut line = String::new();
    let mut line_no = 1usize;
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let feature_idx: usize = cols
            .get(c_idx)
            .with_context(|| format!("{}:{line_no}: missing feature_idx", path.display()))?
            .trim()
            .parse()
            .with_context(|| format!("{}:{line_no}: invalid feature_idx", path.display()))?;
        let name = cols
            .get(c_name)
            .with_context(|| format!("{}:{line_no}: missing name", path.display()))?
            .trim()
            .to_string();
        let unit_name = c_unit
            .and_then(|c| cols.get(c))
            .map_or_else(|| "NA".to_string(), |s| s.trim().to_string());
        let variant_class = c_vc
            .and_then(|c| cols.get(c))
            .map_or_else(|| "amr".to_string(), |s| s.trim().to_string());
        let aa_state = c_aa
            .and_then(|c| cols.get(c))
            .map_or_else(|| "NA".to_string(), |s| s.trim().to_string());
        feats.push(Feature {
            feature_idx,
            name,
            block: FeatureBlock::Concept,
            unit_name,
            variant_class,
            aa_state,
        });
    }
    feats.sort_unstable_by_key(|f| f.feature_idx);
    for (expected, f) in feats.iter().enumerate() {
        ensure!(
            f.feature_idx == expected,
            "{}: concept feature_idx must be contiguous 0..{} (got {} at position {expected})",
            path.display(),
            feats.len(),
            f.feature_idx
        );
    }
    Ok(feats)
}

fn read_concept_coo(
    path: &Path,
    concept_rows: usize,
    n_samples: usize,
) -> Result<Vec<(usize, usize)>> {
    let mut reader = open_maybe_gz(path)?;
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut first_data_seen = false;
    let mut entries = Vec::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_no += 1;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let Some(f_str) = parts.next() else {
            continue;
        };
        let Some(s_str) = parts.next() else {
            bail!("{}:{line_no}: expected two fields", path.display());
        };
        let f_idx: usize = match f_str.parse() {
            Ok(v) => v,
            Err(_) if !first_data_seen => {
                first_data_seen = true;
                continue;
            }
            Err(e) => bail!(
                "{}:{line_no}: invalid feature_idx {:?}: {e}",
                path.display(),
                f_str
            ),
        };
        first_data_seen = true;
        let s_idx: usize = s_str.parse().with_context(|| {
            format!("{}:{line_no}: invalid sample_idx {s_str:?}", path.display())
        })?;
        ensure!(
            f_idx < concept_rows,
            "{}:{line_no}: concept feature_idx {f_idx} >= concept_rows {concept_rows}",
            path.display()
        );
        ensure!(
            s_idx < n_samples,
            "{}:{line_no}: sample_idx {s_idx} >= n_samples {n_samples}",
            path.display()
        );
        entries.push((f_idx, s_idx));
    }
    entries.sort_unstable();
    entries.dedup();
    Ok(entries)
}
