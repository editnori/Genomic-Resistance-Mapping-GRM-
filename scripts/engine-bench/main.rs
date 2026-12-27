//! Standalone multi-cohort real-data benchmark for GRM's experimental
//! prediction-engine modules (`elastic_net`, `combiner`, `late_fusion`,
//! `mic_aft_hetero` vs `mic_aft_linear`).
//!
//! Strictly fail-closed file contract:
//! - Requires explicit non-empty inputs (or `--self-test`), refuses repeated
//!   flags, refuses identical paths for both report roles, refuses unpaired
//!   ancillary arguments, and refuses any `--out-json` aliasing an input file
//!   or clobbering a pre-existing output file.
//! - Enforces Revision 14 report schema (`schema == 2`, `evaluation.revision == 14`),
//!   canonical producer dataset identity (`id == "{species_slug}__{slug(antibiotic)}"`),
//!   declared role/species binding, mandatory `counts.samples`, `counts.k`, and
//!   `features` array (with required non-null unique `u32` feature IDs in source
//!   order), exact producer Schema-2 little-endian `u64`-word bitset length
//!   (`8 * ceil(n / 64)`) with zero trailing pad bits, unique genome IDs, catalog
//!   names, split schemes, and learner names, Revision 14 unavailable-split
//!   encoding (integer `folds`, omitted or explicit empty `test_fold`, and
//!   explicit empty `learners: []`), strict LF-separated unpadded `"0"`/`"1"`
//!   binary cells (rejecting CR and blank data rows, permitting an optional
//!   final LF), non-empty unpadded indicator column names, pre-index row-count
//!   checks, and a JSON positional order receipt (`--ecoli-order-receipt`)
//!   binding the indicator file's exact SHA-256 to the report's ordered
//!   sample-ID SHA-256.
//! - Emits a versioned `source_manifest` (`grm-engine-bench-v1`) with SHA-256
//!   digests, verified `order_binding`, ordered catalog/feature/split-column
//!   identities, dynamic column-derived panel labels, and explicit omission
//!   reasons.

use anyhow::{Context, Result, bail, ensure};
use grm::bits::{BitMatrix, Bits};
use grm::curate::Censor;
use grm::learn::combiner::{
    SimplexCombiner, SimplexConfig, StackConfig, StackedLogisticCombiner, clipped_log_loss,
};
use grm::learn::elastic_net::{self, ElasticNetConfig};
use grm::learn::eval::SplitResult;
use grm::learn::gbt::{self, GbtParams, Objective};
use grm::learn::lasso;
use grm::learn::late_fusion;
use grm::learn::mic_aft_hetero;
use grm::learn::mic_aft_linear::{self, AFT_LINEAR_LAMBDAS};
use grm::learn::scm;
use grm::learn::tie::TieRule;
use grm::learn::tree::{self, TreeParams};
use grm::learn::{
    binary_metrics, fold_masks, grouped_folds, screen, stratified_folds, train_prevalence,
    training_candidates, training_folds, tuning_holdout, validate_folds,
};
use serde::Serialize;
use serde_json::Value;
use std::collections::{HashMap, HashSet};
use std::fs::OpenOptions;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

const BENCH_FORMAT: &str = "grm-engine-bench-v1";
const ORDER_RECEIPT_FORMAT: &str = "grm-positional-order-receipt-v1";
const EXPECTED_REPORT_SCHEMA: u64 = 2;
const EXPECTED_EVAL_REVISION: u64 = 14;
const HOMO_SIGMAS: [f64; 5] = [0.25, 0.5, 1.0, 1.5, 2.5];
static TMP_SEQ: AtomicU64 = AtomicU64::new(1);

fn is_lower_hex64(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

// Minimal pure-Rust SHA-256 (FIPS 180-4) for self-contained source manifests
// without extra link dependencies.
fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut msg = data.to_vec();
    msg.push(0x80);
    while (msg.len() % 64) != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    let (chunks, _) = msg.as_chunks::<64>();
    for chunk in chunks {
        let mut w = [0u32; 64];
        let (words, _) = chunk.as_chunks::<4>();
        for (i, &b) in words.iter().enumerate() {
            w[i] = u32::from_be_bytes(b);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (hv, v) in h.iter_mut().zip([a, b, c, d, e, f, g, hh]) {
            *hv = hv.wrapping_add(v);
        }
    }
    let mut out = String::with_capacity(64);
    for word in h {
        out.push_str(&format!("{word:08x}"));
    }
    out
}

#[derive(Default, Debug)]
struct Args {
    ecoli_report: Option<PathBuf>,
    ecoli_indicators: Option<PathBuf>,
    ecoli_labels: Option<PathBuf>,
    ecoli_order_receipt: Option<PathBuf>,
    kpneu_report: Option<PathBuf>,
    out_json: Option<PathBuf>,
    self_test: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ReportRole {
    Ecoli,
    Kpneu,
}

impl ReportRole {
    fn role_name(self) -> &'static str {
        match self {
            ReportRole::Ecoli => "ecoli_report",
            ReportRole::Kpneu => "kpneu_report",
        }
    }

    fn expected_species_slug(self) -> &'static str {
        match self {
            ReportRole::Ecoli => "escherichia_coli",
            ReportRole::Kpneu => "klebsiella_pneumoniae",
        }
    }
}

fn normalize_path(p: &Path) -> PathBuf {
    if let Ok(c) = std::fs::canonicalize(p) {
        return c;
    }
    if let (Some(parent), Some(name)) = (p.parent(), p.file_name()) {
        let base = if parent.as_os_str().is_empty() {
            Path::new(".")
        } else {
            parent
        };
        if let Ok(cp) = std::fs::canonicalize(base) {
            return cp.join(name);
        }
    }
    p.to_path_buf()
}

fn parse_args_from<I: IntoIterator<Item = String>>(iter: I) -> Result<Args> {
    let mut a = Args::default();
    let mut seen: HashSet<String> = HashSet::new();
    let mut it = iter.into_iter();
    while let Some(flag) = it.next() {
        ensure!(seen.insert(flag.clone()), "repeated flag: {flag}");
        if flag == "--self-test" {
            a.self_test = true;
            continue;
        }
        let val = it
            .next()
            .with_context(|| format!("missing value for {flag}"))?;
        ensure!(!val.is_empty(), "empty value for {flag}");
        match flag.as_str() {
            "--ecoli-report" => a.ecoli_report = Some(PathBuf::from(val)),
            "--ecoli-indicators" => a.ecoli_indicators = Some(PathBuf::from(val)),
            "--ecoli-labels" => a.ecoli_labels = Some(PathBuf::from(val)),
            "--ecoli-order-receipt" => a.ecoli_order_receipt = Some(PathBuf::from(val)),
            "--kpneu-report" => a.kpneu_report = Some(PathBuf::from(val)),
            "--out-json" => a.out_json = Some(PathBuf::from(val)),
            other => bail!("unknown flag: {other}"),
        }
    }
    if a.self_test {
        ensure!(
            a.ecoli_report.is_none()
                && a.ecoli_indicators.is_none()
                && a.ecoli_labels.is_none()
                && a.ecoli_order_receipt.is_none()
                && a.kpneu_report.is_none()
                && a.out_json.is_none(),
            "--self-test cannot be combined with input or output flags"
        );
        return Ok(a);
    }
    ensure!(
        a.ecoli_report.is_some() || a.kpneu_report.is_some(),
        "at least one of --ecoli-report or --kpneu-report is required"
    );
    if let (Some(ep), Some(kp)) = (&a.ecoli_report, &a.kpneu_report) {
        ensure!(
            normalize_path(ep) != normalize_path(kp),
            "--ecoli-report and --kpneu-report cannot reference the same path"
        );
    }
    let any_ancillary =
        a.ecoli_indicators.is_some() || a.ecoli_labels.is_some() || a.ecoli_order_receipt.is_some();
    if any_ancillary {
        ensure!(
            a.ecoli_report.is_some()
                && a.ecoli_indicators.is_some()
                && a.ecoli_labels.is_some()
                && a.ecoli_order_receipt.is_some(),
            "--ecoli-indicators, --ecoli-labels, and --ecoli-order-receipt must all be supplied together with --ecoli-report"
        );
    }
    if let Some(ref out_p) = a.out_json {
        let norm_out = normalize_path(out_p);
        for inp in [
            a.ecoli_report.as_ref(),
            a.ecoli_indicators.as_ref(),
            a.ecoli_labels.as_ref(),
            a.ecoli_order_receipt.as_ref(),
            a.kpneu_report.as_ref(),
        ]
        .into_iter()
        .flatten()
        {
            ensure!(
                norm_out != normalize_path(inp),
                "--out-json cannot alias an input path"
            );
        }
    }
    Ok(a)
}

fn decode_base64_strict(input: &str) -> Result<Vec<u8>> {
    let clean: Vec<u8> = input
        .bytes()
        .filter(|b| !matches!(b, b'\n' | b'\r' | b' ' | b'\t'))
        .collect();
    ensure!(
        !clean.is_empty() && clean.len().is_multiple_of(4),
        "invalid base64 length"
    );
    let mut out = Vec::with_capacity((clean.len() / 4) * 3);
    let (chunks, _) = clean.as_chunks::<4>();
    for (ci, chunk) in chunks.iter().enumerate() {
        let is_last = (ci + 1) * 4 == clean.len();
        let decode_byte = |b: u8| -> Result<u8> {
            match b {
                b'A'..=b'Z' => Ok(b - b'A'),
                b'a'..=b'z' => Ok(b - b'a' + 26),
                b'0'..=b'9' => Ok(b - b'0' + 52),
                b'+' => Ok(62),
                b'/' => Ok(63),
                _ => bail!("invalid base64 character"),
            }
        };
        let a = decode_byte(chunk[0])?;
        let b = decode_byte(chunk[1])?;
        if chunk[2] == b'=' {
            ensure!(is_last && chunk[3] == b'=', "invalid base64 padding");
            ensure!((b & 0x0f) == 0, "non-zero base64 padding bits");
            out.push((a << 2) | (b >> 4));
        } else if chunk[3] == b'=' {
            ensure!(is_last, "invalid base64 padding");
            let c = decode_byte(chunk[2])?;
            ensure!((c & 0x03) == 0, "non-zero base64 padding bits");
            out.push((a << 2) | (b >> 4));
            out.push((b << 4) | (c >> 2));
        } else {
            let c = decode_byte(chunk[2])?;
            let d = decode_byte(chunk[3])?;
            out.push((a << 2) | (b >> 4));
            out.push((b << 4) | (c >> 2));
            out.push((c << 6) | d);
        }
    }
    Ok(out)
}

#[derive(Serialize)]
struct SplitColumnRecord {
    scheme: String,
    learners: Vec<String>,
}

#[derive(Serialize)]
struct OrderBindingRecord {
    format: &'static str,
    receipt_sha256: String,
    indicators_sha256: String,
    sample_order_sha256: String,
}

#[derive(Serialize)]
struct SourceInputRecord {
    role: String,
    dataset_id: String,
    species_slug: String,
    antibiotic: String,
    bytes: usize,
    sha256: String,
    column_names: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    feature_names: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    split_columns: Vec<SplitColumnRecord>,
}

#[derive(Serialize)]
struct OmittedRecord {
    cohort: String,
    item: String,
    reason: String,
}

#[derive(Serialize)]
struct SourceManifest {
    format: &'static str,
    inputs: Vec<SourceInputRecord>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    order_binding: Option<OrderBindingRecord>,
    omitted: Vec<OmittedRecord>,
}

struct ReportCohort {
    id: String,
    species_slug: String,
    antibiotic: String,
    k: u32,
    n: usize,
    y: Bits,
    lineages: Vec<u32>,
    n_lineages: usize,
    catalog_x: BitMatrix,
    catalog_names: Vec<String>,
    kmer_x: BitMatrix,
    kmer_x_fold_independent: bool,
    feature_names: Vec<String>,
    catalog_resistant: Vec<bool>,
    sample_ids: Vec<String>,
    mic_values: Vec<Option<(f64, Censor)>>,
    breakpoint_r_above: Option<i32>,
    splits: Vec<StoredSplit>,
    omitted_splits: Vec<OmittedRecord>,
    file_bytes: usize,
    file_sha256: String,
}

struct StoredSplit {
    scheme: String,
    folds: usize,
    learners: Vec<(String, Vec<f64>)>,
}

/// Canonical slug matching `src/curate.rs:566-576`.
fn canonical_slug(text: &str) -> String {
    text.to_lowercase()
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect::<String>()
        .split('_')
        .filter(|s| !s.is_empty())
        .collect::<Vec<_>>()
        .join("_")
}

fn load_report(path: &Path, role: ReportRole) -> Result<ReportCohort> {
    let raw_bytes =
        std::fs::read(path).with_context(|| format!("read report {}", path.display()))?;
    let file_bytes = raw_bytes.len();
    let file_sha256 = sha256_hex(&raw_bytes);
    let text = String::from_utf8(raw_bytes).context("report must be valid UTF-8")?;
    let v: Value = serde_json::from_str(&text).context("parse report JSON")?;
    ensure!(v.is_object(), "report root must be a JSON object");

    let schema = v["schema"].as_u64().context("missing integer schema")?;
    ensure!(
        schema == EXPECTED_REPORT_SCHEMA,
        "unsupported report schema {schema} (expected {EXPECTED_REPORT_SCHEMA})"
    );
    let eval_rev = v["evaluation"]["revision"]
        .as_u64()
        .context("missing evaluation.revision")?;
    ensure!(
        eval_rev == EXPECTED_EVAL_REVISION,
        "unsupported evaluation.revision {eval_rev} (expected {EXPECTED_EVAL_REVISION})"
    );
    let id = v["id"]
        .as_str()
        .filter(|s| !s.trim().is_empty())
        .context("missing non-empty report id")?
        .to_string();
    let species_slug = v["species_slug"]
        .as_str()
        .filter(|s| !s.trim().is_empty())
        .context("missing non-empty report species_slug")?
        .to_string();
    let antibiotic = v["antibiotic"]
        .as_str()
        .filter(|s| !s.trim().is_empty())
        .context("missing non-empty report antibiotic")?
        .to_string();
    ensure!(
        species_slug == role.expected_species_slug(),
        "report species_slug does not match requested role {}",
        role.role_name()
    );
    let antibiotic_slug = canonical_slug(&antibiotic);
    ensure!(
        !antibiotic_slug.is_empty(),
        "report antibiotic must yield a non-empty canonical slug"
    );
    let expected_id = format!("{species_slug}__{antibiotic_slug}");
    ensure!(
        id == expected_id,
        "report id {:?} does not match canonical producer identity {:?}",
        id,
        expected_id
    );

    let samples = v["samples"].as_array().context("missing samples array")?;
    let n = samples.len();
    ensure!(n > 0, "report samples array must be non-empty");
    let counts_obj = v["counts"].as_object().context("missing counts object")?;
    let cnt = counts_obj
        .get("samples")
        .and_then(Value::as_u64)
        .context("missing integer counts.samples")?;
    ensure!(
        cnt as usize == n,
        "counts.samples ({cnt}) != samples.len() ({n})"
    );
    let k_u64 = counts_obj
        .get("k")
        .and_then(Value::as_u64)
        .context("missing positive integer counts.k")?;
    let k = u32::try_from(k_u64).context("counts.k overflows u32")?;
    ensure!(k >= 1, "counts.k must be >= 1 (got {k})");

    let catalog_arr = v["catalog_groups"]
        .as_array()
        .context("missing catalog_groups array")?;
    let mut catalog_names = Vec::with_capacity(catalog_arr.len());
    let mut seen_catalog = HashSet::with_capacity(catalog_arr.len());
    for (ci, g) in catalog_arr.iter().enumerate() {
        let gname = g
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("catalog_groups[{ci}] must be non-empty string"))?;
        ensure!(
            seen_catalog.insert(gname.to_string()),
            "duplicate entry in catalog_groups at index {ci}"
        );
        catalog_names.push(gname.to_string());
    }
    let n_groups = catalog_names.len();

    let mut y = Bits::zeros(n);
    let mut lineages = Vec::with_capacity(n);
    let mut catalog_resistant = Vec::with_capacity(n);
    let mut sample_ids = Vec::with_capacity(n);
    let mut seen_ids = HashSet::with_capacity(n);
    let mut mic_values = Vec::with_capacity(n);
    let mut cat_rows: Vec<Bits> = (0..n_groups).map(|_| Bits::zeros(n)).collect();

    for (i, s) in samples.iter().enumerate() {
        let sid = s["id"]
            .as_str()
            .filter(|x| !x.trim().is_empty())
            .with_context(|| format!("sample {i} missing non-empty id"))?;
        ensure!(
            seen_ids.insert(sid.to_string()),
            "duplicate sample id in report at index {i}"
        );
        sample_ids.push(sid.to_string());
        if s["resistant"]
            .as_bool()
            .with_context(|| format!("sample {i} missing boolean resistant"))?
        {
            y.insert(i);
        }
        let lin = s["lineage"]
            .as_u64()
            .with_context(|| format!("sample {i} missing integer lineage"))?;
        lineages.push(u32::try_from(lin).context("lineage overflows u32")?);
        catalog_resistant.push(
            s["catalog_resistant"]
                .as_bool()
                .with_context(|| format!("sample {i} missing boolean catalog_resistant"))?,
        );
        let grp_arr = s["groups"]
            .as_array()
            .with_context(|| format!("sample {i} missing groups array"))?;
        for g in grp_arr {
            let idx = g.as_u64().context("group index must be integer")? as usize;
            ensure!(idx < n_groups, "sample {i} group index {idx} out of range");
            cat_rows[idx].insert(i);
        }
        let mic = if s["mic"].is_null() || s.get("mic").is_none() {
            None
        } else {
            ensure!(
                s["mic"].is_object(),
                "sample {i} mic must be object or null"
            );
            let log2 = s["mic"]["log2"]
                .as_f64()
                .filter(|x| x.is_finite())
                .context("mic.log2 must be finite number")?;
            let censor = match s["mic"]["censor"].as_str().context("mic.censor")? {
                "AtMost" => Censor::AtMost,
                "Above" => Censor::Above,
                "Exact" => Censor::Exact,
                _ => bail!("sample {i} mic.censor has invalid value"),
            };
            Some((log2, censor))
        };
        mic_values.push(mic);
    }

    let mut catalog_x = BitMatrix::with_cols(n);
    for r in &cat_rows {
        catalog_x.push_row(r.words());
    }

    // Producer Schema 2 (`src/analysis.rs:218-222,311-313,892-897`) flattens
    // `FeatureNote` (`src/annotate.rs:60-62`, required `u32` feature ID) and
    // serializes whole little-endian u64 words: exact decoded byte length is
    // 8 * ceil(n/64).
    let expected_word_bytes = n.div_ceil(64) * 8;
    let feats = v["features"].as_array().context("missing features array")?;
    let mut kmer_x = BitMatrix::with_cols(n);
    let mut feature_names = Vec::with_capacity(feats.len());
    let mut seen_features = HashSet::with_capacity(feats.len());
    for (fi, f) in feats.iter().enumerate() {
        ensure!(f.is_object(), "features[{fi}] must be a JSON object");
        let fid_u64 = f
            .get("feature")
            .and_then(Value::as_u64)
            .with_context(|| format!("features[{fi}] missing non-null unsigned integer feature"))?;
        let fid = u32::try_from(fid_u64)
            .with_context(|| format!("features[{fi}].feature ({fid_u64}) overflows u32"))?;
        let fname = format!("feature_{fid}");
        ensure!(
            seen_features.insert(fname.clone()),
            "duplicate feature identity {fname} at features[{fi}]"
        );
        feature_names.push(fname);
        let b64 = f["bits"]
            .as_str()
            .with_context(|| format!("features[{fi}] missing string bits"))?;
        let raw =
            decode_base64_strict(b64).with_context(|| format!("features[{fi}] invalid base64"))?;
        ensure!(
            raw.len() == expected_word_bytes,
            "features[{fi}] bit buffer length {} != Schema-2 producer u64-word length {expected_word_bytes} for n={n}",
            raw.len()
        );
        // Verify every trailing padding bit past sample index n is zero.
        for bit_pos in n..(raw.len() * 8) {
            let b = raw[bit_pos / 8];
            ensure!(
                ((b >> (bit_pos % 8)) & 1) == 0,
                "features[{fi}] has non-zero trailing bit at index {bit_pos}"
            );
        }
        let mut row = Bits::zeros(n);
        for i in 0..n {
            if ((raw[i / 8] >> (i % 8)) & 1) != 0 {
                row.insert(i);
            }
        }
        kmer_x.push_row(row.words());
    }

    let mut splits = Vec::new();
    let mut omitted_splits = Vec::new();
    let mut seen_schemes = HashSet::new();
    let sp_arr = v["splits"].as_array().context("missing splits array")?;
    for (si, sp) in sp_arr.iter().enumerate() {
        ensure!(sp.is_object(), "splits[{si}] must be a JSON object");
        let scheme = sp["scheme"]
            .as_str()
            .filter(|s| !s.trim().is_empty())
            .with_context(|| format!("splits[{si}] missing non-empty scheme"))?
            .to_string();
        ensure!(
            seen_schemes.insert(scheme.clone()),
            "duplicate split scheme at splits[{si}]"
        );
        if let Some(unavail_val) = sp.get("unavailable_reason")
            && !unavail_val.is_null()
        {
            let reason = unavail_val
                .as_str()
                .filter(|s| !s.trim().is_empty())
                .with_context(|| {
                    format!("splits[{si}].unavailable_reason must be non-empty string")
                })?;
            // Producer (`src/learn/eval.rs:270-281,1212-1220`) emits an integer
            // `folds`, omits `test_fold` when empty (`skip_serializing_if = "Vec::is_empty"`),
            // and always emits explicit empty `learners: []`. Accept omitted `test_fold`
            // (actual rev14 wire form) or explicit empty `test_fold: []` (compatibility),
            // while rejecting null, malformed, or non-empty arrays.
            let _unavail_folds = sp
                .get("folds")
                .and_then(Value::as_u64)
                .with_context(|| format!("splits[{si}] unavailable split missing integer folds"))?;
            if let Some(tf_val) = sp.get("test_fold") {
                let tf_arr = tf_val.as_array().with_context(|| {
                    format!("splits[{si}] unavailable split test_fold must be an empty array when present")
                })?;
                ensure!(
                    tf_arr.is_empty(),
                    "splits[{si}] marked unavailable but has non-empty test_fold"
                );
            }
            let lr_arr = sp
                .get("learners")
                .and_then(Value::as_array)
                .with_context(|| {
                    format!("splits[{si}] unavailable split missing learners array")
                })?;
            ensure!(
                lr_arr.is_empty(),
                "splits[{si}] marked unavailable but has non-empty learners"
            );
            omitted_splits.push(OmittedRecord {
                cohort: id.clone(),
                item: format!("split:{scheme}"),
                reason: reason.to_string(),
            });
            continue;
        }
        let folds = sp["folds"]
            .as_u64()
            .with_context(|| format!("splits[{si}] missing integer folds"))?
            as usize;
        ensure!(folds >= 2, "splits[{si}] folds ({folds}) < 2");
        let tf_arr = sp["test_fold"]
            .as_array()
            .with_context(|| format!("splits[{si}] missing test_fold array"))?;
        ensure!(
            tf_arr.len() == n,
            "splits[{si}] test_fold length ({}) != n ({n})",
            tf_arr.len()
        );
        for (idx, val) in tf_arr.iter().enumerate() {
            let f_id = val
                .as_u64()
                .with_context(|| format!("splits[{si}].test_fold[{idx}] must be integer"))?
                as usize;
            ensure!(
                f_id < folds,
                "splits[{si}].test_fold[{idx}]={f_id} out of range 0..{folds}"
            );
        }
        let larr = sp["learners"]
            .as_array()
            .with_context(|| format!("splits[{si}] missing learners array"))?;
        ensure!(!larr.is_empty(), "splits[{si}].learners must be non-empty");
        let mut learners = Vec::with_capacity(larr.len());
        let mut seen_learners = HashSet::with_capacity(larr.len());
        for (li, lr) in larr.iter().enumerate() {
            ensure!(
                lr.is_object(),
                "splits[{si}].learners[{li}] must be a JSON object"
            );
            let name = lr["learner"]
                .as_str()
                .filter(|s| !s.trim().is_empty())
                .with_context(|| {
                    format!("splits[{si}].learners[{li}] missing non-empty learner name")
                })?
                .to_string();
            ensure!(
                seen_learners.insert(name.clone()),
                "duplicate learner in splits[{si}].learners[{li}]"
            );
            let sc = lr["scores"]
                .as_array()
                .with_context(|| format!("splits[{si}].learners[{li}] missing scores array"))?;
            ensure!(
                sc.len() == n,
                "splits[{si}].learners[{li}] scores length ({}) != n ({n})",
                sc.len()
            );
            let mut vals = Vec::with_capacity(n);
            for (idx, x) in sc.iter().enumerate() {
                let fx = x.as_f64().filter(|v| v.is_finite()).with_context(|| {
                    format!("splits[{si}].learners[{li}].scores[{idx}] must be finite number")
                })?;
                vals.push(fx);
            }
            learners.push((name, vals));
        }
        splits.push(StoredSplit {
            scheme,
            folds,
            learners,
        });
    }

    let n_lineages = lineages.iter().copied().collect::<HashSet<_>>().len();
    let breakpoint_r_above = if v["breakpoint"].is_null() || v.get("breakpoint").is_none() {
        None
    } else {
        let bp = v["breakpoint"]["r_above"]
            .as_i64()
            .context("breakpoint.r_above must be integer")?;
        Some(i32::try_from(bp).context("breakpoint.r_above overflows i32")?)
    };

    Ok(ReportCohort {
        id,
        species_slug,
        antibiotic,
        k,
        n,
        y,
        lineages,
        n_lineages,
        catalog_x,
        catalog_names,
        kmer_x,
        kmer_x_fold_independent: false,
        feature_names,
        catalog_resistant,
        sample_ids,
        mic_values,
        breakpoint_r_above,
        splits,
        omitted_splits,
        file_bytes,
        file_sha256,
    })
}

fn load_order_receipt(path: &Path) -> Result<(OrderBindingRecord, usize)> {
    let raw =
        std::fs::read(path).with_context(|| format!("read order receipt {}", path.display()))?;
    let bytes = raw.len();
    let receipt_sha256 = sha256_hex(&raw);
    let text = String::from_utf8(raw).context("order receipt must be valid UTF-8")?;
    let v: Value = serde_json::from_str(&text).context("parse order receipt JSON")?;
    let obj = v
        .as_object()
        .context("order receipt root must be a JSON object")?;
    ensure!(
        obj.len() == 3
            && obj.contains_key("format")
            && obj.contains_key("indicators_sha256")
            && obj.contains_key("sample_order_sha256"),
        "order receipt must contain exactly keys: format, indicators_sha256, sample_order_sha256"
    );
    let fmt = obj["format"]
        .as_str()
        .context("order receipt format must be string")?;
    ensure!(
        fmt == ORDER_RECEIPT_FORMAT,
        "unsupported order receipt format (expected {ORDER_RECEIPT_FORMAT})"
    );
    let ind_sha = obj["indicators_sha256"]
        .as_str()
        .filter(|s| is_lower_hex64(s))
        .context("order receipt indicators_sha256 must be 64 lowercase hex characters")?
        .to_string();
    let order_sha = obj["sample_order_sha256"]
        .as_str()
        .filter(|s| is_lower_hex64(s))
        .context("order receipt sample_order_sha256 must be 64 lowercase hex characters")?
        .to_string();
    Ok((
        OrderBindingRecord {
            format: ORDER_RECEIPT_FORMAT,
            receipt_sha256,
            indicators_sha256: ind_sha,
            sample_order_sha256: order_sha,
        },
        bytes,
    ))
}

struct EcoliIndicatorsLoaded {
    x_pure: BitMatrix,
    x_all: BitMatrix,
    has_rule_col: bool,
    ind_rec: SourceInputRecord,
    lbl_rec: SourceInputRecord,
    receipt_rec: SourceInputRecord,
    order_binding: OrderBindingRecord,
}

fn load_ecoli_indicators(
    cohort: &ReportCohort,
    ind_path: &Path,
    lbl_path: &Path,
    receipt_path: &Path,
) -> Result<EcoliIndicatorsLoaded> {
    // 1. Load order receipt binding indicator file bytes to report sample-ID order.
    let (order_binding, receipt_bytes) = load_order_receipt(receipt_path)?;

    let mut order_buf = String::new();
    for sid in &cohort.sample_ids {
        order_buf.push_str(sid);
        order_buf.push('\n');
    }
    let actual_order_sha = sha256_hex(order_buf.as_bytes());
    ensure!(
        actual_order_sha == order_binding.sample_order_sha256,
        "order receipt sample_order_sha256 does not match report sample sequence"
    );

    // 2. Load labels strictly: reject duplicate IDs, malformed columns, or label mismatches.
    let lbl_bytes = std::fs::read(lbl_path).context("read labels file")?;
    let lbl_sha = sha256_hex(&lbl_bytes);
    let lbl_text = String::from_utf8(lbl_bytes).context("labels file must be UTF-8")?;
    let mut lbl_by_id = HashMap::new();
    for (line_no, line) in lbl_text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        ensure!(
            cols.len() == 2,
            "labels line {} must have exactly 2 tab-separated columns",
            line_no + 1
        );
        let id = cols[0].trim();
        ensure!(!id.is_empty(), "labels line {} has empty id", line_no + 1);
        let res = match cols[1].trim() {
            "R" => true,
            "S" => false,
            _ => bail!("labels line {} has invalid call value", line_no + 1),
        };
        ensure!(
            lbl_by_id.insert(id.to_string(), res).is_none(),
            "duplicate genome id in labels file at line {}",
            line_no + 1
        );
    }
    ensure!(
        lbl_by_id.len() == cohort.n,
        "labels unique count ({}) != cohort size ({})",
        lbl_by_id.len(),
        cohort.n
    );
    for (i, sid) in cohort.sample_ids.iter().enumerate() {
        let exp = lbl_by_id
            .get(sid)
            .copied()
            .with_context(|| format!("cohort sample at row {i} missing from labels file"))?;
        ensure!(
            cohort.y.contains(i) == exp,
            "label mismatch between report and labels file at row {i}"
        );
    }

    // 3. Load positional indicators strictly: verify exact SHA-256 against order receipt,
    //    non-empty unique column names, pre-check row count, strict "0"/"1" cells.
    let ind_bytes = std::fs::read(ind_path).context("read indicators file")?;
    let ind_sha = sha256_hex(&ind_bytes);
    ensure!(
        ind_sha == order_binding.indicators_sha256,
        "order receipt indicators_sha256 does not match indicators file bytes"
    );
    let ind_text = String::from_utf8(ind_bytes).context("indicators file must be UTF-8")?;
    ensure!(
        !ind_text.contains('\r'),
        "indicators file must use LF line endings without CR"
    );
    let ind_body = ind_text.strip_suffix('\n').unwrap_or(&ind_text);
    ensure!(!ind_body.is_empty(), "indicators file must not be empty");
    let mut lines = ind_body.split('\n');
    let header_line = lines.next().context("indicators file missing header")?;
    ensure!(
        !header_line.is_empty(),
        "indicators header line must not be empty"
    );
    let header: Vec<String> = header_line.split('\t').map(str::to_string).collect();
    let p = header.len();
    ensure!(p > 0, "indicators header must be non-empty");
    let mut unique_cols = HashSet::with_capacity(p);
    for (ci, col) in header.iter().enumerate() {
        ensure!(
            !col.is_empty() && col == col.trim(),
            "indicators header column {ci} must be non-empty without surrounding whitespace"
        );
        ensure!(
            unique_cols.insert(col.as_str()),
            "indicators header contains duplicate column at index {ci}"
        );
    }

    let rule_col = header.iter().position(|h| h == "rule call");
    let mut rows: Vec<Bits> = (0..p).map(|_| Bits::zeros(cohort.n)).collect();
    let mut idx = 0usize;
    for line in lines {
        ensure!(
            !line.is_empty(),
            "indicators file contains unexpected blank row at data index {idx}"
        );
        ensure!(
            idx < cohort.n,
            "indicators file has excess rows beyond cohort size {}",
            cohort.n
        );
        let vals: Vec<&str> = line.split('\t').collect();
        ensure!(
            vals.len() == p,
            "indicators row {idx} width {} != header width {p}",
            vals.len()
        );
        for (f, &v) in vals.iter().enumerate() {
            match v {
                "1" => rows[f].insert(idx),
                "0" => {}
                _ => bail!(
                    "indicators row {idx} col {f} has invalid non-strict binary cell value {v:?}"
                ),
            }
        }
        if let Some(rc) = rule_col {
            ensure!(
                rows[rc].contains(idx) == cohort.catalog_resistant[idx],
                "rule call alignment mismatch at row {idx}"
            );
        }
        idx += 1;
    }
    ensure!(
        idx == cohort.n,
        "indicators row count ({idx}) != cohort size ({})",
        cohort.n
    );

    let mut x_all = BitMatrix::with_cols(cohort.n);
    let mut x_pure = BitMatrix::with_cols(cohort.n);
    for (f, r) in rows.iter().enumerate() {
        x_all.push_row(r.words());
        if Some(f) != rule_col {
            x_pure.push_row(r.words());
        }
    }

    let ind_rec = SourceInputRecord {
        role: "ecoli_indicators".to_string(),
        dataset_id: cohort.id.clone(),
        species_slug: cohort.species_slug.clone(),
        antibiotic: cohort.antibiotic.clone(),
        bytes: ind_text.len(),
        sha256: ind_sha,
        column_names: header,
        feature_names: Vec::new(),
        split_columns: Vec::new(),
    };
    let lbl_rec = SourceInputRecord {
        role: "ecoli_labels".to_string(),
        dataset_id: cohort.id.clone(),
        species_slug: cohort.species_slug.clone(),
        antibiotic: cohort.antibiotic.clone(),
        bytes: lbl_text.len(),
        sha256: lbl_sha,
        column_names: vec!["genome_id".to_string(), "label".to_string()],
        feature_names: Vec::new(),
        split_columns: Vec::new(),
    };
    let receipt_rec = SourceInputRecord {
        role: "ecoli_order_receipt".to_string(),
        dataset_id: cohort.id.clone(),
        species_slug: cohort.species_slug.clone(),
        antibiotic: cohort.antibiotic.clone(),
        bytes: receipt_bytes,
        sha256: order_binding.receipt_sha256.clone(),
        column_names: vec![
            "format".to_string(),
            "indicators_sha256".to_string(),
            "sample_order_sha256".to_string(),
        ],
        feature_names: Vec::new(),
        split_columns: Vec::new(),
    };
    Ok(EcoliIndicatorsLoaded {
        x_pure,
        x_all,
        has_rule_col: rule_col.is_some(),
        ind_rec,
        lbl_rec,
        receipt_rec,
        order_binding,
    })
}

#[derive(Serialize)]
struct BinaryRow {
    learner: String,
    balanced_accuracy: f64,
    sensitivity: f64,
    specificity: f64,
    vme: f64,
    me: f64,
    auroc: f64,
    auprc: f64,
    balanced_log_loss: f64,
    unweighted_log_loss: f64,
}

#[derive(Serialize)]
struct BinaryBench {
    cohort: String,
    panel: String,
    scheme: String,
    n: usize,
    p: usize,
    n_resistant: usize,
    elapsed_sec: f64,
    mean_simplex_weights: Vec<f64>,
    mean_stacked_coefs: Vec<f64>,
    rows: Vec<BinaryRow>,
}

fn summarize_probs(name: &str, probs: &[f64], y: &Bits, truth: &[bool]) -> BinaryRow {
    let all = Bits::ones(truth.len());
    let m = binary_metrics(truth, probs, 0.5, true);
    BinaryRow {
        learner: name.to_string(),
        balanced_accuracy: m.balanced_accuracy,
        sensitivity: m.sensitivity,
        specificity: m.specificity,
        vme: m.vme,
        me: m.me,
        auroc: m.auroc.unwrap_or(0.0),
        auprc: m.auprc.unwrap_or(0.0),
        balanced_log_loss: clipped_log_loss(probs, y, &all, 1e-6, true),
        unweighted_log_loss: clipped_log_loss(probs, y, &all, 1e-6, false),
    }
}

fn print_binary_table(b: &BinaryBench) {
    println!(
        "\n=== {} | {} | {} (n={}, p={}, R={}, {:.2}s) ===",
        b.cohort, b.panel, b.scheme, b.n, b.p, b.n_resistant, b.elapsed_sec
    );
    if !b.mean_simplex_weights.is_empty() {
        let sw: Vec<String> = b
            .mean_simplex_weights
            .iter()
            .map(|v| format!("{v:.3}"))
            .collect();
        let sc: Vec<String> = b
            .mean_stacked_coefs
            .iter()
            .map(|v| format!("{v:.3}"))
            .collect();
        println!("  Simplex weights: [{}]", sw.join(", "));
        println!("  Stacked coefs:   [{}]", sc.join(", "));
    }
    println!(
        "{:<22} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>8} | {:>8}",
        "Learner", "BalAcc", "Sens", "Spec", "VME", "ME", "AUROC", "AUPRC", "BalLogL", "UnwLogL"
    );
    println!("{}", "-".repeat(112));
    for r in &b.rows {
        println!(
            "{:<22} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>8.4} | {:>8.4}",
            r.learner,
            r.balanced_accuracy,
            r.sensitivity,
            r.specificity,
            r.vme,
            r.me,
            r.auroc,
            r.auprc,
            r.balanced_log_loss,
            r.unweighted_log_loss
        );
    }
}

fn fit_base_learners_on_train(
    x: &BitMatrix,
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    seed: u64,
) -> [Vec<f64>; 5] {
    let n = x.cols;
    let prev = train_prevalence(y, train);
    let (cx, _) = training_candidates(x, train, 3);
    let inner = training_folds(y, train, groups, 3, seed);
    let inner_used = if validate_folds(y, train, &inner, 3).is_ok() {
        inner
    } else {
        training_folds(y, train, None, 3, seed)
    };

    let scm_scores = if cx.rows > 0 {
        let choice = scm::select(&cx, y, train, 6, &inner_used, 3);
        let model = scm::fit(&cx, y, train, choice.kind, choice.p, choice.n_rules, false);
        let pred = model.predict(&cx);
        (0..n).map(|i| pred.contains(i) as u8 as f64).collect()
    } else {
        vec![prev; n]
    };

    let cart_scores = if cx.rows > 0 {
        let (depth, _) = tree::select_depth(&cx, y, train, &inner_used, 3, 8, TieRule::Float);
        let t = tree::fit_tree(
            &cx,
            y,
            train,
            &TreeParams {
                max_depth: depth,
                min_leaf: 1,
                max_features: None,
                seed: 0,
                tie: TieRule::Float,
            },
        );
        t.predict(&cx, depth)
    } else {
        vec![prev; n]
    };

    let (fit_m, val_m) = tuning_holdout(train, y, groups, "group", 0.2, seed)
        .or_else(|_| tuning_holdout(train, y, None, "sample", 0.2, seed))
        .expect("valid tuning holdout");
    let feats_fit = screen(&cx, y, &fit_m, cx.rows);

    let lasso_scores = if !feats_fit.is_empty() {
        let path = lasso::fit_path(&cx, y, &fit_m, &feats_fit, 30, 400);
        if path.is_empty() {
            vec![prev; n]
        } else {
            let best_idx = path
                .iter()
                .enumerate()
                .map(|(idx, m)| (idx, lasso::log_loss(&m.predict_proba(&cx), y, &val_m)))
                .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
                .unwrap()
                .0;
            let lambdas: Vec<f64> = path[..=best_idx].iter().map(|m| m.lambda).collect();
            let refit = lasso::refit_path(&cx, y, train, &feats_fit, &lambdas);
            match refit.last() {
                Some(m) if !m.coef.is_empty() => m.predict_proba(&cx),
                _ => vec![prev; n],
            }
        }
    } else {
        vec![prev; n]
    };

    let gbt_scores = if !feats_fit.is_empty() {
        let (gfit, gval) = tuning_holdout(train, y, groups, "group", 0.15, seed ^ 0x9e37)
            .or_else(|_| tuning_holdout(train, y, None, "sample", 0.15, seed ^ 0x9e37))
            .expect("valid gbt holdout");
        let gfeats = screen(&cx, y, &gfit, cx.rows);
        let m = gbt::fit(
            &cx,
            &Objective::Logistic { y },
            &gfit,
            &gval,
            &gfeats,
            &GbtParams {
                seed,
                tie: TieRule::Float,
                ..Default::default()
            },
        );
        if m.trees.is_empty() {
            vec![prev; n]
        } else {
            m.predict_proba(&cx)
        }
    } else {
        vec![prev; n]
    };

    let enet_cfg = ElasticNetConfig {
        l1_ratios: vec![0.1, 0.3, 0.5, 0.7, 0.9, 1.0],
        n_lambdas: 25,
        inner_folds: 3,
        screened_features: cx.rows,
        seed,
        ..Default::default()
    };
    let enet_scores = if cx.rows > 0 {
        match elastic_net::select_and_fit(&cx, y, train, groups, &enet_cfg) {
            Some(sel) if sel.fit.model.nonzero() > 0 => sel.fit.model.predict_proba(&cx),
            _ => vec![prev; n],
        }
    } else {
        vec![prev; n]
    };

    [
        scm_scores,
        cart_scores,
        lasso_scores,
        gbt_scores,
        enet_scores,
    ]
}

#[allow(clippy::too_many_arguments)]
fn run_matrix_nested_cv(
    cohort: &str,
    panel: &str,
    scheme: &str,
    x: &BitMatrix,
    y: &Bits,
    folds: &[usize],
    k: usize,
    groups: Option<&[u32]>,
) -> BinaryBench {
    let n = x.cols;
    let truth: Vec<bool> = (0..n).map(|i| y.contains(i)).collect();
    let masks = fold_masks(folds, k);
    let names = [
        "scm",
        "cart",
        "lasso",
        "gbt",
        "elastic_net",
        "combiner_simplex",
        "combiner_stacked_l2",
    ];
    let mut oof = vec![vec![0.5; n]; names.len()];
    let mut simplex_w = vec![0.0; 5];
    let mut stack_c = vec![0.0; 5];
    let started = Instant::now();

    for (f, (outer_train, outer_test)) in masks.iter().enumerate() {
        let fold_seed = 42u64.wrapping_add((f as u64 + 1) * 1009);
        let outer_base = fit_base_learners_on_train(x, y, outer_train, groups, fold_seed);
        for b in 0..5 {
            for i in outer_test.iter_ones() {
                oof[b][i] = outer_base[b][i];
            }
        }
        let inner_k = 3usize;
        let inner_f = training_folds(y, outer_train, groups, inner_k, fold_seed ^ 0x55aa);
        let inner_f = if validate_folds(y, outer_train, &inner_f, inner_k).is_ok() {
            inner_f
        } else {
            training_folds(y, outer_train, None, inner_k, fold_seed ^ 0x55aa)
        };
        let mut inner_oof = vec![vec![0.5; n]; 5];
        for (j, (in_fit, in_val)) in fold_masks(&inner_f, inner_k).into_iter().enumerate() {
            let in_fit = in_fit.and(outer_train);
            let in_val = in_val.and(outer_train);
            let base_j = fit_base_learners_on_train(
                x,
                y,
                &in_fit,
                groups,
                fold_seed.wrapping_add((j as u64 + 1) * 7919),
            );
            for b in 0..5 {
                for i in in_val.iter_ones() {
                    inner_oof[b][i] = base_j[b][i];
                }
            }
        }

        let simp = SimplexCombiner::fit(&inner_oof, y, outer_train, &SimplexConfig::default());
        for (acc, &w) in simplex_w.iter_mut().zip(&simp.weights) {
            *acc += w / k as f64;
        }
        let sp = simp.predict_proba(&outer_base);
        for i in outer_test.iter_ones() {
            oof[5][i] = sp[i];
        }

        let stk = StackedLogisticCombiner::fit_cv(
            &inner_oof,
            y,
            outer_train,
            groups,
            &StackConfig {
                seed: fold_seed,
                ..Default::default()
            },
        );
        for (acc, &c) in stack_c.iter_mut().zip(&stk.coef) {
            *acc += c / k as f64;
        }
        let stp = stk.predict_proba(&outer_base);
        for i in outer_test.iter_ones() {
            oof[6][i] = stp[i];
        }
    }

    let rows: Vec<BinaryRow> = names
        .iter()
        .enumerate()
        .map(|(i, &nm)| summarize_probs(nm, &oof[i], y, &truth))
        .collect();
    let bench = BinaryBench {
        cohort: cohort.to_string(),
        panel: panel.to_string(),
        scheme: scheme.to_string(),
        n,
        p: x.rows,
        n_resistant: y.count() as usize,
        elapsed_sec: started.elapsed().as_secs_f64(),
        mean_simplex_weights: simplex_w,
        mean_stacked_coefs: stack_c,
        rows,
    };
    print_binary_table(&bench);
    bench
}

/// Summarizes stored Revision 14 individual base-learner OOF columns without
/// fitting non-nested combiners on them: fitting a meta-learner on stored
/// outer-OOF columns leaks held-out fold labels across outer folds, so
/// combiner rows are explicitly omitted and recorded in `source_manifest.omitted`
/// (use `run_matrix_nested_cv` for leak-free nested OOF combiners).
fn run_stored_oof_combiners(
    cohort: &ReportCohort,
    include_catalog: bool,
    omitted: &mut Vec<OmittedRecord>,
) -> Vec<BinaryBench> {
    let mut out = Vec::new();
    let truth: Vec<bool> = (0..cohort.n).map(|i| cohort.y.contains(i)).collect();
    for sp in &cohort.splits {
        let started = Instant::now();
        let has_catalog = sp.learners.iter().any(|(nm, _)| nm == "catalog");
        if include_catalog && !has_catalog {
            omitted.push(OmittedRecord {
                cohort: cohort.id.clone(),
                item: format!("stored_oof_with_catalog:{}", sp.scheme),
                reason: "no catalog score column present in split".to_string(),
            });
            continue;
        }
        let cols: Vec<(String, Vec<f64>)> = sp
            .learners
            .iter()
            .filter(|(nm, _)| include_catalog || nm != "catalog")
            .cloned()
            .collect();
        let m = cols.len();
        let panel_name = if include_catalog {
            format!("rev14_k{}_{m}learners_with_catalog_oof", cohort.k)
        } else {
            format!("rev14_k{}_{m}learners_oof", cohort.k)
        };
        if m < 2 {
            omitted.push(OmittedRecord {
                cohort: cohort.id.clone(),
                item: format!("{panel_name}:{}", sp.scheme),
                reason: format!("fewer than 2 score columns ({m})"),
            });
            continue;
        }
        omitted.push(OmittedRecord {
            cohort: cohort.id.clone(),
            item: format!("{panel_name}:{}:combiners", sp.scheme),
            reason: "refused non-nested combiner fit on stored outer-OOF scores (held-out fold labels leak across outer folds); use nested matrix CV instead".to_string(),
        });
        let rows: Vec<BinaryRow> = cols
            .iter()
            .map(|(nm, sc)| summarize_probs(nm, sc, &cohort.y, &truth))
            .collect();
        let bench = BinaryBench {
            cohort: cohort.id.clone(),
            panel: panel_name,
            scheme: format!("rev14-{} ({} folds)", sp.scheme, sp.folds),
            n: cohort.n,
            p: m,
            n_resistant: cohort.y.count() as usize,
            elapsed_sec: started.elapsed().as_secs_f64(),
            mean_simplex_weights: Vec::new(),
            mean_stacked_coefs: Vec::new(),
            rows,
        };
        print_binary_table(&bench);
        out.push(bench);
    }
    out
}

fn run_late_fusion_lineage_cv(
    cohort: &ReportCohort,
    omitted: &mut Vec<OmittedRecord>,
) -> Result<Option<BinaryBench>> {
    if !cohort.kmer_x_fold_independent {
        omitted.push(OmittedRecord {
            cohort: cohort.id.clone(),
            item: "late_fusion_lineage_cv:report_kmers".to_string(),
            reason: "refused sequence-only and late-fusion CV on report.json features (full-cohort-selected feature table leaks outer test folds); supply an unselected sequence matrix for leak-free late-fusion CV".to_string(),
        });
        return Ok(None);
    }
    let started = Instant::now();
    let n = cohort.n;
    let k = 5usize;
    let folds = grouped_folds(&cohort.y, &cohort.lineages, k, 42);
    validate_folds(&cohort.y, &Bits::ones(n), &folds, k)?;
    let masks = fold_masks(&folds, k);
    let truth: Vec<bool> = (0..n).map(|i| cohort.y.contains(i)).collect();

    let mut cur_oof = vec![0.5; n];
    let mut seq_oof = vec![0.5; n];
    let mut lf_oof = vec![0.5; n];

    let en_cfg = ElasticNetConfig {
        l1_ratios: vec![0.2, 0.5, 0.8, 1.0],
        n_lambdas: 20,
        inner_folds: 3,
        screened_features: 512,
        seed: 42,
        ..Default::default()
    };

    for (f, (train, test)) in masks.iter().enumerate() {
        let prev = train_prevalence(&cohort.y, train);
        let (cur_cx, _) = training_candidates(&cohort.catalog_x, train, 2);
        let (seq_cx, _) = training_candidates(&cohort.kmer_x, train, 2);
        let c_pred = match elastic_net::select_and_fit(
            &cur_cx,
            &cohort.y,
            train,
            Some(&cohort.lineages),
            &en_cfg,
        ) {
            Some(sel) if sel.fit.model.nonzero() > 0 => sel.fit.model.predict_proba(&cur_cx),
            _ => vec![prev; n],
        };
        let s_pred = match elastic_net::select_and_fit(
            &seq_cx,
            &cohort.y,
            train,
            Some(&cohort.lineages),
            &en_cfg,
        ) {
            Some(sel) if sel.fit.model.nonzero() > 0 => sel.fit.model.predict_proba(&seq_cx),
            _ => vec![prev; n],
        };
        let inner_assign =
            training_folds(&cohort.y, train, Some(&cohort.lineages), 3, 100 + f as u64);
        let inner_folds: Vec<Bits> = fold_masks(&inner_assign, 3)
            .into_iter()
            .map(|(_, v)| v.and(train))
            .filter(|m| m.count() > 0)
            .collect();
        let lf_pred = if cur_cx.rows > 0 && seq_cx.rows > 0 && inner_folds.len() >= 2 {
            let cf: Vec<u32> = (0..cur_cx.rows as u32).collect();
            let sf: Vec<u32> = (0..seq_cx.rows as u32).collect();
            let m = late_fusion::fit_late_fusion(
                &cur_cx,
                &seq_cx,
                &cohort.y,
                train,
                &inner_folds,
                &cf,
                &sf,
                Some(&cohort.lineages),
                &en_cfg,
            );
            m.predict_proba(&cur_cx, &seq_cx)
        } else {
            c_pred.clone()
        };
        for i in test.iter_ones() {
            cur_oof[i] = c_pred[i];
            seq_oof[i] = s_pred[i];
            lf_oof[i] = lf_pred[i];
        }
    }

    let rows = vec![
        summarize_probs("curated_groups_enet", &cur_oof, &cohort.y, &truth),
        summarize_probs("report_kmers_enet", &seq_oof, &cohort.y, &truth),
        summarize_probs("late_fusion_2stage", &lf_oof, &cohort.y, &truth),
    ];
    let bench = BinaryBench {
        cohort: cohort.id.clone(),
        panel: format!(
            "catalog_groups({}) + report_kmers({})",
            cohort.catalog_x.rows, cohort.kmer_x.rows
        ),
        scheme: format!("5-fold TRUE lineage ({} lineages)", cohort.n_lineages),
        n,
        p: cohort.catalog_x.rows + cohort.kmer_x.rows,
        n_resistant: cohort.y.count() as usize,
        elapsed_sec: started.elapsed().as_secs_f64(),
        mean_simplex_weights: Vec::new(),
        mean_stacked_coefs: Vec::new(),
        rows,
    };
    print_binary_table(&bench);
    Ok(Some(bench))
}

#[derive(Serialize)]
struct MicArmRow {
    arm: String,
    n_mic: usize,
    n_exact: usize,
    mean_nll: f64,
    ea_all: f64,
    ea_exact: f64,
    ca: f64,
    vme: f64,
    me: f64,
    mean_sigma: f64,
    sd_sigma: f64,
    err_auroc_sigma: f64,
    err_auroc_margin: f64,
    ca_at_85cov: f64,
    vme_at_85cov: f64,
    ca_at_70cov: f64,
    vme_at_70cov: f64,
}

#[derive(Serialize)]
struct MicBench {
    cohort: String,
    panel: String,
    scheme: String,
    n_mic: usize,
    n_exact: usize,
    breakpoint_r_above: i32,
    elapsed_sec: f64,
    rows: Vec<MicArmRow>,
}

fn roc_auc(labels: &[bool], scores: &[f64]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .filter(|(s, _)| s.is_finite())
        .collect();
    let n_pos = pairs.iter().filter(|(_, y)| *y).count();
    let n_neg = pairs.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut rank_sum = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &(_, y) in &pairs[i..j] {
            if y {
                rank_sum += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum - (n_pos as f64 * (n_pos as f64 + 1.0)) / 2.0) / (n_pos as f64 * n_neg as f64)
}

/// Essential agreement matching `scripts/mic-aft/score.py::agrees` and `rround`
/// (Rust `f64::round`: nearest integer, half away from zero).
fn mic_agrees(mu: f64, value: f64, censor: Censor) -> bool {
    if !mu.is_finite() || !value.is_finite() {
        return false;
    }
    let p = mu.round();
    let v = value.round();
    match censor {
        Censor::Exact => (p - v).abs() <= 1.0,
        Censor::AtMost => p <= v + 1.0,
        Censor::Above => p >= v,
    }
}

fn eval_mic_arm(
    arm: &str,
    mu: &[f64],
    sigma: &[f64],
    values: &[f64],
    censors: &[Censor],
    y_res: &[bool],
    bp: i32,
) -> MicArmRow {
    let n = mu.len();
    let mut nll_sum = 0.0;
    let mut ea_ok = 0usize;
    let mut ex_tot = 0usize;
    let mut ex_ok = 0usize;
    let mut ca_ok = 0usize;
    let mut n_r = 0usize;
    let mut vme_cnt = 0usize;
    let mut n_s = 0usize;
    let mut me_cnt = 0usize;
    let mut is_err = Vec::with_capacity(n);
    let mut neg_margin = Vec::with_capacity(n);

    let thresh = bp as f64 + 0.5;
    for i in 0..n {
        let s = sigma[i].max(1e-6);
        nll_sum += gbt::aft_interval_nll(mu[i], values[i], censors[i], s);
        let in_ea = mic_agrees(mu[i], values[i], censors[i]);
        if in_ea {
            ea_ok += 1;
        }
        if censors[i] == Censor::Exact {
            ex_tot += 1;
            if in_ea {
                ex_ok += 1;
            }
        }
        let pred_r = mu[i] > thresh;
        let err = pred_r != y_res[i];
        is_err.push(err);
        if !err {
            ca_ok += 1;
        }
        if y_res[i] {
            n_r += 1;
            if !pred_r {
                vme_cnt += 1;
            }
        } else {
            n_s += 1;
            if pred_r {
                me_cnt += 1;
            }
        }
        let std_margin = (mu[i] - thresh).abs() / s;
        neg_margin.push(-std_margin);
    }

    let mean_sig = sigma.iter().sum::<f64>() / n as f64;
    let sd_sig = (sigma.iter().map(|&s| (s - mean_sig).powi(2)).sum::<f64>() / n as f64).sqrt();

    let cov_stats = |frac: f64| -> (f64, f64) {
        let keep = ((n as f64 * frac).round() as usize).clamp(1, n);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| neg_margin[a].total_cmp(&neg_margin[b]));
        let mut ok = 0usize;
        let mut r_tot = 0usize;
        let mut vme_c = 0usize;
        for &idx in &order[..keep] {
            if !is_err[idx] {
                ok += 1;
            }
            if y_res[idx] {
                r_tot += 1;
                if is_err[idx] {
                    vme_c += 1;
                }
            }
        }
        (
            ok as f64 / keep as f64,
            if r_tot > 0 {
                vme_c as f64 / r_tot as f64
            } else {
                0.0
            },
        )
    };
    let (ca85, vme85) = cov_stats(0.85);
    let (ca70, vme70) = cov_stats(0.70);

    MicArmRow {
        arm: arm.to_string(),
        n_mic: n,
        n_exact: ex_tot,
        mean_nll: nll_sum / n as f64,
        ea_all: ea_ok as f64 / n as f64,
        ea_exact: if ex_tot > 0 {
            ex_ok as f64 / ex_tot as f64
        } else {
            0.0
        },
        ca: ca_ok as f64 / n as f64,
        vme: if n_r > 0 {
            vme_cnt as f64 / n_r as f64
        } else {
            0.0
        },
        me: if n_s > 0 {
            me_cnt as f64 / n_s as f64
        } else {
            0.0
        },
        mean_sigma: mean_sig,
        sd_sigma: sd_sig,
        err_auroc_sigma: roc_auc(&is_err, sigma),
        err_auroc_margin: roc_auc(&is_err, &neg_margin),
        ca_at_85cov: ca85,
        vme_at_85cov: vme85,
        ca_at_70cov: ca70,
        vme_at_70cov: vme70,
    }
}

fn run_real_mic_lineage_cv(
    cohort: &ReportCohort,
    panel_name: &str,
    full_x: &BitMatrix,
) -> Result<MicBench> {
    let started = Instant::now();
    let bp = cohort.breakpoint_r_above.context("missing breakpoint")?;
    let idx_map: Vec<usize> = (0..cohort.n)
        .filter(|&i| cohort.mic_values[i].is_some())
        .collect();
    let m = idx_map.len();
    ensure!(m >= 10, "too few MIC rows ({m})");
    let mut vals = Vec::with_capacity(m);
    let mut censors = Vec::with_capacity(m);
    let mut lineages = Vec::with_capacity(m);
    let mut y_sub = Bits::zeros(m);
    let mut y_bool = Vec::with_capacity(m);
    for (k, &orig) in idx_map.iter().enumerate() {
        let (v, c) = cohort.mic_values[orig].unwrap();
        vals.push(v);
        censors.push(c);
        lineages.push(cohort.lineages[orig]);
        let r = cohort.y.contains(orig);
        if r {
            y_sub.insert(k);
        }
        y_bool.push(r);
    }

    let mut sub_x = BitMatrix::with_cols(m);
    for f in 0..full_x.rows {
        let mut row = Bits::zeros(m);
        for (k, &orig) in idx_map.iter().enumerate() {
            if full_x.get(f, orig) {
                row.insert(k);
            }
        }
        if row.count() >= 3 && row.count() < (m as u32).saturating_sub(2) {
            sub_x.push_row(row.words());
        }
    }

    let k_folds = 5usize;
    let folds = grouped_folds(&y_sub, &lineages, k_folds, 42);
    validate_folds(&y_sub, &Bits::ones(m), &folds, k_folds)?;
    let masks = fold_masks(&folds, k_folds);

    let mut homo_mu = vec![0.0; m];
    let mut homo_sig = vec![1.0; m];
    let mut het_mu = vec![0.0; m];
    let mut het_sig = vec![1.0; m];

    for (f, (train, test)) in masks.iter().enumerate() {
        let seed = 42u64 + f as u64 * 97;
        let (cx, _) = training_candidates(&sub_x, train, 3);
        let feats: Vec<u32> = (0..cx.rows as u32).collect();
        let (in_fit, in_val) = tuning_holdout(train, &y_sub, Some(&lineages), "group", 0.2, seed)
            .or_else(|_| tuning_holdout(train, &y_sub, None, "sample", 0.2, seed))
            .expect("valid mic holdout");

        let mut best_nll = f64::INFINITY;
        let mut best_sl = (1.0, 1.0);
        for &sig in &HOMO_SIGMAS {
            for &lam in &AFT_LINEAR_LAMBDAS {
                let mdl =
                    mic_aft_linear::fit_linear_aft(&cx, &vals, &censors, &in_fit, &feats, sig, lam);
                let pred = mdl.predict(&cx);
                let mut vnll = 0.0;
                let mut vc = 0usize;
                for i in in_val.iter_ones() {
                    vnll += gbt::aft_interval_nll(pred[i], vals[i], censors[i], sig);
                    vc += 1;
                }
                let mean_vnll = vnll / vc.max(1) as f64;
                if mean_vnll.is_finite() && mean_vnll < best_nll {
                    best_nll = mean_vnll;
                    best_sl = (sig, lam);
                }
            }
        }
        let homo = mic_aft_linear::fit_linear_aft(
            &cx, &vals, &censors, train, &feats, best_sl.0, best_sl.1,
        );
        let hp = homo.predict(&cx);
        for i in test.iter_ones() {
            homo_mu[i] = hp[i];
            homo_sig[i] = homo.sigma;
        }

        let (het, _) = mic_aft_hetero::select_and_fit_hetero_aft(
            &cx, &vals, &censors, train, &in_fit, &in_val, &feats,
        );
        let (hmu, hsig) = het.predict_mu_sigma(&cx);
        for i in test.iter_ones() {
            het_mu[i] = hmu[i];
            het_sig[i] = hsig[i];
        }
    }

    let r_homo = eval_mic_arm(
        "linear-aft-amr (homo)",
        &homo_mu,
        &homo_sig,
        &vals,
        &censors,
        &y_bool,
        bp,
    );
    let r_het = eval_mic_arm(
        "hetero-aft-amr (het)",
        &het_mu,
        &het_sig,
        &vals,
        &censors,
        &y_bool,
        bp,
    );
    let n_exact = r_homo.n_exact;
    let bench = MicBench {
        cohort: cohort.id.clone(),
        panel: panel_name.to_string(),
        scheme: format!("5-fold TRUE lineage MIC CV ({m} MICs, {n_exact} exact)"),
        n_mic: m,
        n_exact,
        breakpoint_r_above: bp,
        elapsed_sec: started.elapsed().as_secs_f64(),
        rows: vec![r_homo, r_het],
    };
    println!(
        "\n=== REAL MIC BENCHMARK: {} | {} | {} ({:.2}s) ===",
        bench.cohort, bench.panel, bench.scheme, bench.elapsed_sec
    );
    println!(
        "{:<22} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7} | {:>7}",
        "MIC Arm",
        "NLL",
        "EA-all",
        "EA-ex",
        "CA",
        "VME",
        "MeanSig",
        "SDSig",
        "ErrAUCm",
        "VME@85",
        "VME@70"
    );
    println!("{}", "-".repeat(118));
    for r in &bench.rows {
        println!(
            "{:<22} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4} | {:>7.4}",
            r.arm,
            r.mean_nll,
            r.ea_all,
            r.ea_exact,
            r.ca,
            r.vme,
            r.mean_sigma,
            r.sd_sigma,
            r.err_auroc_margin,
            r.vme_at_85cov,
            r.vme_at_70cov
        );
    }
    Ok(bench)
}

fn write_json_no_clobber(out_path: &Path, bytes: &[u8]) -> Result<()> {
    let parent = out_path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    std::fs::create_dir_all(parent).with_context(|| format!("create {}", parent.display()))?;
    let fname = out_path
        .file_name()
        .and_then(|s| s.to_str())
        .context("invalid output filename")?;
    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let tmp = parent.join(format!(".{fname}.tmp.{}.{seq}", std::process::id()));
    let mut f = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&tmp)
        .with_context(|| format!("create temp {}", tmp.display()))?;
    let write_res = f.write_all(bytes).and_then(|_| f.sync_all());
    drop(f);
    if let Err(e) = write_res {
        let _ = std::fs::remove_file(&tmp);
        return Err(e.into());
    }
    let link_res = std::fs::hard_link(&tmp, out_path);
    let _ = std::fs::remove_file(&tmp);
    link_res
        .with_context(|| format!("refuse to overwrite existing output {}", out_path.display()))?;
    Ok(())
}

#[derive(Serialize)]
struct AllBenchmarks {
    source_manifest: SourceManifest,
    binary: Vec<BinaryBench>,
    mic: Vec<MicBench>,
}

fn report_input_record(role: ReportRole, cohort: &ReportCohort) -> SourceInputRecord {
    SourceInputRecord {
        role: role.role_name().to_string(),
        dataset_id: cohort.id.clone(),
        species_slug: cohort.species_slug.clone(),
        antibiotic: cohort.antibiotic.clone(),
        bytes: cohort.file_bytes,
        sha256: cohort.file_sha256.clone(),
        column_names: cohort.catalog_names.clone(),
        feature_names: cohort.feature_names.clone(),
        split_columns: cohort
            .splits
            .iter()
            .map(|sp| SplitColumnRecord {
                scheme: sp.scheme.clone(),
                learners: sp.learners.iter().map(|(nm, _)| nm.clone()).collect(),
            })
            .collect(),
    }
}

fn execute_benchmarks(args: &Args) -> Result<AllBenchmarks> {
    let mut inputs = Vec::new();
    let mut order_binding = None;
    let mut omitted = Vec::new();
    let mut binary = Vec::new();
    let mut mic = Vec::new();
    let mut seen_cohorts = HashSet::new();

    if let Some(ref p) = args.ecoli_report {
        let cohort = load_report(p, ReportRole::Ecoli)?;
        ensure!(
            seen_cohorts.insert(cohort.id.clone()),
            "duplicate cohort id across requested roles"
        );
        inputs.push(report_input_record(ReportRole::Ecoli, &cohort));
        omitted.extend(cohort.omitted_splits.iter().map(|o| OmittedRecord {
            cohort: o.cohort.clone(),
            item: o.item.clone(),
            reason: o.reason.clone(),
        }));
        println!(
            "Loaded {}: n={}, R={}, true_lineages={}, catalog_groups={}, report_kmers={}",
            cohort.id,
            cohort.n,
            cohort.y.count(),
            cohort.n_lineages,
            cohort.catalog_x.rows,
            cohort.kmer_x.rows
        );
        if let (Some(ind), Some(lbl), Some(receipt)) = (
            &args.ecoli_indicators,
            &args.ecoli_labels,
            &args.ecoli_order_receipt,
        ) {
            let loaded = load_ecoli_indicators(&cohort, ind, lbl, receipt)?;
            inputs.push(loaded.ind_rec);
            inputs.push(loaded.lbl_rec);
            inputs.push(loaded.receipt_rec);
            order_binding = Some(loaded.order_binding);
            let strat = stratified_folds(&cohort.y, 5, 42);
            let lin = grouped_folds(&cohort.y, &cohort.lineages, 5, 42);
            validate_folds(&cohort.y, &Bits::ones(cohort.n), &strat, 5)?;
            validate_folds(&cohort.y, &Bits::ones(cohort.n), &lin, 5)?;
            let lin_scheme = format!("5-fold TRUE lineage ({} lineages)", cohort.n_lineages);

            if loaded.has_rule_col {
                let pure_panel = format!("X{}_without_rule_call", loaded.x_pure.rows);
                let full_panel = format!("X{}_with_rule_call", loaded.x_all.rows);
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &pure_panel,
                    "5-fold stratified",
                    &loaded.x_pure,
                    &cohort.y,
                    &strat,
                    5,
                    None,
                ));
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &pure_panel,
                    &lin_scheme,
                    &loaded.x_pure,
                    &cohort.y,
                    &lin,
                    5,
                    Some(&cohort.lineages),
                ));
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &full_panel,
                    "5-fold stratified",
                    &loaded.x_all,
                    &cohort.y,
                    &strat,
                    5,
                    None,
                ));
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &full_panel,
                    &lin_scheme,
                    &loaded.x_all,
                    &cohort.y,
                    &lin,
                    5,
                    Some(&cohort.lineages),
                ));
                mic.push(run_real_mic_lineage_cv(
                    &cohort,
                    &pure_panel,
                    &loaded.x_pure,
                )?);
            } else {
                let all_panel = format!("X{}_all_indicator_cols", loaded.x_all.rows);
                omitted.push(OmittedRecord {
                    cohort: cohort.id.clone(),
                    item: "indicators:without_rule_call".to_string(),
                    reason: "no 'rule call' column present in indicators header".to_string(),
                });
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &all_panel,
                    "5-fold stratified",
                    &loaded.x_all,
                    &cohort.y,
                    &strat,
                    5,
                    None,
                ));
                binary.push(run_matrix_nested_cv(
                    &cohort.id,
                    &all_panel,
                    &lin_scheme,
                    &loaded.x_all,
                    &cohort.y,
                    &lin,
                    5,
                    Some(&cohort.lineages),
                ));
                mic.push(run_real_mic_lineage_cv(&cohort, &all_panel, &loaded.x_all)?);
            }
        }
        binary.extend(run_stored_oof_combiners(&cohort, false, &mut omitted));
        binary.extend(run_stored_oof_combiners(&cohort, true, &mut omitted));
        if let Some(lf_bench) = run_late_fusion_lineage_cv(&cohort, &mut omitted)? {
            binary.push(lf_bench);
        }
        let cat_panel = format!("catalog_groups_{}", cohort.catalog_x.rows);
        mic.push(run_real_mic_lineage_cv(
            &cohort,
            &cat_panel,
            &cohort.catalog_x,
        )?);
    }

    if let Some(ref p) = args.kpneu_report {
        let cohort = load_report(p, ReportRole::Kpneu)?;
        ensure!(
            seen_cohorts.insert(cohort.id.clone()),
            "duplicate cohort id across requested roles"
        );
        inputs.push(report_input_record(ReportRole::Kpneu, &cohort));
        omitted.extend(cohort.omitted_splits.iter().map(|o| OmittedRecord {
            cohort: o.cohort.clone(),
            item: o.item.clone(),
            reason: o.reason.clone(),
        }));
        println!(
            "\nLoaded {}: n={}, R={}, true_lineages={}, catalog_groups={}, report_kmers={}",
            cohort.id,
            cohort.n,
            cohort.y.count(),
            cohort.n_lineages,
            cohort.catalog_x.rows,
            cohort.kmer_x.rows
        );
        let strat = stratified_folds(&cohort.y, 5, 42);
        let lin = grouped_folds(&cohort.y, &cohort.lineages, 5, 42);
        validate_folds(&cohort.y, &Bits::ones(cohort.n), &strat, 5)?;
        validate_folds(&cohort.y, &Bits::ones(cohort.n), &lin, 5)?;

        let cat_panel = format!("catalog_groups_{}", cohort.catalog_x.rows);
        let lin_scheme = format!("5-fold TRUE lineage ({} lineages)", cohort.n_lineages);
        binary.push(run_matrix_nested_cv(
            &cohort.id,
            &cat_panel,
            "5-fold stratified",
            &cohort.catalog_x,
            &cohort.y,
            &strat,
            5,
            None,
        ));
        binary.push(run_matrix_nested_cv(
            &cohort.id,
            &cat_panel,
            &lin_scheme,
            &cohort.catalog_x,
            &cohort.y,
            &lin,
            5,
            Some(&cohort.lineages),
        ));
        binary.extend(run_stored_oof_combiners(&cohort, false, &mut omitted));
        binary.extend(run_stored_oof_combiners(&cohort, true, &mut omitted));
        if let Some(lf_bench) = run_late_fusion_lineage_cv(&cohort, &mut omitted)? {
            binary.push(lf_bench);
        }
        mic.push(run_real_mic_lineage_cv(
            &cohort,
            &cat_panel,
            &cohort.catalog_x,
        )?);
    }

    let all = AllBenchmarks {
        source_manifest: SourceManifest {
            format: BENCH_FORMAT,
            inputs,
            order_binding,
            omitted,
        },
        binary,
        mic,
    };
    if let Some(ref out_path) = args.out_json {
        write_json_no_clobber(out_path, &serde_json::to_vec_pretty(&all)?)?;
        println!(
            "\nSaved structured benchmark JSON to {}",
            out_path.display()
        );
    }
    Ok(all)
}

fn synthetic_report_json(
    species_slug: &str,
    antibiotic: &str,
    include_catalog_learner: bool,
    include_unavailable_split: bool,
) -> String {
    // 20 synthetic samples: s0..s9 resistant (lineages 0..5, 2 per lineage),
    // s10..s19 susceptible (lineages 5..10, 2 per lineage).
    // Producer Schema-2 bitset: n = 20 -> ceil(20/64) * 8 = 8 bytes.
    // Bits 0..10 set => u64 = 0x03ff => LE bytes [0xff, 0x03, 0, 0, 0, 0, 0, 0]
    // base64([0xff, 0x03, 0, 0, 0, 0, 0, 0]) = "/wMAAAAAAAA="
    let mut samples = Vec::new();
    for i in 0..20usize {
        let res = i < 10;
        let lin = i / 2;
        let grp = if res { 0 } else { 1 };
        let (log2, censor) = if res {
            (
                if i % 3 == 0 { 2 } else { 3 },
                if i % 3 == 0 { "Above" } else { "Exact" },
            )
        } else {
            (0, if i % 3 == 0 { "AtMost" } else { "Exact" })
        };
        samples.push(format!(
            "{{\"id\":\"s{i}\",\"resistant\":{res},\"lineage\":{lin},\"catalog_resistant\":{res},\"groups\":[{grp}],\"mic\":{{\"log2\":{log2},\"censor\":\"{censor}\"}}}}"
        ));
    }
    let test_fold = "[0,0,1,1,2,2,3,3,4,4,0,0,1,1,2,2,3,3,4,4]";
    let s1 = "[0.9,0.85,0.9,0.85,0.9,0.85,0.9,0.85,0.9,0.85,0.1,0.15,0.1,0.15,0.1,0.15,0.1,0.15,0.1,0.15]";
    let s2 = "[0.88,0.82,0.88,0.82,0.88,0.82,0.88,0.82,0.88,0.82,0.12,0.18,0.12,0.18,0.12,0.18,0.12,0.18,0.12,0.18]";
    let mut learners = vec![
        format!("{{\"learner\":\"l1\",\"scores\":{s1}}}"),
        format!("{{\"learner\":\"l2\",\"scores\":{s2}}}"),
    ];
    if include_catalog_learner {
        let sc =
            "[1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,1.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0]";
        learners.push(format!("{{\"learner\":\"catalog\",\"scores\":{sc}}}"));
    }
    let mut splits = vec![format!(
        "{{\"scheme\":\"random\",\"folds\":5,\"test_fold\":{test_fold},\"learners\":[{}]}}",
        learners.join(",")
    )];
    if include_unavailable_split {
        // Serialize an actual Revision 14 `SplitResult` struct so the positive
        // fixture exercises the exact producer wire form (`test_fold` omitted
        // by `#[serde(default, skip_serializing_if = "Vec::is_empty")]`,
        // explicit `learners: []`, integer `folds`).
        let unavail_struct = SplitResult {
            scheme: "lineage".to_string(),
            folds: 5,
            n_groups: 2,
            test_fold: Vec::new(),
            learners: Vec::new(),
            unavailable_reason: Some("synthetic unavailable split".to_string()),
        };
        let wire = serde_json::to_string(&unavail_struct).expect("serialize SplitResult");
        assert!(
            !wire.contains("\"test_fold\""),
            "producer SplitResult must omit empty test_fold on the wire: {wire}"
        );
        assert!(
            wire.contains("\"learners\":[]"),
            "producer SplitResult must emit explicit empty learners: {wire}"
        );
        splits.push(wire);
    }
    let id = format!("{species_slug}__{}", canonical_slug(antibiotic));
    format!(
        "{{\"schema\":2,\"evaluation\":{{\"revision\":14}},\"id\":\"{id}\",\"species_slug\":\"{species_slug}\",\"antibiotic\":\"{antibiotic}\",\"catalog_groups\":[\"grp_a\",\"grp_b\"],\"breakpoint\":{{\"r_above\":1}},\"counts\":{{\"samples\":20,\"k\":31}},\"samples\":[{}],\"features\":[{{\"feature\":7,\"bits\":\"/wMAAAAAAAA=\"}},{{\"feature\":0,\"bits\":\"/wMAAAAAAAA=\"}}],\"splits\":[{}]}}",
        samples.join(","),
        splits.join(",")
    )
}

struct ExclusiveTempDir(PathBuf);

impl ExclusiveTempDir {
    fn new(tag: &str) -> Result<Self> {
        let base = std::env::temp_dir();
        for _ in 0..256 {
            let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
            let nanos = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0u128, |d| d.as_nanos());
            let candidate = base.join(format!(
                "grm_engine_bench_{tag}_{}_{}_{}",
                std::process::id(),
                seq,
                nanos
            ));
            match std::fs::create_dir(&candidate) {
                Ok(()) => return Ok(Self(candidate)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => {
                    return Err(e)
                        .with_context(|| format!("create exclusive dir {}", candidate.display()));
                }
            }
        }
        bail!("could not allocate unique exclusive temp dir for {tag}")
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for ExclusiveTempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run_self_test() -> Result<()> {
    // 0. Independent NIST FIPS 180-4 SHA-256 test vectors.
    ensure!(
        sha256_hex(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        "SHA-256 empty vector failed"
    );
    ensure!(
        sha256_hex(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        "SHA-256 'abc' vector failed"
    );
    ensure!(
        sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")
            == "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
        "SHA-256 2-block NIST vector failed"
    );
    // 0b. Essential agreement parity with scripts/mic-aft/score.py (rround + agrees).
    ensure!(
        mic_agrees(1.5, 3.0, Censor::Exact),
        "rround(1.5)==2 agrees with Exact(3)"
    );
    ensure!(
        !mic_agrees(1.49, 3.0, Censor::Exact),
        "rround(1.49)==1 disagrees with Exact(3)"
    );
    ensure!(
        mic_agrees(-1.5, -3.0, Censor::Exact),
        "rround(-1.5)==-2 agrees with Exact(-3)"
    );
    ensure!(
        mic_agrees(4.49, 3.0, Censor::AtMost),
        "rround(4.49)==4 agrees with AtMost(3)"
    );
    ensure!(
        !mic_agrees(4.5, 3.0, Censor::AtMost),
        "rround(4.5)==5 disagrees with AtMost(3)"
    );
    ensure!(
        mic_agrees(2.5, 3.0, Censor::Above),
        "rround(2.5)==3 agrees with Above(3)"
    );
    ensure!(
        !mic_agrees(2.49, 3.0, Censor::Above),
        "rround(2.49)==2 disagrees with Above(3)"
    );

    // 1. CLI contract negative checks: empty, duplicate, unpaired, role aliasing.
    ensure!(
        parse_args_from(Vec::<String>::new()).is_err(),
        "empty args must fail"
    );
    ensure!(
        parse_args_from(vec![
            "--ecoli-report".into(),
            "a.json".into(),
            "--ecoli-report".into(),
            "b.json".into()
        ])
        .is_err(),
        "duplicate flags must fail"
    );
    ensure!(
        parse_args_from(vec![
            "--ecoli-report".into(),
            "a.json".into(),
            "--ecoli-indicators".into(),
            "ind.tsv".into()
        ])
        .is_err(),
        "unpaired indicators without labels/order-receipt must fail"
    );
    ensure!(
        parse_args_from(vec![
            "--ecoli-report".into(),
            "same.json".into(),
            "--kpneu-report".into(),
            "same.json".into()
        ])
        .is_err(),
        "identical path for both roles must fail"
    );

    let temp_guard = ExclusiveTempDir::new("selftest")?;
    let dir = temp_guard.path();

    let ecoli_rep = dir.join("ecoli.json");
    let kpneu_rep = dir.join("kpneu.json");
    let valid_ind = dir.join("ind.tsv");
    let valid_lbl = dir.join("lbl.tsv");
    let valid_receipt = dir.join("order_receipt.json");
    let out_json = dir.join("out.json");

    let ecoli_json = synthetic_report_json("escherichia_coli", "synthia_drug_a", true, false);
    let kpneu_json = synthetic_report_json("klebsiella_pneumoniae", "synthia_drug_b", false, true);
    std::fs::write(&ecoli_rep, &ecoli_json)?;
    std::fs::write(&kpneu_rep, &kpneu_json)?;

    // Aliasing output to input report or order receipt must fail.
    ensure!(
        parse_args_from(vec![
            "--ecoli-report".into(),
            ecoli_rep.display().to_string(),
            "--out-json".into(),
            ecoli_rep.display().to_string()
        ])
        .is_err(),
        "output aliasing report must fail"
    );
    ensure!(
        parse_args_from(vec![
            "--ecoli-report".into(),
            ecoli_rep.display().to_string(),
            "--ecoli-indicators".into(),
            valid_ind.display().to_string(),
            "--ecoli-labels".into(),
            valid_lbl.display().to_string(),
            "--ecoli-order-receipt".into(),
            valid_receipt.display().to_string(),
            "--out-json".into(),
            valid_receipt.display().to_string()
        ])
        .is_err(),
        "output aliasing order receipt must fail"
    );

    // Role mismatch, wrong schema/revision, missing counts/features, duplicate keys,
    // contradictory unavailable split, and exact Schema-2 bitset length checks.
    ensure!(
        load_report(&kpneu_rep, ReportRole::Ecoli).is_err(),
        "kpneu report passed as ecoli role must fail"
    );
    ensure!(
        load_report(&ecoli_rep, ReportRole::Kpneu).is_err(),
        "ecoli report passed as kpneu role must fail"
    );

    let check_bad_report = |tag: &str, text: String| -> Result<()> {
        let p = dir.join(format!("bad_{tag}.json"));
        std::fs::write(&p, text)?;
        ensure!(
            load_report(&p, ReportRole::Ecoli).is_err(),
            "malformed report '{tag}' must fail"
        );
        Ok(())
    };
    check_bad_report(
        "schema",
        ecoli_json.replace("\"schema\":2", "\"schema\":99"),
    )?;
    check_bad_report(
        "rev",
        ecoli_json.replace("\"revision\":14", "\"revision\":13"),
    )?;
    check_bad_report(
        "bad_counts_type",
        ecoli_json.replace(
            "\"counts\":{\"samples\":20,\"k\":31}",
            "\"counts\":{\"samples\":\"20\",\"k\":31}",
        ),
    )?;
    check_bad_report(
        "missing_k",
        ecoli_json.replace(
            "\"counts\":{\"samples\":20,\"k\":31}",
            "\"counts\":{\"samples\":20}",
        ),
    )?;
    check_bad_report(
        "zero_k",
        ecoli_json.replace(
            "\"counts\":{\"samples\":20,\"k\":31}",
            "\"counts\":{\"samples\":20,\"k\":0}",
        ),
    )?;
    check_bad_report(
        "id_empty_suffix",
        ecoli_json.replace(
            "\"id\":\"escherichia_coli__synthia_drug_a\"",
            "\"id\":\"escherichia_coli__\"",
        ),
    )?;
    check_bad_report(
        "id_unrelated_suffix",
        ecoli_json.replace(
            "\"id\":\"escherichia_coli__synthia_drug_a\"",
            "\"id\":\"escherichia_coli__other_drug\"",
        ),
    )?;
    check_bad_report(
        "missing_features",
        ecoli_json.replace(
            "\"features\":[{\"feature\":7,\"bits\":\"/wMAAAAAAAA=\"},{\"feature\":0,\"bits\":\"/wMAAAAAAAA=\"}],",
            "",
        ),
    )?;
    check_bad_report(
        "missing_feature_id",
        ecoli_json.replace("{\"feature\":7,", "{"),
    )?;
    check_bad_report(
        "null_feature_id",
        ecoli_json.replace("{\"feature\":7,", "{\"feature\":null,"),
    )?;
    check_bad_report(
        "overflow_feature_id",
        ecoli_json.replace("{\"feature\":7,", "{\"feature\":4294967296,"),
    )?;
    check_bad_report(
        "duplicate_feature_id",
        ecoli_json.replace("{\"feature\":0,", "{\"feature\":7,"),
    )?;
    check_bad_report(
        "dup_catalog",
        ecoli_json.replace("[\"grp_a\",\"grp_b\"]", "[\"grp_a\",\"grp_a\"]"),
    )?;
    check_bad_report(
        "dup_learner",
        ecoli_json.replace("\"learner\":\"l2\"", "\"learner\":\"l1\""),
    )?;
    check_bad_report(
        "dup_scheme",
        ecoli_json.replace(
            "\"splits\":[{",
            "\"splits\":[{\"scheme\":\"random\",\"folds\":0,\"test_fold\":[],\"learners\":[],\"unavailable_reason\":\"x\"},{",
        ),
    )?;
    check_bad_report(
        "contradictory_unavail",
        ecoli_json.replace(
            "\"scheme\":\"random\",",
            "\"scheme\":\"random\",\"unavailable_reason\":\"contradiction\",",
        ),
    )?;
    // Verify BOTH actual rev14 wire form (omitted test_fold via real SplitResult)
    // AND compatibility form (explicit empty test_fold: []) load cleanly on Kpneu!
    let kpneu_loaded = load_report(&kpneu_rep, ReportRole::Kpneu)?;
    ensure!(
        kpneu_loaded.omitted_splits.len() == 1
            && kpneu_loaded.omitted_splits[0].reason == "synthetic unavailable split",
        "real producer SplitResult unavailable split must load cleanly"
    );
    let compat_unavail_p = dir.join("compat_empty_test_fold.json");
    std::fs::write(
        &compat_unavail_p,
        kpneu_json.replace(
            "\"learners\":[],\"unavailable_reason\"",
            "\"test_fold\":[],\"learners\":[],\"unavailable_reason\"",
        ),
    )?;
    let compat_loaded = load_report(&compat_unavail_p, ReportRole::Kpneu)?;
    ensure!(
        compat_loaded.omitted_splits.len() == 1,
        "compatibility explicit empty test_fold: [] must load cleanly"
    );

    // Isolated unavailable-split negative checks against matching ReportRole::Kpneu
    // (asserting the exact validation reason, NOT species role mismatch!).
    let check_bad_kpneu_unavail = |tag: &str, text: String, needle: &str| -> Result<()> {
        let p = dir.join(format!("bad_unavail_{tag}.json"));
        std::fs::write(&p, text)?;
        let err = load_report(&p, ReportRole::Kpneu)
            .err()
            .with_context(|| format!("malformed unavailable split '{tag}' must fail"))?;
        ensure!(
            err.to_string().contains(needle),
            "unavailable split '{tag}' failed for wrong reason (wanted {needle:?}): {err}"
        );
        Ok(())
    };
    check_bad_kpneu_unavail(
        "nonempty_test_fold",
        kpneu_json.replace(
            "\"learners\":[],\"unavailable_reason\"",
            "\"test_fold\":[0],\"learners\":[],\"unavailable_reason\"",
        ),
        "non-empty test_fold",
    )?;
    check_bad_kpneu_unavail(
        "null_test_fold",
        kpneu_json.replace(
            "\"learners\":[],\"unavailable_reason\"",
            "\"test_fold\":null,\"learners\":[],\"unavailable_reason\"",
        ),
        "test_fold must be an empty array",
    )?;
    check_bad_kpneu_unavail(
        "malformed_test_fold",
        kpneu_json.replace(
            "\"learners\":[],\"unavailable_reason\"",
            "\"test_fold\":\"bad\",\"learners\":[],\"unavailable_reason\"",
        ),
        "test_fold must be an empty array",
    )?;
    check_bad_kpneu_unavail(
        "missing_learners",
        kpneu_json.replace("\"learners\":[],", ""),
        "missing learners array",
    )?;
    check_bad_kpneu_unavail(
        "null_learners",
        kpneu_json.replace("\"learners\":[],", "\"learners\":null,"),
        "missing learners array",
    )?;
    check_bad_kpneu_unavail(
        "nonempty_learners",
        kpneu_json.replace(
            "\"learners\":[],\"unavailable_reason\"",
            "\"learners\":[{}],\"unavailable_reason\"",
        ),
        "non-empty learners",
    )?;
    check_bad_kpneu_unavail(
        "missing_folds",
        kpneu_json.replace(
            "\"scheme\":\"lineage\",\"folds\":5,",
            "\"scheme\":\"lineage\",",
        ),
        "missing integer folds",
    )?;
    check_bad_kpneu_unavail(
        "non_int_folds",
        kpneu_json.replace(
            "\"scheme\":\"lineage\",\"folds\":5,",
            "\"scheme\":\"lineage\",\"folds\":\"5\",",
        ),
        "missing integer folds",
    )?;
    // Verify canonical antibiotic slug normalization accepts punctuation antibiotics cleanly.
    let punct_rep = dir.join("punct_ecoli.json");
    std::fs::write(
        &punct_rep,
        synthetic_report_json("escherichia_coli", "amoxicillin/clavulanate", false, false),
    )?;
    let punct_cohort = load_report(&punct_rep, ReportRole::Ecoli)?;
    ensure!(
        punct_cohort.id == "escherichia_coli__amoxicillin_clavulanate",
        "unexpected canonical punctuation id"
    );
    // Exact Schema-2 u64-word length for n=20 is 8 bytes; reject 1, 2, 3, 5, 7, 9 bytes and dirty pad bit.
    for (tag, b64) in [
        ("bits_1b", "/w=="),
        ("bits_2b", "/wM="),
        ("bits_3b", "/wMA"),
        ("bits_5b", "/wMAAAA="),
        ("bits_7b", "/wMAAAAAAA=="),
        ("bits_9b", "/wMAAAAAAAAA"),
        ("bits_dirty_pad", "/wOAAAAAAAA="), // sets bit 23 (past n=20) in 8-byte buffer
    ] {
        check_bad_report(
            tag,
            ecoli_json.replace("\"/wMAAAAAAAA=\"", &format!("\"{b64}\"")),
        )?;
    }

    // Build valid positional indicators, labels, and bound JSON order receipt.
    let mut lbl_ok = String::new();
    let mut ind_ok = String::from("g0\trule call\n");
    let mut order_buf = String::new();
    for i in 0..20usize {
        let res = i < 10;
        lbl_ok.push_str(&format!("s{i}\t{}\n", if res { "R" } else { "S" }));
        ind_ok.push_str(if res { "1\t1\n" } else { "0\t0\n" });
        order_buf.push_str(&format!("s{i}\n"));
    }
    std::fs::write(&valid_lbl, &lbl_ok)?;
    std::fs::write(&valid_ind, &ind_ok)?;
    let ind_sha = sha256_hex(ind_ok.as_bytes());
    let order_sha = sha256_hex(order_buf.as_bytes());
    let receipt_json = format!(
        "{{\"format\":\"{ORDER_RECEIPT_FORMAT}\",\"indicators_sha256\":\"{ind_sha}\",\"sample_order_sha256\":\"{order_sha}\"}}\n"
    );
    std::fs::write(&valid_receipt, &receipt_json)?;

    let cohort = load_report(&ecoli_rep, ReportRole::Ecoli)?;

    // Wrong indicators hash, wrong order hash, extra receipt key, empty column name,
    // duplicate label ID, non-binary cell, and excess row must all fail.
    let bad_ind_hash_rec = dir.join("bad_ind_hash_receipt.json");
    std::fs::write(
        &bad_ind_hash_rec,
        receipt_json.replace(&ind_sha, &"0".repeat(64)),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &valid_ind, &valid_lbl, &bad_ind_hash_rec).is_err(),
        "mismatched indicators_sha256 in order receipt must fail"
    );
    let bad_order_hash_rec = dir.join("bad_order_hash_receipt.json");
    std::fs::write(
        &bad_order_hash_rec,
        receipt_json.replace(&order_sha, &"0".repeat(64)),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &valid_ind, &valid_lbl, &bad_order_hash_rec).is_err(),
        "mismatched sample_order_sha256 in order receipt must fail"
    );
    let extra_key_rec = dir.join("extra_key_receipt.json");
    std::fs::write(
        &extra_key_rec,
        receipt_json.replace("}\n", ",\"extra\":1}\n"),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &valid_ind, &valid_lbl, &extra_key_rec).is_err(),
        "extra key in order receipt must fail"
    );
    let empty_col_ind = dir.join("empty_col.tsv");
    let empty_col_text = ind_ok.replacen("g0\trule call", " \trule call", 1);
    let empty_col_rec = dir.join("empty_col_receipt.json");
    std::fs::write(&empty_col_ind, &empty_col_text)?;
    std::fs::write(
        &empty_col_rec,
        receipt_json.replace(&ind_sha, &sha256_hex(empty_col_text.as_bytes())),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &empty_col_ind, &valid_lbl, &empty_col_rec).is_err(),
        "empty indicator column name must fail"
    );
    let dup_lbl = dir.join("dup_lbl.tsv");
    std::fs::write(&dup_lbl, format!("{lbl_ok}s0\tR\n"))?;
    ensure!(
        load_ecoli_indicators(&cohort, &valid_ind, &dup_lbl, &valid_receipt).is_err(),
        "duplicate label id must fail"
    );
    let bad_cell = dir.join("bad_cell.tsv");
    let bad_cell_text = ind_ok.replacen("1\t1", "2\t1", 1);
    let bad_cell_rec = dir.join("bad_cell_receipt.json");
    std::fs::write(&bad_cell, &bad_cell_text)?;
    std::fs::write(
        &bad_cell_rec,
        receipt_json.replace(&ind_sha, &sha256_hex(bad_cell_text.as_bytes())),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &bad_cell, &valid_lbl, &bad_cell_rec).is_err(),
        "non-binary indicator cell must fail"
    );
    let excess_ind = dir.join("excess.tsv");
    let excess_text = format!("{ind_ok}0\t0\n");
    let excess_rec = dir.join("excess_receipt.json");
    std::fs::write(&excess_ind, &excess_text)?;
    std::fs::write(
        &excess_rec,
        receipt_json.replace(&ind_sha, &sha256_hex(excess_text.as_bytes())),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &excess_ind, &valid_lbl, &excess_rec).is_err(),
        "excess indicator row must fail"
    );
    // Strict TSV contract: padded binary cell and blank interior data row must fail.
    let padded_ind = dir.join("padded.tsv");
    let padded_text = ind_ok.replacen("1\t1", " 1\t1", 1);
    let padded_rec = dir.join("padded_receipt.json");
    std::fs::write(&padded_ind, &padded_text)?;
    std::fs::write(
        &padded_rec,
        receipt_json.replace(&ind_sha, &sha256_hex(padded_text.as_bytes())),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &padded_ind, &valid_lbl, &padded_rec).is_err(),
        "whitespace-padded binary indicator cell must fail"
    );
    let blank_row_ind = dir.join("blank_row.tsv");
    let blank_row_text = ind_ok.replacen("1\t1\n", "1\t1\n\n", 1);
    let blank_row_rec = dir.join("blank_row_receipt.json");
    std::fs::write(&blank_row_ind, &blank_row_text)?;
    std::fs::write(
        &blank_row_rec,
        receipt_json.replace(&ind_sha, &sha256_hex(blank_row_text.as_bytes())),
    )?;
    ensure!(
        load_ecoli_indicators(&cohort, &blank_row_ind, &valid_lbl, &blank_row_rec).is_err(),
        "blank interior data row in indicators must fail"
    );

    // 2. Execute the REAL benchmark & manifest pipeline end-to-end into `out_json`,
    //    re-parse the actual serialized JSON, and inspect manifest, order_binding,
    //    split_columns, dynamic panel labels, omitted records, and no-clobber protection.
    let run_args = parse_args_from(vec![
        "--ecoli-report".into(),
        ecoli_rep.display().to_string(),
        "--ecoli-indicators".into(),
        valid_ind.display().to_string(),
        "--ecoli-labels".into(),
        valid_lbl.display().to_string(),
        "--ecoli-order-receipt".into(),
        valid_receipt.display().to_string(),
        "--kpneu-report".into(),
        kpneu_rep.display().to_string(),
        "--out-json".into(),
        out_json.display().to_string(),
    ])?;
    let _ = execute_benchmarks(&run_args)?;
    let out_bytes = std::fs::read(&out_json)?;
    let parsed: Value = serde_json::from_slice(&out_bytes)?;
    let sm = &parsed["source_manifest"];
    ensure!(sm["format"] == BENCH_FORMAT, "manifest format mismatch");
    let m_inputs = sm["inputs"].as_array().context("manifest inputs array")?;
    ensure!(
        m_inputs.len() == 5,
        "expected 5 manifest inputs (ecoli_report, ind, lbl, receipt, kpneu_report)"
    );
    ensure!(m_inputs[0]["role"] == "ecoli_report");
    ensure!(
        m_inputs[0]["feature_names"] == serde_json::json!(["feature_7", "feature_0"]),
        "feature_names must preserve actual feature ID order"
    );
    ensure!(m_inputs[0]["split_columns"][0]["scheme"] == "random");
    ensure!(
        m_inputs[0]["split_columns"][0]["learners"] == serde_json::json!(["l1", "l2", "catalog"])
    );
    ensure!(sm["order_binding"]["indicators_sha256"] == ind_sha);
    ensure!(sm["order_binding"]["sample_order_sha256"] == order_sha);
    ensure!(sm["order_binding"]["receipt_sha256"] == sha256_hex(receipt_json.as_bytes()));
    let m_omitted = sm["omitted"].as_array().context("manifest omitted array")?;
    ensure!(
        m_omitted.iter().any(|o| o["item"] == "split:lineage"),
        "expected unavailable lineage split in omitted"
    );
    ensure!(
        m_omitted
            .iter()
            .any(|o| o["item"] == "stored_oof_with_catalog:random"),
        "expected missing catalog omission for kpneu split"
    );
    let bin_arr = parsed["binary"].as_array().context("binary array")?;
    let panels: HashSet<&str> = bin_arr.iter().filter_map(|b| b["panel"].as_str()).collect();
    ensure!(panels.contains("X1_without_rule_call"));
    ensure!(panels.contains("X2_with_rule_call"));
    ensure!(panels.contains("rev14_k31_2learners_oof"));
    ensure!(panels.contains("rev14_k31_3learners_with_catalog_oof"));
    ensure!(
        m_omitted
            .iter()
            .any(|o| o["item"] == "rev14_k31_2learners_oof:random:combiners"),
        "non-nested stored-OOF combiner refusal must be recorded in omitted"
    );
    ensure!(
        m_omitted
            .iter()
            .any(|o| o["item"] == "late_fusion_lineage_cv:report_kmers"),
        "report.json full-cohort-selected k-mer late-fusion refusal must be recorded in omitted"
    );
    for b in bin_arr {
        let rows = b["rows"].as_array().context("binary rows array")?;
        if b["panel"].as_str().is_some_and(|p| p.ends_with("_oof")) {
            ensure!(
                rows.iter().all(|r| {
                    let l = r["learner"].as_str().unwrap_or("");
                    l != "combiner_simplex" && l != "combiner_stacked_l2"
                }),
                "stored outer-OOF panel must not emit leaked non-nested combiner rows"
            );
        }
        ensure!(
            rows.iter().all(|r| {
                let l = r["learner"].as_str().unwrap_or("");
                l != "report_kmers_enet" && l != "late_fusion_2stage"
            }),
            "report.json cohort without fold-independent sequence matrix must not emit late-fusion CV rows"
        );
    }

    // Verify fold-independent sequence matrices run full late-fusion lineage CV cleanly.
    let mut raw_seq_cohort = load_report(&ecoli_rep, ReportRole::Ecoli)?;
    ensure!(
        !raw_seq_cohort.kmer_x_fold_independent,
        "load_report must mark report.json features as not fold-independent"
    );
    raw_seq_cohort.kmer_x_fold_independent = true;
    let mut lf_omitted = Vec::new();
    let lf_bench = run_late_fusion_lineage_cv(&raw_seq_cohort, &mut lf_omitted)?
        .context("fold-independent cohort must run late_fusion_lineage_cv")?;
    ensure!(
        lf_omitted.is_empty() && lf_bench.rows.len() == 3,
        "fold-independent late_fusion_lineage_cv must emit 3 rows without omission"
    );

    // 3. Verify missing `'rule call'` column path AND dynamic `counts.k` panel label (k=21).
    let k21_rep = dir.join("ecoli_k21.json");
    std::fs::write(&k21_rep, ecoli_json.replace("\"k\":31", "\"k\":21"))?;
    let no_rule_ind = dir.join("no_rule_ind.tsv");
    let mut no_rule_text = String::from("g0\n");
    for i in 0..20usize {
        no_rule_text.push_str(if i < 10 { "1\n" } else { "0\n" });
    }
    std::fs::write(&no_rule_ind, &no_rule_text)?;
    let no_rule_sha = sha256_hex(no_rule_text.as_bytes());
    let no_rule_rec = dir.join("no_rule_receipt.json");
    std::fs::write(&no_rule_rec, receipt_json.replace(&ind_sha, &no_rule_sha))?;
    let no_rule_out = dir.join("out_norule_k21.json");
    let no_rule_args = parse_args_from(vec![
        "--ecoli-report".into(),
        k21_rep.display().to_string(),
        "--ecoli-indicators".into(),
        no_rule_ind.display().to_string(),
        "--ecoli-labels".into(),
        valid_lbl.display().to_string(),
        "--ecoli-order-receipt".into(),
        no_rule_rec.display().to_string(),
        "--out-json".into(),
        no_rule_out.display().to_string(),
    ])?;
    let _ = execute_benchmarks(&no_rule_args)?;
    let parsed_nr: Value = serde_json::from_slice(&std::fs::read(&no_rule_out)?)?;
    let nr_panels: HashSet<&str> = parsed_nr["binary"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|b| b["panel"].as_str())
        .collect();
    ensure!(nr_panels.contains("X1_all_indicator_cols"));
    ensure!(nr_panels.contains("rev14_k21_2learners_oof"));
    ensure!(nr_panels.contains("rev14_k21_3learners_with_catalog_oof"));
    ensure!(!nr_panels.contains("rev14_k31_2learners_oof"));
    ensure!(
        parsed_nr["source_manifest"]["omitted"]
            .as_array()
            .unwrap()
            .iter()
            .any(|o| o["item"] == "indicators:without_rule_call"),
        "missing rule call column must be recorded in omitted"
    );

    // No-clobber check: re-running to the same --out-json refuses overwrite and preserves original bytes.
    ensure!(
        execute_benchmarks(&run_args).is_err(),
        "no-clobber write must refuse overwriting existing output JSON"
    );
    ensure!(std::fs::read(&out_json)? == out_bytes);

    drop(temp_guard);
    println!("engine-bench --self-test: ALL CONTRACT CHECKS PASSED");
    Ok(())
}

fn main() -> Result<()> {
    let args = parse_args_from(std::env::args().skip(1))?;
    if args.self_test {
        return run_self_test();
    }
    let _ = execute_benchmarks(&args)?;
    Ok(())
}
