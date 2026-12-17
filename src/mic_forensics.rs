//! Clinical MIC surveillance data-forensics audit and opt-in harmonization
//! (`grm mic-audit`).
//!
//! Detects and harmonizes six recurring real-world clinical AST dataset
//! corruptions identified in CRyPTIC *Mycobacterium tuberculosis* and GPS
//! *Streptococcus pneumoniae* surveillance audits:
//!
//! 1. **Mislabeled disc-diffusion zone diameters in MIC columns** (e.g.
//!    `AGAR DILUTION` rows containing integer `6..36` mm zone diameters with
//!    strongly negative correlation against WGS/reported resistance and a
//!    non-power-of-2 integer distribution).
//! 2. **Constant scale multipliers** such as 20x combined TMP:SMX VITEK-2
//!    concentrations (`<10, 20, 40, 80, 160, >320` mg/L instead of 1x TMP
//!    `<=0.5..>16` mg/L), 19x SMX-component shifts, 10x decimal shifts, and
//!    1000x `ng/mL`-as-`mg/L` shifts.
//! 3. **Ordinal S/I/R codes (`1/2/3`) and mixed unlabeled disc zones** in
//!    numeric MIC columns (e.g. blank-method strata mixing `1/2/3` ordinal
//!    codes with `6..32` mm zones).
//! 4. **Implicit strip/panel-ceiling right-censoring pileups** (e.g. Etest
//!    rows piled at exact `32 mg/L` without `>=`, representing censored
//!    `>= 32 mg/L`).
//! 5. **Silent `I -> R` (or `I -> S`) collapse** across cohorts or label
//!    pipelines (e.g. CRyPTIC isoniazid intermediate `0.2/0.4 mg/L` isolates
//!    silently collapsed into `R`, conflating low-level promoter variants with
//!    high-level `katG S315`).
//! 6. **Reserve-drug ECOFF borderline jitter and single-test PPV inflation**
//!    via the exact Gaussian CDF under laboratory repeatability jitter
//!    `sigma_lab` (in log2 dilutions).
//!
//! This module is strictly opt-in and standalone; it does not alter
//! `crate::curate` default behavior or `crate::analysis::EVALUATION_REVISION`.

use crate::curate::{Call, Censor, Mic, parse_call};
use crate::layout::ensure_parent;
use anyhow::{Context, Result, bail, ensure};
use flate2::read::GzDecoder;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Schema version tag for deterministic `ForensicsReport` JSON outputs.
pub const REPORT_SCHEMA: &str = "grm-mic-forensics-v1";

/// Default candidate constant scale multipliers tested by
/// [`detect_scale_multiplier`]:
/// - `20.0`: 1:19 TMP:SMX combined total concentration (e.g. VITEK-2)
/// - `19.0`: 1:19 TMP:SMX reported by SMX component
/// - `10.0`: 10x decimal-point / `mg/100mL` shift
/// - `1000.0`: `ug/L` or `ng/mL` reported in an `mg/L` column
pub const DEFAULT_SCALE_FACTORS: &[f64] = &[20.0, 19.0, 10.0, 1000.0];

/// Default laboratory repeatability jitter (`sigma_lab`, in log2 dilutions)
/// for reserve-drug ECOFF PPV audits (CRyPTIC UKMYC empirical repeatability).
pub const DEFAULT_SIGMA_LAB: f64 = 0.85;

/// Default minimum-cell suppression threshold applied by
/// [`ForensicsReport::redacted_aggregate`] and [`AuditConfig::redact_ids`].
pub const DEFAULT_MIN_CELL: usize = 5;

const MIN_STRATUM_RECORDS: usize = 5;
const DISC_ZONE_MIN_MM: i32 = 6;
const DISC_ZONE_MAX_MM: i32 = 50;

/// Default minimum fraction of numeric records in a `(group, method)` stratum
/// that must be integers in `[6, 50]` mm to trigger the dedicated zone-diameter
/// contamination guard.
pub const DEFAULT_ZONE_CONTAM_MIN_FRACTION: f64 = 0.75;

/// Default maximum fraction of numeric records `< 1.0` mg/L permitted before
/// the dedicated zone-diameter contamination guard rules out a genuine MIC plate.
pub const DEFAULT_ZONE_CONTAM_MAX_BELOW_ONE: f64 = 0.05;

/// Standard Etest / gradient-strip half-dilution integer concentrations in
/// `6..=50` mg/L (in addition to exact powers of 2 `{8, 16, 32}`).
const ETEST_HALF_STEP_INTS: &[i32] = &[6, 12, 24, 48];

/// Standard power-of-2 panel or gradient-strip ceiling concentrations (mg/L).
const STANDARD_CEILINGS: &[f64] = &[8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0];

/// Plausible clinical 1x log2 MIC range (`[-6, 6]`, i.e. `0.015625..=64` mg/L)
/// used to score scale-multiplier candidates when no clean 1x baseline exists.
const CLINICAL_MIC_LOG2_MIN: f64 = -6.0;
const CLINICAL_MIC_LOG2_MAX: f64 = 6.0;

fn default_censor() -> Censor {
    Censor::Exact
}

/// One quantitative AST record audited by `grm mic-audit`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AuditRecord {
    pub sample_id: String,
    /// Cohort stratum such as country, study, BioProject, or laboratory.
    #[serde(default, alias = "country")]
    pub group: String,
    /// Reported laboratory AST method (e.g. `"BROTH MICRODILUTION"`,
    /// `"AGAR DILUTION"`, `"VITEK 2"`, `"Etest"`, or `""`).
    #[serde(default)]
    pub method: String,
    /// Raw unmodified measurement string (e.g. `"<10"`, `"20"`, `"<=0.5"`, `"32"`).
    #[serde(default)]
    pub raw_mic_str: String,
    /// Parsed positive finite numeric value (unrounded `f64`), if parseable.
    #[serde(default)]
    pub parsed_val: Option<f64>,
    /// Censoring direction reused from [`crate::curate::Censor`].
    #[serde(default = "default_censor")]
    pub censor: Censor,
    /// Reported phenotypic S/I/R call, if present.
    #[serde(default)]
    pub reported_sir: Option<Call>,
    /// Optional WGS / genotype-predicted S/I/R call.
    #[serde(default)]
    pub wgs_sir: Option<Call>,
}

impl AuditRecord {
    /// Construct an [`AuditRecord`] from raw strings, parsing `raw_mic_str`
    /// into `parsed_val` and `censor`.
    pub fn new(
        sample_id: impl Into<String>,
        group: impl Into<String>,
        method: impl Into<String>,
        raw_mic_str: impl Into<String>,
        reported_sir: Option<Call>,
        wgs_sir: Option<Call>,
    ) -> Self {
        let raw = raw_mic_str.into();
        let (parsed_val, censor) = parse_raw_mic_str(&raw);
        Self {
            sample_id: sample_id.into(),
            group: group.into(),
            method: method.into(),
            raw_mic_str: raw,
            parsed_val,
            censor,
            reported_sir,
            wgs_sir,
        }
    }

    /// Return the base-2 logarithm of `parsed_val` when positive and finite.
    pub fn log2_val(&self) -> Option<f64> {
        self.parsed_val
            .filter(|v| *v > 0.0 && v.is_finite())
            .map(f64::log2)
    }

    /// Convert this record into [`crate::curate::Mic`] following the exact
    /// censoring-step semantics of `crate::curate::parse_mic` (`<=` at `step`,
    /// `<` at `step - 1`, `>` at `step`, `>=` at `step - 1`).
    pub fn to_curate_mic(&self) -> Option<Mic> {
        let val = self.parsed_val?;
        let (sign, _) = split_mic_sign(&self.raw_mic_str);
        curate_mic_from_val(val, self.censor, sign)
    }

    fn normalized_method(&self) -> String {
        self.method.trim().to_ascii_uppercase()
    }

    fn stratum_key(&self) -> (String, String) {
        (self.group.trim().to_string(), self.normalized_method())
    }
}

/// Convert a positive finite MIC value, [`crate::curate::Censor`], and raw
/// inequality sign into [`crate::curate::Mic`] using the exact step rules of
/// `crate::curate::parse_mic` (`<=` at `step`, `<` at `step - 1`, `>` at
/// `step`, `>=` at `step - 1`).
fn curate_mic_from_val(val: f64, censor: Censor, raw_sign: &str) -> Option<Mic> {
    if !(val > 0.0 && val.is_finite()) {
        return None;
    }
    let step = val.log2().round() as i32;
    let mic = match censor {
        Censor::Exact => Mic {
            log2: step,
            censor: Censor::Exact,
        },
        Censor::AtMost => {
            let adj = if raw_sign == "<" { step - 1 } else { step };
            Mic {
                log2: adj,
                censor: Censor::AtMost,
            }
        }
        Censor::Above => {
            let adj = if matches!(raw_sign, ">=" | "=>" | "≥") {
                step - 1
            } else {
                step
            };
            Mic {
                log2: adj,
                censor: Censor::Above,
            }
        }
    };
    Some(mic)
}

/// Split an optional leading inequality operator from a raw MIC string.
pub fn split_mic_sign(raw: &str) -> (&str, &str) {
    let raw = raw.trim();
    for sign in ["<=", ">=", "=<", "=>", "≤", "≥", "<", ">", "="] {
        if let Some(rest) = raw.strip_prefix(sign) {
            return (sign, rest.trim());
        }
    }
    ("", raw)
}

/// Parse a raw MIC string (e.g. `"<=0.5"`, `"<10"`, `">320"`, `"2/38"`, `"32"`)
/// into an unrounded positive finite `f64` and a [`crate::curate::Censor`].
///
/// For combination strings formatted as `a/b`, the first component `a` is
/// parsed, matching `crate::curate::parse_mic`.
pub fn parse_raw_mic_str(raw: &str) -> (Option<f64>, Censor) {
    let (sign, rest) = split_mic_sign(raw);
    let censor = match sign {
        "<=" | "=<" | "≤" | "<" => Censor::AtMost,
        ">" | ">=" | "=>" | "≥" => Censor::Above,
        _ => Censor::Exact,
    };
    let first = match rest.split('/').next() {
        Some(part) => part.trim(),
        None => return (None, Censor::Exact),
    };
    if first.is_empty() {
        return (None, Censor::Exact);
    }
    match first.parse::<f64>() {
        Ok(v) if v > 0.0 && v.is_finite() => (Some(v), censor),
        _ => (None, Censor::Exact),
    }
}

/// Parse single-letter (`S`/`I`/`R`) or full-word (`Resistant`/`Susceptible`/
/// `Intermediate`) calls, reusing [`crate::curate::parse_call`].
pub fn parse_sir_call(raw: &str) -> Option<Call> {
    let trimmed = raw.trim();
    if trimmed.is_empty() {
        return None;
    }
    match trimmed.to_ascii_uppercase().as_str() {
        "S" => Some(Call::S),
        "I" => Some(Call::I),
        "R" => Some(Call::R),
        "NA" | "ND" | "NULL" | "NONE" | "-" | "." => None,
        _ => parse_call(trimmed),
    }
}

/// Distance in log2 dilutions from `val` to the nearest integer power of 2.
pub fn log2_grid_distance(val: f64) -> f64 {
    let l = val.log2();
    (l - l.round()).abs()
}

/// Check whether `val` lies on the standard clinical 1x two-fold dilution grid.
///
/// For `val >= 0.25` mg/L, clinical panels report exact powers of 2
/// (`0.25, 0.5, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, ...`), so a
/// strict `log2` tolerance (`<= 0.01`) is enforced; this deliberately rejects
/// `1000x`-shifted concentrations like `125, 250, 500, 1000` (which sit
/// `0.0342` dilutions off `128, 256, 512, 1024`).
///
/// For `val < 0.25` mg/L, clinical laboratories routinely round powers of 2 to
/// 2-3 decimals (e.g. `0.12` for `0.125`, `0.06` for `0.0625`, `0.03` for
/// `0.03125`, `0.015`/`0.016` for `0.015625`, `0.008`, `0.004`, `0.002`,
/// `0.001`), where `log2_grid_distance <= 0.065`.
pub fn is_standard_power_of_two_mic(val: f64) -> bool {
    if !(val > 0.0 && val.is_finite()) {
        return false;
    }
    let dist = log2_grid_distance(val);
    if val >= 0.25 - 1e-9 {
        dist <= 0.01
    } else {
        dist <= 0.065
    }
}

fn is_integer_value(val: f64) -> Option<i32> {
    if !(val.is_finite() && val >= (i32::MIN as f64) && val <= (i32::MAX as f64)) {
        return None;
    }
    let r = val.round();
    if (val - r).abs() <= 1e-6 {
        Some(r as i32)
    } else {
        None
    }
}

fn is_zero(v: &usize) -> bool {
    *v == 0
}

fn is_exact_zero_mic_str(rec: &AuditRecord) -> bool {
    if rec.parsed_val.is_some() || rec.censor != Censor::Exact {
        return false;
    }
    let (sign, rest) = split_mic_sign(&rec.raw_mic_str);
    if !sign.is_empty() && sign != "=" {
        return false;
    }
    let first = rest.split('/').next().map_or("", str::trim);
    if first.is_empty() {
        return false;
    }
    first
        .parse::<f64>()
        .is_ok_and(|v| v.is_finite() && v.abs() <= 1e-12)
}

/// Return `true` when `method` explicitly labels a disc-diffusion assay (e.g.
/// `DISC DIFFUSION`, `Disk diffusion`, `Kirby-Bauer`, `DD`, `KB`, `zone`),
/// matching `crate::curate::parse_mic` while excluding gradient-strip MIC
/// methods (e.g. `Etest`, `Gradient diffusion`).
pub fn is_disc_diffusion_method(method: &str) -> bool {
    let upper = method.trim().to_ascii_uppercase();
    if upper.is_empty() || is_gradient_strip_method(&upper) {
        return false;
    }
    if upper.contains("DISC")
        || upper.contains("DISK")
        || upper.contains("KIRBY")
        || upper.contains("BAUER")
        || upper.contains("DIFFUSION")
        || upper.contains("ZONE")
    {
        return true;
    }
    upper
        .split(|c: char| !c.is_ascii_alphanumeric())
        .any(|tok| matches!(tok, "DD" | "KB"))
}

fn is_disc_zone_int(val: f64) -> Option<i32> {
    let iv = is_integer_value(val)?;
    (DISC_ZONE_MIN_MM..=DISC_ZONE_MAX_MM)
        .contains(&iv)
        .then_some(iv)
}

fn is_non_mic_grid_zone_int(iv: i32) -> bool {
    if !(DISC_ZONE_MIN_MM..=DISC_ZONE_MAX_MM).contains(&iv) {
        return false;
    }
    let pow2 = iv > 0 && (iv & (iv - 1)) == 0;
    !pow2 && !ETEST_HALF_STEP_INTS.contains(&iv)
}

fn call_to_resistance_num(c: Call) -> f64 {
    match c {
        Call::S => 0.0,
        Call::I => 0.5,
        Call::R => 1.0,
    }
}

/// Pearson correlation between `xs` and `ys`; `None` if fewer than 4 points or
/// either side has zero variance.
fn pearson_r(xs: &[f64], ys: &[f64]) -> Option<f64> {
    let n = xs.len();
    if n < 4 || n != ys.len() {
        return None;
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let denom = (dx2 * dy2).sqrt();
    if denom <= 1e-12 {
        return None;
    }
    Some((num / denom).clamp(-1.0, 1.0))
}

fn median_f64(vals: &[f64]) -> Option<f64> {
    let mut sorted: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    if sorted.is_empty() {
        return None;
    }
    sorted.sort_by(f64::total_cmp);
    let mid = sorted.len() / 2;
    if sorted.len() % 2 == 1 {
        Some(sorted[mid])
    } else {
        Some(0.5 * (sorted[mid - 1] + sorted[mid]))
    }
}

fn mean_f64(vals: &[f64]) -> Option<f64> {
    if vals.is_empty() {
        return None;
    }
    Some(vals.iter().sum::<f64>() / vals.len() as f64)
}

fn unique_sorted_f64(vals: &[f64]) -> Vec<f64> {
    let mut sorted: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    sorted.sort_by(f64::total_cmp);
    let mut out = Vec::new();
    for v in sorted {
        if out
            .last()
            .is_none_or(|prev: &f64| (v - *prev).abs() > 1e-9 * v.abs().max(1.0))
        {
            out.push(v);
        }
    }
    out
}

#[cfg(test)]
fn is_explained_by_scale_shift(vals: &[f64]) -> bool {
    is_explained_by_scale_shift_with_factors(vals, DEFAULT_SCALE_FACTORS)
}

fn is_explained_by_scale_shift_with_factors(vals: &[f64], candidate_factors: &[f64]) -> bool {
    if vals.len() < MIN_STRATUM_RECORDS {
        return false;
    }
    let factors: &[f64] = if candidate_factors.is_empty() {
        DEFAULT_SCALE_FACTORS
    } else {
        candidate_factors
    };
    let raw_on_grid = vals
        .iter()
        .filter(|&&v| is_standard_power_of_two_mic(v))
        .count() as f64
        / vals.len() as f64;
    if raw_on_grid >= 0.85 {
        return false;
    }
    for &f in factors {
        if !(f > 0.0 && f.is_finite() && (f - 1.0).abs() > 1e-9) {
            continue;
        }
        let snapped = vals
            .iter()
            .filter(|&&v| is_standard_power_of_two_mic(v / f))
            .count() as f64
            / vals.len() as f64;
        if snapped >= 0.85 && snapped - raw_on_grid >= 0.40 {
            return true;
        }
    }
    false
}

// =========================================================================
// 1. Mislabeled disc-diffusion zone diameters in MIC columns
// =========================================================================

/// Detected stratum whose numeric MIC column contains mislabeled
/// disc-diffusion zone diameters (mm).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DiscZoneFinding {
    pub group: String,
    pub method: String,
    pub n_stratum_records: usize,
    pub n_zone_candidate_records: usize,
    /// Share of numeric stratum records falling in integer `6..=50` mm.
    pub zone_integer_fraction: f64,
    /// Share of `6..=50` integer candidates that are not powers of 2.
    pub non_power_of_two_fraction: f64,
    /// Count of distinct integers in `6..=50` outside both 2-fold powers of 2
    /// (`8, 16, 32`) and Etest half-steps (`6, 12, 24, 48`).
    pub distinct_non_mic_grid_ints: usize,
    pub min_val: f64,
    pub max_val: f64,
    /// Pearson correlation `r(value, is_resistant)` against `wgs_sir` (`S=0, I=0.5, R=1`).
    /// Disc zones exhibit strongly negative `r` (larger zone = susceptible).
    pub pearson_r_wgs: Option<f64>,
    /// Pearson correlation `r(value, is_resistant)` against `reported_sir`.
    pub pearson_r_reported: Option<f64>,
    pub susceptible_mean_val: Option<f64>,
    pub resistant_mean_val: Option<f64>,
    /// True when polarity against WGS or reported calls is inverted (`r <= -0.30`).
    pub inverted_polarity: bool,
    /// True when disc zones are mixed into a stratum containing other values
    /// (such as `1/2/3` ordinal codes in blank-method submissions).
    pub is_mixed_stratum: bool,
    pub affected_sample_ids: Vec<String>,
}

/// Detect strata where disc-diffusion zone diameters (integers in `6..=50` mm)
/// were entered into a numeric MIC column (e.g. Poland `AGAR DILUTION` rows
/// with integer `6..36` mm zones and `r = -0.955` vs WGS resistance, or
/// unlabeled `6..32` mm zones mixed into blank-method cohorts), using
/// [`DEFAULT_SCALE_FACTORS`] to avoid confusing scale-shifted MICs for zones.
pub fn detect_mislabeled_disc_zones(records: &[AuditRecord]) -> Vec<DiscZoneFinding> {
    detect_mislabeled_disc_zones_with_factors(records, DEFAULT_SCALE_FACTORS)
}

/// Detect strata where disc-diffusion zone diameters were entered into a
/// numeric MIC column, excluding strata explained by any multiplier in
/// `candidate_factors` (defaulting to [`DEFAULT_SCALE_FACTORS`] when empty).
pub fn detect_mislabeled_disc_zones_with_factors(
    records: &[AuditRecord],
    candidate_factors: &[f64],
) -> Vec<DiscZoneFinding> {
    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    let mut findings = Vec::new();
    for ((group, method), rows) in strata {
        let numeric: Vec<&AuditRecord> = rows
            .iter()
            .copied()
            .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
            .collect();
        let explicit_disc_method = is_disc_diffusion_method(&method);
        if explicit_disc_method {
            if numeric.is_empty() {
                continue;
            }
            let all_vals: Vec<f64> = numeric.iter().filter_map(|r| r.parsed_val).collect();
            let zone_rows_count = numeric
                .iter()
                .filter(|r| r.parsed_val.and_then(is_disc_zone_int).is_some())
                .count();
            let zone_fraction = zone_rows_count as f64 / numeric.len() as f64;
            let non_pow2_count = all_vals
                .iter()
                .filter(|&&v| {
                    is_integer_value(v).is_none_or(|iv| !(iv > 0 && (iv & (iv - 1)) == 0))
                })
                .count();
            let non_pow2_fraction = non_pow2_count as f64 / all_vals.len() as f64;
            let distinct_non_mic_grid_ints = all_vals
                .iter()
                .filter_map(|&v| is_integer_value(v))
                .filter(|&iv| {
                    !(iv > 0 && (iv & (iv - 1)) == 0) && !ETEST_HALF_STEP_INTS.contains(&iv)
                })
                .collect::<BTreeSet<i32>>()
                .len();
            let r_wgs = correlation_vs_call(&numeric, |r| r.wgs_sir);
            let r_rep = correlation_vs_call(&numeric, |r| r.reported_sir);
            let inverted_polarity =
                r_wgs.is_some_and(|r| r <= -0.30) || r_rep.is_some_and(|r| r <= -0.30);
            let (s_mean, r_mean) = mean_by_call(&numeric);
            let min_val = all_vals.iter().copied().fold(f64::INFINITY, f64::min);
            let max_val = all_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let mut affected_sample_ids: Vec<String> =
                numeric.iter().map(|r| r.sample_id.clone()).collect();
            affected_sample_ids.sort();
            affected_sample_ids.dedup();

            findings.push(DiscZoneFinding {
                group,
                method,
                n_stratum_records: rows.len(),
                n_zone_candidate_records: numeric.len(),
                zone_integer_fraction: zone_fraction,
                non_power_of_two_fraction: non_pow2_fraction,
                distinct_non_mic_grid_ints,
                min_val,
                max_val,
                pearson_r_wgs: r_wgs,
                pearson_r_reported: r_rep,
                susceptible_mean_val: s_mean,
                resistant_mean_val: r_mean,
                inverted_polarity,
                is_mixed_stratum: false,
                affected_sample_ids,
            });
            continue;
        }
        if numeric.len() < MIN_STRATUM_RECORDS {
            continue;
        }

        let all_vals: Vec<f64> = numeric.iter().filter_map(|r| r.parsed_val).collect();
        let zone_rows: Vec<&AuditRecord> = numeric
            .iter()
            .copied()
            .filter(|r| r.parsed_val.and_then(is_disc_zone_int).is_some())
            .collect();
        if zone_rows.len() < MIN_STRATUM_RECORDS {
            continue;
        }

        let zone_ints: Vec<i32> = zone_rows
            .iter()
            .filter_map(|r| r.parsed_val.and_then(is_disc_zone_int))
            .collect();
        let zone_fraction = zone_rows.len() as f64 / numeric.len() as f64;
        let non_pow2_count = zone_ints
            .iter()
            .filter(|&&iv| !(iv > 0 && (iv & (iv - 1)) == 0))
            .count();
        let non_pow2_fraction = non_pow2_count as f64 / zone_ints.len() as f64;
        let non_mic_grid_set: BTreeSet<i32> = zone_ints
            .iter()
            .copied()
            .filter(|&iv| is_non_mic_grid_zone_int(iv))
            .collect();
        let distinct_non_mic_grid_ints = non_mic_grid_set.len();

        // Check whether non-zone rows in a mixed stratum are small ordinal-like codes (1/2/3).
        let non_zone_rows: Vec<&AuditRecord> = numeric
            .iter()
            .copied()
            .filter(|r| r.parsed_val.and_then(is_disc_zone_int).is_none())
            .collect();
        let non_zone_are_ordinal = !non_zone_rows.is_empty()
            && non_zone_rows
                .iter()
                .filter_map(|r| r.parsed_val.and_then(is_integer_value))
                .filter(|&iv| matches!(iv, 1..=3))
                .count() as f64
                / non_zone_rows.len() as f64
                >= 0.85;

        let eval_rows = if non_zone_are_ordinal {
            &zone_rows
        } else if zone_fraction >= 0.70 {
            &numeric
        } else {
            continue;
        };

        let r_wgs = correlation_vs_call(eval_rows, |r| r.wgs_sir);
        let r_rep = correlation_vs_call(eval_rows, |r| r.reported_sir);
        let best_r = r_wgs.or(r_rep);

        // Positive correlation against resistance confirms true MIC polarity,
        // not disc-diffusion zone diameters.
        if best_r.is_some_and(|r| r >= 0.20) {
            continue;
        }
        let inverted_polarity =
            r_wgs.is_some_and(|r| r <= -0.30) || r_rep.is_some_and(|r| r <= -0.30);

        // Do not confuse clean scale-shifted MICs (e.g. 10, 20, 40) without
        // inverted polarity for disc zones.
        if !inverted_polarity
            && is_explained_by_scale_shift_with_factors(&all_vals, candidate_factors)
        {
            continue;
        }

        let is_mixed_stratum = zone_fraction < 0.70
            || (non_zone_are_ordinal && non_zone_rows.len() >= MIN_STRATUM_RECORDS);
        let triggered = if zone_fraction >= 0.70 {
            non_pow2_fraction >= 0.35
                && (inverted_polarity
                    || (distinct_non_mic_grid_ints >= 3 && best_r.is_none_or(|r| r < 0.20)))
        } else {
            non_zone_are_ordinal
                && non_pow2_fraction >= 0.40
                && (inverted_polarity || distinct_non_mic_grid_ints >= 4)
        };

        if !triggered {
            continue;
        }

        let (s_mean, r_mean) = mean_by_call(eval_rows);
        let min_val = *zone_ints.iter().min().unwrap_or(&0) as f64;
        let max_val = *zone_ints.iter().max().unwrap_or(&0) as f64;
        let mut affected_sample_ids: Vec<String> =
            zone_rows.iter().map(|r| r.sample_id.clone()).collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        findings.push(DiscZoneFinding {
            group,
            method,
            n_stratum_records: rows.len(),
            n_zone_candidate_records: zone_rows.len(),
            zone_integer_fraction: zone_fraction,
            non_power_of_two_fraction: non_pow2_fraction,
            distinct_non_mic_grid_ints,
            min_val,
            max_val,
            pearson_r_wgs: r_wgs,
            pearson_r_reported: r_rep,
            susceptible_mean_val: s_mean,
            resistant_mean_val: r_mean,
            inverted_polarity,
            is_mixed_stratum,
            affected_sample_ids,
        });
    }

    findings
}

fn correlation_vs_call<F>(rows: &[&AuditRecord], get_call: F) -> Option<f64>
where
    F: Fn(&AuditRecord) -> Option<Call>,
{
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for r in rows {
        if let (Some(v), Some(c)) = (r.parsed_val, get_call(r)) {
            xs.push(v);
            ys.push(call_to_resistance_num(c));
        }
    }
    pearson_r(&xs, &ys)
}

fn mean_by_call(rows: &[&AuditRecord]) -> (Option<f64>, Option<f64>) {
    let mut s_vals = Vec::new();
    let mut r_vals = Vec::new();
    for r in rows {
        let call = r.wgs_sir.or(r.reported_sir);
        if let (Some(v), Some(c)) = (r.parsed_val, call) {
            match c {
                Call::S => s_vals.push(v),
                Call::R => r_vals.push(v),
                Call::I => {}
            }
        }
    }
    (mean_f64(&s_vals), mean_f64(&r_vals))
}

// =========================================================================
// 1b. Dedicated mm zone-diameter contamination guard
// =========================================================================

/// Threshold configuration for [`detect_zone_diameter_contamination_with_config`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ZoneDiameterGuardConfig {
    /// Minimum numeric records required to audit a `(group, method)` stratum.
    /// Default `5`.
    pub min_stratum_records: usize,
    /// Minimum share of numeric values that must be integers in
    /// `[min_zone_mm, max_zone_mm]`. Default `0.75`.
    pub min_zone_integer_fraction: f64,
    /// Strict upper bound on the share of numeric values `< 1.0` mg/L.
    /// Default `0.05`.
    pub max_below_one_fraction: f64,
    /// Inclusive lower integer bound for disk zone diameters (mm). Default `6`.
    pub min_zone_mm: i32,
    /// Inclusive upper integer bound for disk zone diameters (mm). Default `50`.
    pub max_zone_mm: i32,
}

impl Default for ZoneDiameterGuardConfig {
    fn default() -> Self {
        Self {
            min_stratum_records: MIN_STRATUM_RECORDS,
            min_zone_integer_fraction: DEFAULT_ZONE_CONTAM_MIN_FRACTION,
            max_below_one_fraction: DEFAULT_ZONE_CONTAM_MAX_BELOW_ONE,
            min_zone_mm: DISC_ZONE_MIN_MM,
            max_zone_mm: DISC_ZONE_MAX_MM,
        }
    }
}

/// Detected `(group, method)` stratum suspected of containing millimeter
/// disc-diffusion zone diameters stored in a quantitative mg/L MIC column.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ZoneDiameterSuspectGroup {
    pub group: String,
    pub method: String,
    pub n_stratum_records: usize,
    pub n_numeric_records: usize,
    pub n_zone_int_records: usize,
    pub n_below_one_records: usize,
    /// Share of numeric stratum records that are integers in `[6, 50]`.
    pub zone_integer_fraction: f64,
    /// Share of numeric stratum records strictly `< 1.0`.
    pub below_one_fraction: f64,
    /// Share of numeric stratum records that are not exact integer powers of 2.
    pub non_power_of_two_fraction: f64,
    /// Count of distinct integers in `[6, 50]` outside both 2-fold powers of 2
    /// (`8, 16, 32`) and Etest half-steps (`6, 12, 24, 48`).
    pub distinct_non_mic_grid_ints: usize,
    pub min_val: f64,
    pub max_val: f64,
    /// True when `method` explicitly labels a disk/disc-diffusion or zone assay.
    pub is_disc_method: bool,
    /// True when numeric values show inverted polarity (`r <= -0.30`) against
    /// resistance calls (`wgs_sir` or `reported_sir`).
    pub inverted_polarity: bool,
    /// True when numeric values sit inside a tight non-MIC-grid integer band
    /// characteristic of millimeter zone-diameter readings.
    pub tight_integer_band: bool,
    pub pearson_r_wgs: Option<f64>,
    pub pearson_r_reported: Option<f64>,
    pub diagnostic_reasons: Vec<String>,
    pub affected_sample_ids: Vec<String>,
}

/// Detect `(group, method)` strata claiming mg/L MICs that match the empirical
/// millimeter zone-diameter contamination signature: `>= 75%` of numeric values
/// are integers in `[6, 50]` and `< 5%` are `< 1.0` mg/L, confirmed by either an
/// explicit disk/disc method label, inverted resistance polarity, or a tight
/// non-MIC-grid integer band (excluding clean power-of-2 broth microdilution,
/// Etest half-step plates, and scale-shifted strata).
pub fn detect_zone_diameter_contamination(
    records: &[AuditRecord],
) -> Vec<ZoneDiameterSuspectGroup> {
    detect_zone_diameter_contamination_with_config(
        records,
        DEFAULT_SCALE_FACTORS,
        &ZoneDiameterGuardConfig::default(),
    )
}

/// Detect mm zone-diameter contamination while skipping strata explained by any
/// constant scale multiplier in `candidate_factors`.
pub fn detect_zone_diameter_contamination_with_factors(
    records: &[AuditRecord],
    candidate_factors: &[f64],
) -> Vec<ZoneDiameterSuspectGroup> {
    detect_zone_diameter_contamination_with_config(
        records,
        candidate_factors,
        &ZoneDiameterGuardConfig::default(),
    )
}

/// Detect mm zone-diameter contamination with explicit [`ZoneDiameterGuardConfig`].
pub fn detect_zone_diameter_contamination_with_config(
    records: &[AuditRecord],
    candidate_factors: &[f64],
    cfg: &ZoneDiameterGuardConfig,
) -> Vec<ZoneDiameterSuspectGroup> {
    let min_records = cfg.min_stratum_records.max(1);
    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    let mut suspects = Vec::new();
    for ((group, method), rows) in strata {
        let numeric: Vec<&AuditRecord> = rows
            .iter()
            .copied()
            .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
            .collect();
        if numeric.len() < min_records {
            continue;
        }

        let all_vals: Vec<f64> = numeric.iter().filter_map(|r| r.parsed_val).collect();
        let n_numeric = numeric.len();
        let n_num_f = n_numeric as f64;

        let zone_rows: Vec<&AuditRecord> = numeric
            .iter()
            .copied()
            .filter(|r| {
                r.parsed_val
                    .and_then(is_integer_value)
                    .is_some_and(|iv| (cfg.min_zone_mm..=cfg.max_zone_mm).contains(&iv))
            })
            .collect();
        let n_zone_int = zone_rows.len();
        let zone_integer_fraction = n_zone_int as f64 / n_num_f;

        let n_below_one = all_vals.iter().filter(|&&v| v < 1.0 - 1e-9).count();
        let below_one_fraction = n_below_one as f64 / n_num_f;

        if zone_integer_fraction < cfg.min_zone_integer_fraction
            || below_one_fraction >= cfg.max_below_one_fraction
        {
            continue;
        }

        let is_disc_method = is_disc_diffusion_method(&method);
        let non_pow2_count = all_vals
            .iter()
            .filter(|&&v| is_integer_value(v).is_none_or(|iv| !(iv > 0 && (iv & (iv - 1)) == 0)))
            .count();
        let non_power_of_two_fraction = non_pow2_count as f64 / n_num_f;

        let distinct_non_mic_grid_ints = zone_rows
            .iter()
            .filter_map(|r| r.parsed_val.and_then(is_integer_value))
            .filter(|&iv| is_non_mic_grid_zone_int(iv))
            .collect::<BTreeSet<i32>>()
            .len();

        let r_wgs = correlation_vs_call(&numeric, |r| r.wgs_sir);
        let r_rep = correlation_vs_call(&numeric, |r| r.reported_sir);
        let best_r = r_wgs.or(r_rep);
        let inverted_polarity =
            r_wgs.is_some_and(|r| r <= -0.30) || r_rep.is_some_and(|r| r <= -0.30);

        let tight_integer_band =
            non_power_of_two_fraction >= 0.25 && distinct_non_mic_grid_ints >= 2;

        if !is_disc_method {
            if !inverted_polarity
                && is_explained_by_scale_shift_with_factors(&all_vals, candidate_factors)
            {
                continue;
            }
            if !inverted_polarity && best_r.is_some_and(|r| r >= 0.25) {
                continue;
            }
            if !inverted_polarity && !tight_integer_band {
                continue;
            }
        }

        let min_val = all_vals.iter().copied().fold(f64::INFINITY, f64::min);
        let max_val = all_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);

        let mut diagnostic_reasons = vec![
            format!(
                "zone_int_band_{}_{}:{:.1}%",
                cfg.min_zone_mm,
                cfg.max_zone_mm,
                zone_integer_fraction * 100.0
            ),
            format!("sub_1_mg_l_depleted:{:.1}%", below_one_fraction * 100.0),
        ];
        if is_disc_method {
            diagnostic_reasons.push("explicit_disc_method".to_string());
        }
        if inverted_polarity {
            diagnostic_reasons.push("inverted_resistance_polarity".to_string());
        }
        if tight_integer_band {
            diagnostic_reasons.push(format!(
                "tight_non_mic_integer_band:{}distinct",
                distinct_non_mic_grid_ints
            ));
        }

        let affected_source = if is_disc_method { &numeric } else { &zone_rows };
        let mut affected_sample_ids: Vec<String> = affected_source
            .iter()
            .map(|r| r.sample_id.clone())
            .collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        suspects.push(ZoneDiameterSuspectGroup {
            group,
            method,
            n_stratum_records: rows.len(),
            n_numeric_records: n_numeric,
            n_zone_int_records: n_zone_int,
            n_below_one_records: n_below_one,
            zone_integer_fraction,
            below_one_fraction,
            non_power_of_two_fraction,
            distinct_non_mic_grid_ints,
            min_val,
            max_val,
            is_disc_method,
            inverted_polarity,
            tight_integer_band,
            pearson_r_wgs: r_wgs,
            pearson_r_reported: r_rep,
            diagnostic_reasons,
            affected_sample_ids,
        });
    }

    suspects
}

// =========================================================================
// 2. Scale multiplier detection (e.g. 20x combined TMP:SMX VITEK-2)
// =========================================================================

/// Detected stratum whose numeric MICs are multiplied by a constant factor
/// relative to standard 1x 2-fold powers of 2.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ScaleMultiplierFinding {
    pub group: String,
    pub method: String,
    pub n_records: usize,
    pub n_numeric: usize,
    pub detected_factor: f64,
    pub raw_on_grid_fraction: f64,
    pub snapped_on_grid_fraction: f64,
    pub raw_mean_grid_dist: f64,
    pub snapped_mean_grid_dist: f64,
    /// Median log2 offset relative to clean 1x baseline strata after dividing
    /// by `detected_factor`, when clean 1x reference strata exist in the input.
    pub reference_offset_log2: Option<f64>,
    /// True when a clean 1x reference stratum anchored factor selection.
    #[serde(default)]
    pub reference_anchored: bool,
    /// True when no clean 1x reference stratum was available and multiple
    /// candidate factors tied on 2-fold grid fit (e.g. `10x` vs `20x`, which
    /// differ by an exact power of 2), making automatic rescaling unsafe
    /// without a clean 1x reference stratum or an explicit single factor.
    #[serde(default)]
    pub factor_ambiguous: bool,
    /// Other candidate factors that also snapped onto the 2-fold grid (e.g.
    /// `10.0` when `20.0` is selected, since `20 = 2 * 10`). When
    /// `factor_ambiguous` is `true`, lists all tied unanchored grid-fit
    /// factors in ascending order (e.g. `[10.0, 20.0]`).
    pub alternative_factors: Vec<f64>,
    pub distinct_raw_values: Vec<f64>,
    pub distinct_harmonized_values: Vec<f64>,
    pub affected_sample_ids: Vec<String>,
}

struct ReferenceBaseline {
    median_all: Option<f64>,
    median_s: Option<f64>,
    median_r: Option<f64>,
}

impl ReferenceBaseline {
    fn offset_for(&self, rows: &[&AuditRecord], factor: f64) -> Option<f64> {
        let log2_shift = factor.log2();
        let mut all_l = Vec::new();
        let mut s_l = Vec::new();
        let mut r_l = Vec::new();
        for rec in rows {
            if let Some(v) = rec.parsed_val.filter(|v| *v > 0.0 && v.is_finite()) {
                let lv = v.log2() - log2_shift;
                all_l.push(lv);
                match rec.wgs_sir.or(rec.reported_sir) {
                    Some(Call::S) => s_l.push(lv),
                    Some(Call::R) => r_l.push(lv),
                    _ => {}
                }
            }
        }
        let mut class_offsets = Vec::new();
        if s_l.len() >= 3
            && let (Some(ms), Some(ref_ms)) = (median_f64(&s_l), self.median_s)
        {
            class_offsets.push((ms - ref_ms).abs());
        }
        if r_l.len() >= 3
            && let (Some(mr), Some(ref_mr)) = (median_f64(&r_l), self.median_r)
        {
            class_offsets.push((mr - ref_mr).abs());
        }
        if !class_offsets.is_empty() {
            return mean_f64(&class_offsets);
        }
        match (median_f64(&all_l), self.median_all) {
            (Some(m), Some(ref_m)) => Some((m - ref_m).abs()),
            _ => None,
        }
    }
}

/// Detect strata whose MIC values are shifted by a constant factor from
/// `candidate_factors` (default [`DEFAULT_SCALE_FACTORS`] = `[20.0, 19.0, 10.0, 1000.0]`),
/// snapping cleanly onto the standard 1x two-fold dilution grid after division.
///
/// When clean 1x baseline strata are present in `records`
/// (`reference_anchored = true`), power-of-2 equivalent candidates (such as
/// `20.0` vs `10.0`) are disambiguated by minimizing log2 median offset
/// against the clean baseline (matched by SIR class when available), with
/// `factor_ambiguous = false`. Without a clean baseline
/// (`reference_anchored = false`), candidates are ranked deterministically by
/// 2-fold grid alignment, clinical 1x MIC range (`[-6, 6]` log2), and
/// parsimony; whenever multiple candidates tie on grid fit (e.g. `10.0` and
/// `20.0`), `factor_ambiguous` is set to `true`, all tied factors are recorded
/// in `alternative_factors`, and [`harmonize_mic_records`] leaves the stratum
/// `Unchanged` instead of silently applying an unanchored multiplier.
pub fn detect_scale_multiplier(
    records: &[AuditRecord],
    candidate_factors: &[f64],
) -> Vec<ScaleMultiplierFinding> {
    let raw_factors: Vec<f64> = if candidate_factors.is_empty() {
        DEFAULT_SCALE_FACTORS.to_vec()
    } else {
        candidate_factors
            .iter()
            .copied()
            .filter(|f| *f > 0.0 && f.is_finite() && (*f - 1.0).abs() > 1e-9)
            .collect()
    };
    let mut factors = Vec::with_capacity(raw_factors.len());
    for f in raw_factors {
        if !factors.iter().any(|&prev: &f64| (prev - f).abs() <= 1e-9) {
            factors.push(f);
        }
    }
    if factors.is_empty() {
        return Vec::new();
    }

    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    // Pass 1: build clean 1x reference baseline from on-grid strata,
    // excluding explicit disc-diffusion methods and strata already flagged
    // for implicit ceiling pileups or ordinal SIR codes so one corruption
    // cannot bias baseline disambiguation for another.
    let corrupted_baseline_strata: BTreeSet<(String, String)> =
        detect_implicit_ceiling_with_factors(records, &factors)
            .into_iter()
            .map(|f| (f.group, f.method))
            .chain(
                detect_ordinal_sir_codes(records)
                    .into_iter()
                    .map(|f| (f.group, f.method)),
            )
            .collect();
    let mut ref_all = Vec::new();
    let mut ref_s = Vec::new();
    let mut ref_r = Vec::new();
    for (key, rows) in &strata {
        if is_disc_diffusion_method(&key.1) || corrupted_baseline_strata.contains(key) {
            continue;
        }
        let numeric: Vec<&AuditRecord> = rows
            .iter()
            .copied()
            .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
            .collect();
        if numeric.len() < MIN_STRATUM_RECORDS {
            continue;
        }
        let on_grid = numeric
            .iter()
            .filter(|r| r.parsed_val.is_some_and(is_standard_power_of_two_mic))
            .count() as f64
            / numeric.len() as f64;
        if on_grid < 0.85 {
            continue;
        }
        let r_pol = correlation_vs_call(&numeric, |r| r.wgs_sir)
            .or_else(|| correlation_vs_call(&numeric, |r| r.reported_sir));
        if r_pol.is_some_and(|r| r <= -0.30) {
            continue;
        }
        for rec in &numeric {
            if let Some(lv) = rec.log2_val() {
                ref_all.push(lv);
                match rec.wgs_sir.or(rec.reported_sir) {
                    Some(Call::S) => ref_s.push(lv),
                    Some(Call::R) => ref_r.push(lv),
                    _ => {}
                }
            }
        }
    }
    let baseline = ReferenceBaseline {
        median_all: (ref_all.len() >= MIN_STRATUM_RECORDS)
            .then(|| median_f64(&ref_all))
            .flatten(),
        median_s: (ref_s.len() >= 3).then(|| median_f64(&ref_s)).flatten(),
        median_r: (ref_r.len() >= 3).then(|| median_f64(&ref_r)).flatten(),
    };

    // Pass 2: audit each off-grid stratum against candidate multipliers.
    let mut findings = Vec::new();
    for ((group, method), rows) in strata {
        if is_disc_diffusion_method(&method) {
            continue;
        }
        let numeric: Vec<&AuditRecord> = rows
            .iter()
            .copied()
            .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
            .collect();
        if numeric.len() < MIN_STRATUM_RECORDS {
            continue;
        }
        let vals: Vec<f64> = numeric.iter().filter_map(|r| r.parsed_val).collect();
        let raw_on_grid = vals
            .iter()
            .filter(|&&v| is_standard_power_of_two_mic(v))
            .count() as f64
            / vals.len() as f64;
        if raw_on_grid >= 0.85 {
            continue;
        }

        // Inverted polarity indicates disc zones, not a positive scale shift.
        let r_pol = correlation_vs_call(&numeric, |r| r.wgs_sir)
            .or_else(|| correlation_vs_call(&numeric, |r| r.reported_sir));
        if r_pol.is_some_and(|r| r <= -0.30) {
            continue;
        }

        let raw_mean_dist =
            vals.iter().map(|&v| log2_grid_distance(v)).sum::<f64>() / vals.len() as f64;

        fn quant_score(x: f64) -> i64 {
            (x * 1e6).round() as i64
        }

        struct CandidateEval {
            idx: usize,
            factor: f64,
            snapped_fraction: f64,
            snapped_median_dist: f64,
            snapped_mean_dist: f64,
            in_range_fraction: f64,
            out_of_range_penalty: f64,
            ref_offset: Option<f64>,
        }

        impl CandidateEval {
            fn rank_key(&self) -> (i64, i64, i64, i64, i64, u8, i64) {
                let (ref_miss, ref_q) = match self.ref_offset {
                    Some(o) => (0, quant_score(o)),
                    None => (1, i64::MAX),
                };
                (
                    -quant_score(self.snapped_fraction),
                    quant_score(self.snapped_median_dist),
                    quant_score(self.snapped_mean_dist),
                    -quant_score(self.in_range_fraction),
                    quant_score(self.out_of_range_penalty),
                    ref_miss,
                    ref_q,
                )
            }
        }

        let mut candidates = Vec::new();
        for (idx, &factor) in factors.iter().enumerate() {
            let shifted: Vec<f64> = vals.iter().map(|&v| v / factor).collect();
            let dists: Vec<f64> = shifted.iter().map(|&v| log2_grid_distance(v)).collect();
            let snapped_fraction = shifted
                .iter()
                .filter(|&&v| is_standard_power_of_two_mic(v))
                .count() as f64
                / shifted.len() as f64;
            let snapped_mean_dist = dists.iter().sum::<f64>() / dists.len() as f64;
            let snapped_median_dist = median_f64(&dists).unwrap_or(snapped_mean_dist);

            if snapped_fraction >= 0.85
                && snapped_fraction - raw_on_grid >= 0.40
                && snapped_mean_dist < raw_mean_dist * 0.5
                && snapped_mean_dist <= 0.05
            {
                let lo = CLINICAL_MIC_LOG2_MIN - 1e-9;
                let hi = CLINICAL_MIC_LOG2_MAX + 1e-9;
                let mut in_range_count = 0usize;
                let mut penalty_sum = 0.0;
                for &v in &shifted {
                    let lv = v.log2();
                    if (lo..=hi).contains(&lv) {
                        in_range_count += 1;
                    } else {
                        penalty_sum += (CLINICAL_MIC_LOG2_MIN - lv).max(0.0)
                            + (lv - CLINICAL_MIC_LOG2_MAX).max(0.0);
                    }
                }
                let in_range_fraction = in_range_count as f64 / shifted.len() as f64;
                let out_of_range_penalty = penalty_sum / shifted.len() as f64;

                candidates.push(CandidateEval {
                    idx,
                    factor,
                    snapped_fraction,
                    snapped_median_dist,
                    snapped_mean_dist,
                    in_range_fraction,
                    out_of_range_penalty,
                    ref_offset: baseline.offset_for(&numeric, factor),
                });
            }
        }

        if candidates.is_empty() {
            continue;
        }

        let max_snap = candidates
            .iter()
            .map(|c| c.snapped_fraction)
            .fold(f64::NEG_INFINITY, f64::max);
        let min_dist = candidates
            .iter()
            .filter(|c| max_snap - c.snapped_fraction <= 0.02)
            .map(|c| c.snapped_mean_dist)
            .fold(f64::INFINITY, f64::min);

        let mut top: Vec<&CandidateEval> = candidates
            .iter()
            .filter(|c| {
                max_snap - c.snapped_fraction <= 0.02 && c.snapped_mean_dist - min_dist <= 0.01
            })
            .collect();

        // When clean 1x reference offsets exist, retain only candidates within
        // 0.15 log2 dilutions of the closest baseline match.
        let min_ref_offset = top.iter().filter_map(|c| c.ref_offset).reduce(f64::min);
        let reference_anchored = min_ref_offset.is_some();
        if let Some(best_ref) = min_ref_offset {
            top.retain(|c| c.ref_offset.is_some_and(|o| o - best_ref <= 0.15));
        }

        let factor_ambiguous = !reference_anchored && top.len() > 1;

        top.sort_by(|a, b| {
            a.rank_key()
                .cmp(&b.rank_key())
                .then_with(|| a.factor.total_cmp(&b.factor))
                .then_with(|| a.idx.cmp(&b.idx))
        });

        let best = top[0];
        let alternative_factors: Vec<f64> = if factor_ambiguous {
            let mut tied: Vec<f64> = top.iter().map(|c| c.factor).collect();
            tied.sort_by(f64::total_cmp);
            tied
        } else {
            candidates
                .iter()
                .filter(|c| (c.factor - best.factor).abs() > 1e-9)
                .map(|c| c.factor)
                .collect()
        };

        let distinct_raw_values = unique_sorted_f64(&vals);
        let harmonized_vals: Vec<f64> = vals.iter().map(|&v| v / best.factor).collect();
        let distinct_harmonized_values = unique_sorted_f64(&harmonized_vals);
        let mut affected_sample_ids: Vec<String> =
            numeric.iter().map(|r| r.sample_id.clone()).collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        findings.push(ScaleMultiplierFinding {
            group,
            method,
            n_records: rows.len(),
            n_numeric: numeric.len(),
            detected_factor: best.factor,
            raw_on_grid_fraction: raw_on_grid,
            snapped_on_grid_fraction: best.snapped_fraction,
            raw_mean_grid_dist: raw_mean_dist,
            snapped_mean_grid_dist: best.snapped_mean_dist,
            reference_offset_log2: best.ref_offset,
            reference_anchored,
            factor_ambiguous,
            alternative_factors,
            distinct_raw_values,
            distinct_harmonized_values,
            affected_sample_ids,
        });
    }

    findings
}

// =========================================================================
// 3. Ordinal SIR codes (1/2/3) in numeric MIC columns
// =========================================================================

/// Detected stratum containing ordinal S/I/R integer codes (`1/2/3` or
/// `0/1/2`) in a numeric MIC column (optionally mixed with unlabeled
/// `6..=50` mm disc zones).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OrdinalSirFinding {
    pub group: String,
    pub method: String,
    pub n_stratum_records: usize,
    pub n_ordinal_records: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub count_code_0: usize,
    pub count_code_1: usize,
    pub count_code_2: usize,
    pub count_code_3: usize,
    /// Fraction of non-zone (`< 6`) numeric records that are exact uncensored
    /// integers in `{1, 2, 3}` (or `{0, 1, 2}`).
    pub ordinal_fraction_below_6: f64,
    /// True when unlabeled disc-zone-like integers (`6..=50`) also coexist in
    /// this stratum (e.g. Israel blank-method `1/2/3` + `6..32` mm).
    pub coexists_with_disc_zones: bool,
    /// Best inferred ordinal mapping (e.g. `"1=S,2=I,3=R"` or `"1=R,2=I,3=S"`,
    /// or `"0=S,1=I,2=R"` / `"0=R,1=I,2=S"`), when `reported_sir` or `wgs_sir`
    /// labels are available.
    pub inferred_mapping: Option<String>,
    /// Concordance of `{1, 2, 3}` (or `{0, 1, 2}`) with `inferred_mapping`
    /// against available SIR calls.
    pub sir_concordance: Option<f64>,
    pub affected_sample_ids: Vec<String>,
}

/// Detect ordinal S/I/R codes (`1/2/3` or `0/1/2`) entered into numeric MIC
/// columns (e.g. Israel blank-method `1/2/3` codes, standalone or co-occurring
/// with unlabeled `6..32` mm disc zones).
pub fn detect_ordinal_sir_codes(records: &[AuditRecord]) -> Vec<OrdinalSirFinding> {
    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    let mut findings = Vec::new();
    for ((group, method), rows) in strata {
        if is_disc_diffusion_method(&method) {
            continue;
        }

        let mut below_6 = Vec::new();
        let mut zone_ints = Vec::new();
        let mut other_ge_6 = 0usize;
        let mut numeric_or_zero_count = 0usize;

        for &rec in &rows {
            if let Some(v) = rec.parsed_val.filter(|v| *v > 0.0 && v.is_finite()) {
                numeric_or_zero_count += 1;
                if v < DISC_ZONE_MIN_MM as f64 {
                    below_6.push(rec);
                } else if let Some(iv) = is_disc_zone_int(v) {
                    zone_ints.push(iv);
                } else {
                    other_ge_6 += 1;
                }
            } else if is_exact_zero_mic_str(rec) {
                numeric_or_zero_count += 1;
                below_6.push(rec);
            }
        }

        if numeric_or_zero_count < MIN_STRATUM_RECORDS
            || below_6.len() < MIN_STRATUM_RECORDS
            || other_ge_6 > 0
        {
            continue;
        }

        let is_etest = is_gradient_strip_method(&method);

        // If >=6 values exist in the same stratum, require them to be
        // non-power-of-2 disc-zone-like integers rather than clean 2-fold MICs.
        let coexists_with_disc_zones = !zone_ints.is_empty();
        if coexists_with_disc_zones {
            let non_pow2 = zone_ints
                .iter()
                .filter(|&&iv| !(iv > 0 && (iv & (iv - 1)) == 0))
                .count();
            if non_pow2 == 0 {
                continue;
            }
            if is_etest && !zone_ints.iter().any(|&iv| is_non_mic_grid_zone_int(iv)) {
                continue;
            }
        }

        let mut ordinal_rows: Vec<(i32, &AuditRecord)> = Vec::new();
        let mut c0 = 0usize;
        let mut c1 = 0usize;
        let mut c2 = 0usize;
        let mut c3 = 0usize;
        let mut has_fractional_below_1 = false;
        let mut has_non_integer_below_6 = false;
        let mut has_ge_4_below_6 = false;

        for &rec in &below_6 {
            if is_exact_zero_mic_str(rec) {
                c0 += 1;
                ordinal_rows.push((0, rec));
                continue;
            }
            let Some(v) = rec.parsed_val else {
                continue;
            };
            if v < 1.0 - 1e-6 {
                has_fractional_below_1 = true;
            }
            if v >= 4.0 - 1e-6 {
                has_ge_4_below_6 = true;
            }
            match is_integer_value(v) {
                Some(1) if rec.censor == Censor::Exact => {
                    c1 += 1;
                    ordinal_rows.push((1, rec));
                }
                Some(2) if rec.censor == Censor::Exact => {
                    c2 += 1;
                    ordinal_rows.push((2, rec));
                }
                Some(3) if rec.censor == Censor::Exact => {
                    c3 += 1;
                    ordinal_rows.push((3, rec));
                }
                Some(_) => {}
                None => {
                    has_non_integer_below_6 = true;
                }
            }
        }

        // Require an off-grid ordinal sentinel (`3` for `{1, 2, 3}` or `0` for
        // `{0, 1, 2}`) plus >= 2 distinct codes and >= 90% concentration in
        // exact ordinal codes to avoid false alarms on genuine `1/2` or `1/2/4`
        // broth MICs or Etest (`0.5, 0.75, 1, 1.5, 2, 3, 4`).
        let is_one_based = c3 > 0 && c0 == 0;
        let is_zero_based = c0 > 0 && c3 == 0;
        if !is_one_based && !is_zero_based {
            continue;
        }
        let distinct_codes = if is_one_based {
            usize::from(c1 > 0) + usize::from(c2 > 0) + usize::from(c3 > 0)
        } else {
            usize::from(c0 > 0) + usize::from(c1 > 0) + usize::from(c2 > 0)
        };
        let ordinal_fraction_below_6 = ordinal_rows.len() as f64 / below_6.len() as f64;
        if distinct_codes < 2 || ordinal_fraction_below_6 < 0.90 {
            continue;
        }

        let strictly_integer_non_etest =
            !is_etest && !has_fractional_below_1 && !has_non_integer_below_6 && !has_ge_4_below_6;

        let (inferred_mapping, sir_concordance, ordinal_r) =
            evaluate_ordinal_mapping(&ordinal_rows, is_zero_based);
        let passes_call_gate = match sir_concordance {
            None => true,
            Some(acc) if strictly_integer_non_etest => {
                acc >= 0.50 || ordinal_r.is_some_and(|r| r.abs() >= 0.25)
            }
            Some(acc) => acc >= 0.70,
        };
        if !passes_call_gate {
            continue;
        }

        let mut affected_sample_ids: Vec<String> = ordinal_rows
            .iter()
            .map(|(_, r)| r.sample_id.clone())
            .collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        findings.push(OrdinalSirFinding {
            group,
            method,
            n_stratum_records: rows.len(),
            n_ordinal_records: ordinal_rows.len(),
            count_code_0: c0,
            count_code_1: c1,
            count_code_2: c2,
            count_code_3: c3,
            ordinal_fraction_below_6,
            coexists_with_disc_zones,
            inferred_mapping,
            sir_concordance,
            affected_sample_ids,
        });
    }

    findings
}

fn evaluate_ordinal_mapping(
    rows: &[(i32, &AuditRecord)],
    zero_based: bool,
) -> (Option<String>, Option<f64>, Option<f64>) {
    let mut labeled = Vec::new();
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for &(code, rec) in rows {
        if let Some(call) = rec.reported_sir.or(rec.wgs_sir) {
            labeled.push((code, call));
            xs.push(code as f64);
            ys.push(call_to_resistance_num(call));
        }
    }
    if labeled.len() < 4 {
        return (None, None, None);
    }
    let r = pearson_r(&xs, &ys);
    let (low, mid, high, asc_label, desc_label) = if zero_based {
        (0, 1, 2, "0=S,1=I,2=R", "0=R,1=I,2=S")
    } else {
        (1, 2, 3, "1=S,2=I,3=R", "1=R,2=I,3=S")
    };
    let asc = labeled
        .iter()
        .filter(|&&(iv, c)| {
            (iv == low && c == Call::S)
                || (iv == mid && c == Call::I)
                || (iv == high && c == Call::R)
        })
        .count() as f64
        / labeled.len() as f64;
    let desc = labeled
        .iter()
        .filter(|&&(iv, c)| {
            (iv == low && c == Call::R)
                || (iv == mid && c == Call::I)
                || (iv == high && c == Call::S)
        })
        .count() as f64
        / labeled.len() as f64;

    if asc >= desc {
        (Some(asc_label.to_string()), Some(asc), r)
    } else {
        (Some(desc_label.to_string()), Some(desc), r)
    }
}

// =========================================================================
// 4. Implicit strip-ceiling right-censoring pileups
// =========================================================================

/// Detected stratum exhibiting an implicit right-censoring pileup at the
/// maximum strip or panel concentration without `>=` / `>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ImplicitCeilingFinding {
    pub group: String,
    pub method: String,
    pub n_stratum_records: usize,
    pub ceiling_val: f64,
    pub n_exact_at_ceiling: usize,
    pub n_explicit_above_at_ceiling: usize,
    /// Count of exact records in the penultimate dilution step below `ceiling_val`.
    pub n_penultimate_step: usize,
    /// Ratio `n_exact_at_ceiling / max(1, n_penultimate_step)`.
    pub pileup_ratio: f64,
    /// Fraction of all numeric records in the stratum piled at exact `ceiling_val`.
    pub ceiling_exact_fraction: f64,
    /// Fraction of records at `ceiling_val` that lack an explicit `>` / `>=` operator.
    pub uncensored_share_at_ceiling: f64,
    /// Fraction of resistant (`R`) records in the stratum sitting at exact `ceiling_val`.
    pub resistant_saturation_fraction: Option<f64>,
    pub is_gradient_strip_method: bool,
    pub affected_sample_ids: Vec<String>,
}

fn is_standard_ceiling(val: f64) -> bool {
    STANDARD_CEILINGS
        .iter()
        .any(|&c| (val - c).abs() <= 1e-6 * c)
}

fn is_gradient_strip_method(method_upper: &str) -> bool {
    method_upper.contains("ETEST")
        || method_upper.contains("E-TEST")
        || method_upper.contains("E TEST")
        || method_upper.contains("GRADIENT")
        || method_upper.contains("STRIP")
        || method_upper == "MTS"
}

/// Detect implicit strip- or panel-ceiling right-censoring pileups (e.g. 274
/// Etest rows piled at exact `32 mg/L` without `>=`, representing censored
/// `>= 32 mg/L`), using [`DEFAULT_SCALE_FACTORS`] to skip scale-shifted strata.
pub fn detect_implicit_ceiling(records: &[AuditRecord]) -> Vec<ImplicitCeilingFinding> {
    detect_implicit_ceiling_with_factors(records, DEFAULT_SCALE_FACTORS)
}

/// Detect implicit strip- or panel-ceiling right-censoring pileups, excluding
/// strata explained by any multiplier in `candidate_factors` (defaulting to
/// [`DEFAULT_SCALE_FACTORS`] when empty).
pub fn detect_implicit_ceiling_with_factors(
    records: &[AuditRecord],
    candidate_factors: &[f64],
) -> Vec<ImplicitCeilingFinding> {
    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    let mut findings = Vec::new();
    for ((group, method), rows) in strata {
        if is_disc_diffusion_method(&method) {
            continue;
        }
        let numeric: Vec<&AuditRecord> = rows
            .iter()
            .copied()
            .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
            .collect();
        if numeric.len() < 10 {
            continue;
        }

        let vals: Vec<f64> = numeric.iter().filter_map(|r| r.parsed_val).collect();
        let distinct = unique_sorted_f64(&vals);
        if distinct.len() < 3 {
            continue;
        }

        let max_val = *distinct.last().unwrap();
        if !is_standard_ceiling(max_val) {
            continue;
        }

        // Skip strata that are inverted disc zones or unscaled multipliers.
        let r_pol = correlation_vs_call(&numeric, |r| r.wgs_sir)
            .or_else(|| correlation_vs_call(&numeric, |r| r.reported_sir));
        if r_pol.is_some_and(|r| r <= -0.30) {
            continue;
        }
        if is_explained_by_scale_shift_with_factors(&vals, candidate_factors) {
            continue;
        }

        let tol = 1e-6 * max_val;
        let exact_at_max: Vec<&AuditRecord> = numeric
            .iter()
            .copied()
            .filter(|r| {
                r.censor == Censor::Exact
                    && r.parsed_val.is_some_and(|v| (v - max_val).abs() <= tol)
            })
            .collect();
        let n_exact_at_max = exact_at_max.len();
        let n_above_at_max = numeric
            .iter()
            .filter(|r| {
                r.censor == Censor::Above
                    && r.parsed_val.is_some_and(|v| (v - max_val).abs() <= tol)
            })
            .count();

        if n_exact_at_max < 10 {
            continue;
        }
        let uncensored_share = n_exact_at_max as f64 / (n_exact_at_max + n_above_at_max) as f64;
        if uncensored_share < 0.85 {
            continue;
        }

        let max_log2 = max_val.log2();
        let n_penultimate_step = numeric
            .iter()
            .filter(|r| {
                r.censor == Censor::Exact
                    && r.parsed_val.is_some_and(|v| {
                        let d = max_log2 - v.log2();
                        (0.05..=1.25).contains(&d)
                    })
            })
            .count();

        let pileup_ratio = n_exact_at_max as f64 / n_penultimate_step.max(1) as f64;
        let ceiling_exact_fraction = n_exact_at_max as f64 / numeric.len() as f64;

        let resistant_rows: Vec<&AuditRecord> = numeric
            .iter()
            .copied()
            .filter(|r| r.reported_sir.or(r.wgs_sir) == Some(Call::R))
            .collect();
        let resistant_saturation_fraction = if resistant_rows.len() >= 5 {
            let r_at_max = resistant_rows
                .iter()
                .filter(|r| {
                    r.censor == Censor::Exact
                        && r.parsed_val.is_some_and(|v| (v - max_val).abs() <= tol)
                })
                .count();
            Some(r_at_max as f64 / resistant_rows.len() as f64)
        } else {
            None
        };

        let is_strip = is_gradient_strip_method(&method);
        let min_ratio = if is_strip { 2.0 } else { 2.5 };
        if pileup_ratio < min_ratio || ceiling_exact_fraction < 0.05 {
            continue;
        }

        let mut affected_sample_ids: Vec<String> =
            exact_at_max.iter().map(|r| r.sample_id.clone()).collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        findings.push(ImplicitCeilingFinding {
            group,
            method,
            n_stratum_records: rows.len(),
            ceiling_val: max_val,
            n_exact_at_ceiling: n_exact_at_max,
            n_explicit_above_at_ceiling: n_above_at_max,
            n_penultimate_step,
            pileup_ratio,
            ceiling_exact_fraction,
            uncensored_share_at_ceiling: uncensored_share,
            resistant_saturation_fraction,
            is_gradient_strip_method: is_strip,
            affected_sample_ids,
        });
    }

    findings
}

// =========================================================================
// 5. Silent I -> R (or I -> S) collapse audit
// =========================================================================

/// Full 3x3 S/I/R label transition matrix from reference cohort A to target
/// cohort B over matched `sample_id`s.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SirTransitionMatrix {
    pub s_to_s: usize,
    pub s_to_i: usize,
    pub s_to_r: usize,
    pub i_to_s: usize,
    pub i_to_i: usize,
    pub i_to_r: usize,
    pub r_to_s: usize,
    pub r_to_i: usize,
    pub r_to_r: usize,
}

/// Audit report quantifying silent collapse of intermediate (`I`) calls into
/// `R` (or `S`) between two cohorts / pipelines matched on `sample_id`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IntermediateCollapseReport {
    pub n_matched_samples: usize,
    pub n_a_susceptible: usize,
    pub n_a_intermediate: usize,
    pub n_a_resistant: usize,
    pub n_b_susceptible: usize,
    pub n_b_intermediate: usize,
    pub n_b_resistant: usize,
    pub transitions: SirTransitionMatrix,
    pub n_i_collapsed_to_r: usize,
    pub n_i_collapsed_to_s: usize,
    pub n_i_preserved: usize,
    pub i_to_r_collapse_rate: f64,
    pub i_to_s_collapse_rate: f64,
    /// Fraction of cohort B's resistant calls originating from cohort A `I` isolates.
    pub apparent_r_contamination_fraction: f64,
    /// Ratio `n_b_resistant / n_a_resistant` when `n_a_resistant > 0`.
    pub apparent_r_inflation_ratio: Option<f64>,
    pub i_to_r_mic_median: Option<f64>,
    pub i_to_r_mic_min: Option<f64>,
    pub i_to_r_mic_max: Option<f64>,
    pub true_r_mic_median: Option<f64>,
    /// Separation in log2 dilutions between `true_r_mic_median` and `i_to_r_mic_median`.
    pub mic_separation_log2: Option<f64>,
    pub distinct_i_to_r_mics: Vec<f64>,
    pub silent_i_to_r_collapse: bool,
    pub silent_i_to_s_collapse: bool,
    pub detected: bool,
    pub collapsed_i_to_r_sample_ids: Vec<String>,
    pub collapsed_i_to_s_sample_ids: Vec<String>,
}

/// Audit silent `I -> R` (or `I -> S`) label collapse between reference
/// records `records_a` (preserving `S/I/R`) and target records `records_b`
/// (e.g. a binary-collapsed pipeline), joined deterministically on `sample_id`.
///
/// For each record, `reported_sir` is used when present, falling back to
/// `wgs_sir`.
pub fn audit_intermediate_collapse(
    records_a: &[AuditRecord],
    records_b: &[AuditRecord],
) -> IntermediateCollapseReport {
    let mut map_a: BTreeMap<&str, &AuditRecord> = BTreeMap::new();
    for rec in records_a {
        map_a.entry(rec.sample_id.as_str()).or_insert(rec);
    }
    let mut map_b: BTreeMap<&str, &AuditRecord> = BTreeMap::new();
    for rec in records_b {
        map_b.entry(rec.sample_id.as_str()).or_insert(rec);
    }

    let mut transitions = SirTransitionMatrix::default();
    let mut n_matched = 0usize;
    let mut i_to_r_mics = Vec::new();
    let mut true_r_mics = Vec::new();
    let mut collapsed_i_to_r_sample_ids = Vec::new();
    let mut collapsed_i_to_s_sample_ids = Vec::new();

    for (sample_id, rec_a) in &map_a {
        let Some(rec_b) = map_b.get(sample_id) else {
            continue;
        };
        let Some(call_a) = rec_a.reported_sir.or(rec_a.wgs_sir) else {
            continue;
        };
        let Some(call_b) = rec_b.reported_sir.or(rec_b.wgs_sir) else {
            continue;
        };
        n_matched += 1;

        let mic_val = rec_a
            .parsed_val
            .or(rec_b.parsed_val)
            .filter(|v| *v > 0.0 && v.is_finite());

        match (call_a, call_b) {
            (Call::S, Call::S) => transitions.s_to_s += 1,
            (Call::S, Call::I) => transitions.s_to_i += 1,
            (Call::S, Call::R) => transitions.s_to_r += 1,
            (Call::I, Call::S) => {
                transitions.i_to_s += 1;
                collapsed_i_to_s_sample_ids.push((*sample_id).to_string());
            }
            (Call::I, Call::I) => transitions.i_to_i += 1,
            (Call::I, Call::R) => {
                transitions.i_to_r += 1;
                collapsed_i_to_r_sample_ids.push((*sample_id).to_string());
                if let Some(v) = mic_val {
                    i_to_r_mics.push(v);
                }
            }
            (Call::R, Call::S) => transitions.r_to_s += 1,
            (Call::R, Call::I) => transitions.r_to_i += 1,
            (Call::R, Call::R) => {
                transitions.r_to_r += 1;
                if let Some(v) = mic_val {
                    true_r_mics.push(v);
                }
            }
        }
    }

    let n_a_s = transitions.s_to_s + transitions.s_to_i + transitions.s_to_r;
    let n_a_i = transitions.i_to_s + transitions.i_to_i + transitions.i_to_r;
    let n_a_r = transitions.r_to_s + transitions.r_to_i + transitions.r_to_r;

    let n_b_s = transitions.s_to_s + transitions.i_to_s + transitions.r_to_s;
    let n_b_i = transitions.s_to_i + transitions.i_to_i + transitions.r_to_i;
    let n_b_r = transitions.s_to_r + transitions.i_to_r + transitions.r_to_r;

    let i_to_r_collapse_rate = if n_a_i > 0 {
        transitions.i_to_r as f64 / n_a_i as f64
    } else {
        0.0
    };
    let i_to_s_collapse_rate = if n_a_i > 0 {
        transitions.i_to_s as f64 / n_a_i as f64
    } else {
        0.0
    };
    let apparent_r_contamination_fraction = if n_b_r > 0 {
        transitions.i_to_r as f64 / n_b_r as f64
    } else {
        0.0
    };
    let apparent_r_inflation_ratio = (n_a_r > 0).then(|| n_b_r as f64 / n_a_r as f64);

    let i_to_r_mic_median = median_f64(&i_to_r_mics);
    let i_to_r_mic_min = i_to_r_mics.iter().copied().reduce(f64::min);
    let i_to_r_mic_max = i_to_r_mics.iter().copied().reduce(f64::max);
    let true_r_mic_median = median_f64(&true_r_mics);
    let mic_separation_log2 = match (true_r_mic_median, i_to_r_mic_median) {
        (Some(rm), Some(im)) if rm > 0.0 && im > 0.0 => Some(rm.log2() - im.log2()),
        _ => None,
    };
    let distinct_i_to_r_mics = unique_sorted_f64(&i_to_r_mics);

    let silent_i_to_r_collapse = transitions.i_to_r > 0
        && (i_to_r_collapse_rate >= 0.50 || (transitions.i_to_r >= 10 && transitions.i_to_i == 0));
    let silent_i_to_s_collapse = transitions.i_to_s > 0
        && (i_to_s_collapse_rate >= 0.50 || (transitions.i_to_s >= 10 && transitions.i_to_i == 0));
    let detected = silent_i_to_r_collapse || silent_i_to_s_collapse;

    IntermediateCollapseReport {
        n_matched_samples: n_matched,
        n_a_susceptible: n_a_s,
        n_a_intermediate: n_a_i,
        n_a_resistant: n_a_r,
        n_b_susceptible: n_b_s,
        n_b_intermediate: n_b_i,
        n_b_resistant: n_b_r,
        n_i_collapsed_to_r: transitions.i_to_r,
        n_i_collapsed_to_s: transitions.i_to_s,
        n_i_preserved: transitions.i_to_i,
        transitions,
        i_to_r_collapse_rate,
        i_to_s_collapse_rate,
        apparent_r_contamination_fraction,
        apparent_r_inflation_ratio,
        i_to_r_mic_median,
        i_to_r_mic_min,
        i_to_r_mic_max,
        true_r_mic_median,
        mic_separation_log2,
        distinct_i_to_r_mics,
        silent_i_to_r_collapse,
        silent_i_to_s_collapse,
        detected,
        collapsed_i_to_r_sample_ids,
        collapsed_i_to_s_sample_ids,
    }
}

// =========================================================================
// 6. Reserve-drug ECOFF borderline jitter & single-test PPV calculator
// =========================================================================

/// Complementary error function `erfc(x)` for `x >= 0.0` at full `f64`
/// precision using the positive-term Taylor series for `erf(x)` (`x <= 2.5`)
/// and the positive-term Laplace continued fraction for `erfc(x)` (`x > 2.5`).
fn erfc_nonneg(x: f64) -> f64 {
    if x == 0.0 {
        return 1.0;
    }
    if x > 28.0 {
        return 0.0;
    }
    if x <= 2.5 {
        let two_x2 = 2.0 * x * x;
        let mut term = x;
        let mut sum = term;
        for n in 1..=80 {
            term *= two_x2 / (2 * n + 1) as f64;
            sum += term;
            if term <= sum * 1e-16 {
                break;
            }
        }
        let erf_x = (2.0 / PI.sqrt()) * (-x * x).exp() * sum;
        (1.0 - erf_x).clamp(0.0, 1.0)
    } else {
        let mut cf = 0.0;
        for k in (1..=64).rev() {
            cf = (0.5 * k as f64) / (x + cf);
        }
        let val = (-x * x).exp() / (PI.sqrt() * (x + cf));
        val.clamp(0.0, 1.0)
    }
}

/// Standard normal cumulative distribution function `Phi(z)`.
pub fn normal_cdf(z: f64) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    if z == f64::INFINITY {
        return 1.0;
    }
    if z == f64::NEG_INFINITY {
        return 0.0;
    }
    if z >= 0.0 {
        1.0 - 0.5 * erfc_nonneg(z * FRAC_1_SQRT_2)
    } else {
        0.5 * erfc_nonneg(-z * FRAC_1_SQRT_2)
    }
}

/// Analytical ECOFF borderline jitter and single-test PPV inflation audit.
///
/// Models discrete 2-fold dilution measurement jitter `Y = X + eps`,
/// `eps ~ Normal(0, sigma_lab^2)`, with continuity-corrected 2-fold call
/// boundary `Y > ecoff_log2 + 0.5` (equivalently `round(Y) > ecoff_log2`,
/// recovering exact true rates continuously as `sigma_lab -> 0+`).
///
/// Two complementary views are reported:
/// - **Forward jitter (`apparent_resistance_rate`, `single_test_ppv`,
///   `dual_test_ppv`, `inflation_ratio`)**: treats supplied log2 MICs as the
///   noiseless latent distribution `X` and convolves once with
///   `Normal(0, sigma_lab^2)`. Exact for known latent distributions, and a
///   conservative upper bound on jitter inflation when applied to already-noisy
///   observed MICs. [`Self::high_jitter_risk`] triggers on these observed
///   forward-convolved metrics (`single_test_ppv < 0.80` or
///   `inflation_ratio >= 1.50`).
/// - **Deconvolved baseline (`observed_sd_log2`, `estimated_latent_sd_log2`,
///   `deconvolved_apparent_resistance_rate`, `deconvolved_inflation_ratio`,
///   `deconvolved_single_test_ppv`, `deconvolved_dual_test_ppv`)**: accounts
///   for assay repeatability variance already embedded in observed single-test
///   MICs via `sigma_latent = sqrt((obs_var - sigma_lab^2).max(0.0))` and
///   within-class (`WT` / `R`) variance shrinkage prior to convolving with
///   `Normal(0, sigma_lab^2)`, preventing silent double-counting of
///   `sigma_lab^2`. `deconvolved_single_test_ppv` and
///   `deconvolved_inflation_ratio` provide within-class variance-shrunk lower
///   bounds on jitter inflation and do not deconvolve `true_resistance_rate`
///   itself (which remains the observed resolved non-WT proportion).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EcoffJitterPpvReport {
    pub ecoff_log2: f64,
    pub ecoff_mg_l: f64,
    pub sigma_lab: f64,
    pub n_total: usize,
    /// Censored records whose relation to `ecoff_log2` is unresolvable
    /// (`AtMost` above ECOFF or `Above` below ECOFF), excluded from `n_total`.
    #[serde(default)]
    pub n_unresolvable_censored: usize,
    pub n_true_resistant: usize,
    pub n_true_susceptible: usize,
    pub n_within_1_dilution: usize,
    /// Exact fraction of resolved isolates with `|eff_mic_log2 - ecoff_log2| <= 1.0`.
    pub fraction_within_1_dilution: f64,
    /// Empirical standard deviation (`sqrt(obs_var)`) of resolved effective
    /// log2 MICs.
    #[serde(default)]
    pub observed_sd_log2: f64,
    /// Deconvolved latent spread `sqrt((obs_var - sigma_lab^2).max(0.0))` in
    /// log2 dilutions.
    #[serde(default)]
    pub estimated_latent_sd_log2: f64,
    /// True non-wild-type (`Exact` with `x > ecoff_log2` or `Above` with
    /// `x >= ecoff_log2`) prevalence among resolved isolates.
    pub true_resistance_rate: f64,
    /// Forward-convolved apparent resistance rate on a single AST test.
    pub apparent_resistance_rate: f64,
    /// Expected true-positive share of the total cohort (`P(called R, true R)`).
    pub expected_true_positive_rate: f64,
    /// Expected false-positive share of the total cohort (`P(called R, true WT)`).
    pub expected_false_positive_rate: f64,
    /// Expected single-test sensitivity (`P(called R | true R)`).
    pub expected_sensitivity: Option<f64>,
    /// Expected single-test false-positive rate among WT (`P(called R | true WT)`).
    pub expected_wt_false_positive_rate: Option<f64>,
    /// Ratio `apparent_resistance_rate / true_resistance_rate`.
    pub inflation_ratio: Option<f64>,
    /// Forward-convolved single-test positive predictive value
    /// (`P(true R | single test > ECOFF)`).
    pub single_test_ppv: Option<f64>,
    /// Forward-convolved dual-test confirmatory PPV
    /// (`P(true R | two independent tests > ECOFF)`).
    pub dual_test_ppv: Option<f64>,
    /// Unrounded continuous-boundary (`Y > ecoff_log2`) single-test PPV for reference.
    pub continuous_single_test_ppv: Option<f64>,
    /// Deconvolved apparent resistance rate on a single AST test after
    /// subtracting `sigma_lab^2` from within-class observed variance.
    #[serde(default)]
    pub deconvolved_apparent_resistance_rate: f64,
    /// Within-class variance-shrunk lower bound on the jitter inflation ratio
    /// (`deconvolved_apparent_resistance_rate / true_resistance_rate`; does
    /// not deconvolve `true_resistance_rate`).
    #[serde(default)]
    pub deconvolved_inflation_ratio: Option<f64>,
    /// Within-class variance-shrunk single-test PPV lower-inflation bound
    /// (`P(true R | single test > ECOFF)` without double-counting
    /// `sigma_lab^2` on already-observed single-test MICs; does not deconvolve
    /// `true_resistance_rate`).
    #[serde(default)]
    pub deconvolved_single_test_ppv: Option<f64>,
    /// Deconvolved dual-test confirmatory PPV.
    #[serde(default)]
    pub deconvolved_dual_test_ppv: Option<f64>,
    /// True when the observed forward-convolved jitter audit indicates
    /// material apparent resistance inflation or degraded single-test PPV
    /// (`single_test_ppv < 0.80` or `inflation_ratio >= 1.50`).
    pub high_jitter_risk: bool,
}

fn class_deconvolve_shrink(values: &[f64], sigma_lab: f64) -> (f64, f64) {
    if values.is_empty() {
        return (0.0, 1.0);
    }
    let nf = values.len() as f64;
    let mean = values.iter().sum::<f64>() / nf;
    let var = values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / nf;
    if var <= 1e-18 || sigma_lab <= 0.0 {
        return (mean, 1.0);
    }
    let latent_var = (var - sigma_lab * sigma_lab).max(0.0);
    let shrink = (latent_var / var).sqrt();
    (mean, shrink)
}

/// Censor-aware analytical ECOFF borderline jitter and single-test PPV audit.
///
/// Respects [`crate::curate::Censor`] bounds consistent with
/// `crate::curate::call_from_mic`:
/// - `Censor::Exact`: true resistant iff `x > ecoff_log2`, modeled at `x`.
/// - `Censor::Above` (`MIC > 2^x`): true resistant when `x >= ecoff_log2`
///   (e.g. `>16` at ECOFF `16`), modeled at the minimum consistent 2-fold
///   dilution step `x + 1.0` so `round(Y) > ecoff_log2` converges continuously
///   to `1.0` as `sigma_lab -> 0+`. Records with `x < ecoff_log2` are
///   unresolvable against the ECOFF and counted in `n_unresolvable_censored`.
/// - `Censor::AtMost` (`MIC <= 2^x`): true susceptible when `x <= ecoff_log2`,
///   modeled conservatively at `x - 0.5`. Records with `x > ecoff_log2` are
///   unresolvable against the ECOFF and counted in `n_unresolvable_censored`.
///
/// See [`EcoffJitterPpvReport`] for the distinction between forward-convolved
/// and variance-deconvolved metrics.
pub fn ecoff_jitter_ppv_audit_censored(
    mics: &[(f64, Censor)],
    ecoff_log2: f64,
    sigma_lab: f64,
) -> EcoffJitterPpvReport {
    let sigma = if sigma_lab.is_finite() && sigma_lab > 0.0 {
        sigma_lab
    } else {
        0.0
    };
    let ecoff_mg_l = 2.0_f64.powf(ecoff_log2);

    let mut resolved: Vec<(f64, bool)> = Vec::with_capacity(mics.len());
    let mut n_unresolvable_censored = 0usize;
    for &(x, censor) in mics {
        if !x.is_finite() {
            continue;
        }
        match censor {
            Censor::Exact => {
                let is_true_r = x > ecoff_log2 + 1e-9;
                resolved.push((x, is_true_r));
            }
            Censor::Above => {
                if x >= ecoff_log2 - 1e-9 {
                    resolved.push((x + 1.0, true));
                } else {
                    n_unresolvable_censored += 1;
                }
            }
            Censor::AtMost => {
                if x <= ecoff_log2 + 1e-9 {
                    resolved.push((x - 0.5, false));
                } else {
                    n_unresolvable_censored += 1;
                }
            }
        }
    }

    let n_total = resolved.len();
    if n_total == 0 {
        return EcoffJitterPpvReport {
            ecoff_log2,
            ecoff_mg_l,
            sigma_lab: sigma,
            n_total: 0,
            n_unresolvable_censored,
            n_true_resistant: 0,
            n_true_susceptible: 0,
            n_within_1_dilution: 0,
            fraction_within_1_dilution: 0.0,
            observed_sd_log2: 0.0,
            estimated_latent_sd_log2: 0.0,
            true_resistance_rate: 0.0,
            apparent_resistance_rate: 0.0,
            expected_true_positive_rate: 0.0,
            expected_false_positive_rate: 0.0,
            expected_sensitivity: None,
            expected_wt_false_positive_rate: None,
            inflation_ratio: None,
            single_test_ppv: None,
            dual_test_ppv: None,
            continuous_single_test_ppv: None,
            deconvolved_apparent_resistance_rate: 0.0,
            deconvolved_inflation_ratio: None,
            deconvolved_single_test_ppv: None,
            deconvolved_dual_test_ppv: None,
            high_jitter_risk: false,
        };
    }

    let nf = n_total as f64;
    let obs_mean = resolved.iter().map(|&(x, _)| x).sum::<f64>() / nf;
    let obs_var = resolved
        .iter()
        .map(|&(x, _)| (x - obs_mean).powi(2))
        .sum::<f64>()
        / nf;
    let observed_sd_log2 = obs_var.sqrt();
    let estimated_latent_sd_log2 = (obs_var - sigma * sigma).max(0.0).sqrt();

    let mut wt_vals = Vec::new();
    let mut r_vals = Vec::new();
    for &(x, is_r) in &resolved {
        if is_r {
            r_vals.push(x);
        } else {
            wt_vals.push(x);
        }
    }
    let (wt_mean, wt_shrink) = class_deconvolve_shrink(&wt_vals, sigma);
    let (r_mean, r_shrink) = class_deconvolve_shrink(&r_vals, sigma);

    let mut n_true_r = 0usize;
    let mut n_within_1 = 0usize;
    let mut sum_tp = 0.0;
    let mut sum_fp = 0.0;
    let mut sum_tp_dual = 0.0;
    let mut sum_fp_dual = 0.0;
    let mut sum_tp_cont = 0.0;
    let mut sum_fp_cont = 0.0;
    let mut sum_tp_deconv = 0.0;
    let mut sum_fp_deconv = 0.0;
    let mut sum_tp_deconv_dual = 0.0;
    let mut sum_fp_deconv_dual = 0.0;

    // Continuity-corrected 2-fold dilution threshold (`round(Y) > ecoff_log2`).
    let cut_discrete = ecoff_log2 + 0.5;

    for &(x, is_true_r) in &resolved {
        if is_true_r {
            n_true_r += 1;
        }
        if (x - ecoff_log2).abs() <= 1.0 + 1e-9 {
            n_within_1 += 1;
        }

        let x_deconv = if is_true_r {
            r_mean + r_shrink * (x - r_mean)
        } else {
            wt_mean + wt_shrink * (x - wt_mean)
        };

        let (p_disc, p_cont, p_deconv) = if sigma == 0.0 {
            let p = if is_true_r { 1.0 } else { 0.0 };
            (p, p, p)
        } else {
            let pd = normal_cdf((x - cut_discrete) / sigma);
            let pc = normal_cdf((x - ecoff_log2) / sigma);
            let pdec = normal_cdf((x_deconv - cut_discrete) / sigma);
            (pd, pc, pdec)
        };

        if is_true_r {
            sum_tp += p_disc;
            sum_tp_dual += p_disc * p_disc;
            sum_tp_cont += p_cont;
            sum_tp_deconv += p_deconv;
            sum_tp_deconv_dual += p_deconv * p_deconv;
        } else {
            sum_fp += p_disc;
            sum_fp_dual += p_disc * p_disc;
            sum_fp_cont += p_cont;
            sum_fp_deconv += p_deconv;
            sum_fp_deconv_dual += p_deconv * p_deconv;
        }
    }

    let n_true_s = n_total - n_true_r;
    let fraction_within_1_dilution = n_within_1 as f64 / nf;
    let true_resistance_rate = n_true_r as f64 / nf;
    let expected_true_positive_rate = sum_tp / nf;
    let expected_false_positive_rate = sum_fp / nf;
    let apparent_resistance_rate = expected_true_positive_rate + expected_false_positive_rate;

    let expected_sensitivity = (n_true_r > 0).then(|| sum_tp / n_true_r as f64);
    let expected_wt_false_positive_rate = (n_true_s > 0).then(|| sum_fp / n_true_s as f64);
    let inflation_ratio =
        (true_resistance_rate > 0.0).then(|| apparent_resistance_rate / true_resistance_rate);
    let single_test_ppv = (apparent_resistance_rate > 0.0)
        .then(|| expected_true_positive_rate / apparent_resistance_rate);
    let dual_denom = sum_tp_dual + sum_fp_dual;
    let dual_test_ppv = (dual_denom > 0.0).then(|| sum_tp_dual / dual_denom);
    let cont_denom = sum_tp_cont + sum_fp_cont;
    let continuous_single_test_ppv = (cont_denom > 0.0).then(|| sum_tp_cont / cont_denom);

    let deconv_tp_rate = sum_tp_deconv / nf;
    let deconv_fp_rate = sum_fp_deconv / nf;
    let deconvolved_apparent_resistance_rate = deconv_tp_rate + deconv_fp_rate;
    let deconvolved_inflation_ratio = (true_resistance_rate > 0.0)
        .then(|| deconvolved_apparent_resistance_rate / true_resistance_rate);
    let deconvolved_single_test_ppv = (deconvolved_apparent_resistance_rate > 0.0)
        .then(|| deconv_tp_rate / deconvolved_apparent_resistance_rate);
    let deconv_dual_denom = sum_tp_deconv_dual + sum_fp_deconv_dual;
    let deconvolved_dual_test_ppv =
        (deconv_dual_denom > 0.0).then(|| sum_tp_deconv_dual / deconv_dual_denom);

    let high_jitter_risk = single_test_ppv.is_some_and(|ppv| ppv < 0.80)
        || inflation_ratio.is_some_and(|ratio| ratio >= 1.50);

    EcoffJitterPpvReport {
        ecoff_log2,
        ecoff_mg_l,
        sigma_lab: sigma,
        n_total,
        n_unresolvable_censored,
        n_true_resistant: n_true_r,
        n_true_susceptible: n_true_s,
        n_within_1_dilution: n_within_1,
        fraction_within_1_dilution,
        observed_sd_log2,
        estimated_latent_sd_log2,
        true_resistance_rate,
        apparent_resistance_rate,
        expected_true_positive_rate,
        expected_false_positive_rate,
        expected_sensitivity,
        expected_wt_false_positive_rate,
        inflation_ratio,
        single_test_ppv,
        dual_test_ppv,
        continuous_single_test_ppv,
        deconvolved_apparent_resistance_rate,
        deconvolved_inflation_ratio,
        deconvolved_single_test_ppv,
        deconvolved_dual_test_ppv,
        high_jitter_risk,
    }
}

/// Analytically compute borderline density within `±1` dilution of `ecoff_log2`,
/// true vs jitter-inflated apparent resistance rate, inflation ratio, and
/// single-test (plus confirmatory dual-test) PPV via the exact Gaussian CDF,
/// treating every supplied log2 MIC as [`crate::curate::Censor::Exact`].
///
/// For cohorts containing censored readings (`<`, `<=`, `>`, `>=`), prefer
/// [`ecoff_jitter_ppv_audit_censored`].
pub fn ecoff_jitter_ppv_audit(
    mic_log2: &[f64],
    ecoff_log2: f64,
    sigma_lab: f64,
) -> EcoffJitterPpvReport {
    let entries: Vec<(f64, Censor)> = mic_log2.iter().map(|&v| (v, Censor::Exact)).collect();
    ecoff_jitter_ppv_audit_censored(&entries, ecoff_log2, sigma_lab)
}

// =========================================================================
// Unified ForensicsReport & Opt-In Harmonization
// =========================================================================

fn is_false(v: &bool) -> bool {
    !*v
}

fn default_scale_factors() -> Vec<f64> {
    DEFAULT_SCALE_FACTORS.to_vec()
}

fn default_sigma_lab() -> f64 {
    DEFAULT_SIGMA_LAB
}

fn default_min_cell() -> usize {
    DEFAULT_MIN_CELL
}

fn suppress_small_cell(count: usize, min_cell: usize) -> usize {
    if (1..min_cell).contains(&count) {
        0
    } else {
        count
    }
}

/// Summary counts and clean-cohort verdict inside [`ForensicsReport`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ForensicsSummary {
    pub total_records: usize,
    pub numeric_records: usize,
    pub groups_audited: usize,
    pub strata_audited: usize,
    pub disc_zone_findings: usize,
    pub disc_zone_records: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub zone_diameter_suspect_groups: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub zone_diameter_suspect_records: usize,
    pub scale_multiplier_findings: usize,
    pub scale_multiplier_records: usize,
    pub ordinal_sir_findings: usize,
    pub ordinal_sir_records: usize,
    pub implicit_ceiling_findings: usize,
    pub implicit_ceiling_records: usize,
    pub intermediate_collapse_detected: bool,
    pub ecoff_high_jitter_risk: Option<bool>,
    /// True when zero corruption findings were detected across all active checks.
    pub clean: bool,
    /// True when isolate-level sample IDs have been stripped and small cells
    /// below `suppressed_min_cell` suppressed for shareable aggregate reporting.
    #[serde(default, skip_serializing_if = "is_false")]
    pub ids_redacted: bool,
    /// Minimum-cell suppression threshold applied when `ids_redacted` is `true`
    /// (`None` when unredacted or when `min_cell == 0`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub suppressed_min_cell: Option<usize>,
}

/// Complete deterministic MIC forensics audit report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ForensicsReport {
    pub schema: String,
    pub summary: ForensicsSummary,
    pub disc_zones: Vec<DiscZoneFinding>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub zone_diameter_suspects: Vec<ZoneDiameterSuspectGroup>,
    pub scale_multipliers: Vec<ScaleMultiplierFinding>,
    pub ordinal_sir_codes: Vec<OrdinalSirFinding>,
    pub implicit_ceilings: Vec<ImplicitCeilingFinding>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intermediate_collapse: Option<IntermediateCollapseReport>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ecoff_jitter: Option<EcoffJitterPpvReport>,
}

fn redact_disc_zone(finding: &DiscZoneFinding, min_cell: usize) -> Option<DiscZoneFinding> {
    let mut f = finding.clone();
    f.affected_sample_ids.clear();
    if min_cell > 0 {
        if f.n_stratum_records < min_cell || f.n_zone_candidate_records < min_cell {
            return None;
        }
        let stratum_n = f.n_stratum_records;
        let non_zone = stratum_n.saturating_sub(f.n_zone_candidate_records);
        if (1..min_cell).contains(&non_zone) {
            f.n_stratum_records = f.n_zone_candidate_records;
            f.zone_integer_fraction = 1.0;
            f.is_mixed_stratum = false;
            f.pearson_r_wgs = None;
            f.pearson_r_reported = None;
            f.susceptible_mean_val = None;
            f.resistant_mean_val = None;
        }
    }
    Some(f)
}

fn redact_zone_diameter_suspect(
    finding: &ZoneDiameterSuspectGroup,
    min_cell: usize,
) -> Option<ZoneDiameterSuspectGroup> {
    let mut f = finding.clone();
    f.affected_sample_ids.clear();
    if min_cell > 0 {
        if f.n_stratum_records < min_cell
            || f.n_numeric_records < min_cell
            || f.n_zone_int_records < min_cell
        {
            return None;
        }
        let non_num = f.n_stratum_records.saturating_sub(f.n_numeric_records);
        if (1..min_cell).contains(&non_num) {
            f.n_stratum_records = f.n_numeric_records;
        }
        if (1..min_cell).contains(&f.n_below_one_records) {
            f.n_below_one_records = 0;
            f.below_one_fraction = 0.0;
        }
        let non_zone = f.n_numeric_records.saturating_sub(f.n_zone_int_records);
        if (1..min_cell).contains(&non_zone) {
            f.n_numeric_records = f.n_zone_int_records;
            f.n_stratum_records = f.n_stratum_records.saturating_sub(non_zone);
            if (1..min_cell).contains(&f.n_stratum_records.saturating_sub(f.n_numeric_records)) {
                f.n_stratum_records = f.n_numeric_records;
            }
            f.zone_integer_fraction = 1.0;
            f.pearson_r_wgs = None;
            f.pearson_r_reported = None;
        }
    }
    Some(f)
}

fn redact_scale_multiplier(
    finding: &ScaleMultiplierFinding,
    min_cell: usize,
) -> Option<ScaleMultiplierFinding> {
    let mut f = finding.clone();
    f.affected_sample_ids.clear();
    if min_cell > 0 {
        if f.n_records < min_cell || f.n_numeric < min_cell {
            return None;
        }
        let non_num = f.n_records.saturating_sub(f.n_numeric);
        if (1..min_cell).contains(&non_num) {
            f.n_records = f.n_numeric;
        }
    }
    Some(f)
}

fn redact_ordinal_sir(finding: &OrdinalSirFinding, min_cell: usize) -> Option<OrdinalSirFinding> {
    let mut f = finding.clone();
    f.affected_sample_ids.clear();
    if min_cell > 0 {
        if f.n_stratum_records < min_cell || f.n_ordinal_records < min_cell {
            return None;
        }
        let orig_sum = f.count_code_0 + f.count_code_1 + f.count_code_2 + f.count_code_3;
        f.count_code_0 = suppress_small_cell(f.count_code_0, min_cell);
        f.count_code_1 = suppress_small_cell(f.count_code_1, min_cell);
        f.count_code_2 = suppress_small_cell(f.count_code_2, min_cell);
        f.count_code_3 = suppress_small_cell(f.count_code_3, min_cell);
        let new_sum = f.count_code_0 + f.count_code_1 + f.count_code_2 + f.count_code_3;
        let suppressed = orig_sum.saturating_sub(new_sum);
        if suppressed > 0 {
            f.n_ordinal_records = f.n_ordinal_records.saturating_sub(suppressed);
            f.n_stratum_records = f.n_stratum_records.saturating_sub(suppressed);
            f.sir_concordance = None;
        }
        if f.n_stratum_records < min_cell || f.n_ordinal_records < min_cell {
            return None;
        }
        let non_ord = f.n_stratum_records.saturating_sub(f.n_ordinal_records);
        if (1..min_cell).contains(&non_ord) {
            f.n_stratum_records = f.n_ordinal_records;
            f.ordinal_fraction_below_6 = 1.0;
            f.coexists_with_disc_zones = false;
            f.sir_concordance = None;
        } else if suppressed > 0 {
            f.ordinal_fraction_below_6 = if f.coexists_with_disc_zones {
                0.0
            } else {
                (f.n_ordinal_records as f64 / f.n_stratum_records.max(1) as f64).min(1.0)
            };
        }
    }
    Some(f)
}

fn redact_implicit_ceiling(
    finding: &ImplicitCeilingFinding,
    min_cell: usize,
) -> Option<ImplicitCeilingFinding> {
    let mut f = finding.clone();
    f.affected_sample_ids.clear();
    if min_cell > 0 {
        if f.n_stratum_records < min_cell || f.n_exact_at_ceiling < min_cell {
            return None;
        }
        let orig_above = f.n_explicit_above_at_ceiling;
        let orig_penult = f.n_penultimate_step;
        f.n_explicit_above_at_ceiling = suppress_small_cell(orig_above, min_cell);
        f.n_penultimate_step = suppress_small_cell(orig_penult, min_cell);
        let sup_above = orig_above.saturating_sub(f.n_explicit_above_at_ceiling);
        let sup_penult = orig_penult.saturating_sub(f.n_penultimate_step);
        if sup_above > 0 {
            f.n_stratum_records = f.n_stratum_records.saturating_sub(sup_above);
            let n_exact = f.n_exact_at_ceiling as f64;
            let denom = (f.n_exact_at_ceiling + f.n_explicit_above_at_ceiling).max(1);
            f.uncensored_share_at_ceiling = n_exact / denom as f64;
        }
        if sup_penult > 0 {
            f.n_stratum_records = f.n_stratum_records.saturating_sub(sup_penult);
            f.pileup_ratio = f.n_exact_at_ceiling as f64 / f.n_penultimate_step.max(1) as f64;
        }
        if f.n_stratum_records < min_cell {
            return None;
        }
        if sup_above > 0 || sup_penult > 0 {
            let n_exact = f.n_exact_at_ceiling as f64;
            f.ceiling_exact_fraction = (n_exact / f.n_stratum_records.max(1) as f64).min(1.0);
        }
        let remainder = f.n_stratum_records.saturating_sub(f.n_exact_at_ceiling);
        let remainder_suppressed = (1..min_cell).contains(&remainder);
        if remainder_suppressed {
            f.n_stratum_records = f.n_exact_at_ceiling;
            f.ceiling_exact_fraction = 1.0;
        }
        if sup_above > 0 || sup_penult > 0 || remainder_suppressed {
            f.resistant_saturation_fraction = None;
        }
    }
    Some(f)
}

fn redact_intermediate_collapse(
    report: &IntermediateCollapseReport,
    min_cell: usize,
) -> Option<IntermediateCollapseReport> {
    let mut ic = report.clone();
    ic.collapsed_i_to_r_sample_ids.clear();
    ic.collapsed_i_to_s_sample_ids.clear();
    if min_cell > 0 {
        {
            let t = &mut ic.transitions;
            t.s_to_s = suppress_small_cell(t.s_to_s, min_cell);
            t.s_to_i = suppress_small_cell(t.s_to_i, min_cell);
            t.s_to_r = suppress_small_cell(t.s_to_r, min_cell);
            t.i_to_s = suppress_small_cell(t.i_to_s, min_cell);
            t.i_to_i = suppress_small_cell(t.i_to_i, min_cell);
            t.i_to_r = suppress_small_cell(t.i_to_r, min_cell);
            t.r_to_s = suppress_small_cell(t.r_to_s, min_cell);
            t.r_to_i = suppress_small_cell(t.r_to_i, min_cell);
            t.r_to_r = suppress_small_cell(t.r_to_r, min_cell);
        }
        let t = ic.transitions.clone();

        ic.n_a_susceptible = t.s_to_s + t.s_to_i + t.s_to_r;
        ic.n_a_intermediate = t.i_to_s + t.i_to_i + t.i_to_r;
        ic.n_a_resistant = t.r_to_s + t.r_to_i + t.r_to_r;
        ic.n_b_susceptible = t.s_to_s + t.i_to_s + t.r_to_s;
        ic.n_b_intermediate = t.s_to_i + t.i_to_i + t.r_to_i;
        ic.n_b_resistant = t.s_to_r + t.i_to_r + t.r_to_r;
        ic.n_matched_samples = ic.n_a_susceptible + ic.n_a_intermediate + ic.n_a_resistant;
        ic.n_i_collapsed_to_r = t.i_to_r;
        ic.n_i_collapsed_to_s = t.i_to_s;
        ic.n_i_preserved = t.i_to_i;

        if ic.n_matched_samples < min_cell {
            return None;
        }

        ic.i_to_r_collapse_rate = if ic.n_a_intermediate > 0 {
            t.i_to_r as f64 / ic.n_a_intermediate as f64
        } else {
            0.0
        };
        ic.i_to_s_collapse_rate = if ic.n_a_intermediate > 0 {
            t.i_to_s as f64 / ic.n_a_intermediate as f64
        } else {
            0.0
        };
        ic.apparent_r_contamination_fraction = if ic.n_b_resistant > 0 {
            t.i_to_r as f64 / ic.n_b_resistant as f64
        } else {
            0.0
        };
        ic.apparent_r_inflation_ratio =
            (ic.n_a_resistant > 0).then(|| ic.n_b_resistant as f64 / ic.n_a_resistant as f64);

        if t.i_to_r == 0 {
            ic.i_to_r_mic_median = None;
            ic.i_to_r_mic_min = None;
            ic.i_to_r_mic_max = None;
            ic.mic_separation_log2 = None;
            ic.distinct_i_to_r_mics.clear();
            ic.silent_i_to_r_collapse = false;
        }
        if t.r_to_r == 0 {
            ic.true_r_mic_median = None;
            ic.mic_separation_log2 = None;
        }
        if t.i_to_s == 0 {
            ic.silent_i_to_s_collapse = false;
        }
        ic.detected = ic.silent_i_to_r_collapse || ic.silent_i_to_s_collapse;
    }
    Some(ic)
}

fn redact_ecoff_jitter(
    report: &EcoffJitterPpvReport,
    min_cell: usize,
) -> Option<EcoffJitterPpvReport> {
    let mut ecoff = report.clone();
    if min_cell > 0 {
        if ecoff.n_total < min_cell {
            return None;
        }
        ecoff.n_unresolvable_censored =
            suppress_small_cell(ecoff.n_unresolvable_censored, min_cell);
        let orig_r = ecoff.n_true_resistant;
        let orig_s = ecoff.n_true_susceptible;
        if (1..min_cell).contains(&orig_r) || (1..min_cell).contains(&orig_s) {
            // Suppress both complementary counts and every derived rate,
            // ratio, PPV, and dispersion metric so neither count can be
            // algebraically reconstructed from `n_total`.
            ecoff.n_true_resistant = 0;
            ecoff.n_true_susceptible = 0;
            ecoff.true_resistance_rate = 0.0;
            ecoff.apparent_resistance_rate = 0.0;
            ecoff.expected_true_positive_rate = 0.0;
            ecoff.expected_false_positive_rate = 0.0;
            ecoff.expected_sensitivity = None;
            ecoff.expected_wt_false_positive_rate = None;
            ecoff.inflation_ratio = None;
            ecoff.single_test_ppv = None;
            ecoff.dual_test_ppv = None;
            ecoff.continuous_single_test_ppv = None;
            ecoff.deconvolved_apparent_resistance_rate = 0.0;
            ecoff.deconvolved_inflation_ratio = None;
            ecoff.deconvolved_single_test_ppv = None;
            ecoff.deconvolved_dual_test_ppv = None;
            ecoff.observed_sd_log2 = 0.0;
            ecoff.estimated_latent_sd_log2 = 0.0;
        }
        let orig_w1 = ecoff.n_within_1_dilution;
        let orig_outside_w1 = ecoff.n_total.saturating_sub(orig_w1);
        if (1..min_cell).contains(&orig_w1) || (1..min_cell).contains(&orig_outside_w1) {
            ecoff.n_within_1_dilution = 0;
            ecoff.fraction_within_1_dilution = 0.0;
        }
    }
    Some(ecoff)
}

impl ForensicsReport {
    /// Return a shareable zero-ID aggregate copy of this report with all
    /// isolate-level sample ID lists cleared (`affected_sample_ids`,
    /// `collapsed_i_to_r_sample_ids`, `collapsed_i_to_s_sample_ids`) and
    /// small-cell counts below `min_cell` suppressed (when `min_cell > 0`) so
    /// individual isolates cannot be reconstructed by differencing.
    ///
    /// Sets `summary.ids_redacted = true` and
    /// `summary.suppressed_min_cell = (min_cell > 0).then_some(min_cell)`.
    /// Preserves `summary.clean` from the underlying audit so suppressing
    /// small cells never falsely marks a corrupted cohort as clean.
    pub fn redacted_aggregate(&self, min_cell: usize) -> ForensicsReport {
        let disc_zones: Vec<_> = self
            .disc_zones
            .iter()
            .filter_map(|f| redact_disc_zone(f, min_cell))
            .collect();
        let zone_diameter_suspects: Vec<_> = self
            .zone_diameter_suspects
            .iter()
            .filter_map(|f| redact_zone_diameter_suspect(f, min_cell))
            .collect();
        let scale_multipliers: Vec<_> = self
            .scale_multipliers
            .iter()
            .filter_map(|f| redact_scale_multiplier(f, min_cell))
            .collect();
        let ordinal_sir_codes: Vec<_> = self
            .ordinal_sir_codes
            .iter()
            .filter_map(|f| redact_ordinal_sir(f, min_cell))
            .collect();
        let implicit_ceilings: Vec<_> = self
            .implicit_ceilings
            .iter()
            .filter_map(|f| redact_implicit_ceiling(f, min_cell))
            .collect();
        let intermediate_collapse = self
            .intermediate_collapse
            .as_ref()
            .and_then(|ic| redact_intermediate_collapse(ic, min_cell));
        let ecoff_jitter = self
            .ecoff_jitter
            .as_ref()
            .and_then(|e| redact_ecoff_jitter(e, min_cell));

        let disc_zone_records: usize = disc_zones.iter().map(|f| f.n_zone_candidate_records).sum();
        let zone_diameter_suspect_records: usize = zone_diameter_suspects
            .iter()
            .map(|f| f.n_numeric_records)
            .sum();
        let scale_multiplier_records: usize = scale_multipliers.iter().map(|f| f.n_numeric).sum();
        let ordinal_sir_records: usize =
            ordinal_sir_codes.iter().map(|f| f.n_ordinal_records).sum();
        let implicit_ceiling_records: usize =
            implicit_ceilings.iter().map(|f| f.n_exact_at_ceiling).sum();
        let intermediate_collapse_detected =
            intermediate_collapse.as_ref().is_some_and(|r| r.detected);

        let mut summary = self.summary.clone();
        if min_cell > 0 {
            let orig_unres = self
                .ecoff_jitter
                .as_ref()
                .map_or(0, |e| e.n_unresolvable_censored);
            let red_unres = ecoff_jitter
                .as_ref()
                .map_or(0, |e| e.n_unresolvable_censored);
            let sup_unres = orig_unres.saturating_sub(red_unres);
            let orig_disc = self.summary.disc_zone_records;
            let sup_disc = orig_disc.saturating_sub(disc_zone_records);
            let orig_ord = self.summary.ordinal_sir_records;
            let sup_ord = orig_ord.saturating_sub(ordinal_sir_records);
            let orig_ord_zero: usize = self.ordinal_sir_codes.iter().map(|f| f.count_code_0).sum();
            let red_ord_zero: usize = ordinal_sir_codes.iter().map(|f| f.count_code_0).sum();
            let sup_ord_zero = orig_ord_zero.saturating_sub(red_ord_zero);
            let sup_ord_positive = sup_ord.saturating_sub(sup_ord_zero);

            let sup_total = sup_unres + sup_disc + sup_ord;
            let sup_numeric = sup_unres + sup_disc + sup_ord_positive;
            summary.total_records = summary.total_records.saturating_sub(sup_total);
            summary.numeric_records = summary.numeric_records.saturating_sub(sup_numeric);
            let non_num = summary
                .total_records
                .saturating_sub(summary.numeric_records);
            if (1..min_cell).contains(&non_num) {
                summary.total_records = summary.numeric_records;
            }
        }
        summary.total_records = suppress_small_cell(summary.total_records, min_cell);
        summary.numeric_records = suppress_small_cell(summary.numeric_records, min_cell);
        summary.disc_zone_findings = disc_zones.len();
        summary.disc_zone_records = suppress_small_cell(disc_zone_records, min_cell);
        summary.zone_diameter_suspect_groups = zone_diameter_suspects.len();
        summary.zone_diameter_suspect_records =
            suppress_small_cell(zone_diameter_suspect_records, min_cell);
        summary.scale_multiplier_findings = scale_multipliers.len();
        summary.scale_multiplier_records = suppress_small_cell(scale_multiplier_records, min_cell);
        summary.ordinal_sir_findings = ordinal_sir_codes.len();
        summary.ordinal_sir_records = suppress_small_cell(ordinal_sir_records, min_cell);
        summary.implicit_ceiling_findings = implicit_ceilings.len();
        summary.implicit_ceiling_records = suppress_small_cell(implicit_ceiling_records, min_cell);
        summary.intermediate_collapse_detected = intermediate_collapse_detected;
        summary.ecoff_high_jitter_risk = ecoff_jitter.as_ref().map(|e| e.high_jitter_risk);
        summary.ids_redacted = true;
        summary.suppressed_min_cell = (min_cell > 0).then_some(min_cell);

        ForensicsReport {
            schema: self.schema.clone(),
            summary,
            disc_zones,
            zone_diameter_suspects,
            scale_multipliers,
            ordinal_sir_codes,
            implicit_ceilings,
            intermediate_collapse,
            ecoff_jitter,
        }
    }
}

/// Configuration for running the full forensics audit pipeline.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AuditConfig {
    #[serde(default = "default_scale_factors")]
    pub candidate_scale_factors: Vec<f64>,
    #[serde(default)]
    pub ecoff_mg_l: Option<f64>,
    #[serde(default = "default_sigma_lab")]
    pub sigma_lab: f64,
    /// When `true`, [`run_forensics_audit`] returns a shareable zero-ID
    /// aggregate report via [`ForensicsReport::redacted_aggregate`] instead of
    /// diagnostic isolate-level ID lists. Defaults to `false`.
    #[serde(default)]
    pub redact_ids: bool,
    /// Minimum-cell suppression threshold applied when `redact_ids` is `true`
    /// (default `5`; set to `0` to strip sample IDs without cell suppression).
    #[serde(default = "default_min_cell")]
    pub min_cell: usize,
}

impl Default for AuditConfig {
    fn default() -> Self {
        Self {
            candidate_scale_factors: DEFAULT_SCALE_FACTORS.to_vec(),
            ecoff_mg_l: None,
            sigma_lab: DEFAULT_SIGMA_LAB,
            redact_ids: false,
            min_cell: DEFAULT_MIN_CELL,
        }
    }
}

/// Run all applicable forensics detectors and produce a deterministic
/// [`ForensicsReport`].
///
/// When `compare_records` is supplied, [`audit_intermediate_collapse`] runs on
/// `(records, compare_records)`. When `cfg.ecoff_mg_l` is supplied,
/// [`ecoff_jitter_ppv_audit_censored`] runs on the harmonized 1x `(log2, Censor)`
/// MICs so quarantined disc zones, ordinal codes, unscaled concentrations, and
/// censoring bounds are respected in the ECOFF borderline calculation. When
/// `cfg.redact_ids` is `true`, [`ForensicsReport::redacted_aggregate`] is
/// applied at the end with `cfg.min_cell` to return a shareable zero-ID
/// aggregate report.
pub fn run_forensics_audit(
    records: &[AuditRecord],
    compare_records: Option<&[AuditRecord]>,
    cfg: &AuditConfig,
) -> Result<ForensicsReport> {
    if let Some(ecoff) = cfg.ecoff_mg_l {
        ensure!(
            ecoff > 0.0 && ecoff.is_finite(),
            "--ecoff must be a positive finite concentration in mg/L, got {ecoff}"
        );
    }
    ensure!(
        cfg.sigma_lab >= 0.0 && cfg.sigma_lab.is_finite(),
        "--sigma-lab must be a non-negative finite float, got {}",
        cfg.sigma_lab
    );

    let disc_zones =
        detect_mislabeled_disc_zones_with_factors(records, &cfg.candidate_scale_factors);
    let zone_diameter_suspects =
        detect_zone_diameter_contamination_with_factors(records, &cfg.candidate_scale_factors);
    let scale_multipliers = detect_scale_multiplier(records, &cfg.candidate_scale_factors);
    let ordinal_sir_codes = detect_ordinal_sir_codes(records);
    let implicit_ceilings =
        detect_implicit_ceiling_with_factors(records, &cfg.candidate_scale_factors);
    let intermediate_collapse = compare_records.map(|b| audit_intermediate_collapse(records, b));

    let groups: BTreeSet<&str> = records.iter().map(|r| r.group.trim()).collect();
    let strata: BTreeSet<(String, String)> = records.iter().map(AuditRecord::stratum_key).collect();
    let numeric_records = records
        .iter()
        .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
        .count();

    let disc_zone_records: usize = disc_zones.iter().map(|f| f.n_zone_candidate_records).sum();
    let zone_diameter_suspect_records: usize = zone_diameter_suspects
        .iter()
        .map(|f| f.n_numeric_records)
        .sum();
    let scale_multiplier_records: usize = scale_multipliers.iter().map(|f| f.n_numeric).sum();
    let ordinal_sir_records: usize = ordinal_sir_codes.iter().map(|f| f.n_ordinal_records).sum();
    let implicit_ceiling_records: usize =
        implicit_ceilings.iter().map(|f| f.n_exact_at_ceiling).sum();
    let intermediate_collapse_detected = intermediate_collapse.as_ref().is_some_and(|r| r.detected);

    let mut report = ForensicsReport {
        schema: REPORT_SCHEMA.to_string(),
        summary: ForensicsSummary {
            total_records: records.len(),
            numeric_records,
            groups_audited: groups.len(),
            strata_audited: strata.len(),
            disc_zone_findings: disc_zones.len(),
            disc_zone_records,
            zone_diameter_suspect_groups: zone_diameter_suspects.len(),
            zone_diameter_suspect_records,
            scale_multiplier_findings: scale_multipliers.len(),
            scale_multiplier_records,
            ordinal_sir_findings: ordinal_sir_codes.len(),
            ordinal_sir_records,
            implicit_ceiling_findings: implicit_ceilings.len(),
            implicit_ceiling_records,
            intermediate_collapse_detected,
            ecoff_high_jitter_risk: None,
            clean: disc_zones.is_empty()
                && zone_diameter_suspects.is_empty()
                && scale_multipliers.is_empty()
                && ordinal_sir_codes.is_empty()
                && implicit_ceilings.is_empty()
                && !intermediate_collapse_detected,
            ids_redacted: false,
            suppressed_min_cell: None,
        },
        disc_zones,
        zone_diameter_suspects,
        scale_multipliers,
        ordinal_sir_codes,
        implicit_ceilings,
        intermediate_collapse,
        ecoff_jitter: None,
    };

    if let Some(ecoff_mg_l) = cfg.ecoff_mg_l {
        let harmonized = harmonize_mic_records(records, &report);
        let censored_mics: Vec<(f64, Censor)> = harmonized
            .iter()
            .filter_map(harmonized_ecoff_entry)
            .collect();
        let ecoff_report =
            ecoff_jitter_ppv_audit_censored(&censored_mics, ecoff_mg_l.log2(), cfg.sigma_lab);
        report.summary.ecoff_high_jitter_risk = Some(ecoff_report.high_jitter_risk);
        report.ecoff_jitter = Some(ecoff_report);
    }

    if cfg.redact_ids {
        report = report.redacted_aggregate(cfg.min_cell);
    }

    Ok(report)
}

/// Harmonization action applied to an individual [`AuditRecord`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HarmonizeAction {
    /// Record passed all checks and is preserved verbatim.
    Unchanged,
    /// Mislabeled disc-diffusion zone diameter quarantined from quantitative MICs.
    QuarantinedDiscZone,
    /// Scale-shifted MIC divided by the detected constant multiplier.
    RescaledMic,
    /// Ordinal S/I/R code (`1/2/3`) quarantined from quantitative MICs.
    QuarantinedOrdinalCode,
    /// Implicit strip/panel ceiling exact value recoded as right-censored (`>= ceiling`).
    RecodedImplicitCeiling,
}

impl HarmonizeAction {
    pub fn as_str(self) -> &'static str {
        match self {
            HarmonizeAction::Unchanged => "unchanged",
            HarmonizeAction::QuarantinedDiscZone => "quarantined_disc_zone",
            HarmonizeAction::RescaledMic => "rescaled_mic",
            HarmonizeAction::QuarantinedOrdinalCode => "quarantined_ordinal_code",
            HarmonizeAction::RecodedImplicitCeiling => "recoded_implicit_ceiling",
        }
    }
}

/// Harmonized output record paired with its original [`AuditRecord`] and
/// audit provenance.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HarmonizedRecord {
    pub original: AuditRecord,
    pub action: HarmonizeAction,
    /// Harmonized 1x concentration in mg/L (`None` when quarantined or unparseable).
    pub harmonized_val: Option<f64>,
    /// Harmonized censoring status ([`crate::curate::Censor`]).
    pub harmonized_censor: Censor,
    /// Formatted harmonized MIC string (`""` when quarantined).
    pub harmonized_mic_str: String,
    /// Harmonized [`crate::curate::Mic`] (integer log2 step + censor).
    pub harmonized_mic: Option<Mic>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub scale_factor_applied: Option<f64>,
    pub note: String,
}

/// Format a positive MIC concentration cleanly without trailing decimal noise.
pub fn format_mic_number(val: f64) -> String {
    if !val.is_finite() {
        return String::new();
    }
    let rounded = val.round();
    if (val - rounded).abs() <= 1e-9 * val.abs().max(1.0) {
        format!("{}", rounded as i64)
    } else {
        let s = format!("{val:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn format_harmonized_mic_str(
    val: f64,
    censor: Censor,
    strict_at_most: bool,
    inclusive_above: bool,
) -> String {
    let num = format_mic_number(val);
    match censor {
        Censor::Exact => num,
        Censor::AtMost if strict_at_most => format!("<{num}"),
        Censor::AtMost => format!("<={num}"),
        Censor::Above if inclusive_above => format!(">={num}"),
        Censor::Above => format!(">{num}"),
    }
}

/// Map a harmonized record into `(log2, Censor)` under GRM's strict censoring
/// convention (`AtMost` = `<= 2^x`, `Above` = `> 2^x`), preserving unrounded
/// `f64` `log2` precision while shifting strict `<` and inclusive `>=` by `-1`.
fn harmonized_ecoff_entry(h: &HarmonizedRecord) -> Option<(f64, Censor)> {
    let val = h.harmonized_val.filter(|v| *v > 0.0 && v.is_finite())?;
    let base = val.log2();
    let (sign, _) = split_mic_sign(&h.harmonized_mic_str);
    let adj = match h.harmonized_censor {
        Censor::Exact => base,
        Censor::AtMost => {
            if sign == "<" {
                base - 1.0
            } else {
                base
            }
        }
        Censor::Above => {
            if matches!(sign, ">=" | "=>" | "≥") {
                base - 1.0
            } else {
                base
            }
        }
    };
    Some((adj, h.harmonized_censor))
}

/// Apply the findings in `report` to harmonize `records` deterministically
/// without mutating inputs.
///
/// Expects an unredacted diagnostic [`ForensicsReport`] (`!report.summary.ids_redacted`)
/// because disc-zone and ordinal-code quarantining matches isolate-level
/// `affected_sample_ids`.
///
/// Precedence:
/// 1. Disc-zone and ordinal-code quarantines strip invalid quantitative MICs.
/// 2. Scale-multiplier strata divide numeric values by `detected_factor`.
/// 3. Implicit-ceiling exact values at `ceiling_val` are recoded as
///    right-censored `>= ceiling_val` (`Censor::Above`, `Mic { log2: step - 1, Above }`).
pub fn harmonize_mic_records(
    records: &[AuditRecord],
    report: &ForensicsReport,
) -> Vec<HarmonizedRecord> {
    let mut disc_quarantine: BTreeSet<(String, String, String)> = BTreeSet::new();
    for f in &report.disc_zones {
        for sid in &f.affected_sample_ids {
            disc_quarantine.insert((f.group.clone(), f.method.clone(), sid.clone()));
        }
    }

    let mut ordinal_quarantine: BTreeSet<(String, String, String)> = BTreeSet::new();
    for f in &report.ordinal_sir_codes {
        for sid in &f.affected_sample_ids {
            ordinal_quarantine.insert((f.group.clone(), f.method.clone(), sid.clone()));
        }
    }

    let mut zone_suspect_quarantine: BTreeSet<(String, String, String)> = BTreeSet::new();
    for f in &report.zone_diameter_suspects {
        for sid in &f.affected_sample_ids {
            zone_suspect_quarantine.insert((f.group.clone(), f.method.clone(), sid.clone()));
        }
    }

    let mut scale_map: BTreeMap<(String, String), &ScaleMultiplierFinding> = BTreeMap::new();
    for f in &report.scale_multipliers {
        scale_map.insert((f.group.clone(), f.method.clone()), f);
    }

    let mut ceiling_map: BTreeMap<(String, String), f64> = BTreeMap::new();
    for f in &report.implicit_ceilings {
        ceiling_map.insert((f.group.clone(), f.method.clone()), f.ceiling_val);
    }

    records
        .iter()
        .map(|rec| {
            let (group, method) = rec.stratum_key();
            let triple = (group.clone(), method.clone(), rec.sample_id.clone());

            if disc_quarantine.contains(&triple) {
                let note = if is_disc_diffusion_method(&method) {
                    format!(
                        "quarantined disc-diffusion zone ({} mm) in {group}/{method}",
                        rec.raw_mic_str
                    )
                } else {
                    format!(
                        "quarantined mislabeled disc-diffusion zone ({} mm) in {group}/{method}",
                        rec.raw_mic_str
                    )
                };
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::QuarantinedDiscZone,
                    harmonized_val: None,
                    harmonized_censor: Censor::Exact,
                    harmonized_mic_str: String::new(),
                    harmonized_mic: None,
                    scale_factor_applied: None,
                    note,
                };
            }

            if ordinal_quarantine.contains(&triple) {
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::QuarantinedOrdinalCode,
                    harmonized_val: None,
                    harmonized_censor: Censor::Exact,
                    harmonized_mic_str: String::new(),
                    harmonized_mic: None,
                    scale_factor_applied: None,
                    note: format!(
                        "quarantined ordinal SIR code ({}) in {}/{}",
                        rec.raw_mic_str, group, method
                    ),
                };
            }

            if zone_suspect_quarantine.contains(&triple) {
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::QuarantinedDiscZone,
                    harmonized_val: None,
                    harmonized_censor: Censor::Exact,
                    harmonized_mic_str: String::new(),
                    harmonized_mic: None,
                    scale_factor_applied: None,
                    note: format!(
                        "quarantined mm zone-diameter suspect ({} mm) in {group}/{method}",
                        rec.raw_mic_str
                    ),
                };
            }

            if let (Some(scale_finding), Some(val)) = (
                scale_map.get(&(group.clone(), method.clone())),
                rec.parsed_val,
            ) {
                if scale_finding.factor_ambiguous {
                    let mut tied = vec![scale_finding.detected_factor];
                    for &f in &scale_finding.alternative_factors {
                        if !tied.iter().any(|&prev| (prev - f).abs() <= 1e-9) {
                            tied.push(f);
                        }
                    }
                    tied.sort_by(f64::total_cmp);
                    let tied_str = tied
                        .iter()
                        .map(|&f| format!("{}x", format_mic_number(f)))
                        .collect::<Vec<_>>()
                        .join(", ");
                    return HarmonizedRecord {
                        original: rec.clone(),
                        action: HarmonizeAction::Unchanged,
                        harmonized_val: rec.parsed_val,
                        harmonized_censor: rec.censor,
                        harmonized_mic_str: rec.raw_mic_str.clone(),
                        harmonized_mic: rec.to_curate_mic(),
                        scale_factor_applied: None,
                        note: format!(
                            "unanchored scale-factor ambiguity between tied factors ({tied_str}) in {group}/{method}; supply a clean 1x reference stratum or explicit factor to rescale"
                        ),
                    };
                }
                let factor = scale_finding.detected_factor;
                let rescaled = val / factor;
                let (raw_sign, _) = split_mic_sign(&rec.raw_mic_str);
                let strict_at_most = rec.censor == Censor::AtMost && raw_sign == "<";
                let inclusive_above =
                    rec.censor == Censor::Above && matches!(raw_sign, ">=" | "=>" | "≥");
                let mic_str = format_harmonized_mic_str(
                    rescaled,
                    rec.censor,
                    strict_at_most,
                    inclusive_above,
                );
                let harmonized_mic = curate_mic_from_val(rescaled, rec.censor, raw_sign);
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::RescaledMic,
                    harmonized_val: Some(rescaled),
                    harmonized_censor: rec.censor,
                    harmonized_mic_str: mic_str,
                    harmonized_mic,
                    scale_factor_applied: Some(factor),
                    note: format!(
                        "divided raw value {} by {}x scale multiplier",
                        rec.raw_mic_str,
                        format_mic_number(factor)
                    ),
                };
            }

            if let (Some(&ceil), Some(val)) = (
                ceiling_map.get(&(group.clone(), method.clone())),
                rec.parsed_val,
            ) && rec.censor == Censor::Exact
                && (val - ceil).abs() <= 1e-6 * ceil
            {
                let step = val.log2().round() as i32;
                let mic_str = format_harmonized_mic_str(val, Censor::Above, false, true);
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::RecodedImplicitCeiling,
                    harmonized_val: Some(val),
                    harmonized_censor: Censor::Above,
                    harmonized_mic_str: mic_str,
                    // `>= 32` in 2-fold steps equals `> 16` (`log2 = step - 1`, `Censor::Above`),
                    // matching `crate::curate::parse_mic`.
                    harmonized_mic: Some(Mic {
                        log2: step - 1,
                        censor: Censor::Above,
                    }),
                    scale_factor_applied: None,
                    note: format!(
                        "recoded implicit strip/panel ceiling {} as right-censored >={}",
                        rec.raw_mic_str,
                        format_mic_number(ceil)
                    ),
                };
            }

            HarmonizedRecord {
                original: rec.clone(),
                action: HarmonizeAction::Unchanged,
                harmonized_val: rec.parsed_val,
                harmonized_censor: rec.censor,
                harmonized_mic_str: rec.raw_mic_str.clone(),
                harmonized_mic: rec.to_curate_mic(),
                scale_factor_applied: None,
                note: String::new(),
            }
        })
        .collect()
}

// =========================================================================
// File I/O (TSV & JSONL readers, deterministic JSON & TSV writers)
// =========================================================================

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    if is_gz {
        Ok(Box::new(BufReader::new(GzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

#[derive(Deserialize)]
struct RawJsonAuditRecord {
    #[serde(
        alias = "genome_id",
        alias = "isolate_id",
        alias = "id",
        alias = "sample"
    )]
    sample_id: String,
    #[serde(
        default,
        alias = "country",
        alias = "site",
        alias = "study",
        alias = "cohort",
        alias = "stratum"
    )]
    group: String,
    #[serde(
        default,
        alias = "laboratory_typing_method",
        alias = "ast_method",
        alias = "testing_method"
    )]
    method: String,
    #[serde(
        default,
        alias = "mic",
        alias = "raw_mic",
        alias = "mic_str",
        alias = "measurement_value",
        alias = "measurement",
        alias = "value"
    )]
    raw_mic_str: String,
    #[serde(default)]
    parsed_val: Option<f64>,
    #[serde(default)]
    censor: Option<Censor>,
    #[serde(
        default,
        alias = "sir",
        alias = "phenotype",
        alias = "resistant_phenotype",
        alias = "reported",
        alias = "call"
    )]
    reported_sir: Option<String>,
    #[serde(
        default,
        alias = "genotype_sir",
        alias = "wgs_call",
        alias = "predicted_sir"
    )]
    wgs_sir: Option<String>,
}

/// Read [`AuditRecord`] rows from either a headered TSV or a JSONL file
/// (plain or `.gz`), auto-detecting format from extension and content.
pub fn read_audit_records(path: &Path) -> Result<Vec<AuditRecord>> {
    let mut reader = open_maybe_gz(path)?;
    let mut content = String::new();
    reader
        .read_to_string(&mut content)
        .with_context(|| format!("read {}", path.display()))?;

    let first_non_empty = content.lines().map(str::trim).find(|l| !l.is_empty());
    let Some(first) = first_non_empty else {
        bail!("input file {} is empty", path.display());
    };

    let lower = path.to_string_lossy().to_ascii_lowercase();
    let is_jsonl = first.starts_with('{')
        || lower.ends_with(".jsonl")
        || lower.ends_with(".jsonl.gz")
        || lower.ends_with(".ndjson")
        || lower.ends_with(".ndjson.gz");

    if is_jsonl {
        parse_jsonl_records(&content, path)
    } else {
        parse_tsv_records(&content, path)
    }
}

fn parse_jsonl_records(content: &str, path: &Path) -> Result<Vec<AuditRecord>> {
    let mut records = Vec::new();
    for (idx, line) in content.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let raw: RawJsonAuditRecord = serde_json::from_str(trimmed)
            .with_context(|| format!("parse JSONL record {} in {}", idx + 1, path.display()))?;
        let (auto_val, auto_censor) = parse_raw_mic_str(&raw.raw_mic_str);
        let parsed_val = raw
            .parsed_val
            .filter(|v| *v > 0.0 && v.is_finite())
            .or(auto_val);
        let censor = raw.censor.unwrap_or(auto_censor);
        let reported_sir = raw.reported_sir.as_deref().and_then(parse_sir_call);
        let wgs_sir = raw.wgs_sir.as_deref().and_then(parse_sir_call);
        records.push(AuditRecord {
            sample_id: raw.sample_id,
            group: raw.group,
            method: raw.method,
            raw_mic_str: raw.raw_mic_str,
            parsed_val,
            censor,
            reported_sir,
            wgs_sir,
        });
    }
    Ok(records)
}

fn parse_tsv_records(content: &str, path: &Path) -> Result<Vec<AuditRecord>> {
    let mut lines = content.lines();
    let header_line = lines
        .find(|l| !l.trim().is_empty())
        .with_context(|| format!("missing TSV header in {}", path.display()))?;
    let headers: Vec<String> = header_line
        .trim_end_matches('\r')
        .split('\t')
        .map(|h| h.trim().to_ascii_lowercase())
        .collect();

    let find_col = |aliases: &[&str]| -> Option<usize> {
        headers.iter().position(|h| aliases.iter().any(|a| h == a))
    };

    let sample_col = find_col(&["sample_id", "genome_id", "isolate_id", "id", "sample"])
        .with_context(|| {
            format!(
                "TSV {} missing required sample_id column (headers: {:?})",
                path.display(),
                headers
            )
        })?;
    let mic_col = find_col(&[
        "raw_mic_str",
        "mic",
        "raw_mic",
        "mic_str",
        "measurement_value",
        "measurement",
        "value",
    ])
    .with_context(|| {
        format!(
            "TSV {} missing required raw_mic_str/mic column (headers: {:?})",
            path.display(),
            headers
        )
    })?;
    let group_col = find_col(&["group", "country", "site", "study", "cohort", "stratum"]);
    let method_col = find_col(&[
        "method",
        "laboratory_typing_method",
        "ast_method",
        "testing_method",
    ]);
    let reported_col = find_col(&[
        "reported_sir",
        "sir",
        "phenotype",
        "resistant_phenotype",
        "reported",
        "call",
    ]);
    let wgs_col = find_col(&["wgs_sir", "genotype_sir", "wgs_call", "predicted_sir"]);

    let mut records = Vec::new();
    for line in lines {
        let trimmed_line = line.trim_end_matches('\r');
        if trimmed_line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = trimmed_line.split('\t').collect();
        let get = |idx: Option<usize>| -> &str {
            idx.and_then(|i| cols.get(i).copied()).unwrap_or("").trim()
        };
        let sample_id = get(Some(sample_col));
        if sample_id.is_empty() {
            continue;
        }
        let raw_mic = get(Some(mic_col));
        let group = get(group_col);
        let method = get(method_col);
        let reported_sir = parse_sir_call(get(reported_col));
        let wgs_sir = parse_sir_call(get(wgs_col));
        records.push(AuditRecord::new(
            sample_id,
            group,
            method,
            raw_mic,
            reported_sir,
            wgs_sir,
        ));
    }

    Ok(records)
}

/// Write a deterministic pretty-printed [`ForensicsReport`] JSON file with
/// trailing newline.
pub fn write_forensics_report(path: &Path, report: &ForensicsReport) -> Result<()> {
    ensure_parent(path)?;
    let mut json = serde_json::to_string_pretty(report)?;
    json.push('\n');
    std::fs::write(path, json).with_context(|| format!("write {}", path.display()))
}

fn call_str(call: Option<Call>) -> &'static str {
    match call {
        Some(Call::S) => "S",
        Some(Call::I) => "I",
        Some(Call::R) => "R",
        None => "",
    }
}

fn censor_str(c: Censor) -> &'static str {
    match c {
        Censor::Exact => "exact",
        Censor::AtMost => "at_most",
        Censor::Above => "above",
    }
}

/// Write harmonized MIC records as a clean deterministic TSV file.
pub fn write_harmonized_tsv(path: &Path, harmonized: &[HarmonizedRecord]) -> Result<()> {
    ensure_parent(path)?;
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut out = BufWriter::new(file);
    writeln!(
        out,
        "sample_id\tgroup\tmethod\traw_mic_str\toriginal_censor\treported_sir\twgs_sir\taction\tharmonized_mic_str\tharmonized_val\tharmonized_censor\tharmonized_mic_log2\tscale_factor_applied\tnote"
    )?;
    for h in harmonized {
        let h_val = h.harmonized_val.map(format_mic_number).unwrap_or_default();
        let h_log2 = h
            .harmonized_mic
            .map(|m| m.log2.to_string())
            .unwrap_or_default();
        let scale = h
            .scale_factor_applied
            .map(format_mic_number)
            .unwrap_or_default();
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            h.original.sample_id,
            h.original.group,
            h.original.method,
            h.original.raw_mic_str,
            censor_str(h.original.censor),
            call_str(h.original.reported_sir),
            call_str(h.original.wgs_sir),
            h.action.as_str(),
            h.harmonized_mic_str,
            h_val,
            censor_str(h.harmonized_censor),
            h_log2,
            scale,
            h.note,
        )?;
    }
    out.flush()?;
    Ok(())
}

// =========================================================================
// 7. Opt-in TMP-SMX 1:19 ratio / unit-mix guard (v17)
// =========================================================================

/// Default upper bound (mg/L) for trimethoprim-component MIC readings in a
/// trimethoprim-sulfamethoxazole (1:19) cohort.
pub const DEFAULT_TMP_SMX_LOW_MAX_MG_L: f64 = 4.0;

/// Default lower bound (mg/L) for combined-ratio or sulfamethoxazole-component
/// MIC readings in a trimethoprim-sulfamethoxazole (1:19) cohort.
pub const DEFAULT_TMP_SMX_HIGH_MIN_MG_L: f64 = 64.0;

/// Threshold configuration for [`audit_tmp_smx_ratio_mix_with_config`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TmpSmxRatioMixConfig {
    /// Upper MIC threshold (mg/L) identifying trimethoprim-component readings.
    /// Default `4.0`.
    pub low_component_max_mg_l: f64,
    /// Lower MIC threshold (mg/L) identifying suspected 1:19 combined or
    /// sulfamethoxazole-component readings. Default `64.0`.
    pub high_combined_min_mg_l: f64,
    /// Minimum numeric records required before emitting a mixed-scale finding.
    /// Default `5`.
    pub min_records: usize,
}

impl Default for TmpSmxRatioMixConfig {
    fn default() -> Self {
        Self {
            low_component_max_mg_l: DEFAULT_TMP_SMX_LOW_MAX_MG_L,
            high_combined_min_mg_l: DEFAULT_TMP_SMX_HIGH_MIN_MG_L,
            min_records: MIN_STRATUM_RECORDS,
        }
    }
}

/// Structured diagnostic produced by [`audit_tmp_smx_ratio_mix_with_config`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TmpSmxRatioMixFinding {
    pub drug: String,
    pub is_tmp_smx: bool,
    pub n_numeric_records: usize,
    pub n_low_component_records: usize,
    pub n_high_combined_records: usize,
    pub n_high_mic_susceptible: usize,
    pub min_mic_mg_l: Option<f64>,
    pub max_mic_mg_l: Option<f64>,
    /// True when the cohort mixes trimethoprim-component MICs (`<= 4 mg/L`)
    /// with combined-ratio MICs (`>= 64 mg/L`).
    pub mixed_scale_detected: bool,
    /// True when any high-MIC record (`>= 64 mg/L`) is simultaneously reported
    /// clinically susceptible (`S`).
    pub high_mic_susceptible_conflict: bool,
    /// True when either mixed-scale reporting or a high-MIC susceptible
    /// breakpoint contradiction is detected.
    pub detected: bool,
    pub warnings: Vec<String>,
    pub affected_sample_ids: Vec<String>,
}

impl TmpSmxRatioMixFinding {
    /// Return a zero-ID copy with isolate-level `affected_sample_ids` cleared.
    pub fn redacted_zero_id(&self) -> Self {
        let mut out = self.clone();
        out.affected_sample_ids.clear();
        out
    }
}

/// Return `true` when `drug` refers to trimethoprim-sulfamethoxazole
/// (co-trimoxazole / TMP-SMX / SXT).
pub fn is_tmp_smx_drug(drug: &str) -> bool {
    let lower = drug.trim().to_ascii_lowercase();
    if lower.is_empty() {
        return false;
    }
    if lower.contains("trimethoprim") && lower.contains("sulfamethoxazole") {
        return true;
    }
    let compact: String = lower
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    matches!(
        compact.as_str(),
        "tmpsmx" | "smxtmp" | "sxt" | "cotrimoxazole" | "cotrim" | "bactrim"
    )
}

/// Audit a cohort's quantitative MIC records for trimethoprim-sulfamethoxazole
/// (1:19) ratio/unit mixing and high-MIC susceptible breakpoint contradictions.
///
/// This guard is strictly opt-in and emits a structured diagnostic rather than
/// silently mixing trimethoprim-component (`<= 4 mg/L`) and combined-ratio
/// (`>= 64 mg/L`) scales. Non-TMP-SMX drug names always return a clean
/// non-detected report (`is_tmp_smx = false`, `detected = false`).
pub fn audit_tmp_smx_ratio_mix_with_config(
    drug: &str,
    records: &[AuditRecord],
    cfg: &TmpSmxRatioMixConfig,
) -> TmpSmxRatioMixFinding {
    if !is_tmp_smx_drug(drug) {
        return TmpSmxRatioMixFinding {
            drug: drug.to_string(),
            is_tmp_smx: false,
            n_numeric_records: 0,
            n_low_component_records: 0,
            n_high_combined_records: 0,
            n_high_mic_susceptible: 0,
            min_mic_mg_l: None,
            max_mic_mg_l: None,
            mixed_scale_detected: false,
            high_mic_susceptible_conflict: false,
            detected: false,
            warnings: Vec::new(),
            affected_sample_ids: Vec::new(),
        };
    }

    let low_max = cfg.low_component_max_mg_l;
    let high_min = cfg.high_combined_min_mg_l;

    let mut n_numeric = 0usize;
    let mut n_low = 0usize;
    let mut n_high = 0usize;
    let mut n_high_s = 0usize;
    let mut min_val = f64::INFINITY;
    let mut max_val = f64::NEG_INFINITY;
    let mut affected_sample_ids = Vec::new();

    for rec in records {
        let Some(val) = rec.parsed_val.filter(|v| *v > 0.0 && v.is_finite()) else {
            continue;
        };
        n_numeric += 1;
        min_val = min_val.min(val);
        max_val = max_val.max(val);

        // Respect censoring comparator semantics:
        // - Only exact (`=`) or left-censored (`<=`, `<`) bounds establish MIC <= low_max.
        // - Only exact (`=`) or right-censored (`>=`, `>`) bounds establish MIC >= high_min.
        let establishes_low =
            matches!(rec.censor, Censor::Exact | Censor::AtMost) && val <= low_max + 1e-12;
        let establishes_high =
            matches!(rec.censor, Censor::Exact | Censor::Above) && val >= high_min - 1e-12;

        if establishes_low {
            n_low += 1;
        }
        if establishes_high {
            n_high += 1;
            affected_sample_ids.push(rec.sample_id.clone());
            if rec.reported_sir == Some(Call::S) {
                n_high_s += 1;
            }
        }
    }

    affected_sample_ids.sort();
    affected_sample_ids.dedup();

    let mixed_scale_detected = n_numeric >= cfg.min_records.max(2) && n_low > 0 && n_high > 0;
    let high_mic_susceptible_conflict = n_high_s > 0;
    let detected = mixed_scale_detected || high_mic_susceptible_conflict;

    let mut warnings = Vec::new();
    if mixed_scale_detected {
        warnings.push(format!(
            "suspected TMP-SMX 1:19 ratio/unit mix: {n_low}/{n_numeric} records <= {} mg/L (trimethoprim component) coexist with {n_high}/{n_numeric} records >= {} mg/L (combined/sulfamethoxazole scale)",
            format_mic_number(low_max),
            format_mic_number(high_min),
        ));
    }
    if high_mic_susceptible_conflict {
        warnings.push(format!(
            "high-MIC clinical susceptible contradiction: {n_high_s}/{n_high} records >= {} mg/L are flagged susceptible (S)",
            format_mic_number(high_min),
        ));
    }

    if !detected {
        affected_sample_ids.clear();
    }

    TmpSmxRatioMixFinding {
        drug: drug.to_string(),
        is_tmp_smx: true,
        n_numeric_records: n_numeric,
        n_low_component_records: n_low,
        n_high_combined_records: n_high,
        n_high_mic_susceptible: n_high_s,
        min_mic_mg_l: (n_numeric > 0).then_some(min_val),
        max_mic_mg_l: (n_numeric > 0).then_some(max_val),
        mixed_scale_detected,
        high_mic_susceptible_conflict,
        detected,
        warnings,
        affected_sample_ids,
    }
}

/// Convenience wrapper for [`audit_tmp_smx_ratio_mix_with_config`] with default
/// thresholds, returning `Some(finding)` only when a ratio/unit mix or high-MIC
/// susceptible contradiction is detected.
pub fn detect_tmp_smx_ratio_mix(
    drug: &str,
    records: &[AuditRecord],
) -> Option<TmpSmxRatioMixFinding> {
    let finding =
        audit_tmp_smx_ratio_mix_with_config(drug, records, &TmpSmxRatioMixConfig::default());
    finding.detected.then_some(finding)
}

// =========================================================================
// 8. Opt-in Single-Study / BioProject Concentration & Host-Imbalance Guard
// =========================================================================

/// Default maximum fraction of cases permitted from a single study/BioProject
/// before emitting a single-study concentration warning (`>= 0.75`).
pub const DEFAULT_MAX_TOP1_STUDY_SHARE: f64 = 0.75;

/// Default minimum fraction of cases that must share a study/BioProject with at
/// least one susceptible control before emitting a low-overlap warning (`< 0.20`).
pub const DEFAULT_MIN_SHARED_STUDY_CASE_FRACTION: f64 = 0.20;

/// Default maximum host-distribution total variation distance (TVD in `[0, 1]`)
/// between cases and controls before emitting a host-imbalance warning.
pub const DEFAULT_MAX_HOST_IMBALANCE_TVD: f64 = 0.50;

/// Per-sample study/BioProject and host metadata record for
/// [`audit_study_and_host_concentration`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct StudyMetadataRecord {
    pub sample_id: String,
    /// `true` for resistant / high-MIC cases, `false` for susceptible controls.
    pub is_case: bool,
    /// Optional BioProject or study identifier (`None` or `"UNKNOWN"` treated
    /// as unassigned).
    #[serde(default)]
    pub study_id: Option<String>,
    /// Optional host organism / source label (`None` or `"UNKNOWN"` treated as
    /// unassigned).
    #[serde(default)]
    pub host: Option<String>,
}

/// Threshold configuration for [`audit_study_and_host_concentration`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct StudyConcentrationConfig {
    /// Warn when the top-1 study supplies `>= max_top1_study_share` of cases
    /// with study metadata. Default `0.75`.
    pub max_top1_study_share: f64,
    /// Warn when `< min_shared_study_case_fraction` of cases with study metadata
    /// belong to a study that also contributes susceptible controls. Default `0.20`.
    pub min_shared_study_case_fraction: f64,
    /// Warn when host-distribution total variation distance between cases and
    /// controls is `>= max_host_imbalance_tvd`. Default `0.50`.
    pub max_host_imbalance_tvd: f64,
    /// Minimum cases with metadata required to fire concentration or overlap
    /// warnings. Default `5`.
    pub min_cases: usize,
}

impl Default for StudyConcentrationConfig {
    fn default() -> Self {
        Self {
            max_top1_study_share: DEFAULT_MAX_TOP1_STUDY_SHARE,
            min_shared_study_case_fraction: DEFAULT_MIN_SHARED_STUDY_CASE_FRACTION,
            max_host_imbalance_tvd: DEFAULT_MAX_HOST_IMBALANCE_TVD,
            min_cases: MIN_STRATUM_RECORDS,
        }
    }
}

/// Structured diagnostic produced by [`audit_study_and_host_concentration`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StudyConcentrationReport {
    pub n_cases: usize,
    pub n_controls: usize,
    pub n_cases_with_study: usize,
    pub n_controls_with_study: usize,
    pub top1_study: Option<String>,
    pub top1_study_case_count: usize,
    pub top1_study_case_fraction: f64,
    pub n_shared_studies: usize,
    pub n_cases_in_shared_study: usize,
    pub case_control_study_overlap_fraction: f64,
    pub n_cases_with_host: usize,
    pub n_controls_with_host: usize,
    pub top_case_host: Option<String>,
    pub top_control_host: Option<String>,
    /// Total variation distance `0.5 * sum_h |p_case(h) - p_ctrl(h)|` across
    /// non-missing host labels (`0.0` = identical host mix, `1.0` = disjoint hosts).
    pub host_distribution_tvd: Option<f64>,
    /// Overlap coefficient `sum_h min(p_case(h), p_ctrl(h)) = 1.0 - tvd`.
    pub host_overlap_fraction: Option<f64>,
    pub single_study_concentration_warning: bool,
    pub low_study_overlap_warning: bool,
    pub host_imbalance_warning: bool,
    pub detected: bool,
    pub warnings: Vec<String>,
}

impl StudyConcentrationReport {
    /// Return a shareable zero-ID copy with `top1_study` cleared.
    pub fn redacted_zero_id(&self) -> Self {
        let mut out = self.clone();
        out.top1_study = None;
        out
    }
}

fn normalize_optional_label(raw: Option<&str>, lowercase: bool) -> Option<String> {
    let s = raw?.trim();
    if s.is_empty() {
        return None;
    }
    let low = s.to_ascii_lowercase();
    if matches!(
        low.as_str(),
        "unknown" | "na" | "n/a" | "none" | "null" | "missing" | "-" | "."
    ) {
        return None;
    }
    if lowercase {
        Some(low)
    } else {
        Some(s.to_string())
    }
}

fn top_count_entry(counts: &BTreeMap<String, usize>) -> Option<(String, usize)> {
    let mut best: Option<(&String, usize)> = None;
    for (k, &v) in counts {
        match best {
            None => best = Some((k, v)),
            Some((_, bv)) if v > bv => best = Some((k, v)),
            _ => {}
        }
    }
    best.map(|(k, v)| (k.clone(), v))
}

/// Audit a case-control cohort for single-study / BioProject concentration,
/// insufficient case-control study overlap, and case-vs-control host imbalance.
///
/// Emits structured warnings when:
/// - the top-1 study supplies `>= max_top1_study_share` (default `75%`) of cases,
/// - `< min_shared_study_case_fraction` (default `20%`) of cases share a study
///   with susceptible controls, or
/// - host-distribution total variation distance is `>= max_host_imbalance_tvd`
///   (default `0.50`).
pub fn audit_study_and_host_concentration(
    records: &[StudyMetadataRecord],
    cfg: &StudyConcentrationConfig,
) -> StudyConcentrationReport {
    let mut n_cases = 0usize;
    let mut n_controls = 0usize;
    let mut case_studies: BTreeMap<String, usize> = BTreeMap::new();
    let mut ctrl_studies: BTreeMap<String, usize> = BTreeMap::new();
    let mut case_hosts: BTreeMap<String, usize> = BTreeMap::new();
    let mut ctrl_hosts: BTreeMap<String, usize> = BTreeMap::new();

    for rec in records {
        if rec.is_case {
            n_cases += 1;
            if let Some(st) = normalize_optional_label(rec.study_id.as_deref(), false) {
                *case_studies.entry(st).or_insert(0) += 1;
            }
            if let Some(h) = normalize_optional_label(rec.host.as_deref(), true) {
                *case_hosts.entry(h).or_insert(0) += 1;
            }
        } else {
            n_controls += 1;
            if let Some(st) = normalize_optional_label(rec.study_id.as_deref(), false) {
                *ctrl_studies.entry(st).or_insert(0) += 1;
            }
            if let Some(h) = normalize_optional_label(rec.host.as_deref(), true) {
                *ctrl_hosts.entry(h).or_insert(0) += 1;
            }
        }
    }

    let n_cases_with_study: usize = case_studies.values().sum();
    let n_controls_with_study: usize = ctrl_studies.values().sum();
    let (top1_study, top1_study_case_count) = match top_count_entry(&case_studies) {
        Some((k, v)) => (Some(k), v),
        None => (None, 0),
    };
    let top1_study_case_fraction = if n_cases_with_study > 0 {
        top1_study_case_count as f64 / n_cases_with_study as f64
    } else {
        0.0
    };

    let shared_studies: BTreeSet<&String> = case_studies
        .keys()
        .filter(|st| ctrl_studies.contains_key(*st))
        .collect();
    let n_shared_studies = shared_studies.len();
    let n_cases_in_shared_study: usize = shared_studies.iter().map(|st| case_studies[*st]).sum();
    let case_control_study_overlap_fraction = if n_cases_with_study > 0 {
        n_cases_in_shared_study as f64 / n_cases_with_study as f64
    } else {
        0.0
    };

    let n_cases_with_host: usize = case_hosts.values().sum();
    let n_controls_with_host: usize = ctrl_hosts.values().sum();
    let top_case_host = top_count_entry(&case_hosts).map(|(k, _)| k);
    let top_control_host = top_count_entry(&ctrl_hosts).map(|(k, _)| k);

    let (host_distribution_tvd, host_overlap_fraction) = if n_cases_with_host > 0
        && n_controls_with_host > 0
    {
        let all_hosts: BTreeSet<&String> = case_hosts.keys().chain(ctrl_hosts.keys()).collect();
        let mut l1 = 0.0_f64;
        for h in all_hosts {
            let pc = case_hosts.get(h).copied().unwrap_or(0) as f64 / n_cases_with_host as f64;
            let ps = ctrl_hosts.get(h).copied().unwrap_or(0) as f64 / n_controls_with_host as f64;
            l1 += (pc - ps).abs();
        }
        let tvd = (0.5 * l1).clamp(0.0, 1.0);
        (Some(tvd), Some((1.0 - tvd).clamp(0.0, 1.0)))
    } else {
        (None, None)
    };

    let min_cases = cfg.min_cases.max(1);
    let single_study_concentration_warning = n_cases_with_study >= min_cases
        && top1_study_case_fraction >= cfg.max_top1_study_share - 1e-12;
    let low_study_overlap_warning = n_cases_with_study >= min_cases
        && n_controls_with_study > 0
        && case_control_study_overlap_fraction < cfg.min_shared_study_case_fraction - 1e-12;
    let host_imbalance_warning = n_cases_with_host >= min_cases
        && n_controls_with_host >= min_cases
        && host_distribution_tvd.is_some_and(|tvd| tvd >= cfg.max_host_imbalance_tvd - 1e-12);

    let mut warnings = Vec::new();
    if single_study_concentration_warning {
        warnings.push(format!(
            "single-study concentration: top-1 study supplies {:.1}% ({top1_study_case_count}/{n_cases_with_study}) of cases (>= {:.1}% threshold)",
            top1_study_case_fraction * 100.0,
            cfg.max_top1_study_share * 100.0,
        ));
    }
    if low_study_overlap_warning {
        warnings.push(format!(
            "low case-control study overlap: only {:.1}% ({n_cases_in_shared_study}/{n_cases_with_study}) of cases share a study with susceptible controls (< {:.1}% threshold across {n_shared_studies} shared studies)",
            case_control_study_overlap_fraction * 100.0,
            cfg.min_shared_study_case_fraction * 100.0,
        ));
    }
    if host_imbalance_warning {
        let tvd = host_distribution_tvd.unwrap_or(0.0);
        warnings.push(format!(
            "host distribution skew: case-vs-control host TVD = {:.3} (>= {:.3} threshold; top case host={:?}, top control host={:?})",
            tvd, cfg.max_host_imbalance_tvd, top_case_host, top_control_host
        ));
    }

    let detected =
        single_study_concentration_warning || low_study_overlap_warning || host_imbalance_warning;

    StudyConcentrationReport {
        n_cases,
        n_controls,
        n_cases_with_study,
        n_controls_with_study,
        top1_study,
        top1_study_case_count,
        top1_study_case_fraction,
        n_shared_studies,
        n_cases_in_shared_study,
        case_control_study_overlap_fraction,
        n_cases_with_host,
        n_controls_with_host,
        top_case_host,
        top_control_host,
        host_distribution_tvd,
        host_overlap_fraction,
        single_study_concentration_warning,
        low_study_overlap_warning,
        host_imbalance_warning,
        detected,
        warnings,
    }
}

/// Convenience wrapper for [`audit_study_and_host_concentration`] using
/// [`StudyConcentrationConfig::default`].
pub fn detect_study_and_host_concentration(
    records: &[StudyMetadataRecord],
) -> StudyConcentrationReport {
    audit_study_and_host_concentration(records, &StudyConcentrationConfig::default())
}

// =========================================================================
// Tests: planted real-world clinical corruptions + clean negative controls
// =========================================================================

#[cfg(test)]
mod tests {
    use super::*;

    fn clean_broth_records(group: &str, n_per_step: usize) -> Vec<AuditRecord> {
        let schedule: &[(&str, Call)] = &[
            ("<=0.25", Call::S),
            ("0.5", Call::S),
            ("1", Call::S),
            ("2", Call::R),
            ("4", Call::R),
            ("8", Call::R),
            ("16", Call::R),
            (">16", Call::R),
        ];
        let mut out = Vec::new();
        let mut idx = 0usize;
        for &(mic, call) in schedule {
            for _ in 0..n_per_step {
                idx += 1;
                out.push(AuditRecord::new(
                    format!("{group}_clean_{idx:04}"),
                    group,
                    "BROTH MICRODILUTION",
                    mic,
                    Some(call),
                    Some(call),
                ));
            }
        }
        out
    }

    #[test]
    fn normal_cdf_matches_high_precision_reference_values() {
        let cases = [
            (0.0, 0.5),
            (1.0, 0.8413447460685429),
            (-1.0, 0.15865525393145707),
            (1.959963984540054, 0.975),
            (3.0, 0.9986501019683699),
            (-3.0, 0.001349898031630093),
            (5.0, 0.9999997133484281),
            (-5.0, 2.866515718791933e-7),
        ];
        for (z, expected) in cases {
            let got = normal_cdf(z);
            assert!(
                (got - expected).abs() < 1e-12,
                "normal_cdf({z}) = {got}, expected {expected}"
            );
        }
        // Symmetry check across the Taylor/continued-fraction boundary (x = 2.5 => z ~ 3.535).
        for z in [0.5, 1.5, 2.5, 3.5, 3.5355339, 4.0, 6.0] {
            let sum = normal_cdf(z) + normal_cdf(-z);
            assert!((sum - 1.0).abs() < 1e-14, "symmetry failed at z={z}: {sum}");
        }
    }

    #[test]
    fn parse_raw_mic_and_curate_mic_conversion() {
        let r1 = AuditRecord::new("s1", "USA", "BMD", "<=0.5", Some(Call::S), None);
        assert_eq!(r1.parsed_val, Some(0.5));
        assert_eq!(r1.censor, Censor::AtMost);
        assert_eq!(
            r1.to_curate_mic(),
            Some(Mic {
                log2: -1,
                censor: Censor::AtMost
            })
        );

        let r2 = AuditRecord::new("s2", "IND", "VITEK 2", "<10", Some(Call::S), None);
        assert_eq!(r2.parsed_val, Some(10.0));
        assert_eq!(r2.censor, Censor::AtMost);

        let r3 = AuditRecord::new("s3", "USA", "Etest", ">=32", Some(Call::R), None);
        assert_eq!(r3.parsed_val, Some(32.0));
        assert_eq!(r3.censor, Censor::Above);
        assert_eq!(
            r3.to_curate_mic(),
            Some(Mic {
                log2: 4,
                censor: Censor::Above
            })
        );

        let r4 = AuditRecord::new("s4", "USA", "BMD", "2/38", Some(Call::R), None);
        assert_eq!(r4.parsed_val, Some(2.0));
        assert_eq!(r4.censor, Censor::Exact);
        assert_eq!(
            r4.to_curate_mic(),
            Some(Mic {
                log2: 1,
                censor: Censor::Exact
            })
        );
    }

    // ---------------------------------------------------------------------
    // Corruption 1: Poland AGAR DILUTION mislabeled disc-diffusion zones
    // ---------------------------------------------------------------------
    #[test]
    fn detects_and_quarantines_poland_mislabeled_disc_zones() {
        // 45 Poland AGAR DILUTION rows with integer 6..36 mm zone diameters:
        // Resistant isolates -> small zones (6..12 mm), Susceptible -> large zones (24..36 mm).
        let mut records = clean_broth_records("USA", 8);
        let resistant_zones = [
            6, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 6, 7, 8, 9, 10,
        ];
        let susceptible_zones = [
            24, 25, 25, 26, 26, 27, 27, 28, 28, 29, 29, 30, 30, 31, 31, 32, 32, 33, 33, 34, 34, 35,
            35, 36, 36,
        ];
        assert_eq!(resistant_zones.len() + susceptible_zones.len(), 45);

        for (i, &mm) in resistant_zones.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("POL_R_{i:02}"),
                "Poland",
                "AGAR DILUTION",
                mm.to_string(),
                Some(Call::R),
                Some(Call::R),
            ));
        }
        for (i, &mm) in susceptible_zones.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("POL_S_{i:02}"),
                "Poland",
                "AGAR DILUTION",
                mm.to_string(),
                Some(Call::S),
                Some(Call::S),
            ));
        }

        let findings = detect_mislabeled_disc_zones(&records);
        assert_eq!(
            findings.len(),
            1,
            "expected only Poland flagged: {findings:?}"
        );
        let f = &findings[0];
        assert_eq!(f.group, "Poland");
        assert_eq!(f.method, "AGAR DILUTION");
        assert_eq!(f.n_zone_candidate_records, 45);
        assert!((f.min_val - 6.0).abs() < 1e-9);
        assert!((f.max_val - 36.0).abs() < 1e-9);
        assert!(f.inverted_polarity);
        let r_wgs = f.pearson_r_wgs.expect("pearson_r_wgs");
        assert!(
            r_wgs < -0.90,
            "expected strongly negative r vs WGS resistance, got {r_wgs}"
        );
        assert!(f.susceptible_mean_val.unwrap() > f.resistant_mean_val.unwrap());
        assert!(f.non_power_of_two_fraction > 0.70);

        // Must not trigger scale multiplier or ordinal SIR detectors.
        assert!(detect_scale_multiplier(&records, DEFAULT_SCALE_FACTORS).is_empty());
        assert!(detect_ordinal_sir_codes(&records).is_empty());
        assert!(detect_implicit_ceiling(&records).is_empty());

        // Harmonization quarantines all 45 Poland rows and keeps all USA rows intact.
        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert!(!report.summary.clean);
        assert_eq!(report.summary.disc_zone_records, 45);
        let harmonized = harmonize_mic_records(&records, &report);
        let n_quar = harmonized
            .iter()
            .filter(|h| h.action == HarmonizeAction::QuarantinedDiscZone)
            .count();
        let n_unchanged = harmonized
            .iter()
            .filter(|h| h.action == HarmonizeAction::Unchanged)
            .count();
        assert_eq!(n_quar, 45);
        assert_eq!(n_unchanged, 64);
        assert!(
            harmonized
                .iter()
                .filter(|h| h.original.group == "Poland")
                .all(|h| h.harmonized_val.is_none() && h.harmonized_mic.is_none())
        );
    }

    // ---------------------------------------------------------------------
    // Corruption 2: 20x combined TMP:SMX VITEK-2 India scale shift
    // ---------------------------------------------------------------------
    #[test]
    fn detects_and_rescales_india_20x_vitek_tmp_smx() {
        let mut records = clean_broth_records("USA", 15);
        // 297 India VITEK-2 rows reporting combined 20x TMP:SMX (<10..>320 mg/L).
        let india_counts: &[(&str, usize, Call)] = &[
            ("<10", 110, Call::S),
            ("20", 35, Call::S),
            ("40", 30, Call::R),
            ("80", 42, Call::R),
            ("160", 38, Call::R),
            (">320", 42, Call::R),
        ];
        let total_india: usize = india_counts.iter().map(|(_, n, _)| *n).sum();
        assert_eq!(total_india, 297);

        let mut idx = 0usize;
        for &(raw, count, call) in india_counts {
            for _ in 0..count {
                idx += 1;
                records.push(AuditRecord::new(
                    format!("IND_{idx:03}"),
                    "India",
                    "VITEK 2",
                    raw,
                    Some(call),
                    Some(call),
                ));
            }
        }

        let scale_findings = detect_scale_multiplier(&records, DEFAULT_SCALE_FACTORS);
        assert_eq!(scale_findings.len(), 1, "{scale_findings:?}");
        let f = &scale_findings[0];
        assert_eq!(f.group, "India");
        assert_eq!(f.method, "VITEK 2");
        assert_eq!(f.n_numeric, 297);
        assert!((f.detected_factor - 20.0).abs() < 1e-9);
        assert!(f.raw_on_grid_fraction < 0.05);
        assert!((f.snapped_on_grid_fraction - 1.0).abs() < 1e-9);
        assert!(f.snapped_mean_grid_dist < 1e-9);
        assert_eq!(
            f.distinct_harmonized_values,
            vec![0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
        );

        // Must not falsely trigger disc-zone, ordinal, or ceiling detectors.
        assert!(detect_mislabeled_disc_zones(&records).is_empty());
        assert!(detect_ordinal_sir_codes(&records).is_empty());
        assert!(detect_implicit_ceiling(&records).is_empty());

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        let harmonized = harmonize_mic_records(&records, &report);
        let india_harm: Vec<&HarmonizedRecord> = harmonized
            .iter()
            .filter(|h| h.original.group == "India")
            .collect();
        assert_eq!(india_harm.len(), 297);
        assert!(
            india_harm
                .iter()
                .all(|h| h.action == HarmonizeAction::RescaledMic)
        );
        // Verify `<10` -> `<0.5` (`log2 = -2, AtMost`, i.e. `<=0.25`) and
        // `>320` -> `>16` (`log2 = 4, Above`).
        let first_low = india_harm
            .iter()
            .find(|h| h.original.raw_mic_str == "<10")
            .unwrap();
        assert_eq!(first_low.harmonized_val, Some(0.5));
        assert_eq!(first_low.harmonized_mic_str, "<0.5");
        assert_eq!(
            first_low.harmonized_mic,
            Some(Mic {
                log2: -2,
                censor: Censor::AtMost
            })
        );
        let first_high = india_harm
            .iter()
            .find(|h| h.original.raw_mic_str == ">320")
            .unwrap();
        assert_eq!(first_high.harmonized_val, Some(16.0));
        assert_eq!(first_high.harmonized_mic_str, ">16");
        assert_eq!(
            first_high.harmonized_mic,
            Some(Mic {
                log2: 4,
                censor: Censor::Above
            })
        );
    }

    #[test]
    fn detects_19x_and_1000x_scale_shifts_accurately() {
        let mut records = clean_broth_records("REF", 10);
        // 19x SMX-component shift (`9.5, 19, 38, 76, 152, 304`).
        for (i, &(v, c)) in [
            ("<=9.5", Call::S),
            ("19", Call::S),
            ("38", Call::R),
            ("76", Call::R),
            ("152", Call::R),
            (">304", Call::R),
        ]
        .iter()
        .cycle()
        .take(30)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("SMX_{i:02}"),
                "Site19x",
                "BROTH",
                v,
                Some(c),
                None,
            ));
        }
        // 1000x ng/mL-as-mg/L shift (`250, 500, 1000, 2000, 4000, 8000`).
        for (i, &(v, c)) in [
            ("<=250", Call::S),
            ("500", Call::S),
            ("1000", Call::S),
            ("2000", Call::R),
            ("4000", Call::R),
            ("8000", Call::R),
        ]
        .iter()
        .cycle()
        .take(30)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("NG_{i:02}"),
                "Site1000x",
                "BROTH",
                v,
                Some(c),
                None,
            ));
        }

        let findings = detect_scale_multiplier(&records, DEFAULT_SCALE_FACTORS);
        assert_eq!(findings.len(), 2, "{findings:?}");
        let f1000 = findings.iter().find(|f| f.group == "Site1000x").unwrap();
        let f19 = findings.iter().find(|f| f.group == "Site19x").unwrap();
        assert!((f19.detected_factor - 19.0).abs() < 1e-9);
        assert!((f1000.detected_factor - 1000.0).abs() < 1e-9);
    }

    // ---------------------------------------------------------------------
    // Corruption 3: Israel blank-method 1/2/3 ordinal codes + 6..32 mm zones
    // ---------------------------------------------------------------------
    #[test]
    fn detects_israel_ordinal_sir_codes_and_unlabeled_disc_zones() {
        let mut records = clean_broth_records("UK", 8);

        // 24 Israel blank-method ordinal 1/2/3 rows (1=S, 2=I, 3=R).
        for i in 0..12 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_S_{i:02}"),
                "Israel",
                "",
                "1",
                Some(Call::S),
                Some(Call::S),
            ));
        }
        for i in 0..4 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_I_{i:02}"),
                "Israel",
                "",
                "2",
                Some(Call::I),
                None,
            ));
        }
        for i in 0..8 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_R_{i:02}"),
                "Israel",
                "",
                "3",
                Some(Call::R),
                Some(Call::R),
            ));
        }

        // 20 Israel blank-method unlabeled 6..32 mm disc zones in the same stratum.
        let zones_r = [6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
        let zones_s = [22, 23, 24, 25, 26, 27, 28, 29, 30, 32];
        for (i, &z) in zones_r.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("ISR_ZONE_R_{i:02}"),
                "Israel",
                "",
                z.to_string(),
                Some(Call::R),
                Some(Call::R),
            ));
        }
        for (i, &z) in zones_s.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("ISR_ZONE_S_{i:02}"),
                "Israel",
                "",
                z.to_string(),
                Some(Call::S),
                Some(Call::S),
            ));
        }

        let ord = detect_ordinal_sir_codes(&records);
        assert_eq!(ord.len(), 1, "{ord:?}");
        assert_eq!(ord[0].group, "Israel");
        assert_eq!(ord[0].method, "");
        assert_eq!(ord[0].n_ordinal_records, 24);
        assert_eq!(ord[0].count_code_1, 12);
        assert_eq!(ord[0].count_code_2, 4);
        assert_eq!(ord[0].count_code_3, 8);
        assert!(ord[0].coexists_with_disc_zones);
        assert_eq!(ord[0].inferred_mapping.as_deref(), Some("1=S,2=I,3=R"));
        assert!((ord[0].sir_concordance.unwrap() - 1.0).abs() < 1e-9);

        let zones = detect_mislabeled_disc_zones(&records);
        assert_eq!(zones.len(), 1, "{zones:?}");
        assert_eq!(zones[0].group, "Israel");
        assert_eq!(zones[0].n_zone_candidate_records, 20);
        assert!(zones[0].is_mixed_stratum);
        assert!(zones[0].inverted_polarity);

        // Harmonization quarantines ordinal rows and zone rows separately, preserving UK rows.
        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        let harmonized = harmonize_mic_records(&records, &report);
        assert_eq!(
            harmonized
                .iter()
                .filter(|h| h.action == HarmonizeAction::QuarantinedOrdinalCode)
                .count(),
            24
        );
        assert_eq!(
            harmonized
                .iter()
                .filter(|h| h.action == HarmonizeAction::QuarantinedDiscZone)
                .count(),
            20
        );
        assert_eq!(
            harmonized
                .iter()
                .filter(|h| h.action == HarmonizeAction::Unchanged)
                .count(),
            64
        );
    }

    // ---------------------------------------------------------------------
    // Corruption 4: Implicit Etest 32 mg/L ceiling right-censoring pileup
    // ---------------------------------------------------------------------
    #[test]
    fn detects_and_recodes_etest_32_implicit_ceiling_pileup() {
        let mut records = clean_broth_records("USA", 10);

        // Etest distribution: normal values across 0.064..24 mg/L + 274 exact `32` pileup!
        let below_ceiling: &[(&str, usize, Call)] = &[
            ("0.064", 15, Call::S),
            ("0.125", 25, Call::S),
            ("0.25", 35, Call::S),
            ("0.5", 30, Call::S),
            ("1", 20, Call::S),
            ("2", 18, Call::R),
            ("4", 14, Call::R),
            ("8", 12, Call::R),
            ("12", 8, Call::R),
            ("16", 10, Call::R),
            ("24", 6, Call::R),
        ];
        let mut idx = 0usize;
        for &(val, count, call) in below_ceiling {
            for _ in 0..count {
                idx += 1;
                records.push(AuditRecord::new(
                    format!("ET_{idx:04}"),
                    "SouthAfrica",
                    "Etest",
                    val,
                    Some(call),
                    Some(call),
                ));
            }
        }
        for i in 0..274 {
            records.push(AuditRecord::new(
                format!("ET_CEIL_{i:04}"),
                "SouthAfrica",
                "Etest",
                "32",
                Some(Call::R),
                Some(Call::R),
            ));
        }

        let findings = detect_implicit_ceiling(&records);
        assert_eq!(findings.len(), 1, "{findings:?}");
        let f = &findings[0];
        assert_eq!(f.group, "SouthAfrica");
        assert_eq!(f.method, "Etest".to_ascii_uppercase());
        assert!((f.ceiling_val - 32.0).abs() < 1e-9);
        assert_eq!(f.n_exact_at_ceiling, 274);
        assert_eq!(f.n_explicit_above_at_ceiling, 0);
        assert_eq!(f.n_penultimate_step, 16); // 10 at 16 + 6 at 24
        assert!(f.pileup_ratio > 15.0);
        assert!(f.is_gradient_strip_method);
        assert!(f.resistant_saturation_fraction.unwrap() > 0.75);

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        let harmonized = harmonize_mic_records(&records, &report);
        let recoded: Vec<&HarmonizedRecord> = harmonized
            .iter()
            .filter(|h| h.action == HarmonizeAction::RecodedImplicitCeiling)
            .collect();
        assert_eq!(recoded.len(), 274);
        for h in recoded {
            assert_eq!(h.harmonized_val, Some(32.0));
            assert_eq!(h.harmonized_censor, Censor::Above);
            assert_eq!(h.harmonized_mic_str, ">=32");
            assert_eq!(
                h.harmonized_mic,
                Some(Mic {
                    log2: 4,
                    censor: Censor::Above
                })
            );
        }
    }

    // ---------------------------------------------------------------------
    // Corruption 5: CRyPTIC INH silent I -> R collapse (673 isolates)
    // ---------------------------------------------------------------------
    #[test]
    fn audits_cryptic_inh_silent_intermediate_to_resistant_collapse() {
        let mut records_orig = Vec::new();
        let mut records_collapsed = Vec::new();

        // 1200 Susceptible (0.025, 0.05, 0.1 mg/L)
        for i in 0..1200 {
            let mic = ["0.025", "0.05", "0.1"][i % 3];
            let sid = format!("CRYP_S_{i:04}");
            records_orig.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::S),
                Some(Call::S),
            ));
            records_collapsed.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::S),
                Some(Call::S),
            ));
        }

        // 673 Intermediate (0.2 / 0.4 mg/L, low-level inhA/fabG1 promoter) collapsed into R!
        for i in 0..673 {
            let mic = if i % 2 == 0 { "0.2" } else { "0.4" };
            let sid = format!("CRYP_I_{i:04}");
            records_orig.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::I),
                Some(Call::I),
            ));
            records_collapsed.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::R),
                Some(Call::I),
            ));
        }

        // 1500 High-level Resistant (1.6, 3.2, 6.4 mg/L, katG S315)
        for i in 0..1500 {
            let mic = ["1.6", "3.2", "6.4"][i % 3];
            let sid = format!("CRYP_R_{i:04}");
            records_orig.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::R),
                Some(Call::R),
            ));
            records_collapsed.push(AuditRecord::new(
                &sid,
                "CRyPTIC",
                "UKMYC",
                mic,
                Some(Call::R),
                Some(Call::R),
            ));
        }

        let audit = audit_intermediate_collapse(&records_orig, &records_collapsed);
        assert!(audit.detected);
        assert!(audit.silent_i_to_r_collapse);
        assert!(!audit.silent_i_to_s_collapse);
        assert_eq!(audit.n_matched_samples, 1200 + 673 + 1500);
        assert_eq!(audit.n_a_intermediate, 673);
        assert_eq!(audit.n_i_collapsed_to_r, 673);
        assert_eq!(audit.n_i_preserved, 0);
        assert!((audit.i_to_r_collapse_rate - 1.0).abs() < 1e-12);
        assert!((audit.apparent_r_contamination_fraction - (673.0 / 2173.0)).abs() < 1e-12);
        assert!((audit.apparent_r_inflation_ratio.unwrap() - (2173.0 / 1500.0)).abs() < 1e-12);
        assert_eq!(audit.distinct_i_to_r_mics, vec![0.2, 0.4]);
        // Low-level I (0.2 mg/L) vs high-level katG R (3.2 mg/L) = 4.0 log2 dilutions apart.
        assert!((audit.i_to_r_mic_median.unwrap() - 0.2).abs() < 1e-9);
        assert!((audit.true_r_mic_median.unwrap() - 3.2).abs() < 1e-9);
        assert!((audit.mic_separation_log2.unwrap() - 4.0).abs() < 1e-9);
        assert_eq!(audit.collapsed_i_to_r_sample_ids.len(), 673);

        // Negative control: when cohort B preserves I -> I, no collapse is flagged.
        let clean_audit = audit_intermediate_collapse(&records_orig, &records_orig);
        assert!(!clean_audit.detected);
        assert_eq!(clean_audit.n_i_collapsed_to_r, 0);
        assert_eq!(clean_audit.n_i_preserved, 673);
        assert!((clean_audit.i_to_r_collapse_rate - 0.0).abs() < 1e-12);
    }

    // ---------------------------------------------------------------------
    // Corruption 6: LZD reserve-drug ECOFF borderline jitter PPV drop
    // ---------------------------------------------------------------------
    #[test]
    fn ecoff_jitter_ppv_models_lzd_085_dilution_ppv_collapse() {
        // Realistic CRyPTIC MTB Linezolid (LZD) distribution around ECOFF = 1.0 mg/L (log2 = 0.0):
        // 15% at 0.25 (-2), 55% at 0.5 (-1), 28.5% at 1.0 (0),
        // 0.8% at 2.0 (+1), 0.5% at 4.0 (+2), 0.2% at 8.0 (+3) => 1.5% true R.
        let mut mic_log2 = Vec::with_capacity(1000);
        mic_log2.extend(std::iter::repeat_n(-2.0, 150));
        mic_log2.extend(std::iter::repeat_n(-1.0, 550));
        mic_log2.extend(std::iter::repeat_n(0.0, 285));
        mic_log2.extend(std::iter::repeat_n(1.0, 8));
        mic_log2.extend(std::iter::repeat_n(2.0, 5));
        mic_log2.extend(std::iter::repeat_n(3.0, 2));

        let audit = ecoff_jitter_ppv_audit(&mic_log2, 0.0, 0.85);
        assert_eq!(audit.n_total, 1000);
        assert_eq!(audit.n_true_resistant, 15);
        assert_eq!(audit.n_within_1_dilution, 550 + 285 + 8);
        assert!((audit.fraction_within_1_dilution - 0.843).abs() < 1e-12);
        assert!((audit.true_resistance_rate - 0.015).abs() < 1e-12);
        // Severe apparent resistance inflation (>5x) and single-test PPV drop (<15%)!
        assert!(
            audit.apparent_resistance_rate > 0.09,
            "apparent_r = {}",
            audit.apparent_resistance_rate
        );
        let inflation = audit.inflation_ratio.unwrap();
        assert!(inflation > 6.0, "expected >6x inflation, got {inflation}");
        let ppv = audit.single_test_ppv.unwrap();
        assert!(ppv < 0.15, "expected severe PPV drop <15%, got {ppv}");
        let dual_ppv = audit.dual_test_ppv.unwrap();
        assert!(
            dual_ppv > ppv * 2.0,
            "confirmatory repeat test should raise PPV: single={ppv}, dual={dual_ppv}"
        );
        assert!(audit.high_jitter_risk);

        // Zero-jitter check recovers exact true rate and PPV = 1.0 continuously.
        let zero = ecoff_jitter_ppv_audit(&mic_log2, 0.0, 0.0);
        assert!((zero.apparent_resistance_rate - 0.015).abs() < 1e-12);
        assert!((zero.inflation_ratio.unwrap() - 1.0).abs() < 1e-12);
        assert!((zero.single_test_ppv.unwrap() - 1.0).abs() < 1e-12);
        assert!(!zero.high_jitter_risk);

        // Well-separated drug negative control (0% within ±1 dilution of ECOFF):
        let mut separated = Vec::new();
        separated.extend(std::iter::repeat_n(-4.0, 400));
        separated.extend(std::iter::repeat_n(-3.0, 400));
        separated.extend(std::iter::repeat_n(3.0, 100));
        separated.extend(std::iter::repeat_n(4.0, 100));
        let clean_ecoff = ecoff_jitter_ppv_audit(&separated, 0.0, 0.85);
        assert!((clean_ecoff.fraction_within_1_dilution - 0.0).abs() < 1e-12);
        assert!(clean_ecoff.single_test_ppv.unwrap() > 0.995);
        assert!(clean_ecoff.inflation_ratio.unwrap() < 1.02);
        assert!(!clean_ecoff.high_jitter_risk);
    }

    // ---------------------------------------------------------------------
    // Clean-data negative control: zero false alarms across ALL detectors
    // ---------------------------------------------------------------------
    #[test]
    fn clean_1x_broth_microdilution_produces_zero_false_alarms_and_deterministic_json() {
        let mut records = clean_broth_records("USA", 25);
        records.extend(clean_broth_records("UK", 20));
        records.extend(clean_broth_records("Germany", 15));

        // Add clinically rounded small 2-fold MICs (0.015, 0.03, 0.06, 0.12) too.
        for (i, &mic) in ["0.015", "0.03", "0.06", "0.12", "0.25", "0.5", "1", "2"]
            .iter()
            .cycle()
            .take(40)
            .enumerate()
        {
            records.push(AuditRecord::new(
                format!("FR_{i:03}"),
                "France",
                "BROTH MICRODILUTION",
                mic,
                Some(Call::S),
                Some(Call::S),
            ));
        }

        // Also include clean Etest with half-steps and explicit `>=32` right censoring.
        for (i, &(mic, call)) in [
            ("0.064", Call::S),
            ("0.125", Call::S),
            ("0.25", Call::S),
            ("0.38", Call::S),
            ("0.5", Call::S),
            ("0.75", Call::S),
            ("1", Call::S),
            ("1.5", Call::S),
            ("2", Call::R),
            ("3", Call::R),
            ("4", Call::R),
            ("6", Call::R),
            ("8", Call::R),
            ("12", Call::R),
            ("16", Call::R),
            ("24", Call::R),
            (">=32", Call::R),
        ]
        .iter()
        .cycle()
        .take(85)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("ET_CLEAN_{i:03}"),
                "Canada",
                "Etest",
                mic,
                Some(call),
                Some(call),
            ));
        }

        let report_a = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        let report_b = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();

        assert!(report_a.summary.clean, "unexpected findings: {report_a:#?}");
        assert!(report_a.disc_zones.is_empty());
        assert!(report_a.scale_multipliers.is_empty());
        assert!(report_a.ordinal_sir_codes.is_empty());
        assert!(report_a.implicit_ceilings.is_empty());

        let harmonized = harmonize_mic_records(&records, &report_a);
        assert!(
            harmonized
                .iter()
                .all(|h| h.action == HarmonizeAction::Unchanged)
        );

        let json_a = serde_json::to_string_pretty(&report_a).unwrap();
        let json_b = serde_json::to_string_pretty(&report_b).unwrap();
        assert_eq!(
            json_a, json_b,
            "ForensicsReport JSON must be byte-deterministic"
        );
    }

    #[test]
    fn combined_surveillance_cohort_isolates_every_corruption_without_crosstalk() {
        let mut records = clean_broth_records("USA", 10); // 80 clean rows

        // Poland 20 mislabeled disc zones (6..36 mm, unlabeled wgs_sir/reported_sir = None too!)
        for (i, &mm) in [
            6, 7, 9, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 25, 27, 29, 30, 31, 33, 35,
        ]
        .iter()
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("POL_U_{i:02}"),
                "Poland",
                "AGAR DILUTION",
                mm.to_string(),
                None,
                None,
            ));
        }

        // India 30 rows of 20x TMP:SMX VITEK-2
        for (i, &(raw, c)) in [
            ("<10", Call::S),
            ("20", Call::S),
            ("40", Call::R),
            ("80", Call::R),
            ("160", Call::R),
            (">320", Call::R),
        ]
        .iter()
        .cycle()
        .take(30)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("IND_M_{i:02}"),
                "India",
                "VITEK 2",
                raw,
                Some(c),
                Some(c),
            ));
        }

        // Israel pure ordinal 1/2/3 (blank method, descending 1=R,2=I,3=S also works)
        for (i, &(code, call)) in [
            ("1", Call::S),
            ("1", Call::S),
            ("2", Call::I),
            ("3", Call::R),
            ("3", Call::R),
        ]
        .iter()
        .cycle()
        .take(20)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("ISR_P_{i:02}"),
                "Israel",
                "",
                code,
                Some(call),
                None,
            ));
        }

        // Etest 32 ceiling pileup (30 exact `32`, 18 below ceiling)
        for (i, &(val, call)) in [
            ("0.25", Call::S),
            ("0.5", Call::S),
            ("1", Call::S),
            ("4", Call::R),
            ("8", Call::R),
            ("16", Call::R),
        ]
        .iter()
        .cycle()
        .take(18)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("ET_LO_{i:02}"),
                "Brazil",
                "Etest",
                val,
                Some(call),
                None,
            ));
        }
        for i in 0..30 {
            records.push(AuditRecord::new(
                format!("ET_HI_{i:02}"),
                "Brazil",
                "Etest",
                "32",
                Some(Call::R),
                None,
            ));
        }

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert!(!report.summary.clean);
        assert_eq!(report.disc_zones.len(), 1);
        assert_eq!(report.disc_zones[0].group, "Poland");
        assert_eq!(report.scale_multipliers.len(), 1);
        assert_eq!(report.scale_multipliers[0].group, "India");
        assert!((report.scale_multipliers[0].detected_factor - 20.0).abs() < 1e-9);
        assert_eq!(report.ordinal_sir_codes.len(), 1);
        assert_eq!(report.ordinal_sir_codes[0].group, "Israel");
        assert_eq!(report.implicit_ceilings.len(), 1);
        assert_eq!(report.implicit_ceilings[0].group, "Brazil");

        let harmonized = harmonize_mic_records(&records, &report);
        assert_eq!(harmonized.len(), records.len());
        let count_action = |a: HarmonizeAction| harmonized.iter().filter(|h| h.action == a).count();
        assert_eq!(count_action(HarmonizeAction::Unchanged), 80 + 18);
        assert_eq!(count_action(HarmonizeAction::QuarantinedDiscZone), 20);
        assert_eq!(count_action(HarmonizeAction::RescaledMic), 30);
        assert_eq!(count_action(HarmonizeAction::QuarantinedOrdinalCode), 20);
        assert_eq!(count_action(HarmonizeAction::RecodedImplicitCeiling), 30);
    }

    #[test]
    fn scale_multiplier_disambiguates_10x_vs_20x_using_clean_baseline() {
        // Clean 1x baseline: S median at 0.5, R median at 8.0.
        let mut records = Vec::new();
        for i in 0..20 {
            records.push(AuditRecord::new(
                format!("REF_S_{i:02}"),
                "CleanRef",
                "BMD",
                "0.5",
                Some(Call::S),
                None,
            ));
            records.push(AuditRecord::new(
                format!("REF_R_{i:02}"),
                "CleanRef",
                "BMD",
                "8",
                Some(Call::R),
                None,
            ));
        }
        // Planted 10x cohort: S at 5 (5/10 = 0.5), R at 80 (80/10 = 8.0).
        // Both /10 and /20 snap onto powers of 2 (0.5/8 vs 0.25/4), so the
        // clean baseline must disambiguate and choose 10.0!
        for i in 0..15 {
            records.push(AuditRecord::new(
                format!("X10_S_{i:02}"),
                "Site10x",
                "BMD",
                "5",
                Some(Call::S),
                None,
            ));
            records.push(AuditRecord::new(
                format!("X10_R_{i:02}"),
                "Site10x",
                "BMD",
                "80",
                Some(Call::R),
                None,
            ));
        }

        let findings = detect_scale_multiplier(&records, DEFAULT_SCALE_FACTORS);
        assert_eq!(findings.len(), 1, "{findings:?}");
        assert!((findings[0].detected_factor - 10.0).abs() < 1e-9);
        assert!(findings[0].reference_offset_log2.unwrap() < 0.05);
        assert!(findings[0].alternative_factors.contains(&20.0));
    }

    #[test]
    fn tsv_and_jsonl_round_trip_io() {
        let dir = tempfile::tempdir().unwrap();
        let tsv_path = dir.path().join("in.tsv");
        std::fs::write(
            &tsv_path,
            "sample_id\tcountry\tmethod\tmic\treported_sir\twgs_sir\n\
             s1\tIndia\tVITEK 2\t<10\tSusceptible\tS\n\
             s2\tIndia\tVITEK 2\t>320\tResistant\tR\n",
        )
        .unwrap();
        let from_tsv = read_audit_records(&tsv_path).unwrap();
        assert_eq!(from_tsv.len(), 2);
        assert_eq!(from_tsv[0].group, "India");
        assert_eq!(from_tsv[0].parsed_val, Some(10.0));
        assert_eq!(from_tsv[0].censor, Censor::AtMost);
        assert_eq!(from_tsv[0].reported_sir, Some(Call::S));
        assert_eq!(from_tsv[1].censor, Censor::Above);
        assert_eq!(from_tsv[1].reported_sir, Some(Call::R));

        let jsonl_path = dir.path().join("in.jsonl");
        std::fs::write(
            &jsonl_path,
            "{\"genome_id\":\"g1\",\"country\":\"Poland\",\"method\":\"AGAR DILUTION\",\"raw_mic_str\":\"28\",\"reported_sir\":\"S\",\"wgs_sir\":\"Susceptible\"}\n\
             {\"sample_id\":\"g2\",\"group\":\"Poland\",\"method\":\"AGAR DILUTION\",\"mic\":\"6\",\"reported_sir\":\"R\",\"wgs_sir\":\"R\"}\n",
        )
        .unwrap();
        let from_jsonl = read_audit_records(&jsonl_path).unwrap();
        assert_eq!(from_jsonl.len(), 2);
        assert_eq!(from_jsonl[0].sample_id, "g1");
        assert_eq!(from_jsonl[0].parsed_val, Some(28.0));
        assert_eq!(from_jsonl[0].wgs_sir, Some(Call::S));
        assert_eq!(from_jsonl[1].sample_id, "g2");
        assert_eq!(from_jsonl[1].parsed_val, Some(6.0));
    }

    #[test]
    fn rescaled_inequality_signs_preserve_curate_mic_step_semantics() {
        let mut records = clean_broth_records("USA", 10);
        let shifted: &[(&str, Call)] = &[
            ("<10", Call::S),
            ("<=10", Call::S),
            ("20", Call::S),
            ("40", Call::R),
            ("80", Call::R),
            ("160", Call::R),
            (">=320", Call::R),
            ("≥320", Call::R),
            (">320", Call::R),
        ];
        for (i, &(raw, call)) in shifted.iter().cycle().take(27).enumerate() {
            records.push(AuditRecord::new(
                format!("SIGN_{i:02}"),
                "Site20x",
                "VITEK 2",
                raw,
                Some(call),
                Some(call),
            ));
        }

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert_eq!(report.scale_multipliers.len(), 1);
        assert!((report.scale_multipliers[0].detected_factor - 20.0).abs() < 1e-9);

        let harmonized = harmonize_mic_records(&records, &report);
        let find_raw = |raw: &str| {
            harmonized
                .iter()
                .find(|h| h.original.group == "Site20x" && h.original.raw_mic_str == raw)
                .unwrap()
        };

        // `>=320` at 20x is `>=16`, which in GRM's `Above` (`> 2^log2`)
        // convention is `log2 = 3` (`>8`), not `4`.
        let ge = find_raw(">=320");
        assert_eq!(ge.harmonized_val, Some(16.0));
        assert_eq!(ge.harmonized_mic_str, ">=16");
        assert_eq!(
            ge.harmonized_mic,
            Some(Mic {
                log2: 3,
                censor: Censor::Above
            })
        );

        let ge_unicode = find_raw("≥320");
        assert_eq!(ge_unicode.harmonized_mic_str, ">=16");
        assert_eq!(
            ge_unicode.harmonized_mic,
            Some(Mic {
                log2: 3,
                censor: Censor::Above
            })
        );

        // Strict `>320` at 20x is `>16` -> `log2 = 4, Above`.
        let gt = find_raw(">320");
        assert_eq!(gt.harmonized_mic_str, ">16");
        assert_eq!(
            gt.harmonized_mic,
            Some(Mic {
                log2: 4,
                censor: Censor::Above
            })
        );

        // Strict `<10` at 20x is `<0.5` -> `<=0.25` (`log2 = -2, AtMost`).
        let lt = find_raw("<10");
        assert_eq!(lt.harmonized_val, Some(0.5));
        assert_eq!(lt.harmonized_mic_str, "<0.5");
        assert_eq!(
            lt.harmonized_mic,
            Some(Mic {
                log2: -2,
                censor: Censor::AtMost
            })
        );

        // Inclusive `<=10` at 20x is `<=0.5` -> `log2 = -1, AtMost`.
        let le = find_raw("<=10");
        assert_eq!(le.harmonized_mic_str, "<=0.5");
        assert_eq!(
            le.harmonized_mic,
            Some(Mic {
                log2: -1,
                censor: Censor::AtMost
            })
        );

        // Round-trip consistency: re-parsing every rescaled string yields the exact same `Mic`.
        for h in harmonized.iter().filter(|h| h.original.group == "Site20x") {
            let reparsed = AuditRecord::new("rt", "g", "m", &h.harmonized_mic_str, None, None);
            assert_eq!(reparsed.to_curate_mic(), h.harmonized_mic);
        }
    }

    #[test]
    fn ecoff_jitter_censored_classifies_above_at_ecoff_and_deconvolves_noise() {
        // Direct censor-aware audit at ECOFF = 16 mg/L (`ecoff_log2 = 4.0`).
        let mut censored = Vec::new();
        // 40 true-WT `<=16` (4.0, AtMost), 40 true-WT exact `8` (3.0, Exact),
        // 20 true-R `>16` (4.0, Above), plus 2 unresolvable censored records
        // (`>8` at 3.0 Above and `<=32` at 5.0 AtMost).
        censored.extend(std::iter::repeat_n((4.0, Censor::AtMost), 40));
        censored.extend(std::iter::repeat_n((3.0, Censor::Exact), 40));
        censored.extend(std::iter::repeat_n((4.0, Censor::Above), 20));
        censored.push((3.0, Censor::Above));
        censored.push((5.0, Censor::AtMost));

        let audit = ecoff_jitter_ppv_audit_censored(&censored, 4.0, 0.85);
        assert_eq!(audit.n_total, 100);
        assert_eq!(audit.n_unresolvable_censored, 2);
        assert_eq!(audit.n_true_resistant, 20);
        assert_eq!(audit.n_true_susceptible, 80);
        assert!((audit.true_resistance_rate - 0.20).abs() < 1e-12);
        assert!(audit.observed_sd_log2.is_finite() && audit.observed_sd_log2 > 0.0);
        assert!(audit.estimated_latent_sd_log2.is_finite());
        assert!(audit.estimated_latent_sd_log2 <= audit.observed_sd_log2);
        assert!(audit.deconvolved_apparent_resistance_rate.is_finite());
        assert!(audit.deconvolved_single_test_ppv.unwrap().is_finite());

        // Zero-jitter and tiny-jitter continuity check: `>16` at ECOFF 16 converges to sens = 1.0.
        let tiny = ecoff_jitter_ppv_audit_censored(&[(4.0, Censor::Above)], 4.0, 1e-6);
        assert_eq!(tiny.n_true_resistant, 1);
        assert!((tiny.expected_sensitivity.unwrap() - 1.0).abs() < 1e-12);
        assert!((tiny.single_test_ppv.unwrap() - 1.0).abs() < 1e-12);

        // `<=16` at ECOFF 16 has strictly lower WT false-positive rate than exact `16`.
        let at_most_16 = ecoff_jitter_ppv_audit_censored(&[(4.0, Censor::AtMost)], 4.0, 0.85);
        let exact_16 = ecoff_jitter_ppv_audit_censored(&[(4.0, Censor::Exact)], 4.0, 0.85);
        assert_eq!(at_most_16.n_true_susceptible, 1);
        assert!(
            at_most_16.expected_wt_false_positive_rate.unwrap()
                < exact_16.expected_wt_false_positive_rate.unwrap()
        );

        // Deconvolution reduces double-counted jitter inflation on a noisy borderline cohort.
        let mut noisy_obs = Vec::new();
        noisy_obs.extend(std::iter::repeat_n((-2.0, Censor::Exact), 150));
        noisy_obs.extend(std::iter::repeat_n((-1.0, Censor::Exact), 550));
        noisy_obs.extend(std::iter::repeat_n((0.0, Censor::Exact), 285));
        noisy_obs.extend(std::iter::repeat_n((1.0, Censor::Exact), 8));
        noisy_obs.extend(std::iter::repeat_n((2.0, Censor::Exact), 5));
        noisy_obs.extend(std::iter::repeat_n((3.0, Censor::Exact), 2));
        let lzd = ecoff_jitter_ppv_audit_censored(&noisy_obs, 0.0, 0.85);
        assert!(lzd.deconvolved_apparent_resistance_rate < lzd.apparent_resistance_rate);
        assert!(lzd.deconvolved_single_test_ppv.unwrap() > lzd.single_test_ppv.unwrap());

        // End-to-end `run_forensics_audit` preserves `Censor::Above` for `>16` at ECOFF = 16 mg/L.
        let mut recs = Vec::new();
        for i in 0..10 {
            recs.push(AuditRecord::new(
                format!("WT_{i:02}"),
                "SiteA",
                "BMD",
                "<=8",
                Some(Call::S),
                None,
            ));
            recs.push(AuditRecord::new(
                format!("BDR_{i:02}"),
                "SiteA",
                "BMD",
                "16",
                Some(Call::S),
                None,
            ));
            recs.push(AuditRecord::new(
                format!("RES_{i:02}"),
                "SiteA",
                "BMD",
                ">16",
                Some(Call::R),
                None,
            ));
        }
        let cfg = AuditConfig {
            ecoff_mg_l: Some(16.0),
            sigma_lab: 0.85,
            ..AuditConfig::default()
        };
        let full = run_forensics_audit(&recs, None, &cfg).unwrap();
        let ecoff = full.ecoff_jitter.expect("ecoff_jitter");
        assert_eq!(ecoff.n_total, 30);
        assert_eq!(ecoff.n_true_resistant, 10);
        assert_eq!(ecoff.n_true_susceptible, 20);
        assert!((ecoff.true_resistance_rate - (10.0 / 30.0)).abs() < 1e-12);
    }

    #[test]
    fn scale_multiplier_without_baseline_prefers_10x_over_20x_and_uses_clinical_range() {
        // Pure 10x stratum (`5, 10, 20, 40, 80` => true 1x `0.5..8`) with NO clean baseline:
        // must choose 10.0 instead of list-order 20.0.
        let mut records_10x = Vec::new();
        for (i, &(raw, call)) in [
            ("5", Call::S),
            ("10", Call::S),
            ("20", Call::R),
            ("40", Call::R),
            ("80", Call::R),
        ]
        .iter()
        .cycle()
        .take(25)
        .enumerate()
        {
            records_10x.push(AuditRecord::new(
                format!("NB10_{i:02}"),
                "NoBase10x",
                "BMD",
                raw,
                Some(call),
                None,
            ));
        }
        let f10 = detect_scale_multiplier(&records_10x, DEFAULT_SCALE_FACTORS);
        assert_eq!(f10.len(), 1, "{f10:?}");
        assert!((f10[0].detected_factor - 10.0).abs() < 1e-9);
        assert_eq!(f10[0].reference_offset_log2, None);
        assert!(!f10[0].reference_anchored);
        assert!(f10[0].factor_ambiguous);
        assert_eq!(f10[0].alternative_factors, vec![10.0, 20.0]);
        assert_eq!(
            f10[0].distinct_harmonized_values,
            vec![0.5, 1.0, 2.0, 4.0, 8.0]
        );
        // Unanchored ambiguous strata must NOT be silently rescaled in harmonization.
        let rep10 = run_forensics_audit(&records_10x, None, &AuditConfig::default()).unwrap();
        let harm10 = harmonize_mic_records(&records_10x, &rep10);
        for h in &harm10 {
            assert_eq!(h.action, HarmonizeAction::Unchanged);
            assert_eq!(h.scale_factor_applied, None);
            assert!(h.note.contains("ambig"), "unexpected note: {}", h.note);
        }

        // India 20x VITEK-2 rows (`10, 40, 80, 160, 320`) audited ALONE without a
        // 1x reference stratum tie on 10x vs 20x and must NOT be corrupted by
        // blindly dividing 160 by 10 into 16.
        let mut india_alone = Vec::new();
        for (i, &(raw, call)) in [
            ("10", Call::S),
            ("40", Call::R),
            ("80", Call::R),
            ("160", Call::R),
            ("320", Call::R),
        ]
        .iter()
        .cycle()
        .take(25)
        .enumerate()
        {
            india_alone.push(AuditRecord::new(
                format!("IND_SOLO_{i:02}"),
                "India",
                "VITEK 2",
                raw,
                Some(call),
                Some(call),
            ));
        }
        let solo_rep = run_forensics_audit(&india_alone, None, &AuditConfig::default()).unwrap();
        assert_eq!(solo_rep.scale_multipliers.len(), 1);
        let solo_scale = &solo_rep.scale_multipliers[0];
        assert!(!solo_scale.reference_anchored);
        assert!(solo_scale.factor_ambiguous);
        assert_eq!(solo_scale.alternative_factors, vec![10.0, 20.0]);
        let solo_harm = harmonize_mic_records(&india_alone, &solo_rep);
        for h in &solo_harm {
            assert_eq!(h.action, HarmonizeAction::Unchanged);
            assert_eq!(h.scale_factor_applied, None);
        }
        let solo_160 = solo_harm
            .iter()
            .find(|h| h.original.raw_mic_str == "160")
            .unwrap();
        assert_eq!(solo_160.harmonized_val, Some(160.0));
        assert!(solo_160.note.contains("10x, 20x"));

        // Adding a clean 1x reference stratum anchors India to exact 20x rescaling
        // (`160 -> 8`, `[0.5, 2, 4, 8, 16]`).
        let mut india_with_ref = clean_broth_records("USA", 10);
        india_with_ref.extend(india_alone.iter().cloned());
        let anchored_rep =
            run_forensics_audit(&india_with_ref, None, &AuditConfig::default()).unwrap();
        assert_eq!(anchored_rep.scale_multipliers.len(), 1);
        assert!(anchored_rep.scale_multipliers[0].reference_anchored);
        assert!(!anchored_rep.scale_multipliers[0].factor_ambiguous);
        assert!((anchored_rep.scale_multipliers[0].detected_factor - 20.0).abs() < 1e-9);
        let anchored_harm = harmonize_mic_records(&india_with_ref, &anchored_rep);
        let anchored_160 = anchored_harm
            .iter()
            .find(|h| h.original.group == "India" && h.original.raw_mic_str == "160")
            .unwrap();
        assert_eq!(anchored_160.action, HarmonizeAction::RescaledMic);
        assert_eq!(anchored_160.harmonized_val, Some(8.0));

        // Explicit single factor (`20.0`) without baseline is unambiguous and rescales.
        let explicit_cfg = AuditConfig {
            candidate_scale_factors: vec![20.0],
            ..AuditConfig::default()
        };
        let explicit_rep = run_forensics_audit(&india_alone, None, &explicit_cfg).unwrap();
        assert!(!explicit_rep.scale_multipliers[0].reference_anchored);
        assert!(!explicit_rep.scale_multipliers[0].factor_ambiguous);
        let explicit_harm = harmonize_mic_records(&india_alone, &explicit_rep);
        assert!(
            explicit_harm
                .iter()
                .all(|h| h.action == HarmonizeAction::RescaledMic)
        );
        let explicit_160 = explicit_harm
            .iter()
            .find(|h| h.original.raw_mic_str == "160")
            .unwrap();
        assert_eq!(explicit_160.harmonized_val, Some(8.0));

        // Low-MIC 10x stratum (`0.15625..2.5` => `0.015625..0.25`, `log2 = -6..-2`) with NO
        // baseline: `/10` orders ahead of `/20` via clinical `[-6, 6]`, while remaining
        // marked unanchored/ambiguous because 10x and 20x tie on grid fit.
        let mut records_low_10x = Vec::new();
        for (i, &raw) in ["0.15625", "0.3125", "0.625", "1.25", "2.5"]
            .iter()
            .cycle()
            .take(20)
            .enumerate()
        {
            records_low_10x.push(AuditRecord::new(
                format!("LOW10_{i:02}"),
                "Low10x",
                "BMD",
                raw,
                Some(Call::S),
                None,
            ));
        }
        let flow = detect_scale_multiplier(&records_low_10x, DEFAULT_SCALE_FACTORS);
        assert_eq!(flow.len(), 1, "{flow:?}");
        assert!((flow[0].detected_factor - 10.0).abs() < 1e-9);
        assert!(!flow[0].reference_anchored);
        assert!(flow[0].factor_ambiguous);

        // High-MIC 20x stratum (`160..2560` => `8..128`, `log2 = 3..7`) with NO baseline:
        // `/20` orders ahead of `/10` via clinical `[-6, 6]`, while remaining marked
        // unanchored/ambiguous because 10x and 20x tie on grid fit.
        let mut records_high_20x = Vec::new();
        for (i, &raw) in ["160", "320", "640", "1280", "2560"]
            .iter()
            .cycle()
            .take(25)
            .enumerate()
        {
            records_high_20x.push(AuditRecord::new(
                format!("HI20_{i:02}"),
                "High20x",
                "BMD",
                raw,
                Some(Call::R),
                None,
            ));
        }
        let fhigh = detect_scale_multiplier(&records_high_20x, DEFAULT_SCALE_FACTORS);
        assert_eq!(fhigh.len(), 1, "{fhigh:?}");
        assert!((fhigh[0].detected_factor - 20.0).abs() < 1e-9);
        assert!(!fhigh[0].reference_anchored);
        assert!(fhigh[0].factor_ambiguous);
    }

    #[test]
    fn redacted_aggregate_strips_all_sample_ids_and_suppresses_small_cells() {
        let mut records = clean_broth_records("USA", 6); // 48 clean rows

        // Poland disc zones: 10 rows (retained at min_cell = 5, dropped at min_cell = 15).
        for (i, &mm) in [6, 7, 9, 10, 11].iter().enumerate() {
            records.push(AuditRecord::new(
                format!("POL_ZONE_R_{i:02}"),
                "Poland",
                "AGAR DILUTION",
                mm.to_string(),
                Some(Call::R),
                Some(Call::R),
            ));
        }
        for (i, &mm) in [25, 27, 29, 31, 35].iter().enumerate() {
            records.push(AuditRecord::new(
                format!("POL_ZONE_S_{i:02}"),
                "Poland",
                "AGAR DILUTION",
                mm.to_string(),
                Some(Call::S),
                Some(Call::S),
            ));
        }

        // India 20x VITEK-2 scale shift: 12 rows.
        for (i, &(raw, c)) in [
            ("<10", Call::S),
            ("20", Call::S),
            ("40", Call::R),
            ("80", Call::R),
            ("160", Call::R),
            (">320", Call::R),
        ]
        .iter()
        .cycle()
        .take(12)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("IND_20X_{i:02}"),
                "India",
                "VITEK 2",
                raw,
                Some(c),
                Some(c),
            ));
        }

        // Israel ordinal SIR (1/2/3): count_code_2 == 3 (in 1..=4, must be suppressed).
        for i in 0..8 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_1_{i:02}"),
                "Israel",
                "",
                "1",
                Some(Call::S),
                Some(Call::S),
            ));
        }
        for i in 0..3 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_2_{i:02}"),
                "Israel",
                "",
                "2",
                Some(Call::I),
                None,
            ));
        }
        for i in 0..7 {
            records.push(AuditRecord::new(
                format!("ISR_ORD_3_{i:02}"),
                "Israel",
                "",
                "3",
                Some(Call::R),
                Some(Call::R),
            ));
        }

        // Brazil Etest 32 ceiling: n_explicit_above_at_ceiling == 2, n_penultimate_step == 3.
        for (i, &(val, c)) in [
            ("0.25", Call::S),
            ("0.5", Call::S),
            ("1", Call::S),
            ("2", Call::R),
            ("4", Call::R),
            ("8", Call::R),
        ]
        .iter()
        .cycle()
        .take(12)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("BRZ_LO_{i:02}"),
                "Brazil",
                "Etest",
                val,
                Some(c),
                None,
            ));
        }
        for i in 0..3 {
            records.push(AuditRecord::new(
                format!("BRZ_PEN_{i:02}"),
                "Brazil",
                "Etest",
                "16",
                Some(Call::R),
                None,
            ));
        }
        for i in 0..20 {
            records.push(AuditRecord::new(
                format!("BRZ_CEIL_{i:02}"),
                "Brazil",
                "Etest",
                "32",
                Some(Call::R),
                None,
            ));
        }
        for i in 0..2 {
            records.push(AuditRecord::new(
                format!("BRZ_GT_{i:02}"),
                "Brazil",
                "Etest",
                ">32",
                Some(Call::R),
                None,
            ));
        }

        // Matched comparison cohort with small transition cells (s_to_r=1, i_to_s=2, i_to_i=1)
        // plus 2 unresolvable `<=32` rows at ECOFF = 16 mg/L.
        let mut compare = Vec::new();
        for i in 0..20 {
            let sid = format!("CMP_SS_{i:02}");
            records.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "0.5",
                Some(Call::S),
                None,
            ));
            compare.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "0.5",
                Some(Call::S),
                None,
            ));
        }
        records.push(AuditRecord::new(
            "CMP_SR_00",
            "CompareSite",
            "BROTH MICRODILUTION",
            "0.5",
            Some(Call::S),
            None,
        ));
        compare.push(AuditRecord::new(
            "CMP_SR_00",
            "CompareSite",
            "BROTH MICRODILUTION",
            "0.5",
            Some(Call::R),
            None,
        ));
        for i in 0..10 {
            let sid = format!("CMP_IR_{i:02}");
            records.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "1",
                Some(Call::I),
                None,
            ));
            compare.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "1",
                Some(Call::R),
                None,
            ));
        }
        for i in 0..2 {
            let sid = format!("CMP_IS_{i:02}");
            records.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "1",
                Some(Call::I),
                None,
            ));
            compare.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "1",
                Some(Call::S),
                None,
            ));
        }
        records.push(AuditRecord::new(
            "CMP_II_00",
            "CompareSite",
            "BROTH MICRODILUTION",
            "1",
            Some(Call::I),
            None,
        ));
        compare.push(AuditRecord::new(
            "CMP_II_00",
            "CompareSite",
            "BROTH MICRODILUTION",
            "1",
            Some(Call::I),
            None,
        ));
        for i in 0..15 {
            let sid = format!("CMP_RR_{i:02}");
            records.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "4",
                Some(Call::R),
                None,
            ));
            compare.push(AuditRecord::new(
                &sid,
                "CompareSite",
                "BROTH MICRODILUTION",
                "4",
                Some(Call::R),
                None,
            ));
        }
        for i in 0..2 {
            records.push(AuditRecord::new(
                format!("CMP_UNRES_{i:02}"),
                "CompareSite",
                "BROTH MICRODILUTION",
                "<=32",
                None,
                None,
            ));
        }

        let diag_cfg = AuditConfig {
            ecoff_mg_l: Some(16.0),
            sigma_lab: 0.85,
            ..AuditConfig::default()
        };
        let diag = run_forensics_audit(&records, Some(&compare), &diag_cfg).unwrap();
        assert!(!diag.summary.ids_redacted);
        assert_eq!(diag.summary.suppressed_min_cell, None);
        let diag_json = serde_json::to_string_pretty(&diag).unwrap();
        assert!(!diag_json.contains("ids_redacted"));
        assert!(!diag_json.contains("suppressed_min_cell"));
        assert_eq!(diag.disc_zones.len(), 1);
        assert_eq!(diag.scale_multipliers.len(), 1);
        assert_eq!(diag.ordinal_sir_codes.len(), 1);
        assert_eq!(diag.ordinal_sir_codes[0].count_code_2, 3);
        assert_eq!(diag.implicit_ceilings.len(), 1);
        let diag_ceil = &diag.implicit_ceilings[0];
        assert_eq!(diag_ceil.n_explicit_above_at_ceiling, 2);
        assert_eq!(diag_ceil.n_penultimate_step, 3);
        let diag_ic = diag.intermediate_collapse.as_ref().unwrap();
        assert_eq!(diag_ic.transitions.s_to_r, 1);
        assert_eq!(diag_ic.transitions.i_to_s, 2);
        assert_eq!(diag_ic.transitions.i_to_i, 1);
        assert_eq!(diag_ic.n_i_collapsed_to_r, 10);
        let diag_ecoff = diag.ecoff_jitter.as_ref().unwrap();
        assert_eq!(diag_ecoff.n_unresolvable_censored, 2);

        // Both direct `redacted_aggregate(5)` and `AuditConfig { redact_ids: true, min_cell: 5 }`
        // must produce identical zero-ID aggregate reports.
        let redacted = diag.redacted_aggregate(5);
        let auto_cfg = AuditConfig {
            redact_ids: true,
            min_cell: 5,
            ..diag_cfg
        };
        let redacted_auto = run_forensics_audit(&records, Some(&compare), &auto_cfg).unwrap();
        assert_eq!(redacted, redacted_auto);

        assert!(redacted.summary.ids_redacted);
        assert_eq!(redacted.summary.suppressed_min_cell, Some(5));
        assert!(!redacted.summary.clean);

        // All sample ID vectors are empty.
        assert!(redacted.disc_zones[0].affected_sample_ids.is_empty());
        assert!(redacted.scale_multipliers[0].affected_sample_ids.is_empty());
        assert!(redacted.ordinal_sir_codes[0].affected_sample_ids.is_empty());
        assert!(redacted.implicit_ceilings[0].affected_sample_ids.is_empty());

        // Small counts in 1..=4 are suppressed to 0 with consistent totals.
        let ord = &redacted.ordinal_sir_codes[0];
        assert_eq!(ord.count_code_1, 8);
        assert_eq!(ord.count_code_2, 0);
        assert_eq!(ord.count_code_3, 7);
        assert_eq!(ord.n_ordinal_records, 15);
        assert_eq!(ord.n_stratum_records, 15);

        let ceil = &redacted.implicit_ceilings[0];
        assert_eq!(ceil.n_exact_at_ceiling, 20);
        assert_eq!(ceil.n_explicit_above_at_ceiling, 0);
        assert_eq!(ceil.n_penultimate_step, 0);
        assert_eq!(ceil.n_stratum_records, 32);
        assert!((ceil.uncensored_share_at_ceiling - 1.0).abs() < 1e-12);
        assert!((ceil.pileup_ratio - 20.0).abs() < 1e-12);

        let ic = redacted.intermediate_collapse.as_ref().unwrap();
        assert!(ic.collapsed_i_to_r_sample_ids.is_empty());
        assert!(ic.collapsed_i_to_s_sample_ids.is_empty());
        assert_eq!(ic.transitions.s_to_r, 0);
        assert_eq!(ic.transitions.i_to_s, 0);
        assert_eq!(ic.transitions.i_to_i, 0);
        assert_eq!(ic.transitions.i_to_r, 10);
        assert_eq!(ic.n_i_collapsed_to_r, 10);
        assert_eq!(ic.n_i_collapsed_to_s, 0);
        assert_eq!(ic.n_i_preserved, 0);
        assert_eq!(ic.n_a_intermediate, 10);
        assert_eq!(ic.n_b_intermediate, 0);
        assert_eq!(ic.n_matched_samples, 45);
        assert!(ic.detected);

        let ecoff = redacted.ecoff_jitter.as_ref().unwrap();
        assert_eq!(ecoff.n_unresolvable_censored, 0);
        assert_eq!(ecoff.n_true_resistant, 30);
        assert_eq!(ecoff.n_true_susceptible, 116);

        // Zero sample IDs anywhere in serialized JSON, and clean serde round-trip.
        let redacted_json = serde_json::to_string_pretty(&redacted).unwrap();
        for rec in records.iter().chain(compare.iter()) {
            assert!(
                !redacted_json.contains(&rec.sample_id),
                "leaked sample_id {:?} in redacted JSON",
                rec.sample_id
            );
        }
        let round_trip: ForensicsReport = serde_json::from_str(&redacted_json).unwrap();
        assert_eq!(round_trip, redacted);

        // Higher threshold drops entire findings whose primary count falls below `min_cell`,
        // without falsely turning `summary.clean` to true.
        let strict = diag.redacted_aggregate(15);
        assert!(strict.disc_zones.is_empty());
        assert!(strict.scale_multipliers.is_empty());
        assert!(strict.ordinal_sir_codes.is_empty());
        assert_eq!(strict.implicit_ceilings.len(), 1);
        assert_eq!(strict.summary.disc_zone_findings, 0);
        assert_eq!(strict.summary.scale_multiplier_findings, 0);
        assert_eq!(strict.summary.ordinal_sir_findings, 0);
        assert_eq!(strict.summary.suppressed_min_cell, Some(15));
        assert!(!strict.summary.clean);

        // `min_cell = 0` strips all sample IDs without suppressing counts.
        let ids_only = diag.redacted_aggregate(0);
        assert!(ids_only.summary.ids_redacted);
        assert_eq!(ids_only.summary.suppressed_min_cell, None);
        assert_eq!(ids_only.ordinal_sir_codes[0].count_code_2, 3);
        assert!(ids_only.ordinal_sir_codes[0].affected_sample_ids.is_empty());

        // `AuditConfig` serde defaults preserve backward compatibility.
        let cfg_default: AuditConfig = serde_json::from_str("{}").unwrap();
        assert_eq!(cfg_default, AuditConfig::default());
        assert!(!cfg_default.redact_ids);
        assert_eq!(cfg_default.min_cell, 5);
    }

    #[test]
    fn custom_scale_factors_propagate_to_disc_zone_and_implicit_ceiling_guards() {
        // 1) Custom 7x-shifted unlabeled MICs `{7, 14, 28}` sit in the `6..=50` integer
        //    zone range and are not explained by DEFAULT_SCALE_FACTORS.
        let mut zone_like_7x = Vec::new();
        for (i, &raw) in ["7", "14", "28"].iter().cycle().take(15).enumerate() {
            zone_like_7x.push(AuditRecord::new(
                format!("Z7X_{i:02}"),
                "Site7xZone",
                "AGAR DILUTION",
                raw,
                None,
                None,
            ));
        }
        let zone_vals: Vec<f64> = zone_like_7x.iter().filter_map(|r| r.parsed_val).collect();
        assert!(!is_explained_by_scale_shift(&zone_vals));
        assert!(is_explained_by_scale_shift_with_factors(&zone_vals, &[7.0]));
        assert_eq!(detect_mislabeled_disc_zones(&zone_like_7x).len(), 1);
        assert!(detect_mislabeled_disc_zones_with_factors(&zone_like_7x, &[7.0]).is_empty());

        // 2) Custom 7x-shifted Etest stratum with 12 rows at `32` (standard ceiling) and
        //    88 rows on the 7x grid (`1.75, 3.5, 7, 14`): triggers implicit-ceiling under
        //    default factors, but is skipped once `7.0` is supplied in `candidate_scale_factors`.
        let mut ceil_like_7x = Vec::new();
        let spec: &[(&str, usize, Call)] = &[
            ("1.75", 30, Call::S),
            ("3.5", 30, Call::S),
            ("7", 26, Call::R),
            ("14", 2, Call::R),
            ("32", 12, Call::R),
        ];
        let mut idx = 0usize;
        for &(raw, count, call) in spec {
            for _ in 0..count {
                idx += 1;
                ceil_like_7x.push(AuditRecord::new(
                    format!("C7X_{idx:03}"),
                    "Site7xCeil",
                    "Etest",
                    raw,
                    Some(call),
                    Some(call),
                ));
            }
        }
        let ceil_vals: Vec<f64> = ceil_like_7x.iter().filter_map(|r| r.parsed_val).collect();
        assert!(!is_explained_by_scale_shift(&ceil_vals));
        assert!(is_explained_by_scale_shift_with_factors(&ceil_vals, &[7.0]));
        assert_eq!(detect_implicit_ceiling(&ceil_like_7x).len(), 1);
        assert!(detect_implicit_ceiling_with_factors(&ceil_like_7x, &[7.0]).is_empty());

        let mut combined = zone_like_7x;
        combined.extend(ceil_like_7x);
        let cfg = AuditConfig {
            candidate_scale_factors: vec![7.0],
            ..AuditConfig::default()
        };
        let report = run_forensics_audit(&combined, None, &cfg).unwrap();
        assert!(report.disc_zones.is_empty());
        assert!(report.implicit_ceilings.is_empty());
        assert_eq!(report.scale_multipliers.len(), 2);
        assert!(
            report
                .scale_multipliers
                .iter()
                .all(|f| (f.detected_factor - 7.0).abs() < 1e-9)
        );
    }

    #[test]
    fn detects_and_quarantines_israel_mixed_623_zones_and_189_ordinal_at_low_wgs_agreement() {
        let mut records = Vec::new();

        // Real GPS SPN Israel blank-method mixed stratum (`ISRAEL / ""`):
        // 623 disc zones in 6..=32 mm (280 R in 6..=15 mm, 343 S in 19..=32 mm).
        let r_zones = [6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
        for (i, &mm) in r_zones.iter().cycle().take(280).enumerate() {
            records.push(AuditRecord::new(
                format!("ISR_Z_R_{i:03}"),
                "ISRAEL",
                "",
                mm.to_string(),
                None,
                Some(Call::R),
            ));
        }
        let s_zones = [19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32];
        for (i, &mm) in s_zones.iter().cycle().take(343).enumerate() {
            records.push(AuditRecord::new(
                format!("ISR_Z_S_{i:03}"),
                "ISRAEL",
                "",
                mm.to_string(),
                None,
                Some(Call::S),
            ));
        }

        // 189 ordinal `{1, 2, 3}` rows in the same `ISRAEL / ""` stratum with ~52.9%
        // exact `(1,S)|(2,I)|(3,R)` WGS agreement (binary WGS S/R calls + noise).
        for i in 0..70 {
            let wgs = if i < 60 { Call::S } else { Call::R };
            records.push(AuditRecord::new(
                format!("ISR_O1_{i:03}"),
                "ISRAEL",
                "",
                "1",
                None,
                Some(wgs),
            ));
        }
        for i in 0..59 {
            let wgs = if i < 30 { Call::S } else { Call::R };
            records.push(AuditRecord::new(
                format!("ISR_O2_{i:03}"),
                "ISRAEL",
                "",
                "2",
                None,
                Some(wgs),
            ));
        }
        for i in 0..60 {
            let wgs = if i < 20 { Call::S } else { Call::R };
            records.push(AuditRecord::new(
                format!("ISR_O3_{i:03}"),
                "ISRAEL",
                "",
                "3",
                None,
                Some(wgs),
            ));
        }

        // Clean negative controls: genuine 1/2/4 broth MICs, genuine 1/2 broth MICs,
        // and genuine Etest (1.5, 3, 6) strata must NOT false-positive.
        for (i, &(raw, call)) in [("1", Call::S), ("2", Call::S), ("4", Call::R)]
            .iter()
            .cycle()
            .take(30)
            .enumerate()
        {
            records.push(AuditRecord::new(
                format!("BROTH124_{i:02}"),
                "USA",
                "BROTH MICRODILUTION",
                raw,
                Some(call),
                Some(call),
            ));
        }
        for (i, &(raw, call)) in [("1", Call::S), ("2", Call::R)]
            .iter()
            .cycle()
            .take(20)
            .enumerate()
        {
            records.push(AuditRecord::new(
                format!("BROTH12_{i:02}"),
                "UK",
                "BROTH MICRODILUTION",
                raw,
                Some(call),
                Some(call),
            ));
        }
        for (i, &(raw, call)) in [
            ("1.5", Call::S),
            ("3", Call::I),
            ("6", Call::R),
            ("1.5", Call::S),
            ("3", Call::R),
        ]
        .iter()
        .cycle()
        .take(25)
        .enumerate()
        {
            records.push(AuditRecord::new(
                format!("ET1536_{i:02}"),
                "Canada",
                "Etest",
                raw,
                Some(call),
                Some(call),
            ));
        }

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert_eq!(report.disc_zones.len(), 1, "{:?}", report.disc_zones);
        assert_eq!(report.disc_zones[0].group, "ISRAEL");
        assert_eq!(report.disc_zones[0].n_zone_candidate_records, 623);
        assert!(report.disc_zones[0].is_mixed_stratum);
        assert!(report.disc_zones[0].inverted_polarity);

        assert_eq!(
            report.ordinal_sir_codes.len(),
            1,
            "{:?}",
            report.ordinal_sir_codes
        );
        let ord = &report.ordinal_sir_codes[0];
        assert_eq!(ord.group, "ISRAEL");
        assert_eq!(ord.n_ordinal_records, 189);
        assert_eq!(ord.count_code_1, 70);
        assert_eq!(ord.count_code_2, 59);
        assert_eq!(ord.count_code_3, 60);
        assert!(ord.coexists_with_disc_zones);
        let conc = ord.sir_concordance.expect("sir_concordance");
        assert!(
            (0.50..0.60).contains(&conc),
            "expected ~52.9% WGS concordance, got {conc}"
        );

        let harmonized = harmonize_mic_records(&records, &report);
        let isr_zones = harmonized
            .iter()
            .filter(|h| {
                h.original.group == "ISRAEL" && h.action == HarmonizeAction::QuarantinedDiscZone
            })
            .count();
        let isr_ord = harmonized
            .iter()
            .filter(|h| {
                h.original.group == "ISRAEL" && h.action == HarmonizeAction::QuarantinedOrdinalCode
            })
            .count();
        let isr_unchanged = harmonized
            .iter()
            .filter(|h| h.original.group == "ISRAEL" && h.action == HarmonizeAction::Unchanged)
            .count();
        assert_eq!(isr_zones, 623);
        assert_eq!(isr_ord, 189);
        assert_eq!(isr_unchanged, 0);

        // Negative controls remain completely untouched.
        assert_eq!(
            harmonized
                .iter()
                .filter(|h| h.original.group != "ISRAEL" && h.action == HarmonizeAction::Unchanged)
                .count(),
            30 + 20 + 25
        );

        // Also verify 0-based `{0, 1, 2}` ordinal codes at ~53% binary WGS agreement.
        let mut zero_ord = Vec::new();
        for i in 0..20 {
            let wgs = if i < 17 { Call::S } else { Call::R };
            zero_ord.push(AuditRecord::new(
                format!("Z0_{i:02}"),
                "ZeroSite",
                "",
                "0",
                None,
                Some(wgs),
            ));
        }
        for i in 0..20 {
            let wgs = if i < 10 { Call::S } else { Call::R };
            zero_ord.push(AuditRecord::new(
                format!("Z1_{i:02}"),
                "ZeroSite",
                "",
                "1",
                None,
                Some(wgs),
            ));
        }
        for i in 0..20 {
            let wgs = if i < 5 { Call::S } else { Call::R };
            zero_ord.push(AuditRecord::new(
                format!("Z2_{i:02}"),
                "ZeroSite",
                "",
                "2",
                None,
                Some(wgs),
            ));
        }
        let zrep = run_forensics_audit(&zero_ord, None, &AuditConfig::default()).unwrap();
        assert_eq!(zrep.ordinal_sir_codes.len(), 1);
        assert_eq!(zrep.ordinal_sir_codes[0].count_code_0, 20);
        assert_eq!(zrep.ordinal_sir_codes[0].n_ordinal_records, 60);
        assert_eq!(
            zrep.ordinal_sir_codes[0].inferred_mapping.as_deref(),
            Some("0=S,1=I,2=R")
        );
        let zharm = harmonize_mic_records(&zero_ord, &zrep);
        assert!(
            zharm
                .iter()
                .all(|h| h.action == HarmonizeAction::QuarantinedOrdinalCode)
        );
    }

    #[test]
    fn detects_and_quarantines_nepal_explicit_disc_diffusion_including_values_at_or_below_5mm() {
        // Method classifier parity checks.
        for positive in [
            "DISC DIFFUSION",
            "Disk diffusion",
            "Kirby-Bauer",
            "KB",
            "DD",
            "DD (CLSI)",
            "zone diameter",
            "disc",
        ] {
            assert!(
                is_disc_diffusion_method(positive),
                "expected {positive:?} to be recognized as disc diffusion"
            );
        }
        for negative in [
            "BROTH MICRODILUTION",
            "AGAR DILUTION",
            "VITEK 2",
            "Etest",
            "E-test",
            "GRADIENT DIFFUSION",
            "MIDDLEBROOK 7H10",
            "",
        ] {
            assert!(
                !is_disc_diffusion_method(negative),
                "expected {negative:?} NOT to be classified as disc diffusion"
            );
        }

        // Clean USA 1x broth reference (40 rows) + 425 Nepal `DISC DIFFUSION` rows
        // including 169 values <= 5 mm (below the 6 mm heuristic zone floor).
        let mut records = clean_broth_records("USA", 5);
        for i in 0..169 {
            let raw = match i % 10 {
                0 => "<=5",
                1 => "4",
                _ => "5",
            };
            records.push(AuditRecord::new(
                format!("NPL_LOW_{i:03}"),
                "Nepal",
                "DISC DIFFUSION",
                raw,
                Some(Call::R),
                Some(Call::R),
            ));
        }
        let standard_zones = [6, 8, 10, 12, 15, 18, 20, 22, 25, 28, 30, 32, 35];
        for (i, &mm) in standard_zones.iter().cycle().take(256).enumerate() {
            let call = if mm <= 15 { Call::R } else { Call::S };
            records.push(AuditRecord::new(
                format!("NPL_HI_{i:03}"),
                "Nepal",
                "DISC DIFFUSION",
                mm.to_string(),
                Some(call),
                Some(call),
            ));
        }

        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert!(!report.summary.clean);
        assert_eq!(report.disc_zones.len(), 1, "{:?}", report.disc_zones);
        let dz = &report.disc_zones[0];
        assert_eq!(dz.group, "Nepal");
        assert_eq!(dz.method, "DISC DIFFUSION");
        assert_eq!(dz.n_stratum_records, 425);
        assert_eq!(dz.n_zone_candidate_records, 425);
        assert!(dz.min_val <= 5.0);
        assert!(report.scale_multipliers.is_empty());
        assert!(report.ordinal_sir_codes.is_empty());
        assert!(report.implicit_ceilings.is_empty());

        let harmonized = harmonize_mic_records(&records, &report);
        let nepal_quar = harmonized
            .iter()
            .filter(|h| {
                h.original.group == "Nepal"
                    && h.action == HarmonizeAction::QuarantinedDiscZone
                    && h.harmonized_val.is_none()
                    && h.harmonized_mic.is_none()
            })
            .count();
        let nepal_unchanged = harmonized
            .iter()
            .filter(|h| h.original.group == "Nepal" && h.action == HarmonizeAction::Unchanged)
            .count();
        let usa_unchanged = harmonized
            .iter()
            .filter(|h| h.original.group == "USA" && h.action == HarmonizeAction::Unchanged)
            .count();
        assert_eq!(nepal_quar, 425);
        assert_eq!(nepal_unchanged, 0);
        assert_eq!(usa_unchanged, 40);
    }

    #[test]
    fn redacted_aggregate_prevents_algebraic_reconstruction_of_suppressed_counts() {
        let make_cohort = |n_r: usize, n_unres: usize| -> Vec<AuditRecord> {
            let mut recs = Vec::new();
            let n_wt_far = 40usize;
            let n_wt_bdr = 60usize - n_r;
            for i in 0..n_wt_far {
                recs.push(AuditRecord::new(
                    format!("WT_FAR_{i:03}"),
                    "SiteX",
                    "BROTH MICRODILUTION",
                    "0.125",
                    Some(Call::S),
                    Some(Call::S),
                ));
            }
            for i in 0..n_wt_bdr {
                recs.push(AuditRecord::new(
                    format!("WT_BDR_{i:03}"),
                    "SiteX",
                    "BROTH MICRODILUTION",
                    "1",
                    Some(Call::S),
                    Some(Call::S),
                ));
            }
            for i in 0..n_r {
                recs.push(AuditRecord::new(
                    format!("RES_{i:03}"),
                    "SiteX",
                    "BROTH MICRODILUTION",
                    "2",
                    Some(Call::R),
                    Some(Call::R),
                ));
            }
            for i in 0..n_unres {
                recs.push(AuditRecord::new(
                    format!("UNRES_{i:03}"),
                    "SiteX",
                    "BROTH MICRODILUTION",
                    "<=4",
                    None,
                    None,
                ));
            }
            recs
        };

        let cfg = AuditConfig {
            ecoff_mg_l: Some(1.0),
            sigma_lab: 0.85,
            ..AuditConfig::default()
        };

        // Two cohorts with identical `n_total = 100` and `n_within_1_dilution = 60`
        // but different suppressed counts: `(n_r = 2, unres = 3)` vs `(n_r = 4, unres = 1)`.
        let diag_a = run_forensics_audit(&make_cohort(2, 3), None, &cfg).unwrap();
        let diag_b = run_forensics_audit(&make_cohort(4, 1), None, &cfg).unwrap();
        let diag_a_ecoff = diag_a.ecoff_jitter.as_ref().unwrap();
        let diag_b_ecoff = diag_b.ecoff_jitter.as_ref().unwrap();
        assert_eq!(diag_a_ecoff.n_true_resistant, 2);
        assert_eq!(diag_b_ecoff.n_true_resistant, 4);
        assert!(diag_a_ecoff.true_resistance_rate > 0.0);
        assert!(diag_a_ecoff.single_test_ppv.is_some());

        let red_a = diag_a.redacted_aggregate(5);
        let red_b = diag_b.redacted_aggregate(5);
        let json_a = serde_json::to_string_pretty(&red_a).unwrap();
        let json_b = serde_json::to_string_pretty(&red_b).unwrap();

        // Identical redacted JSON proves suppressed counts cannot be algebraically
        // reconstructed from `n_total` or any remaining field.
        assert_eq!(
            json_a, json_b,
            "redacted JSON must not distinguish suppressed small-cell counts"
        );

        let val: serde_json::Value = serde_json::from_str(&json_a).unwrap();
        let ecoff = &val["ecoff_jitter"];
        assert_eq!(ecoff["n_total"], 100);
        assert_eq!(ecoff["n_true_resistant"], 0);
        assert_eq!(ecoff["n_true_susceptible"], 0);
        assert_eq!(ecoff["n_unresolvable_censored"], 0);
        assert_eq!(ecoff["true_resistance_rate"], 0.0);
        assert_eq!(ecoff["apparent_resistance_rate"], 0.0);
        assert_eq!(ecoff["expected_true_positive_rate"], 0.0);
        assert_eq!(ecoff["expected_false_positive_rate"], 0.0);
        assert_eq!(ecoff["deconvolved_apparent_resistance_rate"], 0.0);
        assert_eq!(ecoff["observed_sd_log2"], 0.0);
        assert_eq!(ecoff["estimated_latent_sd_log2"], 0.0);
        for nulled_field in [
            "expected_sensitivity",
            "expected_wt_false_positive_rate",
            "inflation_ratio",
            "single_test_ppv",
            "dual_test_ppv",
            "continuous_single_test_ppv",
            "deconvolved_inflation_ratio",
            "deconvolved_single_test_ppv",
            "deconvolved_dual_test_ppv",
        ] {
            assert!(
                ecoff[nulled_field].is_null(),
                "expected {nulled_field} to be null after small-cell suppression, got {}",
                ecoff[nulled_field]
            );
        }
        // Summary totals also exclude suppressed unresolvable counts so differencing
        // `numeric_records - ecoff.n_total` yields 0 instead of leaking `n_unresolvable_censored`.
        assert_eq!(val["summary"]["total_records"], 100);
        assert_eq!(val["summary"]["numeric_records"], 100);

        // Complementary `n_within_1_dilution` leak check: `48 / 50` leaves `2 < min_cell`
        // outside `+-1` dilution, so `n_within_1_dilution` and its fraction must be suppressed.
        let mut comp_recs = Vec::new();
        for i in 0..2 {
            comp_recs.push(AuditRecord::new(
                format!("OUT_{i:02}"),
                "SiteY",
                "BROTH MICRODILUTION",
                "0.125",
                Some(Call::S),
                Some(Call::S),
            ));
        }
        for i in 0..28 {
            comp_recs.push(AuditRecord::new(
                format!("IN_S_{i:02}"),
                "SiteY",
                "BROTH MICRODILUTION",
                "1",
                Some(Call::S),
                Some(Call::S),
            ));
        }
        for i in 0..20 {
            comp_recs.push(AuditRecord::new(
                format!("IN_R_{i:02}"),
                "SiteY",
                "BROTH MICRODILUTION",
                "2",
                Some(Call::R),
                Some(Call::R),
            ));
        }
        let comp_diag = run_forensics_audit(&comp_recs, None, &cfg).unwrap();
        let comp_diag_ecoff = comp_diag.ecoff_jitter.as_ref().unwrap();
        assert_eq!(comp_diag_ecoff.n_within_1_dilution, 48);
        let comp_red = comp_diag.redacted_aggregate(5);
        let comp_ecoff = comp_red.ecoff_jitter.as_ref().unwrap();
        assert_eq!(comp_ecoff.n_total, 50);
        assert_eq!(comp_ecoff.n_true_resistant, 20);
        assert_eq!(comp_ecoff.n_true_susceptible, 30);
        assert_eq!(comp_ecoff.n_within_1_dilution, 0);
        assert!((comp_ecoff.fraction_within_1_dilution - 0.0).abs() < 1e-12);
    }

    #[test]
    fn zone_diameter_contamination_detects_6_to_40_mm_and_spares_high_mic_broth() {
        let mut records = Vec::new();

        // 1. Legitimate high-MIC broth microdilution plate covering full 0.06..64 doubling series.
        let broth_series: &[(&str, Call)] = &[
            ("<=0.06", Call::S),
            ("0.125", Call::S),
            ("0.25", Call::S),
            ("0.5", Call::S),
            ("1", Call::S),
            ("2", Call::S),
            ("4", Call::I),
            ("8", Call::R),
            ("16", Call::R),
            ("32", Call::R),
            ("64", Call::R),
        ];
        for (i, &(raw, call)) in broth_series.iter().cycle().take(55).enumerate() {
            records.push(AuditRecord::new(
                format!("BMD_FULL_{i:03}"),
                "CleanHospitalA",
                "BROTH MICRODILUTION",
                raw,
                Some(call),
                Some(call),
            ));
        }

        // 2. Legitimate resistant-only high-MIC broth microdilution plate (`8, 16, 32, 64` mg/L):
        //    0% < 1.0 and 75% integers in [6, 50], yet 100% standard 2-fold powers of 2.
        for (i, &raw) in ["8", "16", "32", "64"].iter().cycle().take(40).enumerate() {
            records.push(AuditRecord::new(
                format!("BMD_RES_{i:03}"),
                "CleanHighMicB",
                "BROTH MICRODILUTION",
                raw,
                Some(Call::R),
                Some(Call::R),
            ));
        }

        // 3. Corrupted study A: 6..40 mm disk-diffusion zones mislabeled as BROTH MICRODILUTION
        //    with inverted polarity (small zone = R, large zone = S).
        let corrupted_r = [6, 7, 9, 10, 11, 13, 14, 15, 16, 17, 18];
        let corrupted_s = [22, 24, 25, 27, 28, 30, 31, 33, 35, 38, 40];
        for (i, &mm) in corrupted_r.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("MM_R_{i:02}"),
                "CorruptStudyA",
                "BROTH MICRODILUTION",
                mm.to_string(),
                Some(Call::R),
                Some(Call::R),
            ));
        }
        for (i, &mm) in corrupted_s.iter().enumerate() {
            records.push(AuditRecord::new(
                format!("MM_S_{i:02}"),
                "CorruptStudyA",
                "BROTH MICRODILUTION",
                mm.to_string(),
                Some(Call::S),
                Some(Call::S),
            ));
        }

        // 4. Corrupted study B: tight unlabeled 6..40 mm integer band (no SIR labels at all,
        //    even just 2 distinct non-MIC-grid integers `[14, 19]` claimed as AGAR DILUTION).
        for (i, &mm) in [14, 19].iter().cycle().take(16).enumerate() {
            records.push(AuditRecord::new(
                format!("MM_UNLAB_{i:02}"),
                "CorruptStudyB",
                "AGAR DILUTION",
                mm.to_string(),
                None,
                None,
            ));
        }

        // 5. Corrupted study C: explicit DISK DIFFUSION rows with 6..36 mm values.
        for (i, &mm) in [6, 8, 12, 16, 20, 24, 28, 32, 36]
            .iter()
            .cycle()
            .take(18)
            .enumerate()
        {
            records.push(AuditRecord::new(
                format!("MM_DISK_{i:02}"),
                "CorruptStudyC",
                "DISK DIFFUSION",
                mm.to_string(),
                None,
                None,
            ));
        }

        let suspects = detect_zone_diameter_contamination(&records);
        let flagged_groups: BTreeSet<&str> = suspects.iter().map(|s| s.group.as_str()).collect();
        assert_eq!(
            flagged_groups,
            BTreeSet::from(["CorruptStudyA", "CorruptStudyB", "CorruptStudyC"]),
            "unexpected suspect set: {suspects:#?}"
        );
        assert!(!flagged_groups.contains("CleanHospitalA"));
        assert!(!flagged_groups.contains("CleanHighMicB"));

        let s_a = suspects
            .iter()
            .find(|s| s.group == "CorruptStudyA")
            .unwrap();
        assert!(s_a.zone_integer_fraction >= 0.75);
        assert!(s_a.below_one_fraction < 0.05);
        assert!(s_a.inverted_polarity);
        assert!(s_a.tight_integer_band);
        assert!((s_a.min_val - 6.0).abs() < 1e-9);
        assert!((s_a.max_val - 40.0).abs() < 1e-9);

        let s_b = suspects
            .iter()
            .find(|s| s.group == "CorruptStudyB")
            .unwrap();
        assert!(s_b.tight_integer_band);
        assert_eq!(s_b.distinct_non_mic_grid_ints, 2);

        let s_c = suspects
            .iter()
            .find(|s| s.group == "CorruptStudyC")
            .unwrap();
        assert!(s_c.is_disc_method);

        // Full audit + harmonization quarantines all 3 corrupted studies and leaves clean broth untouched.
        let report = run_forensics_audit(&records, None, &AuditConfig::default()).unwrap();
        assert!(!report.summary.clean);
        assert_eq!(report.summary.zone_diameter_suspect_groups, 3);
        assert_eq!(report.zone_diameter_suspects.len(), 3);

        let harmonized = harmonize_mic_records(&records, &report);
        assert!(harmonized.iter().all(|h| {
            if h.original.group.starts_with("Clean") {
                h.action == HarmonizeAction::Unchanged
            } else {
                h.action == HarmonizeAction::QuarantinedDiscZone && h.harmonized_val.is_none()
            }
        }));

        // Redaction strips all sample IDs cleanly.
        let redacted = report.redacted_aggregate(5);
        let redacted_json = serde_json::to_string_pretty(&redacted).unwrap();
        for rec in &records {
            assert!(!redacted_json.contains(&rec.sample_id));
        }
        let round_trip: ForensicsReport = serde_json::from_str(&redacted_json).unwrap();
        assert_eq!(round_trip, redacted);

        // Backward compatibility: legacy ForensicsReport JSON missing zone_diameter_suspects deserializes.
        let mut legacy = serde_json::to_value(&report).unwrap();
        let obj = legacy.as_object_mut().unwrap();
        obj.remove("zone_diameter_suspects");
        let sum_obj = obj["summary"].as_object_mut().unwrap();
        sum_obj.remove("zone_diameter_suspect_groups");
        sum_obj.remove("zone_diameter_suspect_records");
        let parsed_legacy: ForensicsReport = serde_json::from_value(legacy).unwrap();
        assert!(parsed_legacy.zone_diameter_suspects.is_empty());
        assert_eq!(parsed_legacy.summary.zone_diameter_suspect_groups, 0);
    }

    #[test]
    fn v17_tmp_smx_ratio_mix_detects_mixed_scales_and_susceptible_conflict() {
        assert!(is_tmp_smx_drug("trimethoprim-sulfamethoxazole"));
        assert!(is_tmp_smx_drug("TMP/SMX"));
        assert!(is_tmp_smx_drug("SXT"));
        assert!(is_tmp_smx_drug("co-trimoxazole"));
        assert!(!is_tmp_smx_drug("ciprofloxacin"));
        assert!(!is_tmp_smx_drug("gentamicin"));

        // 1. Mixed 1x TMP-component (<=4 mg/L) and 1:19 combined (>=64 mg/L) with high-MIC S conflict
        let mixed = vec![
            AuditRecord::new("TMP_01", "LabA", "Sensititre", "0.5", Some(Call::S), None),
            AuditRecord::new("TMP_02", "LabA", "Sensititre", "2", Some(Call::S), None),
            AuditRecord::new("TMP_03", "LabA", "Sensititre", "4", Some(Call::R), None),
            AuditRecord::new("TMP_04", "LabB", "UNKNOWN", "64", Some(Call::S), None),
            AuditRecord::new("TMP_05", "LabB", "UNKNOWN", "128", Some(Call::R), None),
            AuditRecord::new("TMP_06", "LabB", "UNKNOWN", ">320", Some(Call::R), None),
        ];
        let finding = detect_tmp_smx_ratio_mix("trimethoprim-sulfamethoxazole", &mixed)
            .expect("expected mixed TMP-SMX scale finding");
        assert!(finding.is_tmp_smx);
        assert!(finding.mixed_scale_detected);
        assert!(finding.high_mic_susceptible_conflict);
        assert!(finding.detected);
        assert_eq!(finding.n_numeric_records, 6);
        assert_eq!(finding.n_low_component_records, 3);
        assert_eq!(finding.n_high_combined_records, 3);
        assert_eq!(finding.n_high_mic_susceptible, 1);
        assert_eq!(finding.warnings.len(), 2);
        assert_eq!(
            finding.affected_sample_ids,
            vec!["TMP_04", "TMP_05", "TMP_06"]
        );

        let redacted = finding.redacted_zero_id();
        assert!(redacted.affected_sample_ids.is_empty());
        assert!(redacted.detected);

        // 2. Clean 1x TMP-SMX cohort (<= 0.5..=16 mg/L, no combined >=64 mg/L) stays clean
        let clean_1x = vec![
            AuditRecord::new("C1", "LabA", "Sensititre", "<=0.5", Some(Call::S), None),
            AuditRecord::new("C2", "LabA", "Sensititre", "1", Some(Call::S), None),
            AuditRecord::new("C3", "LabA", "Sensititre", "2", Some(Call::S), None),
            AuditRecord::new("C4", "LabA", "Sensititre", "4", Some(Call::R), None),
            AuditRecord::new("C5", "LabA", "Sensititre", "16", Some(Call::R), None),
        ];
        assert!(detect_tmp_smx_ratio_mix("TMP-SMX", &clean_1x).is_none());

        // 3. High-MIC-only cohort with a clinical susceptible call still flags conflict
        let high_s_only = vec![
            AuditRecord::new("H1", "LabB", "UNKNOWN", "64", Some(Call::S), None),
            AuditRecord::new("H2", "LabB", "UNKNOWN", "128", Some(Call::R), None),
            AuditRecord::new("H3", "LabB", "UNKNOWN", "256", Some(Call::R), None),
        ];
        let conflict = detect_tmp_smx_ratio_mix("SXT", &high_s_only).unwrap();
        assert!(!conflict.mixed_scale_detected);
        assert!(conflict.high_mic_susceptible_conflict);
        assert!(conflict.detected);

        // 4. Non-TMP-SMX drugs are never flagged by the TMP-SMX ratio guard
        assert!(detect_tmp_smx_ratio_mix("gentamicin", &mixed).is_none());

        // 5. Censoring semantics: left-censored `<=64` with Call::S does NOT establish
        //    MIC >= 64 (nor high-MIC contradiction), and right-censored `>4` does NOT
        //    establish MIC <= 4.
        let censored_safe = vec![
            AuditRecord::new("CS1", "LabA", "Sensititre", "<=0.5", Some(Call::S), None),
            AuditRecord::new("CS2", "LabA", "Sensititre", "1", Some(Call::S), None),
            AuditRecord::new("CS3", "LabA", "Sensititre", "2", Some(Call::S), None),
            AuditRecord::new("CS4", "LabB", "UNKNOWN", "<=64", Some(Call::S), None),
            AuditRecord::new("CS5", "LabB", "UNKNOWN", "<128", Some(Call::S), None),
        ];
        assert!(detect_tmp_smx_ratio_mix("TMP-SMX", &censored_safe).is_none());

        let right_censored_low_not_mixed = vec![
            AuditRecord::new("RC1", "LabA", "Sensititre", ">4", Some(Call::R), None),
            AuditRecord::new("RC2", "LabA", "Sensititre", ">=4", Some(Call::R), None),
            AuditRecord::new("RC3", "LabB", "UNKNOWN", "64", Some(Call::R), None),
            AuditRecord::new("RC4", "LabB", "UNKNOWN", "128", Some(Call::R), None),
            AuditRecord::new("RC5", "LabB", "UNKNOWN", ">320", Some(Call::R), None),
        ];
        assert!(detect_tmp_smx_ratio_mix("TMP-SMX", &right_censored_low_not_mixed).is_none());
    }

    #[test]
    fn v17_study_concentration_and_host_imbalance_guard() {
        // 1. Single-study dominated cases (85% in STUDY_A), 10% shared study overlap,
        //    and stark poultry-vs-canine host skew.
        let mut skewed = Vec::new();
        for i in 0..17 {
            skewed.push(StudyMetadataRecord {
                sample_id: format!("CASE_A_{i:02}"),
                is_case: true,
                study_id: Some("STUDY_A".to_string()),
                host: Some("Gallus gallus".to_string()),
            });
        }
        for i in 0..3 {
            skewed.push(StudyMetadataRecord {
                sample_id: format!("CASE_B_{i:02}"),
                is_case: true,
                study_id: Some("STUDY_SHARED".to_string()),
                host: Some("Gallus gallus".to_string()),
            });
        }
        // Controls come almost entirely from disjoint STUDY_C and a canine host
        for i in 0..18 {
            skewed.push(StudyMetadataRecord {
                sample_id: format!("CTRL_C_{i:02}"),
                is_case: false,
                study_id: Some("STUDY_C".to_string()),
                host: Some("Canis lupus familiaris".to_string()),
            });
        }
        for i in 0..2 {
            skewed.push(StudyMetadataRecord {
                sample_id: format!("CTRL_S_{i:02}"),
                is_case: false,
                study_id: Some("STUDY_SHARED".to_string()),
                host: Some("Canis lupus familiaris".to_string()),
            });
        }
        // UNKNOWN study strings must NOT be counted as shared studies
        skewed.push(StudyMetadataRecord {
            sample_id: "CASE_UNK".to_string(),
            is_case: true,
            study_id: Some("UNKNOWN".to_string()),
            host: Some("unknown".to_string()),
        });
        skewed.push(StudyMetadataRecord {
            sample_id: "CTRL_UNK".to_string(),
            is_case: false,
            study_id: Some("UNKNOWN".to_string()),
            host: None,
        });

        let rep = detect_study_and_host_concentration(&skewed);
        assert!(rep.detected);
        assert!(rep.single_study_concentration_warning);
        assert!(rep.low_study_overlap_warning);
        assert!(rep.host_imbalance_warning);
        assert_eq!(rep.n_cases_with_study, 20);
        assert_eq!(rep.n_controls_with_study, 20);
        assert_eq!(rep.top1_study.as_deref(), Some("STUDY_A"));
        assert!((rep.top1_study_case_fraction - 0.85).abs() < 1e-9);
        assert_eq!(rep.n_shared_studies, 1);
        assert!((rep.case_control_study_overlap_fraction - 0.15).abs() < 1e-9);
        assert!((rep.host_distribution_tvd.unwrap() - 1.0).abs() < 1e-9);
        assert!((rep.host_overlap_fraction.unwrap() - 0.0).abs() < 1e-9);
        assert_eq!(rep.warnings.len(), 3);

        // Zero-ID redaction removes top1_study while preserving warnings & metrics
        let redacted = rep.redacted_zero_id();
        assert!(redacted.top1_study.is_none());
        let json = serde_json::to_string(&redacted).unwrap();
        assert!(!json.contains("STUDY_A"));

        // 2. Balanced multi-study cohort with matched hosts stays clean
        let mut balanced = Vec::new();
        for s_idx in 0..4 {
            let study = format!("BAL_STUDY_{s_idx}");
            for i in 0..5 {
                balanced.push(StudyMetadataRecord {
                    sample_id: format!("BC_{s_idx}_{i}"),
                    is_case: true,
                    study_id: Some(study.clone()),
                    host: Some("Homo sapiens".to_string()),
                });
                balanced.push(StudyMetadataRecord {
                    sample_id: format!("BS_{s_idx}_{i}"),
                    is_case: false,
                    study_id: Some(study.clone()),
                    host: Some("Homo sapiens".to_string()),
                });
            }
        }
        let clean_rep = detect_study_and_host_concentration(&balanced);
        assert!(!clean_rep.detected);
        assert!(!clean_rep.single_study_concentration_warning);
        assert!(!clean_rep.low_study_overlap_warning);
        assert!(!clean_rep.host_imbalance_warning);
        assert!((clean_rep.top1_study_case_fraction - 0.25).abs() < 1e-9);
        assert!((clean_rep.case_control_study_overlap_fraction - 1.0).abs() < 1e-9);
        assert!((clean_rep.host_distribution_tvd.unwrap() - 0.0).abs() < 1e-9);
        assert!(clean_rep.warnings.is_empty());
    }
}
