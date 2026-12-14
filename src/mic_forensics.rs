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

const MIN_STRATUM_RECORDS: usize = 5;
const DISC_ZONE_MIN_MM: i32 = 6;
const DISC_ZONE_MAX_MM: i32 = 50;

/// Standard Etest / gradient-strip half-dilution integer concentrations in
/// `6..=50` mg/L (in addition to exact powers of 2 `{8, 16, 32}`).
const ETEST_HALF_STEP_INTS: &[i32] = &[6, 12, 24, 48];

/// Standard power-of-2 panel or gradient-strip ceiling concentrations (mg/L).
const STANDARD_CEILINGS: &[f64] = &[8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0];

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
        let val = self.parsed_val.filter(|v| *v > 0.0 && v.is_finite())?;
        let step = val.log2().round() as i32;
        let (sign, _) = split_mic_sign(&self.raw_mic_str);
        let mic = match self.censor {
            Censor::Exact => Mic {
                log2: step,
                censor: Censor::Exact,
            },
            Censor::AtMost => {
                let adj = if sign == "<" { step - 1 } else { step };
                Mic {
                    log2: adj,
                    censor: Censor::AtMost,
                }
            }
            Censor::Above => {
                let adj = if matches!(sign, ">=" | "=>" | "≥") {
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

    fn normalized_method(&self) -> String {
        self.method.trim().to_ascii_uppercase()
    }

    fn stratum_key(&self) -> (String, String) {
        (self.group.trim().to_string(), self.normalized_method())
    }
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

fn is_explained_by_scale_shift(vals: &[f64]) -> bool {
    if vals.len() < MIN_STRATUM_RECORDS {
        return false;
    }
    let raw_on_grid = vals
        .iter()
        .filter(|&&v| is_standard_power_of_two_mic(v))
        .count() as f64
        / vals.len() as f64;
    if raw_on_grid >= 0.85 {
        return false;
    }
    for &f in DEFAULT_SCALE_FACTORS {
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
/// unlabeled `6..32` mm zones mixed into blank-method cohorts).
pub fn detect_mislabeled_disc_zones(records: &[AuditRecord]) -> Vec<DiscZoneFinding> {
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

        let eval_rows = if zone_fraction >= 0.70 {
            &numeric
        } else if non_zone_are_ordinal {
            &zone_rows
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
        if !inverted_polarity && is_explained_by_scale_shift(&all_vals) {
            continue;
        }

        let is_mixed_stratum = zone_fraction < 0.70;
        let triggered = if !is_mixed_stratum {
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
    /// Other candidate factors that also snapped onto the 2-fold grid (e.g.
    /// `10.0` when `20.0` is selected, since `20 = 2 * 10`).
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
/// When clean 1x baseline strata are present in `records`, power-of-2
/// equivalent candidates (such as `20.0` vs `10.0`) are disambiguated by
/// minimizing log2 median offset against the clean baseline (matched by SIR
/// class when available). Otherwise ties break by `candidate_factors` order.
pub fn detect_scale_multiplier(
    records: &[AuditRecord],
    candidate_factors: &[f64],
) -> Vec<ScaleMultiplierFinding> {
    let factors: Vec<f64> = if candidate_factors.is_empty() {
        DEFAULT_SCALE_FACTORS.to_vec()
    } else {
        candidate_factors
            .iter()
            .copied()
            .filter(|f| *f > 0.0 && f.is_finite() && (*f - 1.0).abs() > 1e-9)
            .collect()
    };
    if factors.is_empty() {
        return Vec::new();
    }

    let mut strata: BTreeMap<(String, String), Vec<&AuditRecord>> = BTreeMap::new();
    for rec in records {
        strata.entry(rec.stratum_key()).or_default().push(rec);
    }

    // Pass 1: build clean 1x reference baseline from on-grid strata.
    let mut ref_all = Vec::new();
    let mut ref_s = Vec::new();
    let mut ref_r = Vec::new();
    for rows in strata.values() {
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

        struct CandidateEval {
            idx: usize,
            factor: f64,
            snapped_fraction: f64,
            snapped_mean_dist: f64,
            ref_offset: Option<f64>,
        }

        let mut candidates = Vec::new();
        for (idx, &factor) in factors.iter().enumerate() {
            let shifted: Vec<f64> = vals.iter().map(|&v| v / factor).collect();
            let snapped_fraction = shifted
                .iter()
                .filter(|&&v| is_standard_power_of_two_mic(v))
                .count() as f64
                / shifted.len() as f64;
            let snapped_mean_dist =
                shifted.iter().map(|&v| log2_grid_distance(v)).sum::<f64>() / shifted.len() as f64;

            if snapped_fraction >= 0.85
                && snapped_fraction - raw_on_grid >= 0.40
                && snapped_mean_dist < raw_mean_dist * 0.5
                && snapped_mean_dist <= 0.05
            {
                candidates.push(CandidateEval {
                    idx,
                    factor,
                    snapped_fraction,
                    snapped_mean_dist,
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

        top.sort_by(|a, b| match (a.ref_offset, b.ref_offset) {
            (Some(oa), Some(ob)) if (oa - ob).abs() > 0.15 => oa.total_cmp(&ob),
            _ => a.idx.cmp(&b.idx),
        });

        let best = top[0];
        let alternative_factors: Vec<f64> = candidates
            .iter()
            .filter(|c| (c.factor - best.factor).abs() > 1e-9)
            .map(|c| c.factor)
            .collect();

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

/// Detected stratum containing ordinal S/I/R integer codes (`1/2/3`) in a
/// numeric MIC column (optionally mixed with unlabeled `6..=50` mm disc zones).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OrdinalSirFinding {
    pub group: String,
    pub method: String,
    pub n_stratum_records: usize,
    pub n_ordinal_records: usize,
    pub count_code_1: usize,
    pub count_code_2: usize,
    pub count_code_3: usize,
    /// Fraction of non-zone (`< 6`) numeric records that are exact uncensored
    /// integers in `{1, 2, 3}`.
    pub ordinal_fraction_below_6: f64,
    /// True when unlabeled disc-zone-like integers (`6..=50`) also coexist in
    /// this stratum (e.g. Israel blank-method `1/2/3` + `6..32` mm).
    pub coexists_with_disc_zones: bool,
    /// Best inferred ordinal mapping (e.g. `"1=S,2=I,3=R"` or `"1=R,2=I,3=S"`),
    /// when `reported_sir` or `wgs_sir` labels are available.
    pub inferred_mapping: Option<String>,
    /// Concordance of `{1, 2, 3}` with `inferred_mapping` against available SIR calls.
    pub sir_concordance: Option<f64>,
    pub affected_sample_ids: Vec<String>,
}

/// Detect ordinal S/I/R codes (`1/2/3`) entered into numeric MIC columns (e.g.
/// Israel blank-method `1/2/3` codes, standalone or co-occurring with unlabeled
/// `6..32` mm disc zones).
pub fn detect_ordinal_sir_codes(records: &[AuditRecord]) -> Vec<OrdinalSirFinding> {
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
        if numeric.len() < MIN_STRATUM_RECORDS {
            continue;
        }

        let mut below_6 = Vec::new();
        let mut zone_ints = Vec::new();
        let mut other_ge_6 = 0usize;

        for rec in &numeric {
            let v = rec.parsed_val.unwrap();
            if v < DISC_ZONE_MIN_MM as f64 {
                below_6.push(*rec);
            } else if let Some(iv) = is_disc_zone_int(v) {
                zone_ints.push(iv);
            } else {
                other_ge_6 += 1;
            }
        }

        if below_6.len() < MIN_STRATUM_RECORDS || other_ge_6 > 0 {
            continue;
        }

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
        }

        let mut ordinal_rows = Vec::new();
        let mut c1 = 0usize;
        let mut c2 = 0usize;
        let mut c3 = 0usize;
        for rec in &below_6 {
            if rec.censor == Censor::Exact
                && let Some(iv) = rec.parsed_val.and_then(is_integer_value)
            {
                match iv {
                    1 => {
                        c1 += 1;
                        ordinal_rows.push(*rec);
                    }
                    2 => {
                        c2 += 1;
                        ordinal_rows.push(*rec);
                    }
                    3 => {
                        c3 += 1;
                        ordinal_rows.push(*rec);
                    }
                    _ => {}
                }
            }
        }

        let distinct_codes = usize::from(c1 > 0) + usize::from(c2 > 0) + usize::from(c3 > 0);
        let ordinal_fraction_below_6 = ordinal_rows.len() as f64 / below_6.len() as f64;

        // Require `3` (off the 2-fold MIC grid) plus >= 2 distinct codes and
        // >= 90% concentration in exact `{1, 2, 3}` to avoid false alarms on
        // clean 1x MICs (`1, 2`) or Etest (`0.5, 0.75, 1, 1.5, 2, 3, 4`).
        if c3 == 0 || distinct_codes < 2 || ordinal_fraction_below_6 < 0.90 {
            continue;
        }

        let (inferred_mapping, sir_concordance) = evaluate_ordinal_mapping(&ordinal_rows);
        if sir_concordance.is_some_and(|acc| acc < 0.70) {
            continue;
        }

        let mut affected_sample_ids: Vec<String> =
            ordinal_rows.iter().map(|r| r.sample_id.clone()).collect();
        affected_sample_ids.sort();
        affected_sample_ids.dedup();

        findings.push(OrdinalSirFinding {
            group,
            method,
            n_stratum_records: rows.len(),
            n_ordinal_records: ordinal_rows.len(),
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

fn evaluate_ordinal_mapping(rows: &[&AuditRecord]) -> (Option<String>, Option<f64>) {
    let mut labeled = Vec::new();
    for rec in rows {
        if let (Some(iv), Some(call)) = (
            rec.parsed_val.and_then(is_integer_value),
            rec.reported_sir.or(rec.wgs_sir),
        ) {
            labeled.push((iv, call));
        }
    }
    if labeled.len() < 4 {
        return (None, None);
    }
    let asc = labeled
        .iter()
        .filter(|&&(iv, c)| matches!((iv, c), (1, Call::S) | (2, Call::I) | (3, Call::R)))
        .count() as f64
        / labeled.len() as f64;
    let desc = labeled
        .iter()
        .filter(|&&(iv, c)| matches!((iv, c), (1, Call::R) | (2, Call::I) | (3, Call::S)))
        .count() as f64
        / labeled.len() as f64;

    if asc >= desc {
        (Some("1=S,2=I,3=R".to_string()), Some(asc))
    } else {
        (Some("1=R,2=I,3=S".to_string()), Some(desc))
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
/// `>= 32 mg/L`).
pub fn detect_implicit_ceiling(records: &[AuditRecord]) -> Vec<ImplicitCeilingFinding> {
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
        if is_explained_by_scale_shift(&vals) {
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
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EcoffJitterPpvReport {
    pub ecoff_log2: f64,
    pub ecoff_mg_l: f64,
    pub sigma_lab: f64,
    pub n_total: usize,
    pub n_true_resistant: usize,
    pub n_true_susceptible: usize,
    pub n_within_1_dilution: usize,
    /// Exact fraction of isolates with `|mic_log2 - ecoff_log2| <= 1.0`.
    pub fraction_within_1_dilution: f64,
    /// True non-wild-type (`mic_log2 > ecoff_log2`) prevalence.
    pub true_resistance_rate: f64,
    /// Jitter-inflated apparent resistance rate on a single AST test.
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
    /// Single-test positive predictive value (`P(true R | single test > ECOFF)`).
    pub single_test_ppv: Option<f64>,
    /// Dual-test confirmatory PPV (`P(true R | two independent tests > ECOFF)`).
    pub dual_test_ppv: Option<f64>,
    /// Unrounded continuous-boundary (`Y > ecoff_log2`) single-test PPV for reference.
    pub continuous_single_test_ppv: Option<f64>,
    /// True when borderline jitter materially inflates apparent resistance or
    /// degrades single-test PPV (`single_test_ppv < 0.80` or `inflation_ratio >= 1.5`).
    pub high_jitter_risk: bool,
}

/// Analytically compute borderline density within `±1` dilution of `ecoff_log2`,
/// true vs jitter-inflated apparent resistance rate, inflation ratio, and
/// single-test (plus confirmatory dual-test) PPV via the exact Gaussian CDF.
pub fn ecoff_jitter_ppv_audit(
    mic_log2: &[f64],
    ecoff_log2: f64,
    sigma_lab: f64,
) -> EcoffJitterPpvReport {
    let valid: Vec<f64> = mic_log2.iter().copied().filter(|v| v.is_finite()).collect();
    let n_total = valid.len();
    let sigma = if sigma_lab.is_finite() && sigma_lab > 0.0 {
        sigma_lab
    } else {
        0.0
    };
    let ecoff_mg_l = 2.0_f64.powf(ecoff_log2);

    if n_total == 0 {
        return EcoffJitterPpvReport {
            ecoff_log2,
            ecoff_mg_l,
            sigma_lab: sigma,
            n_total: 0,
            n_true_resistant: 0,
            n_true_susceptible: 0,
            n_within_1_dilution: 0,
            fraction_within_1_dilution: 0.0,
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
            high_jitter_risk: false,
        };
    }

    let mut n_true_r = 0usize;
    let mut n_within_1 = 0usize;
    let mut sum_tp = 0.0;
    let mut sum_fp = 0.0;
    let mut sum_tp_dual = 0.0;
    let mut sum_fp_dual = 0.0;
    let mut sum_tp_cont = 0.0;
    let mut sum_fp_cont = 0.0;

    // Continuity-corrected 2-fold dilution threshold (`round(Y) > ecoff_log2`).
    let cut_discrete = ecoff_log2 + 0.5;

    for &x in &valid {
        let is_true_r = x > ecoff_log2 + 1e-9;
        if is_true_r {
            n_true_r += 1;
        }
        if (x - ecoff_log2).abs() <= 1.0 + 1e-9 {
            n_within_1 += 1;
        }

        let (p_disc, p_cont) = if sigma == 0.0 {
            let p = if is_true_r { 1.0 } else { 0.0 };
            (p, p)
        } else {
            let pd = normal_cdf((x - cut_discrete) / sigma);
            let pc = normal_cdf((x - ecoff_log2) / sigma);
            (pd, pc)
        };

        if is_true_r {
            sum_tp += p_disc;
            sum_tp_dual += p_disc * p_disc;
            sum_tp_cont += p_cont;
        } else {
            sum_fp += p_disc;
            sum_fp_dual += p_disc * p_disc;
            sum_fp_cont += p_cont;
        }
    }

    let nf = n_total as f64;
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

    let high_jitter_risk = single_test_ppv.is_some_and(|ppv| ppv < 0.80)
        || inflation_ratio.is_some_and(|ratio| ratio >= 1.50);

    EcoffJitterPpvReport {
        ecoff_log2,
        ecoff_mg_l,
        sigma_lab: sigma,
        n_total,
        n_true_resistant: n_true_r,
        n_true_susceptible: n_true_s,
        n_within_1_dilution: n_within_1,
        fraction_within_1_dilution,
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
        high_jitter_risk,
    }
}

// =========================================================================
// Unified ForensicsReport & Opt-In Harmonization
// =========================================================================

/// Summary counts and clean-cohort verdict inside [`ForensicsReport`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ForensicsSummary {
    pub total_records: usize,
    pub numeric_records: usize,
    pub groups_audited: usize,
    pub strata_audited: usize,
    pub disc_zone_findings: usize,
    pub disc_zone_records: usize,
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
}

/// Complete deterministic MIC forensics audit report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ForensicsReport {
    pub schema: String,
    pub summary: ForensicsSummary,
    pub disc_zones: Vec<DiscZoneFinding>,
    pub scale_multipliers: Vec<ScaleMultiplierFinding>,
    pub ordinal_sir_codes: Vec<OrdinalSirFinding>,
    pub implicit_ceilings: Vec<ImplicitCeilingFinding>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub intermediate_collapse: Option<IntermediateCollapseReport>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ecoff_jitter: Option<EcoffJitterPpvReport>,
}

/// Configuration for running the full forensics audit pipeline.
#[derive(Clone, Debug)]
pub struct AuditConfig {
    pub candidate_scale_factors: Vec<f64>,
    pub ecoff_mg_l: Option<f64>,
    pub sigma_lab: f64,
}

impl Default for AuditConfig {
    fn default() -> Self {
        Self {
            candidate_scale_factors: DEFAULT_SCALE_FACTORS.to_vec(),
            ecoff_mg_l: None,
            sigma_lab: DEFAULT_SIGMA_LAB,
        }
    }
}

/// Run all applicable forensics detectors and produce a deterministic
/// [`ForensicsReport`].
///
/// When `compare_records` is supplied, [`audit_intermediate_collapse`] runs on
/// `(records, compare_records)`. When `cfg.ecoff_mg_l` is supplied,
/// [`ecoff_jitter_ppv_audit`] runs on the harmonized 1x `log2` MICs so
/// quarantined disc zones, ordinal codes, and unscaled concentrations do not
/// distort the ECOFF borderline calculation.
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

    let disc_zones = detect_mislabeled_disc_zones(records);
    let scale_multipliers = detect_scale_multiplier(records, &cfg.candidate_scale_factors);
    let ordinal_sir_codes = detect_ordinal_sir_codes(records);
    let implicit_ceilings = detect_implicit_ceiling(records);
    let intermediate_collapse = compare_records.map(|b| audit_intermediate_collapse(records, b));

    let groups: BTreeSet<&str> = records.iter().map(|r| r.group.trim()).collect();
    let strata: BTreeSet<(String, String)> = records.iter().map(AuditRecord::stratum_key).collect();
    let numeric_records = records
        .iter()
        .filter(|r| r.parsed_val.is_some_and(|v| v > 0.0 && v.is_finite()))
        .count();

    let disc_zone_records: usize = disc_zones.iter().map(|f| f.n_zone_candidate_records).sum();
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
            scale_multiplier_findings: scale_multipliers.len(),
            scale_multiplier_records,
            ordinal_sir_findings: ordinal_sir_codes.len(),
            ordinal_sir_records,
            implicit_ceiling_findings: implicit_ceilings.len(),
            implicit_ceiling_records,
            intermediate_collapse_detected,
            ecoff_high_jitter_risk: None,
            clean: disc_zones.is_empty()
                && scale_multipliers.is_empty()
                && ordinal_sir_codes.is_empty()
                && implicit_ceilings.is_empty()
                && !intermediate_collapse_detected,
        },
        disc_zones,
        scale_multipliers,
        ordinal_sir_codes,
        implicit_ceilings,
        intermediate_collapse,
        ecoff_jitter: None,
    };

    if let Some(ecoff_mg_l) = cfg.ecoff_mg_l {
        let harmonized = harmonize_mic_records(records, &report);
        let mic_log2: Vec<f64> = harmonized
            .iter()
            .filter_map(|h| h.harmonized_val.filter(|v| *v > 0.0 && v.is_finite()))
            .map(f64::log2)
            .collect();
        let ecoff_report = ecoff_jitter_ppv_audit(&mic_log2, ecoff_mg_l.log2(), cfg.sigma_lab);
        report.summary.ecoff_high_jitter_risk = Some(ecoff_report.high_jitter_risk);
        report.ecoff_jitter = Some(ecoff_report);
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

fn format_harmonized_mic_str(val: f64, censor: Censor, inclusive_above: bool) -> String {
    let num = format_mic_number(val);
    match censor {
        Censor::Exact => num,
        Censor::AtMost => format!("<={num}"),
        Censor::Above if inclusive_above => format!(">={num}"),
        Censor::Above => format!(">{num}"),
    }
}

/// Apply the findings in `report` to harmonize `records` deterministically
/// without mutating inputs.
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

    let mut scale_map: BTreeMap<(String, String), f64> = BTreeMap::new();
    for f in &report.scale_multipliers {
        scale_map.insert((f.group.clone(), f.method.clone()), f.detected_factor);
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
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::QuarantinedDiscZone,
                    harmonized_val: None,
                    harmonized_censor: Censor::Exact,
                    harmonized_mic_str: String::new(),
                    harmonized_mic: None,
                    scale_factor_applied: None,
                    note: format!(
                        "quarantined mislabeled disc-diffusion zone ({} mm) in {}/{}",
                        rec.raw_mic_str, group, method
                    ),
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

            if let (Some(&factor), Some(val)) = (
                scale_map.get(&(group.clone(), method.clone())),
                rec.parsed_val,
            ) {
                let rescaled = val / factor;
                let step = rescaled.log2().round() as i32;
                let mic_str = format_harmonized_mic_str(rescaled, rec.censor, false);
                return HarmonizedRecord {
                    original: rec.clone(),
                    action: HarmonizeAction::RescaledMic,
                    harmonized_val: Some(rescaled),
                    harmonized_censor: rec.censor,
                    harmonized_mic_str: mic_str,
                    harmonized_mic: Some(Mic {
                        log2: step,
                        censor: rec.censor,
                    }),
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
                let mic_str = format_harmonized_mic_str(val, Censor::Above, true);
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
        // Verify `<10` -> `<=0.5` (`log2 = -1, AtMost`) and `>320` -> `>16` (`log2 = 4, Above`).
        let first_low = india_harm
            .iter()
            .find(|h| h.original.raw_mic_str == "<10")
            .unwrap();
        assert_eq!(first_low.harmonized_val, Some(0.5));
        assert_eq!(first_low.harmonized_mic_str, "<=0.5");
        assert_eq!(
            first_low.harmonized_mic,
            Some(Mic {
                log2: -1,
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
}
