//! Versioned, SHA-256-pinned external clinical breakpoint tables and exact-mg/L
//! MIC interpretation for opt-in curation (`grm curate --breakpoint-table`).
//!
//! Unlike `crate::curate::parse_mic`, which rounds MICs to integer log2 steps
//! for empirical regression, this module preserves exact `mg/L` values, parses
//! inequality operators strictly without fallbacks, validates `a/b` combination
//! values against explicit `formulation` rules, and separates `Call::I` from
//! Area of Technical Uncertainty (`PublicMicOutcome::Atu`).

use crate::bvbrc::AmrRecord;
use crate::curate::Call;
use crate::drugs::{self, NameKind, Vocabulary};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// Required header columns of a clinical breakpoint TSV file.
pub const REQUIRED_COLUMNS: [&str; 13] = [
    "species",
    "antibiotic",
    "formulation",
    "method",
    "units",
    "indication",
    "s_le_mg_l",
    "r_gt_mg_l",
    "atu_lo_mg_l",
    "atu_hi_mg_l",
    "authority",
    "edition",
    "notes",
];

const RELATIVE_TOLERANCE: f64 = 1e-6;

/// Provenance pinned into `qc.json` when `grm curate --breakpoint-table` runs.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BreakpointTableMeta {
    pub authority: String,
    pub edition: String,
    pub sha256: String,
    pub entries: usize,
}

/// How a breakpoint row expects quantitative MIC values to be formulated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Formulation {
    /// Single-agent MIC only; `a/b` combination pairs fail closed.
    Single,
    /// Combination tested at fixed `first:second` ratio (e.g. `ratio:1:19`).
    Ratio { first: f64, second: f64 },
    /// Combination with fixed second-component concentration (e.g. `fixed_second:2`).
    FixedSecond { second_mg_l: f64 },
    /// Explicit opt-in to interpret the first component of `a/b` (or scalar `a`).
    FirstComponent,
}

impl Formulation {
    fn parse(raw: &str) -> Result<Self> {
        let s = raw.trim().to_ascii_lowercase();
        if s == "single" {
            return Ok(Formulation::Single);
        }
        if s == "first_component" {
            return Ok(Formulation::FirstComponent);
        }
        if let Some(rest) = s.strip_prefix("ratio:") {
            let parts: Vec<&str> = rest.split(':').collect();
            ensure!(parts.len() == 2, "invalid ratio formulation {raw:?}");
            let first = parse_strict_positive_f64(parts[0])?;
            let second = parse_strict_positive_f64(parts[1])?;
            return Ok(Formulation::Ratio { first, second });
        }
        if let Some(rest) = s.strip_prefix("fixed_second:") {
            let second_mg_l = parse_strict_positive_f64(rest)?;
            return Ok(Formulation::FixedSecond { second_mg_l });
        }
        bail!("unsupported formulation {raw:?}");
    }

    /// Extracts the exact `mg/L` concentration for threshold comparison,
    /// returning `None` (fail closed) if the measurement shape or ratio fails.
    pub fn extract_mg_l(self, value: ExactMicValue) -> Option<f64> {
        match (self, value) {
            (Formulation::Single, ExactMicValue::Single(v)) => Some(v),
            (Formulation::Ratio { first, second }, ExactMicValue::Pair(a, b)) => {
                let (lhs, rhs) = (a * second, b * first);
                (lhs.is_finite()
                    && rhs.is_finite()
                    && (lhs - rhs).abs() <= RELATIVE_TOLERANCE * lhs.abs().max(rhs.abs()))
                .then_some(a)
            }
            (Formulation::FixedSecond { second_mg_l }, ExactMicValue::Pair(a, b)) => {
                ((b - second_mg_l).abs() <= RELATIVE_TOLERANCE * b.abs().max(second_mg_l.abs()))
                    .then_some(a)
            }
            (Formulation::FirstComponent, ExactMicValue::Pair(a, _) | ExactMicValue::Single(a)) => {
                Some(a)
            }
            _ => None,
        }
    }
}

/// Laboratory MIC method declared on a breakpoint table row.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum BreakpointMethod {
    Mic,
    BrothDilution,
    AgarDilution,
    GradientStrip,
}

impl BreakpointMethod {
    fn parse(raw: &str) -> Result<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "mic" => Ok(BreakpointMethod::Mic),
            "broth_dilution" => Ok(BreakpointMethod::BrothDilution),
            "agar_dilution" => Ok(BreakpointMethod::AgarDilution),
            "gradient_strip" => Ok(BreakpointMethod::GradientStrip),
            _ => bail!("unsupported breakpoint method {raw:?}"),
        }
    }
}

/// One validated row of a clinical breakpoint TSV table.
#[derive(Clone, Debug, PartialEq)]
pub struct BreakpointEntry {
    pub species: String,
    pub antibiotic: String,
    pub formulation: Formulation,
    pub method: BreakpointMethod,
    /// Canonical concentration unit (`"mg/L"`, normalized from `"mg/L"` or `"ug/mL"`).
    pub units: String,
    pub indication: String,
    pub s_le_mg_l: f64,
    pub r_gt_mg_l: f64,
    pub atu_lo_mg_l: Option<f64>,
    pub atu_hi_mg_l: Option<f64>,
    pub authority: String,
    pub edition: String,
    pub notes: String,
}

/// Exact inequality operator parsed from a raw MIC record.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MicOp {
    Exact,
    AtMost,
    Below,
    Above,
    AtLeast,
}

impl MicOp {
    fn is_left_censor(self) -> bool {
        matches!(self, MicOp::AtMost | MicOp::Below)
    }

    fn is_right_censor(self) -> bool {
        matches!(self, MicOp::Above | MicOp::AtLeast)
    }
}

/// Exact numeric concentration in `mg/L` before any log2 rounding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExactMicValue {
    Single(f64),
    Pair(f64, f64),
}

/// Exact parsed MIC measurement in `mg/L`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExactMic {
    pub op: MicOp,
    pub value: ExactMicValue,
}

/// Outcome of interpreting one measurement or one consolidated `(genome, drug)`
/// pair against a pinned clinical breakpoint table.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PublicMicOutcome {
    S,
    R,
    I,
    Atu,
    AmbiguousCensor,
    UnsupportedMeasurement,
    Conflict,
    NoEntry,
}

impl PublicMicOutcome {
    /// Unambiguous clinical category (`S`, `R`, or `I`). `Atu` and unresolved
    /// outcomes return `None`.
    pub fn call(self) -> Option<Call> {
        match self {
            PublicMicOutcome::S => Some(Call::S),
            PublicMicOutcome::R => Some(Call::R),
            PublicMicOutcome::I => Some(Call::I),
            _ => None,
        }
    }

    /// `Some(true)` for ATU, `Some(false)` for unambiguous `S`/`R`/`I`, and
    /// `None` when ATU overlap was not resolved.
    pub fn is_atu(self) -> Option<bool> {
        match self {
            PublicMicOutcome::Atu => Some(true),
            PublicMicOutcome::S | PublicMicOutcome::R | PublicMicOutcome::I => Some(false),
            _ => None,
        }
    }

    /// Stable machine-readable label recorded in `Phenotype.public_mic_status`.
    pub fn status(self) -> &'static str {
        match self {
            PublicMicOutcome::S => "s",
            PublicMicOutcome::R => "r",
            PublicMicOutcome::I => "i",
            PublicMicOutcome::Atu => "atu",
            PublicMicOutcome::AmbiguousCensor => "ambiguous_censor",
            PublicMicOutcome::UnsupportedMeasurement => "unsupported_measurement",
            PublicMicOutcome::Conflict => "conflict",
            PublicMicOutcome::NoEntry => "no_entry",
        }
    }
}

/// Validated, SHA-256-pinned external clinical breakpoint table.
#[derive(Clone, Debug)]
pub struct BreakpointTable {
    meta: BreakpointTableMeta,
    entries: Vec<BreakpointEntry>,
    by_pair: BTreeMap<(String, String), Vec<usize>>,
}

impl BreakpointTable {
    /// Reads and validates a breakpoint TSV file, hashing exact raw file bytes.
    pub fn from_file(path: &Path) -> Result<Self> {
        let bytes = std::fs::read(path)
            .with_context(|| format!("failed to read breakpoint table {}", path.display()))?;
        Self::from_bytes(&bytes)
            .with_context(|| format!("invalid breakpoint table {}", path.display()))
    }

    /// Validates raw TSV bytes and pins their exact SHA-256 hex digest.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let sha256 = sha256_hex(bytes);
        let text = std::str::from_utf8(bytes).context("breakpoint table must be valid UTF-8")?;
        let mut lines = text.lines();
        let header_line = lines
            .next()
            .context("breakpoint table is empty (missing header row)")?
            .trim_end_matches('\r');
        let header: Vec<&str> = header_line.split('\t').collect();
        let col_index = validate_header(&header)?;

        let mut entries = Vec::new();
        let mut seen_keys: BTreeSet<(String, String, BreakpointMethod, String)> = BTreeSet::new();
        let mut by_pair: BTreeMap<(String, String), Vec<usize>> = BTreeMap::new();
        let (mut table_authority, mut table_edition): (Option<String>, Option<String>) =
            (None, None);

        for (idx, raw_line) in lines.enumerate() {
            let line_no = idx + 2;
            let line = raw_line.trim_end_matches('\r');
            ensure!(!line.is_empty(), "line {line_no}: empty row is not allowed");
            let cols: Vec<&str> = line.split('\t').collect();
            ensure!(
                cols.len() == header.len(),
                "line {line_no}: expected {} columns, got {}",
                header.len(),
                cols.len()
            );
            let field = |name: &str| cols[col_index[name]].trim();
            let req = |name: &str| -> Result<&str> {
                let v = field(name);
                ensure!(!v.is_empty(), "line {line_no}: {name} is empty");
                Ok(v)
            };

            let (species, antibiotic, indication) =
                (req("species")?, req("antibiotic")?, req("indication")?);
            let formulation = Formulation::parse(field("formulation"))
                .with_context(|| format!("line {line_no}"))?;
            let method = BreakpointMethod::parse(field("method"))
                .with_context(|| format!("line {line_no}"))?;
            let units = normalize_units(field("units"))
                .with_context(|| format!("line {line_no}: units {:?}", field("units")))?;
            let s_le_mg_l = parse_strict_positive_f64(field("s_le_mg_l"))
                .with_context(|| format!("line {line_no}: s_le_mg_l"))?;
            let r_gt_mg_l = parse_strict_positive_f64(field("r_gt_mg_l"))
                .with_context(|| format!("line {line_no}: r_gt_mg_l"))?;
            ensure!(
                s_le_mg_l <= r_gt_mg_l,
                "line {line_no}: s_le_mg_l ({s_le_mg_l}) > r_gt_mg_l ({r_gt_mg_l})"
            );
            let (atu_lo_mg_l, atu_hi_mg_l) =
                parse_atu_bounds(field("atu_lo_mg_l"), field("atu_hi_mg_l"), line_no)?;
            let (authority, edition) = (req("authority")?, req("edition")?);
            ensure_consistent(&mut table_authority, authority, "authority", line_no)?;
            ensure_consistent(&mut table_edition, edition, "edition", line_no)?;

            let (sp_k, ab_k) = (
                species.to_ascii_lowercase(),
                canonical_antibiotic_key(antibiotic),
            );
            let key = (
                sp_k.clone(),
                ab_k.clone(),
                method,
                indication.to_ascii_lowercase(),
            );
            ensure!(
                seen_keys.insert(key),
                "line {line_no}: duplicate breakpoint key ({species:?}, {antibiotic:?}, {:?}, {indication:?})",
                field("method")
            );

            by_pair.entry((sp_k, ab_k)).or_default().push(entries.len());
            entries.push(BreakpointEntry {
                species: species.to_string(),
                antibiotic: antibiotic.to_string(),
                formulation,
                method,
                units: units.to_string(),
                indication: indication.to_string(),
                s_le_mg_l,
                r_gt_mg_l,
                atu_lo_mg_l,
                atu_hi_mg_l,
                authority: authority.to_string(),
                edition: edition.to_string(),
                notes: field("notes").to_string(),
            });
        }

        ensure!(!entries.is_empty(), "breakpoint table has no data rows");
        let meta = BreakpointTableMeta {
            authority: table_authority.expect("non-empty entries set authority"),
            edition: table_edition.expect("non-empty entries set edition"),
            sha256,
            entries: entries.len(),
        };
        Ok(BreakpointTable {
            meta,
            entries,
            by_pair,
        })
    }

    pub fn meta(&self) -> BreakpointTableMeta {
        self.meta.clone()
    }

    pub fn entries(&self) -> &[BreakpointEntry] {
        &self.entries
    }

    /// Evaluates one raw `AmrRecord` against this table. Returns `None` if the
    /// record carries no quantitative measurement text at all.
    pub fn interpret_record(
        &self,
        species: &str,
        antibiotic: &str,
        record: &AmrRecord,
    ) -> Option<(PublicMicOutcome, Option<MicOp>)> {
        non_empty(record.measurement_value.as_deref())
            .or_else(|| non_empty(record.measurement.as_deref()))?;

        let key = (
            species.trim().to_ascii_lowercase(),
            canonical_antibiotic_key(antibiotic),
        );
        let Some(indices) = self.by_pair.get(&key) else {
            return Some((PublicMicOutcome::NoEntry, None));
        };

        let method = classify_record_method(record);
        if method == RecordMicMethod::DiskOrUnsupported {
            return Some((PublicMicOutcome::UnsupportedMeasurement, None));
        }
        let Some(mic) = parse_record_mic_exact(record) else {
            return Some((PublicMicOutcome::UnsupportedMeasurement, None));
        };

        let candidates =
            match resolve_method_entries(indices.iter().map(|&i| &self.entries[i]), method) {
                MethodLookup::Matches(v) => v,
                MethodLookup::NoEntry => return Some((PublicMicOutcome::NoEntry, Some(mic.op))),
                MethodLookup::Ambiguous => {
                    return Some((PublicMicOutcome::UnsupportedMeasurement, Some(mic.op)));
                }
            };
        // BV-BRC lacks clinical indication; multiple matching indications fail closed.
        if candidates.len() != 1 {
            return Some((PublicMicOutcome::UnsupportedMeasurement, Some(mic.op)));
        }
        Some((
            interpret_public_breakpoint(mic, candidates[0]),
            Some(mic.op),
        ))
    }

    /// Consolidates every raw measurement record for one `(genome_id, antibiotic)`
    /// pair. Returns `None` if no record carries a measurement. Any discordant
    /// outcomes (including mixed `NoEntry` and matched records) or opposing
    /// censor directions resolve to `Conflict`.
    pub fn interpret_pair(
        &self,
        species: &str,
        antibiotic: &str,
        records: &[&AmrRecord],
    ) -> Option<PublicMicOutcome> {
        let mut outcomes: BTreeSet<PublicMicOutcome> = BTreeSet::new();
        let (mut has_left_censor, mut has_right_censor) = (false, false);

        for record in records {
            let Some((outcome, op)) = self.interpret_record(species, antibiotic, record) else {
                continue;
            };
            if let Some(op) = op {
                has_left_censor |= op.is_left_censor();
                has_right_censor |= op.is_right_censor();
            }
            outcomes.insert(outcome);
        }

        if outcomes.is_empty() {
            return None;
        }
        if (has_left_censor && has_right_censor) || outcomes.len() > 1 {
            return Some(PublicMicOutcome::Conflict);
        }
        outcomes.into_iter().next()
    }
}

/// Parses an exact MIC measurement in `mg/L` without log2 rounding or silent
/// fallbacks. Accepts only `mg/L`, `ug/mL`, and UTF-8 micro-sign equivalents
/// (`1 ug/mL == 1 mg/L`), parses `""` / `"="` / `"=="`, `"<="`, `"<"`, `">"`,
/// `">="` strictly, fails closed on unrecognized or conflicting signs, and
/// keeps `a/b` pairs distinct.
pub fn parse_mic_exact(
    raw_value: Option<&str>,
    raw_sign: Option<&str>,
    raw_units: Option<&str>,
) -> Option<ExactMic> {
    normalize_units(raw_units?).ok()?;
    let (val_prefix, number_part) = split_leading_operator(non_empty(raw_value)?);
    let val_op = if val_prefix.is_empty() {
        None
    } else {
        Some(parse_nonempty_op(val_prefix)?)
    };
    let sign_op = match raw_sign.map(str::trim) {
        None | Some("") => None,
        Some(s) => Some(parse_nonempty_op(s)?),
    };
    let op = match (sign_op, val_op) {
        (None, None) => MicOp::Exact,
        (Some(a), None) | (None, Some(a)) => a,
        (Some(a), Some(b)) if a == b => a,
        (Some(_), Some(_)) => return None,
    };

    let value = parse_mic_value(number_part)?;
    Some(ExactMic { op, value })
}

/// Parses an exact MIC measurement from an `AmrRecord`, rejecting disk
/// diffusion / Kirby-Bauer / agar-diffusion records (except E-test gradient
/// strips) and failing closed if `measurement` carries an unrecognized or
/// conflicting operator or a value that disagrees with `measurement_value`.
pub fn parse_record_mic_exact(record: &AmrRecord) -> Option<ExactMic> {
    if classify_record_method(record) == RecordMicMethod::DiskOrUnsupported {
        return None;
    }
    let mv = non_empty(record.measurement_value.as_deref());
    let meas = non_empty(record.measurement.as_deref());
    let raw_value = mv.or(meas)?;
    let parsed = parse_mic_exact(
        Some(raw_value),
        record.measurement_sign.as_deref(),
        record.measurement_unit.as_deref(),
    )?;
    if let (Some(_), Some(m_str)) = (mv, meas) {
        let (m_prefix, m_num) = split_leading_operator(m_str);
        if !m_prefix.is_empty() {
            let m_op = parse_nonempty_op(m_prefix)?;
            if m_op != parsed.op {
                return None;
            }
        }
        let m_val = parse_mic_value(m_num)?;
        if !exact_values_match(parsed.value, m_val) {
            return None;
        }
    }
    Some(parsed)
}

fn parse_mic_value(raw: &str) -> Option<ExactMicValue> {
    let number = raw.trim();
    if number.is_empty() {
        return None;
    }
    if number.contains('/') {
        let mut parts = number.split('/');
        let first = parse_strict_positive_f64(parts.next()?.trim()).ok()?;
        let second = parse_strict_positive_f64(parts.next()?.trim()).ok()?;
        if parts.next().is_some() {
            return None;
        }
        Some(ExactMicValue::Pair(first, second))
    } else {
        Some(ExactMicValue::Single(
            parse_strict_positive_f64(number).ok()?,
        ))
    }
}

fn approx_eq_pos(x: f64, y: f64) -> bool {
    x.is_finite() && y.is_finite() && (x - y).abs() <= RELATIVE_TOLERANCE * x.abs().max(y.abs())
}

fn exact_values_match(a: ExactMicValue, b: ExactMicValue) -> bool {
    match (a, b) {
        (ExactMicValue::Single(x), ExactMicValue::Single(y)) => approx_eq_pos(x, y),
        (ExactMicValue::Pair(x1, x2), ExactMicValue::Pair(y1, y2)) => {
            approx_eq_pos(x1, y1) && approx_eq_pos(x2, y2)
        }
        _ => false,
    }
}

/// Strict two-bound clinical breakpoint interpreter over exact `mg/L` values.
pub fn interpret_public_breakpoint(mic: ExactMic, entry: &BreakpointEntry) -> PublicMicOutcome {
    let Some(v) = entry.formulation.extract_mg_l(mic.value) else {
        return PublicMicOutcome::UnsupportedMeasurement;
    };
    if let (Some(lo), Some(hi)) = (entry.atu_lo_mg_l, entry.atu_hi_mg_l) {
        let overlaps_atu = match mic.op {
            MicOp::Exact => v >= lo && v <= hi,
            MicOp::AtMost => v >= lo,
            MicOp::Below => v > lo,
            MicOp::Above => v < hi,
            MicOp::AtLeast => v <= hi,
        };
        if overlaps_atu {
            return PublicMicOutcome::Atu;
        }
    }
    match mic.op {
        MicOp::Exact if v <= entry.s_le_mg_l => PublicMicOutcome::S,
        MicOp::Exact if v > entry.r_gt_mg_l => PublicMicOutcome::R,
        MicOp::Exact => PublicMicOutcome::I,
        MicOp::AtMost | MicOp::Below if v <= entry.s_le_mg_l => PublicMicOutcome::S,
        MicOp::Above if v >= entry.r_gt_mg_l => PublicMicOutcome::R,
        MicOp::AtLeast if v > entry.r_gt_mg_l => PublicMicOutcome::R,
        MicOp::AtMost | MicOp::Below | MicOp::Above | MicOp::AtLeast => {
            PublicMicOutcome::AmbiguousCensor
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum RecordMicMethod {
    DiskOrUnsupported,
    BrothDilution,
    AgarDilution,
    GradientStrip,
    GenericMic,
    Unspecified,
}

fn classify_record_method(record: &AmrRecord) -> RecordMicMethod {
    let method = record
        .laboratory_typing_method
        .as_deref()
        .unwrap_or("")
        .trim()
        .to_ascii_lowercase();
    let platform = record
        .laboratory_typing_platform
        .as_deref()
        .unwrap_or("")
        .trim()
        .to_ascii_lowercase();
    if platform.contains("disk") || platform.contains("disc") || platform.contains("kirby") {
        return RecordMicMethod::DiskOrUnsupported;
    }
    if platform.contains("e-test")
        || platform.contains("etest")
        || method.contains("gradient")
        || method.contains("e-test")
        || method.contains("etest")
    {
        return RecordMicMethod::GradientStrip;
    }
    if method.contains("disk")
        || method.contains("disc")
        || method.contains("kirby")
        || method.contains("diffusion")
    {
        return RecordMicMethod::DiskOrUnsupported;
    }
    match (method.contains("broth"), method.contains("agar")) {
        (true, true) => RecordMicMethod::GenericMic,
        (true, false) => RecordMicMethod::BrothDilution,
        (false, true) => RecordMicMethod::AgarDilution,
        (false, false) if method.is_empty() => RecordMicMethod::Unspecified,
        (false, false) => RecordMicMethod::GenericMic,
    }
}

enum MethodLookup<'a> {
    Matches(Vec<&'a BreakpointEntry>),
    NoEntry,
    Ambiguous,
}

fn resolve_method_entries<'a>(
    entries: impl Iterator<Item = &'a BreakpointEntry>,
    method: RecordMicMethod,
) -> MethodLookup<'a> {
    let all: Vec<&'a BreakpointEntry> = entries.collect();
    let generic: Vec<_> = all
        .iter()
        .copied()
        .filter(|e| e.method == BreakpointMethod::Mic)
        .collect();
    let target = match method {
        RecordMicMethod::BrothDilution => Some(BreakpointMethod::BrothDilution),
        RecordMicMethod::AgarDilution => Some(BreakpointMethod::AgarDilution),
        RecordMicMethod::GradientStrip => Some(BreakpointMethod::GradientStrip),
        RecordMicMethod::GenericMic | RecordMicMethod::Unspecified => None,
        RecordMicMethod::DiskOrUnsupported => return MethodLookup::Ambiguous,
    };
    if let Some(target) = target {
        let mut combined: Vec<_> = all.iter().copied().filter(|e| e.method == target).collect();
        let covered: BTreeSet<String> = combined
            .iter()
            .map(|e| e.indication.to_ascii_lowercase())
            .collect();
        combined.extend(
            generic
                .into_iter()
                .filter(|e| !covered.contains(&e.indication.to_ascii_lowercase())),
        );
        return if combined.is_empty() {
            MethodLookup::NoEntry
        } else {
            MethodLookup::Matches(combined)
        };
    }
    if all.iter().any(|e| e.method != BreakpointMethod::Mic) {
        MethodLookup::Ambiguous
    } else if generic.is_empty() {
        MethodLookup::NoEntry
    } else {
        MethodLookup::Matches(generic)
    }
}

fn validate_header<'a>(header: &[&'a str]) -> Result<BTreeMap<&'a str, usize>> {
    let required: BTreeSet<&str> = REQUIRED_COLUMNS.into_iter().collect();
    let mut index: BTreeMap<&'a str, usize> = BTreeMap::new();
    for (i, &col) in header.iter().enumerate() {
        ensure!(required.contains(col), "unknown column {col:?}");
        ensure!(index.insert(col, i).is_none(), "duplicate column {col:?}");
    }
    for col in REQUIRED_COLUMNS {
        ensure!(index.contains_key(col), "missing required column {col:?}");
    }
    Ok(index)
}

fn ensure_consistent(
    slot: &mut Option<String>,
    val: &str,
    label: &str,
    line_no: usize,
) -> Result<()> {
    match slot {
        None => *slot = Some(val.to_string()),
        Some(prev) => ensure!(
            prev == val,
            "line {line_no}: {label} {val:?} disagrees with {prev:?}"
        ),
    }
    Ok(())
}

/// Normalizes MIC units to canonical `"mg/L"` (`1 ug/mL == 1 mg/L`), accepting
/// ASCII `"mg/L"` / `"ug/mL"` and UTF-8 micro-sign `"µg/mL"` / `"μg/mL"`.
fn normalize_units(raw: &str) -> Result<&'static str> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "mg/l" | "ug/ml" | "\u{00b5}g/ml" | "\u{03bc}g/ml" => Ok("mg/L"),
        _ => bail!("expected mg/L or ug/mL"),
    }
}

fn parse_strict_positive_f64(raw: &str) -> Result<f64> {
    let s = raw.trim();
    ensure!(
        !s.is_empty() && !s.starts_with(['+', '-']),
        "invalid numeric value {raw:?}"
    );
    let value: f64 = s
        .parse()
        .with_context(|| format!("invalid float {raw:?}"))?;
    ensure!(
        value.is_finite() && value > 0.0,
        "expected finite positive float, got {raw:?}"
    );
    Ok(value)
}

fn parse_atu_bounds(
    lo_raw: &str,
    hi_raw: &str,
    line_no: usize,
) -> Result<(Option<f64>, Option<f64>)> {
    match (lo_raw.is_empty(), hi_raw.is_empty()) {
        (true, true) => Ok((None, None)),
        (false, false) => {
            let lo = parse_strict_positive_f64(lo_raw)
                .with_context(|| format!("line {line_no}: atu_lo_mg_l"))?;
            let hi = parse_strict_positive_f64(hi_raw)
                .with_context(|| format!("line {line_no}: atu_hi_mg_l"))?;
            ensure!(
                lo <= hi,
                "line {line_no}: atu_lo_mg_l ({lo}) > atu_hi_mg_l ({hi})"
            );
            Ok((Some(lo), Some(hi)))
        }
        _ => bail!("line {line_no}: atu_lo_mg_l and atu_hi_mg_l must both be blank or both set"),
    }
}

fn split_leading_operator(raw: &str) -> (&str, &str) {
    let trimmed = raw.trim();
    let idx = trimmed
        .find(|c: char| c.is_ascii_digit() || c == '.')
        .unwrap_or(trimmed.len());
    (trimmed[..idx].trim(), trimmed[idx..].trim())
}

fn parse_nonempty_op(raw: &str) -> Option<MicOp> {
    match raw {
        "=" | "==" => Some(MicOp::Exact),
        "<=" => Some(MicOp::AtMost),
        "<" => Some(MicOp::Below),
        ">" => Some(MicOp::Above),
        ">=" => Some(MicOp::AtLeast),
        _ => None,
    }
}

/// Canonicalizes exact GRM antibiotic names (including combination component
/// ordering and built-in spelling overrides) without edit-distance guessing.
fn canonical_antibiotic_key(raw: &str) -> String {
    let trimmed = raw.trim();
    let res = drugs::resolve(trimmed, &Vocabulary::default());
    if res.kind == NameKind::Drug
        && !res.components.is_empty()
        && res
            .components
            .iter()
            .all(|c| !c.source.starts_with("grm:edit-distance-"))
    {
        res.canonical
    } else {
        trimmed.to_ascii_lowercase()
    }
}

fn non_empty(s: Option<&str>) -> Option<&str> {
    s.map(str::trim).filter(|v| !v.is_empty())
}

fn sha256_hex(bytes: &[u8]) -> String {
    ring::digest::digest(&ring::digest::SHA256, bytes)
        .as_ref()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\tnotes";

    fn tsv(rows: &[&str]) -> String {
        let mut out = String::from(HEADER);
        for row in rows {
            out.push('\n');
            out.push_str(row);
        }
        out.push('\n');
        out
    }

    fn synth_entry(
        s_le_mg_l: f64,
        r_gt_mg_l: f64,
        atu: Option<(f64, f64)>,
        formulation: Formulation,
    ) -> BreakpointEntry {
        BreakpointEntry {
            species: "Escherichia coli".into(),
            antibiotic: "meropenem".into(),
            formulation,
            method: BreakpointMethod::Mic,
            units: "mg/L".into(),
            indication: "systemic".into(),
            s_le_mg_l,
            r_gt_mg_l,
            atu_lo_mg_l: atu.map(|(lo, _)| lo),
            atu_hi_mg_l: atu.map(|(_, hi)| hi),
            authority: "SYNTHETIC".into(),
            edition: "test-v1".into(),
            notes: String::new(),
        }
    }

    fn amr_rec(
        value: Option<&str>,
        sign: Option<&str>,
        unit: Option<&str>,
        method: Option<&str>,
    ) -> AmrRecord {
        AmrRecord {
            genome_id: "562.1".into(),
            antibiotic: "meropenem".into(),
            measurement_value: value.map(Into::into),
            measurement_sign: sign.map(Into::into),
            measurement_unit: unit.map(Into::into),
            laboratory_typing_method: method.map(Into::into),
            ..Default::default()
        }
    }

    #[test]
    fn exact_mg_l_precision_preserves_etest_half_dilutions() {
        let mic = parse_mic_exact(Some("1.5"), None, Some("mg/L")).unwrap();
        assert_eq!(
            mic,
            ExactMic {
                op: MicOp::Exact,
                value: ExactMicValue::Single(1.5),
            }
        );

        let two_bound = synth_entry(1.0, 2.0, None, Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(mic, &two_bound),
            PublicMicOutcome::I
        );

        let tight_bound = synth_entry(1.0, 1.0, None, Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(mic, &tight_bound),
            PublicMicOutcome::R
        );

        let m019 = parse_mic_exact(Some("0.19"), Some("="), Some("ug/mL")).unwrap();
        let bp019 = synth_entry(0.125, 0.25, None, Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(m019, &bp019),
            PublicMicOutcome::I
        );

        let m0094 = parse_mic_exact(Some("0.094"), None, Some("mg/L")).unwrap();
        let bp0094 = synth_entry(0.06, 0.125, None, Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(m0094, &bp0094),
            PublicMicOutcome::I
        );
    }

    #[test]
    fn all_five_inequality_operators_and_ambiguous_censoring() {
        let bp = synth_entry(1.0, 2.0, None, Formulation::Single);

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("1.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("1.5"), Some("="), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::I
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("2.0"), Some("=="), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::I
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("2.5"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::R
        );

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<=1.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("2.0"), Some("<="), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<1.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("1.5"), Some("<"), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">2.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::R
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("1.0"), Some(">"), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">=4.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::R
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("2.0"), Some(">="), Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );
    }

    #[test]
    fn atu_overlap_is_isolated_and_strictly_distinct_from_intermediate() {
        let bp = synth_entry(2.0, 8.0, Some((4.0, 4.0)), Formulation::Single);

        let i_out = interpret_public_breakpoint(
            parse_mic_exact(Some("3.0"), None, Some("mg/L")).unwrap(),
            &bp,
        );
        assert_eq!(i_out, PublicMicOutcome::I);
        assert_eq!(i_out.call(), Some(Call::I));
        assert_eq!(i_out.is_atu(), Some(false));

        let atu_exact = interpret_public_breakpoint(
            parse_mic_exact(Some("4.0"), None, Some("mg/L")).unwrap(),
            &bp,
        );
        assert_eq!(atu_exact, PublicMicOutcome::Atu);
        assert_eq!(atu_exact.call(), None);
        assert_eq!(atu_exact.is_atu(), Some(true));

        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<=4.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::Atu
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<4.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<=2.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">=4.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::Atu
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">4.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::AmbiguousCensor
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">8.0"), None, Some("mg/L")).unwrap(),
                &bp
            ),
            PublicMicOutcome::R
        );

        let bp_edge = synth_entry(4.0, 4.0, Some((4.0, 4.0)), Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<=4.0"), None, Some("mg/L")).unwrap(),
                &bp_edge
            ),
            PublicMicOutcome::Atu
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("<4.0"), None, Some("mg/L")).unwrap(),
                &bp_edge
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">4.0"), None, Some("mg/L")).unwrap(),
                &bp_edge
            ),
            PublicMicOutcome::R
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some(">=4.0"), None, Some("mg/L")).unwrap(),
                &bp_edge
            ),
            PublicMicOutcome::Atu
        );
    }

    #[test]
    fn combination_drugs_require_matching_formulation_rule() {
        let pair_mic = parse_mic_exact(Some("2/38"), None, Some("mg/L")).unwrap();
        assert_eq!(
            pair_mic,
            ExactMic {
                op: MicOp::Exact,
                value: ExactMicValue::Pair(2.0, 38.0),
            }
        );

        let single_bp = synth_entry(2.0, 4.0, None, Formulation::Single);
        assert_eq!(
            interpret_public_breakpoint(pair_mic, &single_bp),
            PublicMicOutcome::UnsupportedMeasurement
        );

        let ratio_bp = synth_entry(
            2.0,
            4.0,
            None,
            Formulation::Ratio {
                first: 1.0,
                second: 19.0,
            },
        );
        assert_eq!(
            interpret_public_breakpoint(pair_mic, &ratio_bp),
            PublicMicOutcome::S
        );
        let high_pair = parse_mic_exact(Some(">4/76"), None, Some("mg/L")).unwrap();
        assert_eq!(
            interpret_public_breakpoint(high_pair, &ratio_bp),
            PublicMicOutcome::R
        );
        let wrong_ratio = parse_mic_exact(Some("2/40"), None, Some("mg/L")).unwrap();
        assert_eq!(
            interpret_public_breakpoint(wrong_ratio, &ratio_bp),
            PublicMicOutcome::UnsupportedMeasurement
        );
        let scalar = parse_mic_exact(Some("2"), None, Some("mg/L")).unwrap();
        assert_eq!(
            interpret_public_breakpoint(scalar, &ratio_bp),
            PublicMicOutcome::UnsupportedMeasurement
        );

        let fixed_bp = synth_entry(
            8.0,
            8.0,
            None,
            Formulation::FixedSecond { second_mg_l: 2.0 },
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("8/2"), None, Some("mg/L")).unwrap(),
                &fixed_bp
            ),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("16/2"), None, Some("mg/L")).unwrap(),
                &fixed_bp
            ),
            PublicMicOutcome::R
        );
        assert_eq!(
            interpret_public_breakpoint(
                parse_mic_exact(Some("8/4"), None, Some("mg/L")).unwrap(),
                &fixed_bp
            ),
            PublicMicOutcome::UnsupportedMeasurement
        );

        let first_bp = synth_entry(2.0, 4.0, None, Formulation::FirstComponent);
        assert_eq!(
            interpret_public_breakpoint(pair_mic, &first_bp),
            PublicMicOutcome::S
        );
        assert_eq!(
            interpret_public_breakpoint(scalar, &first_bp),
            PublicMicOutcome::S
        );
    }

    #[test]
    fn parser_fails_closed_on_bad_units_signs_and_conflicting_signs() {
        assert_eq!(parse_mic_exact(Some("2"), None, None), None);
        assert_eq!(parse_mic_exact(Some("28"), None, Some("mm")), None);
        assert_eq!(parse_mic_exact(Some("2"), None, Some("%")), None);
        assert_eq!(parse_mic_exact(Some("2"), None, Some("")), None);

        assert!(parse_mic_exact(Some("2"), None, Some(" MG/L ")).is_some());
        assert!(parse_mic_exact(Some("2"), None, Some("ug/mL")).is_some());

        assert_eq!(parse_mic_exact(Some("~4"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("4"), Some("~"), Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("!=4"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("4"), Some("!="), Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("=<4"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("-4"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("+4"), None, Some("mg/L")), None);

        assert_eq!(parse_mic_exact(Some(">4"), Some("<="), Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("<=4"), Some("<"), Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("<=4"), Some("="), Some("mg/L")), None);

        assert_eq!(
            parse_mic_exact(Some("<=4"), Some("<="), Some("mg/L")),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(4.0),
            })
        );

        assert_eq!(parse_mic_exact(Some("0"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("1/2/3"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("2/-38"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("NaN"), None, Some("mg/L")), None);
        assert_eq!(parse_mic_exact(Some("inf"), None, Some("mg/L")), None);
    }

    #[test]
    fn tsv_validation_pins_sha256_and_refuses_schema_or_bound_errors() {
        let valid = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\tnote",
            "Escherichia coli\ttrimethoprim/sulfamethoxazole\tratio:1:19\tmic\tug/mL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(valid.as_bytes()).unwrap();
        let meta = table.meta();
        assert_eq!(meta.authority, "SYNTHETIC");
        assert_eq!(meta.edition, "v1");
        assert_eq!(meta.entries, 2);
        assert_eq!(meta.sha256, sha256_hex(valid.as_bytes()));
        assert_eq!(table.entries()[1].units, "mg/L");

        let dup = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "escherichia coli\tMEROPENEM\tsingle\tmic\tmg/L\tSYSTEMIC\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(dup.as_bytes()).is_err());

        for bad_row in [
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t8\t2\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t0\t2\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t4\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t8\t4\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tmic\tmm\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tdisk\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tunknown\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ] {
            let text = tsv(&[bad_row]);
            assert!(
                BreakpointTable::from_bytes(text.as_bytes()).is_err(),
                "expected refusal for row: {bad_row}"
            );
        }

        let extra_col = format!(
            "{HEADER}\textra\nEscherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t\tx\n"
        );
        assert!(BreakpointTable::from_bytes(extra_col.as_bytes()).is_err());

        let missing_col = "species\tantibiotic\ts_le_mg_l\nEscherichia coli\tmeropenem\t2\n";
        assert!(BreakpointTable::from_bytes(missing_col.as_bytes()).is_err());

        let mixed = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tciprofloxacin\tsingle\tmic\tmg/L\tsystemic\t0.25\t0.5\t\t\tOTHER\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(mixed.as_bytes()).is_err());
        assert!(BreakpointTable::from_bytes(format!("{HEADER}\n").as_bytes()).is_err());

        // Reordered combination alias collides as duplicate key; typo is not fuzzy-guessed.
        let dup_combo = tsv(&[
            "Escherichia coli\ttrimethoprim/sulfamethoxazole\tratio:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tsulfamethoxazole/trimethoprim\tratio:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(dup_combo.as_bytes()).is_err());
        assert_eq!(canonical_antibiotic_key("meropenam"), "meropenam");
    }

    #[test]
    fn multi_record_consolidation_marks_discordance_and_opposing_censors_conflict() {
        let text = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tmic\tmg/L\tsystemic\t1\t4\t2\t2\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let s1 = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let s2 = amr_rec(Some("1"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        let r1 = amr_rec(Some("8"), None, Some("mg/L"), Some("Broth dilution"));
        let i1 = amr_rec(Some("3"), None, Some("mg/L"), Some("Broth dilution"));
        let atu1 = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        let left_amb = amr_rec(Some("3"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        let right_amb = amr_rec(Some("3"), Some(">"), Some("mg/L"), Some("Broth dilution"));
        let disk_mislabeled = amr_rec(Some("30"), None, Some("mg/L"), Some("Disk diffusion"));
        let kirby_mislabeled = amr_rec(Some("30"), None, Some("mg/L"), Some("Kirby-Bauer"));
        let mut etest = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Disk diffusion"));
        etest.laboratory_typing_platform = Some("E-test".into());

        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&s1, &s2]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&etest]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&disk_mislabeled]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&kirby_mislabeled]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&s1, &r1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&s1, &i1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&s1, &atu1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&left_amb, &right_amb]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "ampicillin", &[&s1]),
            Some(PublicMicOutcome::NoEntry)
        );
    }

    #[test]
    fn method_specific_lookup_and_conflicting_measurement_field_fail_closed() {
        let text = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tbroth_dilution\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tagar_dilution\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Streptococcus pneumoniae\tpenicillin\tsingle\tmic\tmg/L\tmeningitis\t0.06\t0.06\t\t\tSYNTHETIC\tv1\t",
            "Streptococcus pneumoniae\tpenicillin\tsingle\tmic\tmg/L\tnon_meningitis\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let broth = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        let agar = amr_rec(Some("2"), None, Some("mg/L"), Some("Agar dilution"));
        let generic = amr_rec(Some("2"), None, Some("mg/L"), Some("MIC"));
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&broth]),
            Some(PublicMicOutcome::I)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&agar]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&generic]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        let pen = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            table.interpret_pair("Streptococcus pneumoniae", "penicillin", &[&pen]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        // measurement carries a conflicting operator against measurement_value + measurement_sign.
        let mut conflicting = amr_rec(Some("4"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        conflicting.measurement = Some(">4".into());
        assert_eq!(parse_record_mic_exact(&conflicting), None);
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&conflicting]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
    }

    #[test]
    fn measurement_field_rejects_noncanonical_operators_and_discordant_values() {
        for bad_meas in ["=>4", "=<4", "~4", "!=4", "<=4"] {
            let mut rec = amr_rec(Some("4"), None, Some("mg/L"), Some("Broth dilution"));
            rec.measurement = Some(bad_meas.into());
            assert_eq!(
                parse_record_mic_exact(&rec),
                None,
                "expected refusal for measurement={bad_meas:?}"
            );
        }

        for discordant in ["2/38", "16", "2 mg/L"] {
            let mut rec = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
            rec.measurement = Some(discordant.into());
            assert_eq!(
                parse_record_mic_exact(&rec),
                None,
                "expected refusal for discordant measurement={discordant:?}"
            );
        }

        let mut ok_with_op = amr_rec(Some("4"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        ok_with_op.measurement = Some("<=4".into());
        assert_eq!(
            parse_record_mic_exact(&ok_with_op),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(4.0),
            })
        );

        let mut ok_plain = amr_rec(Some("4"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        ok_plain.measurement = Some("4".into());
        assert_eq!(
            parse_record_mic_exact(&ok_plain),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(4.0),
            })
        );

        let mut ok_pair = amr_rec(Some("2/38"), None, Some("mg/L"), Some("Broth dilution"));
        ok_pair.measurement = Some("2/38".into());
        assert_eq!(
            parse_record_mic_exact(&ok_pair),
            Some(ExactMic {
                op: MicOp::Exact,
                value: ExactMicValue::Pair(2.0, 38.0),
            })
        );
    }

    #[test]
    fn mixed_no_entry_and_matched_records_conflict_and_all_no_entry_stays_no_entry() {
        let text = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tbroth_dilution\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let broth_s = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let agar_high = amr_rec(Some("32"), Some(">"), Some("mg/L"), Some("Agar dilution"));
        let agar_low = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Agar dilution"));

        // Mixed matched + NoEntry fails closed to Conflict.
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&broth_s, &agar_high]),
            Some(PublicMicOutcome::Conflict)
        );
        // All-NoEntry stays NoEntry.
        assert_eq!(
            table.interpret_pair("Escherichia coli", "meropenem", &[&agar_low]),
            Some(PublicMicOutcome::NoEntry)
        );
        let unmapped_a = amr_rec(
            Some("0.5"),
            Some("<="),
            Some("mg/L"),
            Some("Broth dilution"),
        );
        let unmapped_b = amr_rec(Some("32"), Some(">"), Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            table.interpret_pair(
                "Escherichia coli",
                "ampicillin",
                &[&unmapped_a, &unmapped_b]
            ),
            Some(PublicMicOutcome::NoEntry)
        );
    }

    #[test]
    fn method_override_merges_indications_tightens_methods_ratio_overflow_and_unicode_units() {
        // Cross-indication ambiguity: broth_dilution/meningitis + mic/non_meningitis.
        let cross = tsv(&[
            "Streptococcus pneumoniae\tpenicillin\tsingle\tbroth_dilution\tmg/L\tmeningitis\t0.06\t0.06\t\t\tSYNTHETIC\tv1\t",
            "Streptococcus pneumoniae\tpenicillin\tsingle\tmic\tmg/L\tnon_meningitis\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let cross_table = BreakpointTable::from_bytes(cross.as_bytes()).unwrap();
        let pen_broth = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let pen_agar = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Agar dilution"));
        assert_eq!(
            cross_table.interpret_pair("Streptococcus pneumoniae", "penicillin", &[&pen_broth]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            cross_table.interpret_pair("Streptococcus pneumoniae", "penicillin", &[&pen_agar]),
            Some(PublicMicOutcome::S)
        );

        // Same-indication override: broth_dilution/systemic overrides mic/systemic.
        let same = tsv(&[
            "Escherichia coli\tmeropenem\tsingle\tbroth_dilution\t\u{00b5}g/mL\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Escherichia coli\tmeropenem\tsingle\tmic\t\u{03bc}g/mL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let same_table = BreakpointTable::from_bytes(same.as_bytes()).unwrap();
        assert_eq!(same_table.entries()[0].units, "mg/L");
        assert_eq!(same_table.entries()[1].units, "mg/L");

        let broth2 = amr_rec(
            Some("2"),
            None,
            Some("\u{00b5}g/mL"),
            Some("Broth dilution"),
        );
        let agar2 = amr_rec(Some("2"), None, Some("\u{03bc}g/mL"), Some("Agar dilution"));
        let both_methods = amr_rec(
            Some("2"),
            None,
            Some("mg/L"),
            Some("Broth and agar dilution"),
        );
        let agar_diff = amr_rec(Some("2"), None, Some("mg/L"), Some("Agar diffusion"));
        let mut disk_platform = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        disk_platform.laboratory_typing_platform = Some("Kirby-Bauer disk".into());
        let mut biomerieux_etest = amr_rec(Some("2"), None, Some("mg/L"), Some("Disk diffusion"));
        biomerieux_etest.laboratory_typing_platform = Some("bioMerieux E-test".into());

        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&broth2]),
            Some(PublicMicOutcome::I)
        );
        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&agar2]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&both_methods]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&agar_diff]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&disk_platform]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Escherichia coli", "meropenem", &[&biomerieux_etest]),
            Some(PublicMicOutcome::S)
        );

        // Ratio overflow guard: huge first component overflowing a*second -> inf must fail closed.
        let ratio = Formulation::Ratio {
            first: 1.0,
            second: 19.0,
        };
        assert_eq!(ratio.extract_mg_l(ExactMicValue::Pair(1e308, 1.0)), None);
        assert!(parse_mic_exact(Some("1.5"), None, Some("\u{00b5}g/mL")).is_some());
        assert!(parse_mic_exact(Some("1.5"), None, Some("\u{03bc}g/mL")).is_some());
    }
}
