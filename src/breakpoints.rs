//! Versioned external breakpoint tables and `mg/L` MIC interpretation for
//! opt-in curation (`grm curate --breakpoint-table`). The loader records the
//! raw-byte SHA-256 digest of the table file in `qc.json`.
//!
//! Unlike `crate::curate::parse_mic`, which rounds MICs to integer log2 steps
//! for empirical regression, this module compares MIC values and breakpoint
//! cuts as `f64` doubles in `mg/L` with no `log2` rounding, parses inequality
//! operators strictly without fallbacks, validates `a/b` combination values
//! against explicit `formulation` rules, and separates `Call::I` from Area of
//! Technical Uncertainty (`PublicMicOutcome::Atu`).
//!
//! A combination row (`ratio`, `fixed_second`, `first_component`) reads an
//! `a/b` value by position, in the order the row's `antibiotic` names its
//! drugs. A record gets that row's call only when its own `antibiotic` is
//! the row's name as written. The comparison ignores only ASCII case, `_`
//! written for a space, and extra ASCII white space: the space, tab, line
//! feed, form feed and carriage return. Any other record fails closed as
//! `PublicMicOutcome::UnsupportedMeasurement`: the other order, a salt, an
//! alias, a misspelling, or another word for the same drugs.
//!
//! Rows that differ only in `indication` load into the table; because input
//! records carry no indication, a record matching multiple indication rows
//! fails closed as `PublicMicOutcome::UnsupportedMeasurement` at call time.
//!
//! Table loading requires valid UTF-8, a trailing `\n`, and rejects any data
//! cell containing a control character (`char::is_control`: ASCII
//! `0x00..=0x1F`, `0x7F`, and Unicode C1 `U+0080..=U+009F`) before trimming
//! (after stripping normal LF or CRLF line endings).

use crate::bvbrc::AmrRecord;
use crate::curate::Call;
use crate::drugs::{self, NameKind, Vocabulary};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// Required header columns of a breakpoint TSV file.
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

/// Table provenance and raw-byte SHA-256 digest recorded in `qc.json` when
/// `grm curate --breakpoint-table` runs.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct BreakpointTableMeta {
    pub authority: String,
    pub edition: String,
    pub sha256: String,
    pub entries: usize,
}

/// How a breakpoint row expects quantitative MIC values to be formulated.
///
/// `Ratio`, `FixedSecond`, and `FirstComponent` read an `a/b` value by
/// position: `a` belongs to the first drug the row's `antibiotic` writes and
/// `b` to the second. [`BreakpointTable::interpret_record`] therefore gives
/// such a row's call only to a record whose own `antibiotic` is the row's
/// name as written, and `PublicMicOutcome::UnsupportedMeasurement` to any
/// other.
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

    /// Extracts the `f64` concentration in `mg/L` for threshold comparison
    /// without `log2` rounding, returning `None` (fail closed) if the
    /// measurement shape or ratio fails. A pair is read by position alone;
    /// no drug name is checked here.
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

/// One validated row of a breakpoint TSV table.
#[derive(Clone, Debug, PartialEq)]
pub struct BreakpointEntry {
    pub species: String,
    pub antibiotic: String,
    pub formulation: Formulation,
    pub method: BreakpointMethod,
    /// Canonical concentration unit (`"mg/L"`), normalized from any of the
    /// four accepted unit spellings (`"mg/L"`, `"ug/mL"`, `"µg/mL"`, `"μg/mL"`),
    /// ignoring ASCII case (for example `"MG/L"` or `"mg/l"`).
    pub units: String,
    pub indication: String,
    pub s_le_mg_l: f64,
    pub r_gt_mg_l: f64,
    pub atu_lo_mg_l: Option<f64>,
    pub atu_hi_mg_l: Option<f64>,
    pub authority: String,
    pub edition: String,
}

/// Inequality operator parsed from a raw MIC record.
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

/// Numeric concentration in `mg/L` stored as `f64` without `log2` rounding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ExactMicValue {
    Single(f64),
    Pair(f64, f64),
}

/// Parsed MIC measurement in `mg/L` stored as `f64` without `log2` rounding.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExactMic {
    pub op: MicOp,
    pub value: ExactMicValue,
}

/// Outcome of interpreting one measurement or one consolidated `(genome, drug)`
/// pair against an external breakpoint table.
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
    /// Unambiguous category (`S`, `R`, or `I`). `Atu` and unresolved outcomes
    /// return `None`.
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

/// Validated external breakpoint table whose loader records the raw-byte
/// SHA-256 digest in `qc.json`.
///
/// Two rows that differ only in `indication` load into the table; any record
/// matching both fails closed at call time
/// (`PublicMicOutcome::UnsupportedMeasurement`).
#[derive(Clone, Debug)]
pub struct BreakpointTable {
    meta: BreakpointTableMeta,
    entries: Vec<BreakpointEntry>,
    by_pair: BTreeMap<(String, String), Vec<usize>>,
    vocab: Vocabulary,
}

impl BreakpointTable {
    /// Reads and validates a breakpoint TSV file using the default GRM drug
    /// vocabulary, requiring a trailing `\n` and recording the SHA-256 digest
    /// of the raw file bytes.
    pub fn from_file(path: &Path) -> Result<Self> {
        Self::from_file_with_vocab(path, &Vocabulary::default())
    }

    /// Reads and validates a breakpoint TSV file using curation's drug
    /// [`Vocabulary`] for antibiotic canonicalization at both load and lookup
    /// time, requiring a trailing `\n` and recording the SHA-256 digest of the
    /// raw file bytes.
    pub fn from_file_with_vocab(path: &Path, vocab: &Vocabulary) -> Result<Self> {
        let bytes = std::fs::read(path)
            .with_context(|| format!("failed to read breakpoint table {}", path.display()))?;
        Self::from_bytes_with_vocab(&bytes, vocab)
            .with_context(|| format!("invalid breakpoint table {}", path.display()))
    }

    /// Validates raw TSV bytes (requiring a trailing `\n`) using the default
    /// GRM drug vocabulary and records their raw-byte SHA-256 hex digest in
    /// [`BreakpointTableMeta`].
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        Self::from_bytes_with_vocab(bytes, &Vocabulary::default())
    }

    /// Validates raw TSV bytes (requiring a trailing `\n`) using curation's
    /// drug [`Vocabulary`] and records their raw-byte SHA-256 hex digest in
    /// [`BreakpointTableMeta`].
    ///
    /// Duplicate `(species, antibiotic, method, indication)` keys are rejected;
    /// rows differing only in `indication` load and fail closed at call time
    /// when a record matches more than one indication. Any data cell containing
    /// a control character (`char::is_control`: ASCII `0x00..=0x1F`, `0x7F`,
    /// and Unicode C1 `U+0080..=U+009F`) is rejected before trimming (after
    /// normal LF or CRLF line endings are stripped).
    pub fn from_bytes_with_vocab(bytes: &[u8], vocab: &Vocabulary) -> Result<Self> {
        let sha256 = sha256_hex(bytes);
        let text = std::str::from_utf8(bytes).context("breakpoint table must be valid UTF-8")?;
        ensure!(
            !text.is_empty(),
            "breakpoint table is empty (missing header row)"
        );
        ensure!(
            text.ends_with('\n'),
            "breakpoint table must end with a trailing newline (possibly truncated)"
        );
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

        for (idx, line) in lines.enumerate() {
            let line_no = idx + 2;
            ensure!(!line.is_empty(), "line {line_no}: empty row is not allowed");
            let cols: Vec<&str> = line.split('\t').collect();
            ensure!(
                cols.len() == header.len(),
                "line {line_no}: expected {} columns, got {}",
                header.len(),
                cols.len()
            );
            for (&col_name, &cell) in header.iter().zip(&cols) {
                ensure!(
                    !cell.chars().any(char::is_control),
                    "line {line_no}: {col_name} contains a control character"
                );
            }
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
                canonical_antibiotic_key(antibiotic, vocab),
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
            vocab: vocab.clone(),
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
    ///
    /// `antibiotic` finds the row, and the vocabulary folds every name of one
    /// combination onto the same row: either order, a salt, an alias. A row
    /// whose formulation is not `single` reads an `a/b` value by position,
    /// so on such a row the record's own `antibiotic` must be the row's name
    /// as written (`written_name`). Any other record, a scalar value
    /// included, fails closed as `PublicMicOutcome::UnsupportedMeasurement`.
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
            canonical_antibiotic_key(antibiotic, &self.vocab),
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
        // BV-BRC lacks indication; multiple matching indications fail closed.
        if candidates.len() != 1 {
            return Some((PublicMicOutcome::UnsupportedMeasurement, Some(mic.op)));
        }
        let entry = candidates[0];
        // The lookup key sorts a combination's names and folds its other
        // names, so it cannot tell which drug the record wrote first.
        if entry.formulation != Formulation::Single
            && written_name(&record.antibiotic) != written_name(&entry.antibiotic)
        {
            return Some((PublicMicOutcome::UnsupportedMeasurement, Some(mic.op)));
        }
        Some((interpret_public_breakpoint(mic, entry), Some(mic.op)))
    }

    /// Consolidates every raw measurement record for one `(genome_id, antibiotic)`
    /// pair. Returns `None` if no record carries a measurement. Any discordant
    /// outcomes (including mixed `NoEntry` and matched records) resolve to
    /// `Conflict`. Opposing censor directions also resolve to `Conflict` when
    /// the species/drug has a table row, while a species/drug with no table row
    /// returns `NoEntry` before inspecting record operators.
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

/// Parses a MIC measurement as `f64` in `mg/L` without `log2` rounding or
/// silent fallbacks. Accepts the four unit spellings `"mg/L"`, `"ug/mL"`,
/// `"µg/mL"`, and `"μg/mL"` ignoring ASCII case (`1 ug/mL == 1 mg/L`), parses
/// `""` / `"="` / `"=="`, `"<="`, `"<"`, `">"`, `">="` strictly, fails closed
/// on unrecognized or conflicting signs, and keeps `a/b` pairs distinct.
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

/// Parses a MIC measurement as `f64` in `mg/L` without `log2` rounding from an
/// `AmrRecord`, rejecting disk diffusion / Kirby-Bauer / agar-diffusion records
/// (except E-test gradient strips) and failing closed if `measurement` carries
/// an unrecognized or conflicting operator or a value that disagrees with
/// `measurement_value`.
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

/// Two-bound breakpoint interpreter comparing MIC values and cuts as `f64`
/// doubles in `mg/L` with no `log2` rounding.
///
/// ATU rule: any overlap between a measurement (including a censored interval)
/// and the inclusive `[atu_lo_mg_l, atu_hi_mg_l]` band yields
/// [`PublicMicOutcome::Atu`] (for example, `<=8` under `s_le_mg_l = 8` with
/// ATU `8..=16` yields `Atu`). By contrast, `S` and `R` require the entire
/// interval implied by the operator to lie within that category; otherwise a
/// censored measurement yields [`PublicMicOutcome::AmbiguousCensor`].
///
/// An `a/b` pair is read by position and no drug name is checked here.
/// [`BreakpointTable::interpret_record`] checks the record's name order
/// against the row's before it calls this.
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
    GenericOrUnspecified,
}

/// Classifies a record's laboratory MIC method from trimmed, ASCII-lowercased
/// `laboratory_typing_method` and `laboratory_typing_platform` substrings, in
/// this exact order:
///
/// 1. **Platform disk refusal (checked first):** if `laboratory_typing_platform`
///    contains `"disk"`, `"disc"`, or `"kirby"` (ASCII case-insensitive), return
///    [`RecordMicMethod::DiskOrUnsupported`]. This check runs before any E-test
///    or gradient rule on `method` or `platform`, so a platform disk word
///    refuses the record even when `method` or `platform` also names E-test or
///    gradient. Only `"disk"`, `"disc"`, and `"kirby"` refuse via `platform`;
///    `"diffusion"` in `platform` does not refuse a record (though `"diffusion"`
///    in `method` does at step 3).
/// 2. **Gradient strip:** if `laboratory_typing_platform` contains `"e-test"`
///    or `"etest"` (ASCII case-insensitive), or `laboratory_typing_method`
///    contains `"gradient"`, `"e-test"`, or `"etest"`, return
///    [`RecordMicMethod::GradientStrip`]. `"gradient"` in `platform` alone does
///    not classify a record as `GradientStrip`.
/// 3. **Method disk refusal:** if `laboratory_typing_method` contains `"disk"`,
///    `"disc"`, `"kirby"`, or `"diffusion"`, return
///    [`RecordMicMethod::DiskOrUnsupported`].
/// 4. **Dilution or generic:** if `laboratory_typing_method` contains `"broth"`
///    alone, return [`RecordMicMethod::BrothDilution`]; if `"agar"` alone,
///    return [`RecordMicMethod::AgarDilution`]; if both `"broth"` and `"agar"`,
///    or neither, return [`RecordMicMethod::GenericOrUnspecified`].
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
        (true, false) => RecordMicMethod::BrothDilution,
        (false, true) => RecordMicMethod::AgarDilution,
        (true, true) | (false, false) => RecordMicMethod::GenericOrUnspecified,
    }
}

enum MethodLookup<'a> {
    Matches(Vec<&'a BreakpointEntry>),
    NoEntry,
    Ambiguous,
}

/// Resolves table entries for one record's laboratory MIC method.
///
/// When a species/drug has any method-specific row (`broth_dilution`,
/// `agar_dilution`, or `gradient_strip`), a record with no named method or a
/// generic `"MIC"` method returns [`MethodLookup::Ambiguous`] and fails closed
/// as [`PublicMicOutcome::UnsupportedMeasurement`]. Named methods prefer rows
/// matching their method per indication and fall back to generic `mic` rows
/// only for indications not covered by a row of the record's own method.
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
        RecordMicMethod::GenericOrUnspecified => None,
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
/// `"mg/L"`, `"ug/mL"`, `"µg/mL"`, and `"μg/mL"` while ignoring ASCII case
/// (such as `"MG/L"` or `"mg/l"`).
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

/// Canonicalizes exact antibiotic names using the supplied [`Vocabulary`]
/// (including combination component ordering and built-in spelling overrides)
/// without edit-distance guessing.
fn canonical_antibiotic_key(raw: &str, vocab: &Vocabulary) -> String {
    let trimmed = raw.trim();
    let res = drugs::resolve(trimmed, vocab);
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

/// `raw` as the name-order check compares it: in ASCII lower case, with `_`
/// read as a space, runs of ASCII white space joined, and none at either end
/// or beside a `/`. ASCII white space is the space, tab, line feed, form
/// feed and carriage return. A vertical tab is not part of it.
///
/// The check asks the vocabulary nothing. A vocabulary can give two written
/// names one resolved name, and a resolved name does not say whether it is
/// one drug or several, nor in which order an `a/b` value lists them. Two
/// names that are equal here hold the same words in the same order, and
/// `drugs::resolve` splits both into the same parts. Nothing else is
/// folded, so a letter or a space outside ASCII makes another name.
fn written_name(raw: &str) -> String {
    raw.replace('_', " ")
        .split('/')
        .map(|part| part.split_ascii_whitespace().collect::<Vec<_>>().join(" "))
        .collect::<Vec<_>>()
        .join("/")
        .to_ascii_lowercase()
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

    // Every species, drug name, and cut value in `synth_entry` and all tests
    // calling it is made up for tests.
    fn synth_entry(
        s_le_mg_l: f64,
        r_gt_mg_l: f64,
        atu: Option<(f64, f64)>,
        formulation: Formulation,
    ) -> BreakpointEntry {
        BreakpointEntry {
            species: "Species alpha".into(),
            antibiotic: "drug-alpha".into(),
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
            antibiotic: "drug-alpha".into(),
            measurement_value: value.map(Into::into),
            measurement_sign: sign.map(Into::into),
            measurement_unit: unit.map(Into::into),
            laboratory_typing_method: method.map(Into::into),
            ..Default::default()
        }
    }

    #[test]
    fn double_mg_l_precision_preserves_etest_half_dilutions() {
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
    fn tsv_validation_records_sha256_and_refuses_schema_or_bound_errors() {
        // Every species, drug, and cut value in this table is made up for tests.
        let valid = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\tnote",
            "Species alpha\tdrug-combo-ratio\tratio:1:19\tmic\tug/mL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(valid.as_bytes()).unwrap();
        let meta = table.meta();
        assert_eq!(meta.authority, "SYNTHETIC");
        assert_eq!(meta.edition, "v1");
        assert_eq!(meta.entries, 2);
        // Byte 2 of this SHA-256 digest is 0x05 (< 0x10), catching missing zero padding.
        assert_eq!(meta.sha256.len(), 64);
        assert_eq!(
            meta.sha256,
            "4f3505c2fd7c18a292a46c8f73bf3690b64aef4d57aed249eca23e11e8217f5b"
        );
        assert_eq!(table.entries()[1].units, "mg/L");

        // Every species, drug, and cut value in this table is made up for tests.
        let dup = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "species alpha\tDRUG-ALPHA\tsingle\tmic\tmg/L\tSYSTEMIC\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(dup.as_bytes()).is_err());

        // Every species, drug, and cut value in these invalid rows is made up for tests.
        for bad_row in [
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t8\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t0\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t4\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t8\t4\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmm\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tdisk\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tunknown\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ] {
            let text = tsv(&[bad_row]);
            assert!(
                BreakpointTable::from_bytes(text.as_bytes()).is_err(),
                "expected refusal for row: {bad_row}"
            );
        }

        // Every species, drug, and cut value in these schema-error tables is made up for tests.
        let extra_col = format!(
            "{HEADER}\textra\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t\tx\n"
        );
        assert!(BreakpointTable::from_bytes(extra_col.as_bytes()).is_err());

        let missing_col = "species\tantibiotic\ts_le_mg_l\nSpecies alpha\tdrug-alpha\t2\n";
        assert!(BreakpointTable::from_bytes(missing_col.as_bytes()).is_err());

        // Every species, drug, and cut value in this mixed-authority table is made up for tests.
        let mixed = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-beta\tsingle\tmic\tmg/L\tsystemic\t0.25\t0.5\t\t\tOTHER\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(mixed.as_bytes()).is_err());
        assert!(BreakpointTable::from_bytes(format!("{HEADER}\n").as_bytes()).is_err());

        // Every species, drug, and cut value in this duplicate-combination table is made up for tests.
        let dup_combo = tsv(&[
            "Species alpha\tdrug-combo-ratio\tratio:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tDRUG-COMBO-RATIO\tratio:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(dup_combo.as_bytes()).is_err());

        // Canonicalization folds reordered known combination names and never fuzzy-guesses typos.
        let default_vocab = Vocabulary::default();
        assert_eq!(
            canonical_antibiotic_key("trimethoprim/sulfamethoxazole", &default_vocab),
            canonical_antibiotic_key("sulfamethoxazole/trimethoprim", &default_vocab)
        );
        assert_eq!(
            canonical_antibiotic_key("meropenam", &default_vocab),
            "meropenam"
        );
    }

    #[test]
    fn multi_record_consolidation_marks_discordance_and_opposing_censors_conflict() {
        // Every species, drug, and cut value in this table is made up for tests.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t2\t2\tSYNTHETIC\tv1\t",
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
            table.interpret_pair("Species alpha", "drug-alpha", &[&s1, &s2]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&etest]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&disk_mislabeled]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&kirby_mislabeled]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&s1, &r1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&s1, &i1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&s1, &atu1]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&left_amb, &right_amb]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-gamma", &[&s1]),
            Some(PublicMicOutcome::NoEntry)
        );
    }

    #[test]
    fn method_specific_lookup_and_conflicting_measurement_field_fail_closed() {
        // Every species, drug, and cut value in this table is made up for tests.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tagar_dilution\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species beta\tdrug-beta\tsingle\tmic\tmg/L\tindication_a\t0.06\t0.06\t\t\tSYNTHETIC\tv1\t",
            "Species beta\tdrug-beta\tsingle\tmic\tmg/L\tindication_b\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let broth = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        let agar = amr_rec(Some("2"), None, Some("mg/L"), Some("Agar dilution"));
        let generic = amr_rec(Some("2"), None, Some("mg/L"), Some("MIC"));
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&broth]),
            Some(PublicMicOutcome::I)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&agar]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&generic]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        let beta_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            table.interpret_pair("Species beta", "drug-beta", &[&beta_rec]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        // measurement carries a conflicting operator against measurement_value + measurement_sign.
        let mut conflicting = amr_rec(Some("4"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        conflicting.measurement = Some(">4".into());
        assert_eq!(parse_record_mic_exact(&conflicting), None);
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&conflicting]),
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
        // Every species, drug, and cut value in this table is made up for tests.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let broth_s = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let agar_high = amr_rec(Some("32"), Some(">"), Some("mg/L"), Some("Agar dilution"));
        let agar_low = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Agar dilution"));

        // Mixed matched + NoEntry fails closed to Conflict.
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&broth_s, &agar_high]),
            Some(PublicMicOutcome::Conflict)
        );
        // All-NoEntry stays NoEntry.
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&agar_low]),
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
            table.interpret_pair("Species alpha", "drug-gamma", &[&unmapped_a, &unmapped_b]),
            Some(PublicMicOutcome::NoEntry)
        );
    }

    #[test]
    fn method_override_merges_indications_tightens_methods_ratio_overflow_and_unicode_units() {
        // Every species, drug, and cut value in this cross-indication table is made up for tests.
        // Cross-indication ambiguity: broth_dilution/indication_a + mic/indication_b.
        let cross = tsv(&[
            "Species beta\tdrug-beta\tsingle\tbroth_dilution\tmg/L\tindication_a\t0.06\t0.06\t\t\tSYNTHETIC\tv1\t",
            "Species beta\tdrug-beta\tsingle\tmic\tmg/L\tindication_b\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let cross_table = BreakpointTable::from_bytes(cross.as_bytes()).unwrap();
        let beta_broth = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let beta_agar = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Agar dilution"));
        assert_eq!(
            cross_table.interpret_pair("Species beta", "drug-beta", &[&beta_broth]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            cross_table.interpret_pair("Species beta", "drug-beta", &[&beta_agar]),
            Some(PublicMicOutcome::S)
        );

        // Every species, drug, and cut value in this override table is made up for tests.
        // Same-indication override: broth_dilution/systemic overrides mic/systemic.
        let same = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\t\u{00b5}g/mL\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\t\u{03bc}g/mL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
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
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&broth2]),
            Some(PublicMicOutcome::I)
        );
        assert_eq!(
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&agar2]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&both_methods]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&agar_diff]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&disk_platform]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );
        assert_eq!(
            same_table.interpret_pair("Species alpha", "drug-alpha", &[&biomerieux_etest]),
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

    #[test]
    fn tsv_validation_rejects_truncated_edition_bound_header_and_formulation_faults() {
        let dir = tempfile::tempdir().unwrap();
        let write_and_load = |name: &str, text: &str| -> Result<BreakpointTable> {
            let p = dir.path().join(name);
            std::fs::write(&p, text).unwrap();
            BreakpointTable::from_file(&p)
        };

        // Every species, drug, and cut value in these tables is made up for tests.
        // F34: missing trailing newline fails closed in both from_bytes and from_file.
        let valid_lf = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let truncated = valid_lf.trim_end_matches('\n');
        assert!(BreakpointTable::from_bytes(truncated.as_bytes()).is_err());
        assert!(write_and_load("truncated.tsv", truncated).is_err());
        assert!(write_and_load("valid_lf.tsv", &valid_lf).is_ok());
        let valid_crlf = valid_lf.replace('\n', "\r\n");
        assert!(write_and_load("valid_crlf.tsv", &valid_crlf).is_ok());

        // F11 (b55): mg/dL unit rejected on table load.
        // Synthetic made-up table values.
        let bad_unit = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/dL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(bad_unit.as_bytes()).is_err());
        assert!(write_and_load("bad_unit.tsv", &bad_unit).is_err());

        // F17 (b17): two editions under the same authority fail closed.
        // Synthetic made-up table values.
        let mixed_edition = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-beta\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv2\t",
        ]);
        assert!(BreakpointTable::from_bytes(mixed_edition.as_bytes()).is_err());
        assert!(write_and_load("mixed_edition.tsv", &mixed_edition).is_err());

        // F18 (b15): S cut = 1.5 * R cut fails closed.
        // Synthetic made-up table values.
        let inverted_1_5x = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t3\t2\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(inverted_1_5x.as_bytes()).is_err());

        // F19 (b54): duplicated column name in header fails closed.
        // Synthetic made-up table values.
        let dup_header = format!(
            "{HEADER}\tnotes\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t\t\n"
        );
        assert!(BreakpointTable::from_bytes(dup_header.as_bytes()).is_err());

        // F20 (b57): inf and 1e999 as cuts fail closed.
        // F21 (b56): leading '+' as cut fails closed.
        // F22 (b59): half an ATU band fails closed for both halves (blank low + set high, set low + blank high).
        // F23 (b03): ratio with three parts (ratio:1:2:3) fails closed.
        // Synthetic made-up table values.
        for bad_row in [
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\tinf\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\tinf\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1e999\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t1e999\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t+2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t+4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t4\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t8\t4\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:1:2:3\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ] {
            let text = tsv(&[bad_row]);
            assert!(
                BreakpointTable::from_bytes(text.as_bytes()).is_err(),
                "expected refusal for row: {bad_row}"
            );
        }

        // F24 (b02): first_component row loads from file and interprets an a/b record cleanly.
        // Synthetic made-up table values.
        let first_comp_tsv = tsv(&[
            "Species alpha\tdrug-combo-first\tfirst_component\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let first_comp_table = write_and_load("first_comp.tsv", &first_comp_tsv).unwrap();
        let mut pair_s = amr_rec(Some("2/10"), None, Some("mg/L"), Some("Broth dilution"));
        pair_s.antibiotic = "drug-combo-first".into();
        let mut pair_r = amr_rec(Some("8/10"), None, Some("mg/L"), Some("Broth dilution"));
        pair_r.antibiotic = "drug-combo-first".into();
        assert_eq!(
            first_comp_table.interpret_pair("Species alpha", "drug-combo-first", &[&pair_s]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            first_comp_table.interpret_pair("Species alpha", "drug-combo-first", &[&pair_r]),
            Some(PublicMicOutcome::R)
        );
    }

    #[test]
    fn opposing_censors_with_single_outcome_conflict_across_all_operators() {
        // Every species, drug, and cut value in this table is made up for tests.
        // No ATU band here, so censored values in (1, 4) all yield AmbiguousCensor;
        // Agar dilution records yield NoEntry because only broth_dilution is present.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        // Single-outcome NoEntry records with opposing censors:
        // covers F5 (b09: < vs >=), F6 (b10: <= vs >), F8 (b25: NoEntry keeps op).
        let ne_lt = amr_rec(Some("1"), Some("<"), Some("mg/L"), Some("Agar dilution"));
        let ne_le = amr_rec(Some("1"), Some("<="), Some("mg/L"), Some("Agar dilution"));
        let ne_gt = amr_rec(Some("16"), Some(">"), Some("mg/L"), Some("Agar dilution"));
        let ne_ge = amr_rec(Some("16"), Some(">="), Some("mg/L"), Some("Agar dilution"));

        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &ne_lt),
            Some((PublicMicOutcome::NoEntry, Some(MicOp::Below)))
        );
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &ne_le),
            Some((PublicMicOutcome::NoEntry, Some(MicOp::AtMost)))
        );
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &ne_gt),
            Some((PublicMicOutcome::NoEntry, Some(MicOp::Above)))
        );
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &ne_ge),
            Some((PublicMicOutcome::NoEntry, Some(MicOp::AtLeast)))
        );

        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&ne_lt, &ne_ge]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&ne_le, &ne_gt]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&ne_le, &ne_ge]),
            Some(PublicMicOutcome::Conflict)
        );

        // Single-outcome AmbiguousCensor records with opposing censors:
        // covers F5 (b09), F6 (b10), and F7 (b28: <= and >= both yielding AmbiguousCensor).
        let amb_lt = amr_rec(Some("3"), Some("<"), Some("mg/L"), Some("Broth dilution"));
        let amb_le = amr_rec(Some("3"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        let amb_gt = amr_rec(Some("3"), Some(">"), Some("mg/L"), Some("Broth dilution"));
        let amb_ge = amr_rec(Some("3"), Some(">="), Some("mg/L"), Some("Broth dilution"));

        for (rec, expected_op) in [
            (&amb_lt, MicOp::Below),
            (&amb_le, MicOp::AtMost),
            (&amb_gt, MicOp::Above),
            (&amb_ge, MicOp::AtLeast),
        ] {
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", rec),
                Some((PublicMicOutcome::AmbiguousCensor, Some(expected_op)))
            );
        }

        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&amb_le, &amb_ge]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&amb_lt, &amb_ge]),
            Some(PublicMicOutcome::Conflict)
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&amb_le, &amb_gt]),
            Some(PublicMicOutcome::Conflict)
        );
    }

    #[test]
    fn method_platform_and_gradient_strip_rules_fail_closed() {
        // Every species, drug, and cut value in this table is made up for tests.
        // F9 (b48): platform "Etest" (without hyphen) takes the gradient_strip row.
        // F10 (b47): platform "Kirby-Bauer" (without "disk"/"disc") fails closed.
        let both_methods = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tgradient_strip\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tsystemic\t4\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(both_methods.as_bytes()).unwrap();

        let mut etest_platform = amr_rec(Some("2"), None, Some("mg/L"), None);
        etest_platform.laboratory_typing_platform = Some("Etest".into());
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&etest_platform]),
            Some(PublicMicOutcome::I)
        );

        let mut kirby_platform = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        kirby_platform.laboratory_typing_platform = Some("Kirby-Bauer".into());
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&kirby_platform]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        // f14: platform containing "disc" alone (no "disk"/"kirby") fails closed.
        for disc_plat in ["disc dispenser", "disc"] {
            let mut disc_only = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
            disc_only.laboratory_typing_platform = Some(disc_plat.into());
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&disc_only]),
                Some(PublicMicOutcome::UnsupportedMeasurement),
                "expected refusal for platform={disc_plat:?}"
            );
            assert_eq!(parse_record_mic_exact(&disc_only), None);
        }

        // Platform disk word is checked before method E-test / gradient words.
        let mut disc_over_etest = amr_rec(Some("0.5"), None, Some("mg/L"), Some("E-test"));
        disc_over_etest.laboratory_typing_platform = Some("disc dispenser".into());
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&disc_over_etest]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        // Every species, drug, and cut value in this table is made up for tests.
        // F12 (b08): gradient_strip row alone must NOT match a Broth dilution record.
        let strip_only = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tgradient_strip\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
        ]);
        let strip_table = BreakpointTable::from_bytes(strip_only.as_bytes()).unwrap();
        let broth_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&broth_rec]),
            Some(PublicMicOutcome::NoEntry)
        );
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&etest_platform]),
            Some(PublicMicOutcome::I)
        );
    }

    #[test]
    fn method_classification_rules_cover_all_four_steps() {
        // Synthetic made-up table values.
        let text = tsv(&[
            "Species alpha\tdrug-mic\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-broth\tsingle\tbroth_dilution\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-agar\tsingle\tagar_dilution\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-grad\tsingle\tgradient_strip\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        let s = Some(PublicMicOutcome::S);
        let ne = Some(PublicMicOutcome::NoEntry);
        let unsup = Some(PublicMicOutcome::UnsupportedMeasurement);
        let expected_outcomes = |class: RecordMicMethod| match class {
            RecordMicMethod::DiskOrUnsupported => [unsup, unsup, unsup, unsup],
            RecordMicMethod::GradientStrip => [s, ne, ne, s],
            RecordMicMethod::BrothDilution => [s, s, ne, ne],
            RecordMicMethod::AgarDilution => [s, ne, s, ne],
            RecordMicMethod::GenericOrUnspecified => [s, unsup, unsup, unsup],
        };

        let cases: &[(Option<&str>, Option<&str>, RecordMicMethod)] = &[
            // Step 1: platform disk words ("disk", "disc", "kirby") refuse first.
            (
                Some("disk reader"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("DISK READER"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("disc dispenser"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("DISC DISPENSER"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("Kirby-Bauer station"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("disk reader"),
                Some("E-test"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("disc dispenser"),
                Some("gradient strip"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("Kirby station"),
                Some("etest"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (
                Some("disk e-test combo"),
                Some("broth dilution"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            // Step 1 boundary: "diffusion" in platform alone does not refuse.
            (
                Some("diffusion plate"),
                Some("broth dilution"),
                RecordMicMethod::BrothDilution,
            ),
            (
                Some("DIFFUSION PLATE"),
                Some("agar dilution"),
                RecordMicMethod::AgarDilution,
            ),
            // Step 2: gradient strip ("e-test", "etest" in platform; "gradient", "e-test", "etest" in method).
            (
                Some("e-test strip"),
                Some("broth dilution"),
                RecordMicMethod::GradientStrip,
            ),
            (
                Some("E-TEST STRIP"),
                Some("broth dilution"),
                RecordMicMethod::GradientStrip,
            ),
            (
                Some("etest reader"),
                Some("broth dilution"),
                RecordMicMethod::GradientStrip,
            ),
            (
                Some("ETEST READER"),
                Some("agar dilution"),
                RecordMicMethod::GradientStrip,
            ),
            (None, Some("e-test"), RecordMicMethod::GradientStrip),
            (None, Some("E-TEST"), RecordMicMethod::GradientStrip),
            (None, Some("etest"), RecordMicMethod::GradientStrip),
            (None, Some("gradient strip"), RecordMicMethod::GradientStrip),
            (None, Some("GRADIENT"), RecordMicMethod::GradientStrip),
            // Step 2 boundary: "gradient" in platform alone does not make a gradient strip.
            (
                Some("gradient reader"),
                Some("broth dilution"),
                RecordMicMethod::BrothDilution,
            ),
            (
                Some("GRADIENT READER"),
                Some("agar dilution"),
                RecordMicMethod::AgarDilution,
            ),
            (
                Some("gradient reader"),
                None,
                RecordMicMethod::GenericOrUnspecified,
            ),
            // Step 2 precedes Step 3: gradient strip wins over method disk words.
            (
                None,
                Some("E-test diffusion"),
                RecordMicMethod::GradientStrip,
            ),
            (
                None,
                Some("gradient disk diffusion"),
                RecordMicMethod::GradientStrip,
            ),
            (
                Some("e-test"),
                Some("disk diffusion"),
                RecordMicMethod::GradientStrip,
            ),
            (
                Some("etest"),
                Some("kirby disc"),
                RecordMicMethod::GradientStrip,
            ),
            // Step 3: method disk words ("disk", "disc", "kirby", "diffusion") refuse.
            (None, Some("disk assay"), RecordMicMethod::DiskOrUnsupported),
            (None, Some("broth disk"), RecordMicMethod::DiskOrUnsupported),
            (None, Some("DISK ASSAY"), RecordMicMethod::DiskOrUnsupported),
            (None, Some("broth disc"), RecordMicMethod::DiskOrUnsupported),
            (None, Some("DISC ASSAY"), RecordMicMethod::DiskOrUnsupported),
            (
                None,
                Some("agar diffusion"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (None, Some("DIFFUSION"), RecordMicMethod::DiskOrUnsupported),
            (
                None,
                Some("kirby method"),
                RecordMicMethod::DiskOrUnsupported,
            ),
            (None, Some("KIRBY"), RecordMicMethod::DiskOrUnsupported),
            // Step 4: broth, agar, broth+agar, generic "MIC", None, case, and spacing.
            (None, Some("broth dilution"), RecordMicMethod::BrothDilution),
            (
                None,
                Some("  BROTH Microdilution  "),
                RecordMicMethod::BrothDilution,
            ),
            (None, Some("agar dilution"), RecordMicMethod::AgarDilution),
            (
                None,
                Some("  AGAR Dilution  "),
                RecordMicMethod::AgarDilution,
            ),
            (
                None,
                Some("broth and agar"),
                RecordMicMethod::GenericOrUnspecified,
            ),
            (
                None,
                Some("  AGAR or BROTH  "),
                RecordMicMethod::GenericOrUnspecified,
            ),
            (None, Some("MIC"), RecordMicMethod::GenericOrUnspecified),
            (None, Some("mic"), RecordMicMethod::GenericOrUnspecified),
            (None, None, RecordMicMethod::GenericOrUnspecified),
            (
                Some("  standard reader  "),
                Some("  broth dilution  "),
                RecordMicMethod::BrothDilution,
            ),
            (
                None,
                Some("Bauer method"),
                RecordMicMethod::GenericOrUnspecified,
            ),
        ];

        let drugs = ["drug-mic", "drug-broth", "drug-agar", "drug-grad"];
        for &(platform, method, expected_class) in cases {
            let mut rec = amr_rec(Some("1"), None, Some("mg/L"), method);
            rec.laboratory_typing_platform = platform.map(Into::into);
            assert_eq!(
                classify_record_method(&rec),
                expected_class,
                "classify_record_method mismatch for platform={platform:?} method={method:?}"
            );
            if matches!(expected_class, RecordMicMethod::DiskOrUnsupported) {
                assert_eq!(
                    parse_record_mic_exact(&rec),
                    None,
                    "expected parse_record_mic_exact refusal for platform={platform:?} method={method:?}"
                );
            } else {
                assert!(
                    parse_record_mic_exact(&rec).is_some(),
                    "expected parse_record_mic_exact acceptance for platform={platform:?} method={method:?}"
                );
            }
            for (drug, want) in drugs.iter().zip(expected_outcomes(expected_class)) {
                rec.antibiotic = (*drug).into();
                let got = table.interpret_pair("Species alpha", drug, &[&rec]);
                assert_eq!(
                    got, want,
                    "platform={platform:?} method={method:?} drug={drug}"
                );
            }
        }
    }

    #[test]
    fn parser_tolerance_blank_measurement_decimal_units_and_disk_guard() {
        // Every species, drug, and cut value in this table is made up for tests.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-fixed\tfixed_second:2\tmic\tmg/L\tsystemic\t8\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        // F11 (b55): record with unit mg/dL fails closed.
        let mg_dl = amr_rec(Some("2"), None, Some("mg/dL"), Some("Broth dilution"));
        assert_eq!(parse_mic_exact(Some("2"), None, Some("mg/dL")), None);
        assert_eq!(parse_record_mic_exact(&mg_dl), None);
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &mg_dl),
            Some((PublicMicOutcome::UnsupportedMeasurement, None))
        );

        // F13 (b01): 0.1% off ratio, 0.1% off fixed_second, and 0.1% off measurement_value fail closed.
        let mut off_ratio = amr_rec(Some("2/38.038"), None, Some("mg/L"), Some("Broth dilution"));
        off_ratio.antibiotic = "drug-combo-ratio".into();
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-combo-ratio", &[&off_ratio]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        let mut off_fixed = amr_rec(Some("8/2.002"), None, Some("mg/L"), Some("Broth dilution"));
        off_fixed.antibiotic = "drug-combo-fixed".into();
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-combo-fixed", &[&off_fixed]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        let mut off_meas = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        off_meas.measurement = Some("2.002".into());
        assert_eq!(parse_record_mic_exact(&off_meas), None);
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &off_meas),
            Some((PublicMicOutcome::UnsupportedMeasurement, None))
        );

        // F14 (b63): blank/whitespace measurement counts as no measurement.
        for blank in ["", "   ", "\t "] {
            let mut no_val = amr_rec(None, None, Some("mg/L"), Some("Broth dilution"));
            no_val.measurement = Some(blank.into());
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", &no_val),
                None,
                "blank measurement {blank:?} should count as no measurement"
            );
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&no_val]),
                None
            );

            let mut with_val = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
            with_val.measurement = Some(blank.into());
            assert_eq!(
                parse_record_mic_exact(&with_val),
                Some(ExactMic {
                    op: MicOp::Exact,
                    value: ExactMicValue::Single(0.5),
                })
            );
        }

        // F25 (b61): leading-dot decimal ".5" parses as 0.5.
        assert_eq!(
            parse_mic_exact(Some(".5"), None, Some("mg/L")),
            Some(ExactMic {
                op: MicOp::Exact,
                value: ExactMicValue::Single(0.5),
            })
        );
        assert_eq!(
            parse_mic_exact(Some("<=.5"), None, Some("mg/L")),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(0.5),
            })
        );
        let dot_half = amr_rec(Some(".5"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            parse_record_mic_exact(&dot_half),
            Some(ExactMic {
                op: MicOp::Exact,
                value: ExactMicValue::Single(0.5),
            })
        );

        // F41 (b32): direct parse_record_mic_exact returns None for disk diffusion records.
        let disk_rec = amr_rec(Some("2"), None, Some("mg/L"), Some("Disk diffusion"));
        assert_eq!(parse_record_mic_exact(&disk_rec), None);
        let mut kirby_rec = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        kirby_rec.laboratory_typing_platform = Some("Kirby-Bauer".into());
        assert_eq!(parse_record_mic_exact(&kirby_rec), None);
    }

    fn synth_vocab(names: &[&str], folds: &[(&str, &str)]) -> Vocabulary {
        synth_vocab_with_salts(names, folds, &[])
    }

    fn synth_vocab_with_salts(
        names: &[&str],
        folds: &[(&str, &str)],
        salts: &[(&str, &str)],
    ) -> Vocabulary {
        let dir = tempfile::tempdir().unwrap();
        let mut preferred = String::from("value\tpreferred_name\tclassification\n");
        for name in names {
            preferred.push_str(&format!("{name}\t{name}\tgeneric\n"));
        }
        std::fs::write(dir.path().join("preferred_ingredients.tsv"), &preferred).unwrap();
        std::fs::write(
            dir.path().join("preferred_base_names.tsv"),
            "value\tpreferred_name\tclassification\n",
        )
        .unwrap();
        let mut brand_folds = String::from("observed\tcanonical\n");
        for (obs, canon) in folds {
            brand_folds.push_str(&format!("{obs}\t{canon}\n"));
        }
        std::fs::write(dir.path().join("brand_generic_folds.tsv"), &brand_folds).unwrap();
        for file in ["drug_name_typo_folds.tsv", "ingredient_abbrev_folds.tsv"] {
            std::fs::write(dir.path().join(file), "observed\tcanonical\n").unwrap();
        }
        let mut salt_rows = String::from("ingredient_name\tsalt_base_ingredient\n");
        for (salt, base) in salts {
            salt_rows.push_str(&format!("{salt}\t{base}\n"));
        }
        std::fs::write(dir.path().join("salt_base_ingredients.tsv"), &salt_rows).unwrap();
        Vocabulary::load_sigdrug(dir.path()).unwrap()
    }

    #[test]
    fn tsv_validation_enforces_utf8_row_cells_headers_ratios_and_case_rules() {
        // n02: empty bytes report the empty-table message, not missing trailing newline.
        let empty_err = BreakpointTable::from_bytes(b"").unwrap_err();
        assert!(
            empty_err.to_string().contains("empty"),
            "expected empty-table error message, got: {empty_err}"
        );

        // Every species, drug, and cut value in this table is made up for tests.
        // n03: non-UTF-8 byte inside an otherwise valid 13-column TSV fails closed.
        let mut bad_utf8 = format!(
            "{HEADER}\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\tbad"
        )
        .into_bytes();
        bad_utf8.push(0xff);
        bad_utf8.extend_from_slice(b"note\n");
        assert!(BreakpointTable::from_bytes(&bad_utf8).is_err());

        // Every species, drug, and cut value in this table is made up for tests.
        // n04: header ending in two CRs before LF loads cleanly.
        let two_cr_header = format!(
            "{HEADER}\r\r\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t\n"
        );
        let two_cr_table = BreakpointTable::from_bytes(two_cr_header.as_bytes()).unwrap();
        assert_eq!(two_cr_table.meta().entries, 1);

        // Every species, drug, and cut value in this table is made up for tests.
        // n05: blank row in the middle fails closed.
        let blank_mid = format!(
            "{HEADER}\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t\n\nSpecies alpha\tdrug-beta\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t\n"
        );
        assert!(BreakpointTable::from_bytes(blank_mid.as_bytes()).is_err());
        // Every species, drug, and cut value in this table is made up for tests.
        // n05: blank row at the end fails closed.
        let blank_end = format!(
            "{HEADER}\nSpecies alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t\n\n"
        );
        assert!(BreakpointTable::from_bytes(blank_end.as_bytes()).is_err());

        // Every species, drug, and cut value in this table is made up for tests.
        // n06: extra cell (14 cells) on a data row fails closed.
        let extra_cell = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\tnote\textra",
        ]);
        assert!(BreakpointTable::from_bytes(extra_cell.as_bytes()).is_err());
        // Every species, drug, and cut value in this table is made up for tests.
        // n06: missing cell (12 cells) on a data row fails closed.
        let short_row = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1",
        ]);
        assert!(BreakpointTable::from_bytes(short_row.as_bytes()).is_err());

        // Every species, drug, and cut value in these rows is made up for tests.
        // n07..n11: blank species, antibiotic, indication, authority, or edition each fail closed.
        // n13: ratio or fixed_second with 0, negative, or inf each fail closed.
        for bad_row in [
            "\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\t\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\t\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\t\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\t\t",
            "Species alpha\tdrug-combo-ratio\tratio:0:1\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:1:0\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:-1:2\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:1:-2\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:inf:1\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tratio:1:inf\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-fixed\tfixed_second:0\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-fixed\tfixed_second:-2\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-fixed\tfixed_second:inf\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ] {
            let text = tsv(&[bad_row]);
            assert!(
                BreakpointTable::from_bytes(text.as_bytes()).is_err(),
                "expected refusal for row: {bad_row}"
            );
        }

        // Every species, drug, and cut value in this table is made up for tests.
        // n54: mixed case in authority fails closed.
        let auth_case = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-beta\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tsynthetic\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(auth_case.as_bytes()).is_err());
        // Every species, drug, and cut value in this table is made up for tests.
        // n54: mixed case in edition fails closed.
        let ed_case = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tV1\t",
            "Species alpha\tdrug-beta\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes(ed_case.as_bytes()).is_err());

        // Every species, drug, and cut value in this table is made up for tests.
        // b21: 12-column table missing only the required `notes` column fails closed.
        let missing_notes = concat!(
            "species\tantibiotic\tformulation\tmethod\tunits\tindication\ts_le_mg_l\tr_gt_mg_l\tatu_lo_mg_l\tatu_hi_mg_l\tauthority\tedition\n",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\n",
        );
        assert!(BreakpointTable::from_bytes(missing_notes.as_bytes()).is_err());

        // Every species, drug, and cut value in this table is made up for tests.
        // n12: formulation names ignore ASCII case.
        let mixed_form = tsv(&[
            "Species alpha\tdrug-alpha\tSingle\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-ratio\tRATIO:1:19\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-fixed\tFixed_Second:2\tmic\tmg/L\tsystemic\t8\t8\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-first\tFirst_Component\tmic\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let form_table = BreakpointTable::from_bytes(mixed_form.as_bytes()).unwrap();
        assert_eq!(form_table.entries()[0].formulation, Formulation::Single);
        assert_eq!(
            form_table.entries()[1].formulation,
            Formulation::Ratio {
                first: 1.0,
                second: 19.0
            }
        );
        assert_eq!(
            form_table.entries()[2].formulation,
            Formulation::FixedSecond { second_mg_l: 2.0 }
        );
        assert_eq!(
            form_table.entries()[3].formulation,
            Formulation::FirstComponent
        );
    }

    #[test]
    fn method_specific_agar_etest_gradient_and_indication_case_rules() {
        // Every species, drug, and cut value in this table is made up for tests.
        // n19: agar_dilution row alone matches Agar dilution and refuses Broth dilution.
        let agar_only = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tagar_dilution\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
        ]);
        let agar_table = BreakpointTable::from_bytes(agar_only.as_bytes()).unwrap();
        let agar_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Agar dilution"));
        let broth_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let generic_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("MIC"));
        assert_eq!(
            agar_table.interpret_pair("Species alpha", "drug-alpha", &[&agar_rec]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            agar_table.interpret_pair("Species alpha", "drug-alpha", &[&broth_rec]),
            Some(PublicMicOutcome::NoEntry)
        );
        assert_eq!(
            agar_table.interpret_pair("Species alpha", "drug-alpha", &[&generic_rec]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        // Every species, drug, and cut value in this table is made up for tests.
        // n47 & n48: E-test, Etest, and Gradient diffusion methods (empty platform) match gradient_strip.
        let strip_only = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tgradient_strip\tmg/L\tsystemic\t1\t2\t\t\tSYNTHETIC\tv1\t",
        ]);
        let strip_table = BreakpointTable::from_bytes(strip_only.as_bytes()).unwrap();
        let etest_hyphen = amr_rec(Some("0.5"), None, Some("mg/L"), Some("E-test"));
        let etest_plain = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Etest"));
        let gradient_diff = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Gradient diffusion"));
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&etest_hyphen]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&etest_plain]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&gradient_diff]),
            Some(PublicMicOutcome::S)
        );
        assert_eq!(
            strip_table.interpret_pair("Species alpha", "drug-alpha", &[&broth_rec]),
            Some(PublicMicOutcome::NoEntry)
        );

        // Every species, drug, and cut value in these tables is made up for tests.
        // n52: indication coverage ignores ASCII case between method-specific and generic rows.
        let upper_specific = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tURI\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\turi\t4\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        let upper_table = BreakpointTable::from_bytes(upper_specific.as_bytes()).unwrap();
        let broth_two = amr_rec(Some("2"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            upper_table.interpret_pair("Species alpha", "drug-alpha", &[&broth_two]),
            Some(PublicMicOutcome::I)
        );

        // Every species, drug, and cut value in this table is made up for tests.
        let lower_specific = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\turi\t1\t2\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tURI\t4\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        let lower_table = BreakpointTable::from_bytes(lower_specific.as_bytes()).unwrap();
        assert_eq!(
            lower_table.interpret_pair("Species alpha", "drug-alpha", &[&broth_two]),
            Some(PublicMicOutcome::I)
        );
    }

    #[test]
    fn measurement_only_spaced_ops_pair_second_value_and_censor_operators() {
        // Every species, drug, and cut value in this table is made up for tests.
        let text = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tbroth_dilution\tmg/L\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-combo-first\tfirst_component\tmic\tmg/L\tsystemic\t20\t40\t\t\tSYNTHETIC\tv1\t",
            "Species beta\tdrug-beta\tsingle\tmic\tmg/L\tindication_a\t1\t4\t\t\tSYNTHETIC\tv1\t",
            "Species beta\tdrug-beta\tsingle\tmic\tmg/L\tindication_b\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(text.as_bytes()).unwrap();

        // n37 & n57: surrounding spaces on measurement_sign and space between operator and number.
        assert_eq!(
            parse_mic_exact(Some("4"), Some(" <= "), Some("mg/L")),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(4.0),
            })
        );
        assert_eq!(
            parse_mic_exact(Some("<= 8"), None, Some("mg/L")),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(8.0),
            })
        );

        // n28 & n43: blank measurement_value with measurement text alone parses and calls cleanly.
        let mut blank_val_meas_only = amr_rec(Some(""), None, Some("mg/L"), Some("Broth dilution"));
        blank_val_meas_only.measurement = Some("<= 2".into());
        assert_eq!(
            parse_record_mic_exact(&blank_val_meas_only),
            Some(ExactMic {
                op: MicOp::AtMost,
                value: ExactMicValue::Single(2.0),
            })
        );
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &blank_val_meas_only),
            Some((PublicMicOutcome::S, Some(MicOp::AtMost)))
        );
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&blank_val_meas_only]),
            Some(PublicMicOutcome::S)
        );

        let mut none_val_meas_only = amr_rec(None, None, Some("mg/L"), Some("Broth dilution"));
        none_val_meas_only.measurement = Some("8".into());
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-alpha", &[&none_val_meas_only]),
            Some(PublicMicOutcome::R)
        );

        // n44: a/b pair whose first value matches and second value disagrees fails closed.
        let mut second_mismatch = amr_rec(Some("19/1"), None, Some("mg/L"), Some("Broth dilution"));
        second_mismatch.antibiotic = "drug-combo-first".into();
        second_mismatch.measurement = Some("19/2".into());
        assert_eq!(parse_record_mic_exact(&second_mismatch), None);
        assert_eq!(
            table.interpret_pair("Species alpha", "drug-combo-first", &[&second_mismatch]),
            Some(PublicMicOutcome::UnsupportedMeasurement)
        );

        let mut first_mismatch = amr_rec(Some("19/2"), None, Some("mg/L"), Some("Broth dilution"));
        first_mismatch.antibiotic = "drug-combo-first".into();
        first_mismatch.measurement = Some("38/2".into());
        assert_eq!(parse_record_mic_exact(&first_mismatch), None);

        // n31: ambiguous-method records preserve their censor operator and conflict when opposed.
        let amb_method_le = amr_rec(Some("1"), Some("<="), Some("mg/L"), Some("MIC"));
        let amb_method_ge = amr_rec(Some("8"), Some(">="), Some("mg/L"), None);
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &amb_method_le),
            Some((
                PublicMicOutcome::UnsupportedMeasurement,
                Some(MicOp::AtMost)
            ))
        );
        assert_eq!(
            table.interpret_record("Species alpha", "drug-alpha", &amb_method_ge),
            Some((
                PublicMicOutcome::UnsupportedMeasurement,
                Some(MicOp::AtLeast)
            ))
        );
        assert_eq!(
            table.interpret_pair(
                "Species alpha",
                "drug-alpha",
                &[&amb_method_le, &amb_method_ge]
            ),
            Some(PublicMicOutcome::Conflict)
        );

        // n32: multi-indication records preserve their censor operator and conflict when opposed.
        let mut multi_ind_le = amr_rec(Some("1"), Some("<="), Some("mg/L"), Some("Broth dilution"));
        multi_ind_le.antibiotic = "drug-beta".into();
        let mut multi_ind_ge = amr_rec(Some("8"), Some(">="), Some("mg/L"), Some("Broth dilution"));
        multi_ind_ge.antibiotic = "drug-beta".into();
        assert_eq!(
            table.interpret_record("Species beta", "drug-beta", &multi_ind_le),
            Some((
                PublicMicOutcome::UnsupportedMeasurement,
                Some(MicOp::AtMost)
            ))
        );
        assert_eq!(
            table.interpret_record("Species beta", "drug-beta", &multi_ind_ge),
            Some((
                PublicMicOutcome::UnsupportedMeasurement,
                Some(MicOp::AtLeast)
            ))
        );
        assert_eq!(
            table.interpret_pair("Species beta", "drug-beta", &[&multi_ind_le, &multi_ind_ge]),
            Some(PublicMicOutcome::Conflict)
        );
    }

    #[test]
    fn vocabulary_canonicalizes_table_and_record_drug_names() {
        let vocab = synth_vocab(&["drug-alpha"], &[("drug-alpha-syn", "drug-alpha")]);
        let s_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));

        // Every species, drug, and cut value in this table is made up for tests.
        // n23: table row spelling "drug-alpha-syn" canonicalizes via vocab to match record "drug-alpha".
        let table_syn_tsv = tsv(&[
            "Species alpha\tdrug-alpha-syn\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table_syn =
            BreakpointTable::from_bytes_with_vocab(table_syn_tsv.as_bytes(), &vocab).unwrap();
        assert_eq!(
            table_syn.interpret_pair("Species alpha", "drug-alpha", &[&s_rec]),
            Some(PublicMicOutcome::S)
        );

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("syn_table.tsv");
        std::fs::write(&path, &table_syn_tsv).unwrap();
        let file_table = BreakpointTable::from_file_with_vocab(&path, &vocab).unwrap();
        assert_eq!(
            file_table.interpret_pair("Species alpha", "drug-alpha", &[&s_rec]),
            Some(PublicMicOutcome::S)
        );

        // Every species, drug, and cut value in this table is made up for tests.
        // n30: record drug spelling "drug-alpha-syn" canonicalizes via vocab to match table row "drug-alpha".
        let table_canon_tsv = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table_canon =
            BreakpointTable::from_bytes_with_vocab(table_canon_tsv.as_bytes(), &vocab).unwrap();
        assert_eq!(
            table_canon.interpret_record("Species alpha", "drug-alpha-syn", &s_rec),
            Some((PublicMicOutcome::S, Some(MicOp::Exact)))
        );
        assert_eq!(
            table_canon.interpret_pair("Species alpha", "drug-alpha-syn", &[&s_rec]),
            Some(PublicMicOutcome::S)
        );

        // Every species, drug, and cut value in this table is made up for tests.
        // Synonyms folding to the same canonical drug are rejected as duplicate keys.
        let dup_syn_tsv = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
            "Species alpha\tdrug-alpha-syn\tsingle\tmic\tmg/L\tsystemic\t2\t8\t\t\tSYNTHETIC\tv1\t",
        ]);
        assert!(BreakpointTable::from_bytes_with_vocab(dup_syn_tsv.as_bytes(), &vocab).is_err());
    }

    #[test]
    fn combination_rows_call_only_records_naming_drugs_in_row_order() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let vocab = synth_vocab(
            &["madeupone", "madeuptwo"],
            &[("madeupduo", "madeupone-madeuptwo")],
        );
        // Either written order and the one-word name find one table key, the
        // sorted key curation passes as `antibiotic` whatever a record wrote.
        let key = canonical_antibiotic_key("madeupone/madeuptwo", &vocab);
        assert_eq!(key, "madeupone/madeuptwo");
        for name in ["madeuptwo/madeupone", "MadeUpTwo / MadeUpOne", "madeupduo"] {
            assert_eq!(canonical_antibiotic_key(name, &vocab), key, "{name}");
        }
        assert_eq!(
            written_name(" MadeUpTwo  / Made_Up  One "),
            "madeuptwo/made up one"
        );

        let table_of = |row_name: &str, formulation: &str, s_le: &str, r_gt: &str| {
            let row = format!(
                "Species alpha\t{row_name}\t{formulation}\tmic\tmg/L\tsystemic\t{s_le}\t{r_gt}\t\t\tSYNTHETIC\tv1\t"
            );
            BreakpointTable::from_bytes_with_vocab(tsv(&[row.as_str()]).as_bytes(), &vocab).unwrap()
        };
        let rec = |name: &str, value: &str| {
            let mut r = amr_rec(Some(value), None, Some("mg/L"), Some("Broth dilution"));
            r.antibiotic = name.into();
            r
        };
        let outcome = |table: &BreakpointTable, name: &str, value: &str| {
            table.interpret_pair("Species alpha", &key, &[&rec(name, value)])
        };
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);
        let (row_order, other_order) = ("madeupone/madeuptwo", "madeuptwo/madeupone");

        // first_component: the cut values belong to the row's first drug.
        let first = table_of(row_order, "first_component", "3", "7");
        assert_eq!(outcome(&first, row_order, "1/50"), s);
        assert_eq!(outcome(&first, "MadeUpOne / MadeUpTwo", "50/1"), r);
        assert_eq!(outcome(&first, row_order, "1"), s);
        for value in ["50/1", "1/50", "1"] {
            assert_eq!(outcome(&first, other_order, value), unsupported, "{value}");
        }
        assert_eq!(outcome(&first, "madeupduo", "1/50"), unsupported);
        assert_eq!(
            first.interpret_record("Species alpha", &key, &rec(other_order, "<=50/1")),
            Some((
                PublicMicOutcome::UnsupportedMeasurement,
                Some(MicOp::AtMost)
            ))
        );
        let (same, other) = (rec(row_order, "1/50"), rec(other_order, "50/1"));
        assert_eq!(
            first.interpret_pair("Species alpha", &key, &[&same, &other]),
            Some(PublicMicOutcome::Conflict)
        );

        // ratio: numbers that fit the ratio under the other name order get no call.
        let ratio = table_of(row_order, "ratio:1:19", "2", "4");
        assert_eq!(outcome(&ratio, row_order, "2/38"), s);
        assert_eq!(outcome(&ratio, row_order, "8/152"), r);
        for value in ["2/38", "38/2"] {
            assert_eq!(outcome(&ratio, other_order, value), unsupported, "{value}");
        }
        assert_eq!(outcome(&ratio, "madeupduo", "2/38"), unsupported);

        // fixed_second: a fitting second number under the other name order gets no call.
        let fixed = table_of(row_order, "fixed_second:2", "8", "8");
        assert_eq!(outcome(&fixed, row_order, "8/2"), s);
        assert_eq!(outcome(&fixed, row_order, "16/2"), r);
        for value in ["8/2", "2/8"] {
            assert_eq!(outcome(&fixed, other_order, value), unsupported, "{value}");
        }
        assert_eq!(outcome(&fixed, "madeupduo", "8/2"), unsupported);

        // A row written in the unsorted order is read in that order, not the key's.
        let first_rev = table_of(other_order, "first_component", "3", "7");
        assert_eq!(outcome(&first_rev, other_order, "1/50"), s);
        assert_eq!(outcome(&first_rev, row_order, "50/1"), unsupported);
        assert_eq!(outcome(&first_rev, "madeupduo", "1/50"), unsupported);

        // A one-word row calls only records written with the one word.
        let first_duo = table_of("madeupduo", "first_component", "3", "7");
        assert_eq!(outcome(&first_duo, "madeupduo", "1/50"), s);
        assert_eq!(outcome(&first_duo, " MADEUPDUO ", "50/1"), r);
        for name in [row_order, other_order] {
            assert_eq!(outcome(&first_duo, name, "1/50"), unsupported, "{name}");
        }

        // A single row reads no pair, so the name order does not matter there.
        let single = table_of(row_order, "single", "3", "7");
        for name in [row_order, other_order, "madeupduo"] {
            assert_eq!(outcome(&single, name, "1"), s, "{name}");
            assert_eq!(outcome(&single, name, "1/50"), unsupported, "{name}");
        }
    }

    /// One made-up row for "Species alpha", loaded under `vocab`.
    fn combo_table(
        vocab: &Vocabulary,
        row_name: &str,
        formulation: &str,
        s_le: &str,
        r_gt: &str,
    ) -> BreakpointTable {
        let row = format!(
            "Species alpha\t{row_name}\t{formulation}\tmic\tmg/L\tsystemic\t{s_le}\t{r_gt}\t\t\tSYNTHETIC\tv1\t"
        );
        BreakpointTable::from_bytes_with_vocab(tsv(&[row.as_str()]).as_bytes(), vocab).unwrap()
    }

    /// The outcome of one made-up broth record named `name`, found under `key`.
    fn combo_outcome(
        table: &BreakpointTable,
        key: &str,
        name: &str,
        value: &str,
    ) -> Option<PublicMicOutcome> {
        let mut r = amr_rec(Some(value), None, Some("mg/L"), Some("Broth dilution"));
        r.antibiotic = name.into();
        table.interpret_pair("Species alpha", key, &[&r])
    }

    #[test]
    fn combination_rows_match_a_name_for_several_drugs_only_by_its_written_word() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        // `madeupduo` and `madeuppair` are one-word names for the pair in one
        // order and `madeupowt` is one for the other order. The vocabulary
        // folds either hyphen pair onto `madeupone-madeuptwo`.
        let vocab = synth_vocab(
            &["madeupone", "madeuptwo"],
            &[
                ("madeupduo", "madeupone-madeuptwo"),
                ("madeuppair", "madeupone-madeuptwo"),
                ("madeupowt", "madeuptwo-madeupone"),
                ("madeupone-madeuptwo", "madeupone-madeuptwo"),
                ("madeuptwo-madeupone", "madeupone-madeuptwo"),
            ],
        );
        let key = canonical_antibiotic_key("madeupone/madeuptwo", &vocab);
        let words = [
            "madeupduo",
            "madeuppair",
            "madeupowt",
            "madeupone-madeuptwo",
            "madeuptwo-madeupone",
        ];
        for name in words {
            assert_eq!(canonical_antibiotic_key(name, &vocab), key, "{name}");
            assert_eq!(written_name(name), name, "{name}");
        }
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);
        let written_out = ["madeupone/madeuptwo", "madeuptwo/madeupone"];

        // A row written with one of the 5 words calls a record written with
        // the same word and no other, whichever drugs the other word names.
        for row_name in words {
            let table = combo_table(&vocab, row_name, "first_component", "3", "7");
            for name in words {
                let want = if name == row_name { s } else { unsupported };
                assert_eq!(
                    combo_outcome(&table, &key, name, "1/50"),
                    want,
                    "{row_name} {name}"
                );
            }
            assert_eq!(
                combo_outcome(&table, &key, &row_name.to_uppercase(), "50/1"),
                r,
                "{row_name}"
            );
            for name in written_out {
                assert_eq!(
                    combo_outcome(&table, &key, name, "1/50"),
                    unsupported,
                    "{row_name} {name}"
                );
            }
        }

        // A row that writes the drugs out calls none of the 5 words.
        for row_name in written_out {
            let table = combo_table(&vocab, row_name, "first_component", "3", "7");
            for name in words {
                for value in ["1/50", "50/1"] {
                    assert_eq!(
                        combo_outcome(&table, &key, name, value),
                        unsupported,
                        "{row_name} {name} {value}"
                    );
                }
            }
        }
    }

    #[test]
    fn combination_rows_fail_closed_on_repeated_reordered_and_unresolved_names() {
        // Every species, drug name, and cut value in this test is made up.
        let vocab = synth_vocab(&["madeupone", "madeuptwo", "madeupthree"], &[]);
        let s = Some(PublicMicOutcome::S);
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);

        // A drug named twice is one more part than the row writes.
        let pair_key = canonical_antibiotic_key("madeupone/madeuptwo", &vocab);
        let pair = combo_table(&vocab, "madeupone/madeuptwo", "first_component", "3", "7");
        for name in [
            "madeupone/madeuptwo/madeupone",
            "madeupone/madeupone/madeuptwo",
            "madeupone/madeuptwo/madeuptwo",
        ] {
            assert_eq!(canonical_antibiotic_key(name, &vocab), pair_key, "{name}");
            assert_eq!(
                combo_outcome(&pair, &pair_key, name, "1/50"),
                unsupported,
                "{name}"
            );
        }

        // A row that names a drug twice calls a record that names it twice in
        // the same places, and no other.
        let twice_name = "madeupone/madeuptwo/madeupone";
        let twice = combo_table(&vocab, twice_name, "first_component", "3", "7");
        assert_eq!(combo_outcome(&twice, &pair_key, twice_name, "1"), s);
        assert_eq!(
            combo_outcome(&twice, &pair_key, "madeupone/madeupone/madeuptwo", "1"),
            unsupported
        );

        // A drug named twice side by side is compared place by place too.
        let side_name = "madeupone/madeupone/madeuptwo";
        let side = combo_table(&vocab, side_name, "first_component", "3", "7");
        assert_eq!(combo_outcome(&side, &pair_key, side_name, "1"), s);
        for name in [
            "madeupone/madeuptwo",
            "madeupone/madeupone/madeupone/madeuptwo",
            twice_name,
        ] {
            assert_eq!(
                combo_outcome(&side, &pair_key, name, "1"),
                unsupported,
                "{name}"
            );
        }

        // 3 drugs: of their 6 orders, only the row's own gets the call.
        let three_name = "madeupone/madeuptwo/madeupthree";
        let three_key = canonical_antibiotic_key(three_name, &vocab);
        let three = combo_table(&vocab, three_name, "first_component", "3", "7");
        assert_eq!(combo_outcome(&three, &three_key, three_name, "1"), s);
        for name in [
            "madeupone/madeupthree/madeuptwo",
            "madeuptwo/madeupone/madeupthree",
            "madeuptwo/madeupthree/madeupone",
            "madeupthree/madeupone/madeuptwo",
            "madeupthree/madeuptwo/madeupone",
        ] {
            assert_eq!(canonical_antibiotic_key(name, &vocab), three_key, "{name}");
            assert_eq!(
                combo_outcome(&three, &three_key, name, "1"),
                unsupported,
                "{name}"
            );
        }

        // A name that does not resolve is compared as written, whatever its
        // case or padding. `zq` is too short for a spelling guess.
        let raw_key = canonical_antibiotic_key("zq/madeuptwo", &vocab);
        assert_eq!(raw_key, "zq/madeuptwo");
        let raw = combo_table(&vocab, "zq/madeuptwo", "first_component", "3", "7");
        for name in ["zq/madeuptwo", "ZQ/MadeUpTwo", " zq/madeuptwo "] {
            assert_eq!(combo_outcome(&raw, &raw_key, name, "1/50"), s, "{name}");
        }
        assert_eq!(
            combo_outcome(&raw, &raw_key, "madeuptwo/zq", "1/50"),
            unsupported
        );
    }

    #[test]
    fn combination_rows_give_no_call_to_another_written_form_of_the_row_name() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);

        // `madeupzed` is no drug of this vocabulary, so the resolver keeps the
        // fold target `madeupone-madeupzed` whole, as one name. Both hyphen
        // orders and 2 one-word names resolve to it.
        let whole = synth_vocab(
            &["madeupone"],
            &[
                ("madeupone-madeupzed", "madeupone-madeupzed"),
                ("madeupzed-madeupone", "madeupone-madeupzed"),
                ("madeupduo", "madeupone-madeupzed"),
                ("madeupoud", "madeupone-madeupzed"),
            ],
        );
        let whole_key = "madeupone-madeupzed";
        let whole_names = [
            "madeupone-madeupzed",
            "madeupzed-madeupone",
            "madeupduo",
            "madeupoud",
        ];
        for name in whole_names {
            let res = drugs::resolve(name, &whole);
            assert_eq!(res.kind, NameKind::Drug, "{name}");
            assert_eq!(res.components.len(), 1, "{name}");
            assert_eq!(canonical_antibiotic_key(name, &whole), whole_key, "{name}");
        }
        for row_name in whole_names {
            let table = combo_table(&whole, row_name, "first_component", "3", "7");
            for name in whole_names {
                let same = name == row_name;
                assert_eq!(
                    combo_outcome(&table, whole_key, name, "1/50"),
                    if same { s } else { unsupported },
                    "{row_name} {name}"
                );
                assert_eq!(
                    combo_outcome(&table, whole_key, name, "50/1"),
                    if same { r } else { unsupported },
                    "{row_name} {name}"
                );
            }
            assert_eq!(
                combo_outcome(&table, whole_key, &row_name.to_uppercase(), "50/1"),
                r,
                "{row_name}"
            );
        }

        // Two hyphen orders that fold onto one known one-word name: the
        // resolved name holds no `-` and no `/`, and it still names 2 drugs.
        let word = synth_vocab(
            &["madeupduo"],
            &[
                ("madeupone-madeuptwo", "madeupduo"),
                ("madeuptwo-madeupone", "madeupduo"),
            ],
        );
        let word_names = ["madeupone-madeuptwo", "madeuptwo-madeupone", "madeupduo"];
        for name in word_names {
            assert_eq!(canonical_antibiotic_key(name, &word), "madeupduo", "{name}");
        }
        for row_name in word_names {
            let table = combo_table(&word, row_name, "first_component", "3", "7");
            for name in word_names {
                assert_eq!(
                    combo_outcome(&table, "madeupduo", name, "50/1"),
                    if name == row_name { r } else { unsupported },
                    "{row_name} {name}"
                );
            }
        }

        // An alias, a salt, a space for the `/`, and a letter or a space
        // outside ASCII each find the row's key, and each is another written
        // name.
        let forms = synth_vocab_with_salts(
            &["madeupone", "madeuptwo"],
            &[("madeupalias", "madeupone")],
            &[("madeupone sodium", "madeupone")],
        );
        let row_name = "madeupone/madeuptwo";
        let key = canonical_antibiotic_key(row_name, &forms);
        let pair = combo_table(&forms, row_name, "first_component", "3", "7");
        let single = combo_table(&forms, row_name, "single", "3", "7");
        assert_eq!(
            combo_outcome(&pair, &key, " MADEUPONE / MadeUpTwo ", "1/50"),
            s
        );
        for name in [
            "madeupalias/madeuptwo",
            "madeupone sodium/madeuptwo",
            "madeupone madeuptwo",
            "madeup\u{e9}one/madeuptwo",
            "madeupone\u{a0}/madeuptwo",
        ] {
            assert_eq!(canonical_antibiotic_key(name, &forms), key, "{name}");
            assert_eq!(
                combo_outcome(&pair, &key, name, "1/50"),
                unsupported,
                "{name}"
            );
            // A single row reads one number, so every name that finds it keeps its call.
            assert_eq!(combo_outcome(&single, &key, name, "1"), s, "{name}");
        }

        // A row written with the salt calls a record written with the salt.
        let salt_name = "madeupone sodium/madeuptwo";
        let salt = combo_table(&forms, salt_name, "first_component", "3", "7");
        assert_eq!(
            combo_outcome(&salt, &key, "MadeUpOne_Sodium / madeuptwo", "1/50"),
            s
        );
        assert_eq!(combo_outcome(&salt, &key, row_name, "1/50"), unsupported);
    }

    #[test]
    fn combination_rows_fold_the_row_name_as_they_fold_the_record_name() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);
        let vocab = synth_vocab_with_salts(
            &["madeupone", "madeuptwo"],
            &[],
            &[("madeupone sodium", "madeupone")],
        );
        let plain = "madeupone sodium/madeuptwo";
        let key = canonical_antibiotic_key(plain, &vocab);

        // Each row's own name holds a capital, a `_`, a run of spaces or a
        // space beside the `/`. A record written plainly still gets the call.
        for row_name in [
            "MadeUpOne Sodium/MadeUpTwo",
            "madeupone_sodium/madeuptwo",
            "madeupone  sodium/madeuptwo",
            "madeupone sodium / madeuptwo",
            "MadeUpOne_Sodium  /  MadeUpTwo",
        ] {
            assert_eq!(
                canonical_antibiotic_key(row_name, &vocab),
                key,
                "{row_name}"
            );
            let table = combo_table(&vocab, row_name, "first_component", "3", "7");
            assert_eq!(combo_outcome(&table, &key, plain, "1/50"), s, "{row_name}");
            assert_eq!(combo_outcome(&table, &key, plain, "50/1"), r, "{row_name}");
            assert_eq!(
                combo_outcome(&table, &key, row_name, "50/1"),
                r,
                "{row_name}"
            );
            assert_eq!(
                combo_outcome(&table, &key, "madeuptwo/madeupone sodium", "50/1"),
                unsupported,
                "{row_name}"
            );
        }
    }

    #[test]
    fn combination_rows_read_every_underscore_in_a_name_as_a_space() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        // The record writes 2 `_` in its first name; both read as spaces.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let vocab = synth_vocab_with_salts(
            &["madeupthree", "madeupfour"],
            &[],
            &[("madeupthree sodium", "madeupthree")],
        );
        let row_name = "madeupthree sodium/madeupfour";
        let key = canonical_antibiotic_key(row_name, &vocab);
        let table = combo_table(&vocab, row_name, "first_component", "3", "7");
        for record in [
            "madeupthree_sodium_/madeupfour",
            "_madeupthree_sodium/madeupfour",
        ] {
            assert_eq!(written_name(record), row_name, "{record}");
            assert_eq!(combo_outcome(&table, &key, record, "50/1"), r, "{record}");
            assert_eq!(combo_outcome(&table, &key, record, "1/50"), s, "{record}");
        }
    }

    #[test]
    fn combination_rows_join_white_space_beside_every_slash_of_three_drugs() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        // The row names 3 drugs; the record puts white space beside the second `/`.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let vocab = synth_vocab(&["madeupthree", "madeupfour", "madeupfive"], &[]);
        let row_name = "madeupthree/madeupfour/madeupfive";
        let key = canonical_antibiotic_key(row_name, &vocab);
        let table = combo_table(&vocab, row_name, "first_component", "3", "7");
        for record in [
            "madeupthree/madeupfour / madeupfive",
            "madeupthree/madeupfour\t/madeupfive",
            "madeupthree / madeupfour /  madeupfive",
        ] {
            assert_eq!(written_name(record), row_name, "{record}");
            assert_eq!(combo_outcome(&table, &key, record, "50/1"), r, "{record}");
            assert_eq!(combo_outcome(&table, &key, record, "1/50"), s, "{record}");
        }
    }

    #[test]
    fn combination_rows_lower_no_letter_outside_ascii() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);
        let vocab = synth_vocab(&["madeupone", "madeuptwo"], &[]);

        // The resolver drops a letter outside ASCII, so both names find one
        // key. The check lowers ASCII letters alone, so a small and a capital
        // letter outside ASCII make 2 names.
        let small = "madeup\u{e9}one/madeuptwo";
        let capital = "madeup\u{c9}one/madeuptwo";
        let key = canonical_antibiotic_key(small, &vocab);
        for (row_name, other) in [(small, capital), (capital, small)] {
            assert_eq!(
                canonical_antibiotic_key(row_name, &vocab),
                key,
                "{row_name}"
            );
            let table = combo_table(&vocab, row_name, "first_component", "3", "7");
            // The ASCII letters in capitals, the other letter as the row has it.
            let shouted = row_name.to_ascii_uppercase();
            assert_eq!(
                combo_outcome(&table, &key, row_name, "1/50"),
                s,
                "{row_name}"
            );
            assert_eq!(
                combo_outcome(&table, &key, &shouted, "50/1"),
                r,
                "{row_name}"
            );
            for name in [other.to_string(), other.to_ascii_uppercase()] {
                assert_eq!(
                    combo_outcome(&table, &key, &name, "1/50"),
                    unsupported,
                    "{row_name} {name}"
                );
                assert_eq!(
                    combo_outcome(&table, &key, &name, "50/1"),
                    unsupported,
                    "{row_name} {name}"
                );
            }
        }
    }

    #[test]
    fn combination_rows_read_ascii_white_space_inside_a_record_name_as_a_space() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let (s, r) = (Some(PublicMicOutcome::S), Some(PublicMicOutcome::R));
        let vocab = synth_vocab_with_salts(
            &["madeupone", "madeuptwo"],
            &[],
            &[("madeupone sodium", "madeupone")],
        );
        let row_name = "madeupone sodium/madeuptwo";
        let key = canonical_antibiotic_key(row_name, &vocab);
        let table = combo_table(&vocab, row_name, "first_component", "3", "7");

        // A tab, a line feed, a form feed and a carriage return are ASCII
        // white space. Each reads as a space: between 2 words, beside the
        // `/`, and at an end.
        for space in ['\t', '\n', '\u{c}', '\r'] {
            for name in [
                format!("madeupone{space}sodium/madeuptwo"),
                format!("madeupone sodium{space}/{space}madeuptwo"),
                format!("{space}madeupone {space}sodium/madeuptwo{space}"),
            ] {
                assert_eq!(canonical_antibiotic_key(&name, &vocab), key, "{name:?}");
                assert_eq!(combo_outcome(&table, &key, &name, "1/50"), s, "{name:?}");
                assert_eq!(combo_outcome(&table, &key, &name, "50/1"), r, "{name:?}");
            }
        }
    }

    #[test]
    fn combination_rows_give_no_call_to_a_vertical_tab_inside_a_record_name() {
        // Every species, drug name, vocabulary entry, and cut value in this test is made up.
        let s = Some(PublicMicOutcome::S);
        let unsupported = Some(PublicMicOutcome::UnsupportedMeasurement);
        let vocab = synth_vocab_with_salts(
            &["madeupone", "madeuptwo"],
            &[],
            &[("madeupone sodium", "madeupone")],
        );
        let row_name = "madeupone sodium/madeuptwo";
        let key = canonical_antibiotic_key(row_name, &vocab);
        let pair = combo_table(&vocab, row_name, "first_component", "3", "7");
        let single = combo_table(&vocab, row_name, "single", "3", "7");

        // The resolver reads a vertical tab as a space, so each name finds
        // the row's key. A vertical tab is not ASCII white space, so the
        // check keeps it and the name is another name.
        for name in [
            "madeupone\u{b}sodium/madeuptwo",
            "madeupone sodium\u{b}/madeuptwo",
            "madeupone sodium/\u{b}madeuptwo",
        ] {
            assert_eq!(canonical_antibiotic_key(name, &vocab), key, "{name:?}");
            assert_eq!(
                combo_outcome(&pair, &key, name, "1/50"),
                unsupported,
                "{name:?}"
            );
            assert_eq!(
                combo_outcome(&pair, &key, name, "50/1"),
                unsupported,
                "{name:?}"
            );
            // A single row reads one number, so every name that finds it keeps its call.
            assert_eq!(combo_outcome(&single, &key, name, "1"), s, "{name:?}");
        }
    }

    #[test]
    fn generic_mic_and_broth_agar_records_match_mic_only_rows() {
        // Every species, drug, and cut value in this table is made up for tests.
        let mic_only = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let table = BreakpointTable::from_bytes(mic_only.as_bytes()).unwrap();

        // f58: "MIC", None, and "" records match a mic-only drug for both S and R.
        for method in [Some("MIC"), None, Some("")] {
            let s_rec = amr_rec(Some("0.5"), None, Some("mg/L"), method);
            let r_rec = amr_rec(Some("8"), None, Some("mg/L"), method);
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", &s_rec),
                Some((PublicMicOutcome::S, Some(MicOp::Exact))),
                "expected S for method={method:?}"
            );
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", &r_rec),
                Some((PublicMicOutcome::R, Some(MicOp::Exact))),
                "expected R for method={method:?}"
            );
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&s_rec]),
                Some(PublicMicOutcome::S)
            );
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&r_rec]),
                Some(PublicMicOutcome::R)
            );
        }

        // f54: broth-and-agar methods classify as generic and match a mic-only drug.
        for method in ["Broth and agar dilution", "broth/agar"] {
            let s_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some(method));
            let r_rec = amr_rec(Some("8"), None, Some("mg/L"), Some(method));
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", &s_rec),
                Some((PublicMicOutcome::S, Some(MicOp::Exact))),
                "expected S for method={method:?}"
            );
            assert_eq!(
                table.interpret_record("Species alpha", "drug-alpha", &r_rec),
                Some((PublicMicOutcome::R, Some(MicOp::Exact))),
                "expected R for method={method:?}"
            );
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&s_rec]),
                Some(PublicMicOutcome::S)
            );
            assert_eq!(
                table.interpret_pair("Species alpha", "drug-alpha", &[&r_rec]),
                Some(PublicMicOutcome::R)
            );
        }

        // f16: outer spaces on record species are trimmed before table lookup.
        let s_broth = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let r_broth = amr_rec(Some("8"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            table.interpret_record("  Species alpha  ", "drug-alpha", &s_broth),
            Some((PublicMicOutcome::S, Some(MicOp::Exact)))
        );
        assert_eq!(
            table.interpret_record("  Species alpha  ", "drug-alpha", &r_broth),
            Some((PublicMicOutcome::R, Some(MicOp::Exact)))
        );
        assert_eq!(
            table.interpret_pair("  Species alpha  ", "drug-alpha", &[&s_broth]),
            Some(PublicMicOutcome::S)
        );
    }

    #[test]
    fn tsv_load_trims_padded_cells_names_file_path_and_rejects_control_bytes() {
        // Every species, drug, and cut value in this table is made up for tests.
        // f17: leading and trailing ASCII spaces in every data cell trim to the unpadded entries.
        let unpadded_tsv = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmg/L\tsystemic\t1\t4\t2\t2\tSYNTHETIC\tv1\tnote",
            "Species alpha\tdrug-combo-ratio\tratio:1:19\tbroth_dilution\t\u{00b5}g/mL\tsystemic\t2\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        // Every species, drug, and cut value in this table is made up for tests.
        let padded_tsv = tsv(&[
            "  Species alpha  \t drug-alpha \t single \t mic \t mg/L \t systemic \t 1 \t 4 \t 2 \t 2 \t SYNTHETIC \t v1 \t note ",
            " Species alpha \t  drug-combo-ratio  \t ratio:1:19 \t broth_dilution \t \u{00b5}g/mL \t systemic \t 2 \t 4 \t   \t   \t SYNTHETIC \t v1 \t   ",
        ]);
        let unpadded = BreakpointTable::from_bytes(unpadded_tsv.as_bytes()).unwrap();
        let padded = BreakpointTable::from_bytes(padded_tsv.as_bytes()).unwrap();
        assert_eq!(padded.entries(), unpadded.entries());
        assert_eq!(padded.meta().authority, unpadded.meta().authority);
        assert_eq!(padded.meta().edition, unpadded.meta().edition);
        assert_eq!(padded.meta().entries, unpadded.meta().entries);

        let s_rec = amr_rec(Some("0.5"), None, Some("mg/L"), Some("Broth dilution"));
        let r_rec = amr_rec(Some("8"), None, Some("mg/L"), Some("Broth dilution"));
        assert_eq!(
            padded.interpret_record("Species alpha", "drug-alpha", &s_rec),
            unpadded.interpret_record("Species alpha", "drug-alpha", &s_rec)
        );
        assert_eq!(
            padded.interpret_record("Species alpha", "drug-alpha", &s_rec),
            Some((PublicMicOutcome::S, Some(MicOp::Exact)))
        );
        assert_eq!(
            padded.interpret_record("Species alpha", "drug-alpha", &r_rec),
            unpadded.interpret_record("Species alpha", "drug-alpha", &r_rec)
        );
        assert_eq!(
            padded.interpret_record("Species alpha", "drug-alpha", &r_rec),
            Some((PublicMicOutcome::R, Some(MicOp::Exact)))
        );

        // Positive control: valid CRLF table (with UTF-8 units and space padding) loads identically.
        let crlf_tsv = padded_tsv.replace('\n', "\r\n");
        let crlf_table = BreakpointTable::from_bytes(crlf_tsv.as_bytes()).unwrap();
        assert_eq!(crlf_table.entries(), unpadded.entries());

        // f10: from_file_with_vocab names the file path on both missing files and malformed TSVs.
        let vocab = Vocabulary::default();
        let dir = tempfile::tempdir().unwrap();
        let missing_path = dir.path().join("missing_breakpoint_table.tsv");
        let missing_err = BreakpointTable::from_file_with_vocab(&missing_path, &vocab).unwrap_err();
        assert!(
            missing_err
                .to_string()
                .contains(&missing_path.display().to_string()),
            "missing-file error must name path: {missing_err}"
        );

        // Every species, drug, and cut value in this table is made up for tests.
        let bad_unit_tsv = tsv(&[
            "Species alpha\tdrug-alpha\tsingle\tmic\tmm\tsystemic\t1\t4\t\t\tSYNTHETIC\tv1\t",
        ]);
        let malformed_path = dir.path().join("malformed_breakpoint_table.tsv");
        std::fs::write(&malformed_path, &bad_unit_tsv).unwrap();
        let malformed_err =
            BreakpointTable::from_file_with_vocab(&malformed_path, &vocab).unwrap_err();
        assert!(
            malformed_err
                .to_string()
                .contains(&malformed_path.display().to_string()),
            "malformed-table error must name path: {malformed_err}"
        );

        // Synthetic made-up table values.
        // Exhaustively reject all 31 single-cell ASCII control codes (0x00..=0x1F and 0x7F
        // excluding tab and LF) and all 32 Unicode C1 control codes (U+0080..=U+009F,
        // including U+0085 NEL) across all 13 columns on both data row 1 (line 2) and
        // data row 2 (line 3), at start, inner, and end positions before trimming.
        let base_rows: [[&str; 13]; 2] = [
            [
                "Species alpha",
                "drug-alpha",
                "single",
                "mic",
                "mg/L",
                "systemic",
                "10",
                "40",
                "20",
                "20",
                "SYNTHETIC",
                "v1",
                "note alpha",
            ],
            [
                "Species beta",
                "drug-beta",
                "single",
                "broth_dilution",
                "\u{00b5}g/mL",
                "systemic",
                "10",
                "40",
                "20",
                "20",
                "SYNTHETIC",
                "v1",
                "note beta",
            ],
        ];
        let render_two_rows = |rows: &[Vec<String>; 2]| -> String {
            let first = rows[0].join("\t");
            let second = rows[1].join("\t");
            tsv(&[&first, &second])
        };
        let clean_rows: [Vec<String>; 2] = [
            base_rows[0].iter().map(|s| (*s).to_string()).collect(),
            base_rows[1].iter().map(|s| (*s).to_string()).collect(),
        ];
        let clean_table =
            BreakpointTable::from_bytes(render_two_rows(&clean_rows).as_bytes()).unwrap();
        assert_eq!(clean_table.entries().len(), 2);

        let control_chars: Vec<char> = (0x00u8..=0x1Fu8)
            .filter(|&b| b != b'\t' && b != b'\n')
            .chain(std::iter::once(0x7Fu8))
            .map(char::from)
            .chain('\u{0080}'..='\u{009F}')
            .collect();
        assert_eq!(control_chars.len(), 63);

        for (row_idx, expected_line) in [(0usize, "line 2"), (1usize, "line 3")] {
            for (col_idx, &col_name) in REQUIRED_COLUMNS.iter().enumerate() {
                let base_cell = base_rows[row_idx][col_idx];
                let split_at = base_cell.chars().next().map_or(0, char::len_utf8);
                let (head, tail) = base_cell.split_at(split_at);
                for &ctrl in &control_chars {
                    let placements: [(&str, String); 3] = [
                        ("start", format!("{ctrl}{base_cell}")),
                        ("inner", format!("{head}{ctrl}{tail}")),
                        ("end", format!("{base_cell}{ctrl}")),
                    ];
                    for (place, injected) in placements {
                        let mut mutated = clean_rows.clone();
                        mutated[row_idx][col_idx] = injected;
                        let candidate = render_two_rows(&mutated);
                        // A single trailing CR at the end of column 12 (notes) before LF is a
                        // valid CRLF line ending; verify it loads cleanly and reject double CR.
                        if col_idx == 12 && place == "end" && ctrl == '\r' {
                            let crlf_row_table =
                                BreakpointTable::from_bytes(candidate.as_bytes()).unwrap();
                            assert_eq!(crlf_row_table.entries(), clean_table.entries());
                            let mut double_cr = clean_rows.clone();
                            double_cr[row_idx][col_idx] = format!("{base_cell}\r\r");
                            let err =
                                BreakpointTable::from_bytes(render_two_rows(&double_cr).as_bytes())
                                    .unwrap_err();
                            let msg = err.to_string();
                            assert!(
                                msg.contains(expected_line)
                                    && msg.contains(col_name)
                                    && msg.contains("control character"),
                                "expected {expected_line}, {col_name}, and control character for double-CR, got: {msg}"
                            );
                            continue;
                        }
                        let err = BreakpointTable::from_bytes(candidate.as_bytes()).unwrap_err();
                        let msg = err.to_string();
                        assert!(
                            msg.contains(expected_line)
                                && msg.contains(col_name)
                                && msg.contains("control character"),
                            "expected {expected_line}, {col_name}, and control character for U+{:04X} at {place}, got: {msg}",
                            ctrl as u32
                        );
                    }
                    // Control-only notes cell (including whitespace controls that .trim() would
                    // empty out) must also be rejected on both data rows.
                    if col_idx == 12 {
                        let mut only_ctrl = clean_rows.clone();
                        only_ctrl[row_idx][col_idx] = if ctrl == '\r' {
                            "\r\r".to_string()
                        } else {
                            ctrl.to_string()
                        };
                        let err =
                            BreakpointTable::from_bytes(render_two_rows(&only_ctrl).as_bytes())
                                .unwrap_err();
                        let msg = err.to_string();
                        assert!(
                            msg.contains(expected_line)
                                && msg.contains("notes")
                                && msg.contains("control character"),
                            "expected {expected_line}, notes, and control character for control-only U+{:04X}, got: {msg}",
                            ctrl as u32
                        );
                    }
                }
            }
        }

        // Synthetic made-up table values.
        // Control-character load errors through from_file_with_vocab name path, line, and column
        // on both row 1 (ASCII NUL) and row 2 (Unicode C1 controls U+0085 NEL and U+0080).
        let mut nul_first_row = clean_rows.clone();
        nul_first_row[0][0] = "Species\0alpha".to_string();
        let nul_path = dir.path().join("nul_species_table.tsv");
        std::fs::write(&nul_path, render_two_rows(&nul_first_row)).unwrap();
        let nul_err = BreakpointTable::from_file_with_vocab(&nul_path, &vocab).unwrap_err();
        assert!(
            nul_err
                .to_string()
                .contains(&nul_path.display().to_string()),
            "control-character file error must name path: {nul_err}"
        );
        let full_chain = format!("{nul_err:#}");
        assert!(
            full_chain.contains("line 2")
                && full_chain.contains("species")
                && full_chain.contains("control character"),
            "control-character error chain must name line and column: {full_chain}"
        );

        for (file_name, bad_species) in [
            (
                "c1_nel_second_row_table.tsv",
                "\u{0085}Species beta\u{0085}",
            ),
            ("c1_pad_second_row_table.tsv", "Species\u{0080}beta"),
        ] {
            let mut c1_second_row = clean_rows.clone();
            c1_second_row[1][0] = bad_species.to_string();
            let c1_path = dir.path().join(file_name);
            std::fs::write(&c1_path, render_two_rows(&c1_second_row)).unwrap();
            let c1_err = BreakpointTable::from_file_with_vocab(&c1_path, &vocab).unwrap_err();
            assert!(
                c1_err.to_string().contains(&c1_path.display().to_string()),
                "C1 control file error must name path: {c1_err}"
            );
            let c1_chain = format!("{c1_err:#}");
            assert!(
                c1_chain.contains("line 3")
                    && c1_chain.contains("species")
                    && c1_chain.contains("control character"),
                "C1 control error chain must name line 3 and species: {c1_chain}"
            );
        }
    }
}
