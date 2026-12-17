//! Standalone opt-in 3-tier deterministic multi-drug MIC panel QA audit
//! (`multidrug_qa`).
//!
//! Implements the empirically validated cross-drug panel quality-assurance
//! rules from the 4-species CABBAGE multi-drug MIC consistency study
//! (`N = 60,733` quantitative genotyped isolates across *E. coli*,
//! *S. enterica*, *C. jejuni*, and *S. pneumoniae*):
//!
//! 0. **Within-`(study, platform)` WT log2-MIC centering:** Removes the
//!    `36%–59%` assay-floor correlation inflation caused by pooled plate
//!    censoring floors before evaluating any cross-drug MIC shift.
//! 1. **Tier 1 — Same-Class Sister Conflict Flag:** Flags unexplained
//!    high-MIC spikes (`>= +3.0` wells above WT, non-left-censored, zero
//!    canonical class-X AMR) whose co-tested same-class sister drug(s) all sit
//!    at wild-type (`<= +0.5` wells above WT, non-right-censored) — separating
//!    single-drug transcription/unit/lab errors from corroborated biological
//!    resistance.
//! 2. **Tier 2 — Multi-Class Linkage / Sample-Swap Quarantine Flag:** Flags
//!    isolates where `>= 2` (`Warning`) or `>= 3` (`Quarantine`) canonical
//!    high-penetrance drug classes are simultaneously discordant forward
//!    (`AMR-`, `>= +3.0` wells) or reverse (`AMR+`, `<= +0.5` wells), and
//!    summarizes study- and database-bucket-level forward-vs-reverse asymmetry
//!    (`fwd >> rev` indicates pre-WGS MDR plasmid loss; elevated symmetric
//!    `fwd ~ rev` indicates BioSample-to-AST linkage swaps).
//! 3. **Tier 3 — Cross-Class Efflux vs. MDR-Backbone Triage Router:** Computes
//!    the parsimonious 3-feature panel summary (`n_offtarget_amr_classes`,
//!    `mean_other_amr_neg_shift`, `mean_other_all_shift`) and routes every
//!    unexplained spike into four mutually exclusive deterministic buckets:
//!    - [`TriageBucket::MultiClassPlasmidOrSwap`]
//!    - [`TriageBucket::BroadEffluxOrPorinShift`]
//!    - [`TriageBucket::IsolatedSpikeMdrBackbone`]
//!    - [`TriageBucket::IsolatedSpikeCleanBackbone`]
//!
//! This module is strictly opt-in and standalone; it does not modify
//! `crate::analysis::EVALUATION_REVISION`, `crate::curate`, or Revision 14
//! defaults. All aggregate reports enforce a strict zero-ID policy (zero
//! BioSample, SRA/ENA, Assembly, BioProject, or GenBank identifiers).

use crate::curate::Censor;
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Schema tag for strictly aggregate zero-ID [`MultiDrugQaAggregateReport`] JSON outputs.
pub const MULTIDRUG_QA_SCHEMA: &str = "grm-multidrug-qa-v1";

/// Default minimum number of wild-type (`!has_class_amr`) records required in a
/// `(drug, study_group, platform)`, `(drug, study_group)`, or `(drug, platform)`
/// stratum before falling back to a coarser WT median baseline.
pub const DEFAULT_MIN_WT_STRATUM: usize = 10;

/// Default minimum centered shift (in log2 dilutions / wells above WT) defining
/// an unexplained high-MIC spike (`>= +3.0` wells, non-left-censored).
pub const DEFAULT_DISCORDANT_SHIFT_WELLS: f64 = 3.0;

/// Default maximum centered shift (in log2 dilutions / wells above WT) defining
/// wild-type phenotypic consistency (`<= +0.5` wells, non-right-censored).
pub const DEFAULT_WT_MAX_SHIFT_WELLS: f64 = 0.5;

/// Default minimum centered shift on a co-tested same-class sister drug
/// corroborating a biological resistance spike (`>= +2.0` wells, non-left-censored).
pub const DEFAULT_SISTER_CORROBORATION_WELLS: f64 = 2.0;

/// Default minimum canonical high-penetrance drug classes simultaneously
/// discordant to trigger a Tier 2 `Warning` flag.
pub const DEFAULT_LINKAGE_WARN_CLASSES: usize = 2;

/// Default minimum canonical high-penetrance drug classes simultaneously
/// discordant to trigger a Tier 2 `Quarantine` flag.
pub const DEFAULT_LINKAGE_QUARANTINE_CLASSES: usize = 3;

/// Default minimum canonical high-penetrance classes tested on an isolate to
/// enter study/database-bucket rate denominators.
pub const DEFAULT_MIN_CANONICAL_CLASSES_FOR_BUCKET: usize = 4;

/// Default minimum distinct other drug classes tested to deem panel triage
/// context sufficient for Tier 3 cross-class routing.
pub const DEFAULT_MIN_OTHER_CLASSES_FOR_TRIAGE: usize = 2;

/// Default mean shift across other AMR-negative classes triggering
/// [`TriageBucket::BroadEffluxOrPorinShift`] directly (`>= +0.75` wells).
pub const DEFAULT_BROAD_EFFLUX_MEAN_SHIFT: f64 = 0.75;

/// Default moderate mean shift across other AMR-negative classes paired with
/// `>= 2` classes shifted `>= +1.0` well triggering [`TriageBucket::BroadEffluxOrPorinShift`].
pub const DEFAULT_BROAD_EFFLUX_MODERATE_MEAN_SHIFT: f64 = 0.50;

/// Default minimum off-target acquired AMR classes triggering
/// [`TriageBucket::IsolatedSpikeMdrBackbone`].
pub const DEFAULT_MDR_BACKBONE_MIN_OFFTARGET_CLASSES: usize = 2;

/// Default forward-vs-reverse count ratio threshold distinguishing asymmetric
/// pre-WGS plasmid loss (`fwd / rev >= 2.0`) from symmetric linkage swaps.
pub const DEFAULT_ASYMMETRY_RATIO_THRESHOLD: f64 = 2.0;

/// Default maximum `>= 2`-class mismatch rate (0.7%) for a bucket to be
/// classified as [`AsymmetryDiagnosis::Clean`].
pub const DEFAULT_CLEAN_MAX_GE2_RATE: f64 = 0.007;

/// Default maximum `>= 3`-class mismatch rate (0.35%) for a bucket to be
/// classified as [`AsymmetryDiagnosis::Clean`].
pub const DEFAULT_CLEAN_MAX_GE3_RATE: f64 = 0.0035;

/// Default minimum evaluated isolates in a study or database bucket required
/// before emitting a non-`InsufficientData` [`AsymmetryDiagnosis`].
pub const DEFAULT_MIN_BUCKET_ISOLATES: usize = 20;

/// Maps an antibiotic name (case-insensitive) to its disjoint Study D
/// pharmacological class label (e.g., `"BETA_LACTAM"`, `"QUINOLONE"`,
/// `"AMINOGLYCOSIDE"`, `"TETRACYCLINE"`, `"PHENICOL"`, `"FOLATE"`,
/// `"MACROLIDE_MLS"`), returning `"OTHER"` for unrecognized agents.
pub fn canonical_pharm_class(drug: &str) -> &'static str {
    let norm = normalize_drug_name(drug);
    match norm.as_str() {
        // Beta-lactams (penicillins, cephalosporins, monobactams, carbapenems)
        "ampicillin"
        | "amoxicillin"
        | "amoxicillin-clavulanic acid"
        | "ampicillin-sulbactam"
        | "piperacillin"
        | "piperacillin-tazobactam"
        | "ticarcillin-clavulanic acid"
        | "penicillin"
        | "cefazolin"
        | "cefuroxime"
        | "cefoxitin"
        | "cefotetan"
        | "ceftriaxone"
        | "cefotaxime"
        | "ceftazidime"
        | "ceftiofur"
        | "cefpodoxime"
        | "cefepime"
        | "aztreonam"
        | "meropenem"
        | "imipenem"
        | "ertapenem"
        | "cefotaxime-clavulanic acid"
        | "ceftazidime-clavulanic acid"
        | "cefoperazone-sulbactam"
        | "ceftazidime-avibactam"
        | "ceftolozane-tazobactam"
        | "meropenem-vaborbactam"
        | "imipenem-relebactam" => "BETA_LACTAM",
        // Quinolones / fluoroquinolones
        "ciprofloxacin" | "nalidixic acid" | "levofloxacin" | "moxifloxacin" | "enrofloxacin" => {
            "QUINOLONE"
        }
        // Aminoglycosides
        "gentamicin" | "amikacin" | "tobramycin" | "streptomycin" | "kanamycin" => "AMINOGLYCOSIDE",
        // Tetracyclines / glycylcyclines
        "tetracycline" | "minocycline" | "tigecycline" | "doxycycline" => "TETRACYCLINE",
        // Phenicols
        "chloramphenicol" | "florfenicol" => "PHENICOL",
        // Folate pathway
        "trimethoprim-sulfamethoxazole"
        | "tmp-smx"
        | "sxt"
        | "sulfisoxazole"
        | "sulfamethoxazole"
        | "trimethoprim" => "FOLATE",
        // Macrolide / Lincosamide / Ketolide / Streptogramin
        "azithromycin"
        | "erythromycin"
        | "clindamycin"
        | "telithromycin"
        | "quinupristin-dalfopristin" => "MACROLIDE_MLS",
        // Other disjoint classes
        "colistin" | "polymyxin b" => "POLYMYXIN",
        "fosfomycin" => "FOSFOMYCIN",
        "nitrofurantoin" => "NITROFURAN",
        "vancomycin" | "teicoplanin" => "GLYCOPEPTIDE",
        "linezolid" | "tedizolid" => "OXAZOLIDINONE",
        "daptomycin" => "LIPOPEPTIDE",
        "rifampin" | "rifampicin" => "ANSAMYCIN",
        _ => "OTHER",
    }
}

fn normalize_drug_name(drug: &str) -> String {
    let trimmed = drug.trim().to_ascii_lowercase();
    let mut out = String::with_capacity(trimmed.len());
    let mut prev_space = false;
    for ch in trimmed.chars() {
        let mapped = match ch {
            '/' | '_' => '-',
            c if c.is_whitespace() => ' ',
            c => c,
        };
        if mapped == ' ' {
            if !prev_space {
                out.push(' ');
                prev_space = true;
            }
        } else {
            out.push(mapped);
            prev_space = false;
        }
    }
    out
}

fn resolve_pharm_class(drug: &str, supplied: &str) -> String {
    let trimmed = supplied.trim();
    if trimmed.is_empty() {
        canonical_pharm_class(drug).to_string()
    } else {
        trimmed.to_ascii_uppercase()
    }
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
    let sum: f64 = vals.iter().copied().filter(|v| v.is_finite()).sum();
    let cnt = vals.iter().filter(|v| v.is_finite()).count();
    (cnt > 0).then(|| sum / cnt as f64)
}

/// Scans `text` for public sequence/sample accession patterns prohibited by
/// GRM's zero-ID policy (BioSample `SAM[NED]*`, SRA/ENA `[SED]R[RPXS]#####+`,
/// Assembly `GC[AF]_######+`, BioProject `PRJ[NED][A-Z]###+`, and RefSeq/GenBank
/// prefixes such as `NC_######+`, `NZ_...`, `CP######+`).
pub fn contains_disallowed_identifier(text: &str) -> bool {
    let bytes = text.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    while i < n {
        if bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' {
            let start = i;
            while i < n && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            let tok = &text[start..i];
            if token_is_disallowed_identifier(tok) {
                return true;
            }
            if tok.contains('_') {
                let parts: Vec<&str> = tok.split('_').filter(|s| !s.is_empty()).collect();
                for part in &parts {
                    if token_is_disallowed_identifier(part) {
                        return true;
                    }
                }
                for pair in parts.windows(2) {
                    let joined = format!("{}_{}", pair[0], pair[1]);
                    if token_is_disallowed_identifier(&joined) {
                        return true;
                    }
                }
            }
        } else {
            i += 1;
        }
    }
    false
}

fn token_is_disallowed_identifier(tok: &str) -> bool {
    let upper = tok.to_ascii_uppercase();
    let b = upper.as_bytes();
    let len = b.len();

    // BioSample: SAMN / SAME / SAMD followed by >= 4 alphanumeric chars including >= 3 digits.
    if len >= 8
        && (upper.starts_with("SAMN") || upper.starts_with("SAME") || upper.starts_with("SAMD"))
    {
        let rest = &b[4..];
        let digits = rest.iter().filter(|c| c.is_ascii_digit()).count();
        if digits >= 3 && rest.iter().all(u8::is_ascii_alphanumeric) {
            return true;
        }
    }

    // BioProject: PRJNA / PRJEB / PRJDB / PRJEA / PRJDA / PRJNB followed by >= 3 digits.
    if len >= 8 && upper.starts_with("PRJ") {
        let valid_db = matches!(b[3], b'N' | b'E' | b'D') && b[4].is_ascii_uppercase();
        if valid_db && b[5..].iter().all(u8::is_ascii_digit) {
            return true;
        }
    }

    // SRA / ENA run, experiment, sample, study: [SED]R[RPXS] + >= 5 digits (and ERS/SRS/DRS).
    if len >= 8
        && matches!(b[0], b'S' | b'E' | b'D')
        && b[1] == b'R'
        && matches!(b[2], b'R' | b'P' | b'X' | b'S')
        && b[3..].iter().all(u8::is_ascii_digit)
    {
        return true;
    }

    // Assembly accession: GCA_ / GCF_ + >= 6 digits.
    if len >= 10
        && (upper.starts_with("GCA_") || upper.starts_with("GCF_"))
        && b[4..].iter().all(u8::is_ascii_digit)
    {
        return true;
    }

    // RefSeq / GenBank chromosome or contig prefixes: NC_/NZ_/NW_/NM_/NP_/XM_/XP_/WP_ + >= 6 digits
    // (or NZ_ + 4 letters + >= 6 digits), or GenBank 2-letter + >= 6 digits (e.g. CP012345).
    for prefix in [
        "NC_", "NZ_", "NW_", "NM_", "NP_", "XM_", "XP_", "WP_", "AC_", "NG_",
    ] {
        if let Some(rest) = upper.strip_prefix(prefix) {
            let rb = rest.as_bytes();
            let digits = rb.iter().filter(|c| c.is_ascii_digit()).count();
            if digits >= 6 && rb.iter().all(u8::is_ascii_alphanumeric) {
                return true;
            }
        }
    }
    if len >= 8
        && b[0].is_ascii_uppercase()
        && b[1].is_ascii_uppercase()
        && b[2..].iter().all(u8::is_ascii_digit)
    {
        return true;
    }

    false
}

/// Configuration thresholds for the 3-tier deterministic multi-drug panel QA audit.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MultiDrugQaConfig {
    /// Minimum WT records in a `(drug, study_group, platform)` / `(drug, study_group)` /
    /// `(drug, platform)` stratum to use that stratum's WT median. Default `10`.
    pub min_wt_stratum: usize,
    /// Minimum centered shift (wells above WT) for an unexplained high-MIC spike
    /// (`!has_class_amr`, non-left-censored). Default `3.0`.
    pub discordant_shift_wells: f64,
    /// Maximum centered shift (wells above WT) considered phenotypically WT
    /// (non-right-censored). Default `0.5`.
    pub wt_max_shift_wells: f64,
    /// Minimum centered shift on a co-tested same-class sister drug that
    /// corroborates biological resistance (non-left-censored). Default `2.0`.
    pub sister_corroboration_wells: f64,
    /// Minimum simultaneously discordant canonical high-penetrance classes for a
    /// Tier 2 `Warning` flag. Default `2`.
    pub linkage_warn_classes: usize,
    /// Minimum simultaneously discordant canonical high-penetrance classes for a
    /// Tier 2 `Quarantine` flag. Default `3`.
    pub linkage_quarantine_classes: usize,
    /// Minimum canonical high-penetrance classes tested on an isolate to include
    /// it in Tier 2 study/database-bucket rate summaries. Default `4`.
    pub min_canonical_classes_for_bucket: usize,
    /// Minimum other drug classes tested on an isolate for `sufficient_panel_context`
    /// in Tier 3 triage. Default `2`.
    pub min_other_classes_for_triage: usize,
    /// Mean shift across other AMR-negative classes directly classifying a spike
    /// as [`TriageBucket::BroadEffluxOrPorinShift`]. Default `0.75`.
    pub broad_efflux_mean_shift: f64,
    /// Moderate mean shift across other AMR-negative classes paired with `>= 2`
    /// classes shifted `>= +1.0` well classifying [`TriageBucket::BroadEffluxOrPorinShift`].
    /// Default `0.50`.
    pub broad_efflux_moderate_mean_shift: f64,
    /// Minimum off-target acquired AMR classes classifying an isolated spike as
    /// [`TriageBucket::IsolatedSpikeMdrBackbone`]. Default `2`.
    pub mdr_backbone_min_offtarget_classes: usize,
    /// Forward-vs-reverse ratio threshold separating asymmetric plasmid loss
    /// (`fwd >> rev`) from symmetric linkage swaps (`fwd ~ rev`). Default `2.0`.
    pub asymmetry_ratio_threshold: f64,
    /// Maximum `>= 2`-class mismatch rate for [`AsymmetryDiagnosis::Clean`]. Default `0.007`.
    pub clean_max_ge2_rate: f64,
    /// Maximum `>= 3`-class mismatch rate for [`AsymmetryDiagnosis::Clean`]. Default `0.0035`.
    pub clean_max_ge3_rate: f64,
    /// Minimum evaluated isolates in a bucket before assigning a diagnosis other
    /// than [`AsymmetryDiagnosis::InsufficientData`]. Default `20`.
    pub min_bucket_isolates: usize,
}

impl Default for MultiDrugQaConfig {
    fn default() -> Self {
        Self {
            min_wt_stratum: DEFAULT_MIN_WT_STRATUM,
            discordant_shift_wells: DEFAULT_DISCORDANT_SHIFT_WELLS,
            wt_max_shift_wells: DEFAULT_WT_MAX_SHIFT_WELLS,
            sister_corroboration_wells: DEFAULT_SISTER_CORROBORATION_WELLS,
            linkage_warn_classes: DEFAULT_LINKAGE_WARN_CLASSES,
            linkage_quarantine_classes: DEFAULT_LINKAGE_QUARANTINE_CLASSES,
            min_canonical_classes_for_bucket: DEFAULT_MIN_CANONICAL_CLASSES_FOR_BUCKET,
            min_other_classes_for_triage: DEFAULT_MIN_OTHER_CLASSES_FOR_TRIAGE,
            broad_efflux_mean_shift: DEFAULT_BROAD_EFFLUX_MEAN_SHIFT,
            broad_efflux_moderate_mean_shift: DEFAULT_BROAD_EFFLUX_MODERATE_MEAN_SHIFT,
            mdr_backbone_min_offtarget_classes: DEFAULT_MDR_BACKBONE_MIN_OFFTARGET_CLASSES,
            asymmetry_ratio_threshold: DEFAULT_ASYMMETRY_RATIO_THRESHOLD,
            clean_max_ge2_rate: DEFAULT_CLEAN_MAX_GE2_RATE,
            clean_max_ge3_rate: DEFAULT_CLEAN_MAX_GE3_RATE,
            min_bucket_isolates: DEFAULT_MIN_BUCKET_ISOLATES,
        }
    }
}

/// One quantitative drug-isolate MIC measurement entering the multi-drug QA audit.
///
/// Isolates are keyed strictly by integer index `isolate_idx` so raw BioSample,
/// SRA/ENA, or assembly accessions never enter audit structures or reports.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PanelMeasurement {
    /// Zero-ID integer isolate identifier grouping co-tested drugs on one panel.
    pub isolate_idx: usize,
    /// Anonymized study / publication component label (e.g., `"S001"`).
    pub study_group: String,
    /// Coarse database/source bucket (e.g., `"NARMS"`, `"NCBI_NDARO"`, `"PATRIC_MICROREACT"`).
    pub database_bucket: String,
    /// Quantitative AST platform (e.g., `"Sensititre"`, `"Vitek"`, `"Broth"`).
    pub platform: String,
    /// Antibiotic name (normalized case-insensitively).
    pub drug: String,
    /// Disjoint pharmacological class; if empty, inferred via [`canonical_pharm_class`].
    #[serde(default)]
    pub pharm_class: String,
    /// Observed quantitative log2 MIC (mg/L).
    pub log2_mic: f64,
    /// Censoring direction (`Exact`, `AtMost`, `Above`).
    pub censor: Censor,
    /// `true` when the isolate carries a known non-intrinsic subclass-exact AMR
    /// determinant for this drug.
    pub has_class_amr: bool,
    /// `true` when this drug-gene pair belongs to the canonical high-penetrance
    /// Tier 2 linkage/swap audit set.
    #[serde(default)]
    pub is_canonical_high_penetrance: bool,
}

impl PanelMeasurement {
    /// Convenience constructor populating `pharm_class` via [`canonical_pharm_class`].
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        isolate_idx: usize,
        study_group: impl Into<String>,
        database_bucket: impl Into<String>,
        platform: impl Into<String>,
        drug: impl Into<String>,
        log2_mic: f64,
        censor: Censor,
        has_class_amr: bool,
        is_canonical_high_penetrance: bool,
    ) -> Self {
        let drug_s = drug.into();
        let pharm_class = canonical_pharm_class(&drug_s).to_string();
        Self {
            isolate_idx,
            study_group: study_group.into(),
            database_bucket: database_bucket.into(),
            platform: platform.into(),
            drug: drug_s,
            pharm_class,
            log2_mic,
            censor,
            has_class_amr,
            is_canonical_high_penetrance,
        }
    }
}

// ============================================================================
// Step 0: Within-(study, platform) WT log2-MIC centering
// ============================================================================

/// Hierarchy level from which a measurement's wild-type log2-MIC baseline was drawn.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum WtBaselineSource {
    /// Exact `(drug, study_group, platform)` WT median (`count >= min_wt_stratum`).
    StudyPlatform,
    /// Fallback `(drug, study_group)` WT median (`count >= min_wt_stratum`).
    Study,
    /// Fallback `(drug, platform)` WT median (`count >= min_wt_stratum`).
    Platform,
    /// Fallback global `(drug)` WT median across all WT measurements.
    DrugGlobal,
    /// Zero WT observations existed for this drug (`0.0` fallback).
    FallbackZero,
}

/// A deduplicated measurement centered against its within-`(study, platform)`
/// wild-type log2-MIC median.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CenteredMeasurement {
    pub isolate_idx: usize,
    pub study_group: String,
    pub database_bucket: String,
    pub platform: String,
    pub drug: String,
    pub pharm_class: String,
    pub log2_mic: f64,
    pub censor: Censor,
    pub has_class_amr: bool,
    pub is_canonical_high_penetrance: bool,
    /// Wild-type baseline median log2 MIC subtracted from `log2_mic`.
    pub wt_baseline_log2: f64,
    /// Centered shift `log2_mic - wt_baseline_log2` in doubling dilutions (wells).
    pub delta_wells: f64,
    /// Conservative supported lower bound on centered shift (`delta_wells`), when established
    /// by `Exact`, `Above`, or consistent mixed-direction (`Above` + `AtMost`) duplicates.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub supported_min_delta: Option<f64>,
    /// Conservative supported upper bound on centered shift (`delta_wells`), when established
    /// by `Exact`, `AtMost`, or consistent mixed-direction (`Above` + `AtMost`) duplicates.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub supported_max_delta: Option<f64>,
    /// Stratum granularity used to estimate `wt_baseline_log2`.
    pub baseline_source: WtBaselineSource,
}

impl CenteredMeasurement {
    /// Returns `true` iff the measurement's supported lower bound establishes an
    /// elevation of at least `min_wells` above its wild-type baseline.
    #[must_use]
    pub fn is_supported_elevated(&self, min_wells: f64) -> bool {
        self.supported_min_delta
            .is_some_and(|d| d.is_finite() && d >= min_wells)
    }

    /// Returns `true` iff the measurement's supported upper bound establishes a
    /// wild-type MIC at or below `max_wt_wells` above baseline.
    #[must_use]
    pub fn is_supported_wt(&self, max_wt_wells: f64) -> bool {
        self.supported_max_delta
            .is_some_and(|d| d.is_finite() && d <= max_wt_wells)
    }

    /// Returns a censor-safe shift for cross-class elevation averages: uses the
    /// supported lower bound when available (`Exact`, `Above`, or consistent
    /// mixed interval), uses the upper bound when left-censored at or below WT
    /// (`<= 0.0`), and returns `None` for uninformative left-censored positive
    /// upper bounds (e.g., `AtMost(+2)`) or contradictory mixed bounds.
    #[must_use]
    fn censor_safe_elevation_shift(&self) -> Option<f64> {
        if let Some(min_d) = self.supported_min_delta
            && min_d.is_finite()
        {
            return Some(min_d);
        }
        if let Some(max_d) = self.supported_max_delta
            && max_d.is_finite()
            && max_d <= 0.0
        {
            return Some(max_d);
        }
        None
    }
}

/// Aggregate summary of within-`(study, platform)` WT centering.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct WtCenteringSummary {
    pub n_input_measurements: usize,
    pub n_non_finite_dropped: usize,
    pub n_dedup_measurements: usize,
    pub n_distinct_isolates: usize,
    pub n_distinct_drugs: usize,
    pub n_study_platform_strata: usize,
    pub n_used_study_platform: usize,
    pub n_used_study_fallback: usize,
    pub n_used_platform_fallback: usize,
    pub n_used_drug_global_fallback: usize,
    pub n_used_zero_fallback: usize,
}

/// Output of [`center_wt_log2_mics`].
#[derive(Clone, Debug, PartialEq)]
pub struct WtCenteringOutput {
    pub centered: Vec<CenteredMeasurement>,
    pub summary: WtCenteringSummary,
}

/// Deduplicates `(isolate_idx, drug)` measurements deterministically and centers
/// each log2 MIC against its wild-type (`!has_class_amr`) median within
/// `(drug, study_group, platform)`, falling back through `(drug, study_group)`,
/// `(drug, platform)`, and `(drug)` when a stratum has fewer than
/// `min_wt_stratum` WT records.
pub fn center_wt_log2_mics(
    measurements: &[PanelMeasurement],
    min_wt_stratum: usize,
) -> WtCenteringOutput {
    let min_wt = min_wt_stratum.max(1);
    let mut non_finite_dropped = 0usize;

    // Group by (isolate_idx, normalized_drug) deterministically.
    let mut by_pair: BTreeMap<(usize, String), Vec<&PanelMeasurement>> = BTreeMap::new();
    for m in measurements {
        if !m.log2_mic.is_finite() {
            non_finite_dropped += 1;
            continue;
        }
        let drug_norm = normalize_drug_name(&m.drug);
        if drug_norm.is_empty() {
            non_finite_dropped += 1;
            continue;
        }
        by_pair
            .entry((m.isolate_idx, drug_norm))
            .or_default()
            .push(m);
    }

    // Deduplicate each (isolate_idx, drug): prefer Exact rows when computing median,
    // break ties deterministically by (study_group, platform, database_bucket).
    struct DedupRow {
        isolate_idx: usize,
        study_group: String,
        database_bucket: String,
        platform: String,
        drug: String,
        pharm_class: String,
        log2_mic: f64,
        censor: Censor,
        lower_bound_log2: Option<f64>,
        upper_bound_log2: Option<f64>,
        include_in_wt_pool: bool,
        has_class_amr: bool,
        is_canonical_high_penetrance: bool,
    }

    let mut dedup: Vec<DedupRow> = Vec::with_capacity(by_pair.len());
    for ((isolate_idx, drug), mut rows) in by_pair {
        rows.sort_by(|a, b| {
            let ea = u8::from(a.censor != Censor::Exact);
            let eb = u8::from(b.censor != Censor::Exact);
            ea.cmp(&eb)
                .then_with(|| a.study_group.cmp(&b.study_group))
                .then_with(|| a.platform.cmp(&b.platform))
                .then_with(|| a.database_bucket.cmp(&b.database_bucket))
                .then_with(|| a.log2_mic.total_cmp(&b.log2_mic))
        });
        let first = rows[0];
        let exact_vals: Vec<f64> = rows
            .iter()
            .filter(|r| r.censor == Censor::Exact)
            .map(|r| r.log2_mic)
            .collect();
        let (log2_mic, censor, lower_bound_log2, upper_bound_log2, include_in_wt_pool) =
            if !exact_vals.is_empty() {
                let m = median_f64(&exact_vals).unwrap();
                (m, Censor::Exact, Some(m), Some(m), true)
            } else {
                let above_vals: Vec<f64> = rows
                    .iter()
                    .filter(|r| r.censor == Censor::Above)
                    .map(|r| r.log2_mic)
                    .collect();
                let at_most_vals: Vec<f64> = rows
                    .iter()
                    .filter(|r| r.censor == Censor::AtMost)
                    .map(|r| r.log2_mic)
                    .collect();
                if above_vals.is_empty() {
                    let u = median_f64(&at_most_vals).unwrap();
                    (u, Censor::AtMost, None, Some(u), true)
                } else if at_most_vals.is_empty() {
                    let l = median_f64(&above_vals).unwrap();
                    (l, Censor::Above, Some(l), None, true)
                } else {
                    // Mixed censoring directions (`Above` and `AtMost`, no exact value):
                    // preserve the exact supported interval `(lower, upper]` when consistent
                    // instead of inventing an unsupported one-sided bound at the median, and
                    // drop both bounds when duplicates contradict (`lower > upper`).
                    let lower = above_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    let upper = at_most_vals.iter().copied().fold(f64::INFINITY, f64::min);
                    if lower <= upper {
                        (upper, Censor::AtMost, Some(lower), Some(upper), false)
                    } else {
                        (0.5 * (lower + upper), Censor::AtMost, None, None, false)
                    }
                }
            };
        let has_class_amr = rows.iter().any(|r| r.has_class_amr);
        let is_canonical_high_penetrance = rows.iter().any(|r| r.is_canonical_high_penetrance);
        let pharm_class = resolve_pharm_class(&drug, &first.pharm_class);
        dedup.push(DedupRow {
            isolate_idx,
            study_group: first.study_group.trim().to_string(),
            database_bucket: first.database_bucket.trim().to_string(),
            platform: first.platform.trim().to_string(),
            drug,
            pharm_class,
            log2_mic,
            censor,
            lower_bound_log2,
            upper_bound_log2,
            include_in_wt_pool,
            has_class_amr,
            is_canonical_high_penetrance,
        });
    }

    // Collect WT log2-MIC values at each hierarchy level.
    let mut wt_sp: BTreeMap<(String, String, String), Vec<f64>> = BTreeMap::new();
    let mut wt_study: BTreeMap<(String, String), Vec<f64>> = BTreeMap::new();
    let mut wt_plat: BTreeMap<(String, String), Vec<f64>> = BTreeMap::new();
    let mut wt_drug: BTreeMap<String, Vec<f64>> = BTreeMap::new();

    let mut distinct_isolates: BTreeSet<usize> = BTreeSet::new();
    let mut distinct_drugs: BTreeSet<String> = BTreeSet::new();
    let mut distinct_sp_strata: BTreeSet<(String, String)> = BTreeSet::new();

    for r in &dedup {
        distinct_isolates.insert(r.isolate_idx);
        distinct_drugs.insert(r.drug.clone());
        distinct_sp_strata.insert((r.study_group.clone(), r.platform.clone()));
        if !r.has_class_amr && r.include_in_wt_pool {
            wt_sp
                .entry((r.drug.clone(), r.study_group.clone(), r.platform.clone()))
                .or_default()
                .push(r.log2_mic);
            wt_study
                .entry((r.drug.clone(), r.study_group.clone()))
                .or_default()
                .push(r.log2_mic);
            wt_plat
                .entry((r.drug.clone(), r.platform.clone()))
                .or_default()
                .push(r.log2_mic);
            wt_drug.entry(r.drug.clone()).or_default().push(r.log2_mic);
        }
    }

    let med_sp: BTreeMap<(String, String, String), f64> = wt_sp
        .into_iter()
        .filter_map(|(k, v)| (v.len() >= min_wt).then(|| (k, median_f64(&v).unwrap())))
        .collect();
    let med_study: BTreeMap<(String, String), f64> = wt_study
        .into_iter()
        .filter_map(|(k, v)| (v.len() >= min_wt).then(|| (k, median_f64(&v).unwrap())))
        .collect();
    let med_plat: BTreeMap<(String, String), f64> = wt_plat
        .into_iter()
        .filter_map(|(k, v)| (v.len() >= min_wt).then(|| (k, median_f64(&v).unwrap())))
        .collect();
    let med_drug: BTreeMap<String, f64> = wt_drug
        .into_iter()
        .filter_map(|(k, v)| median_f64(&v).map(|m| (k, m)))
        .collect();

    let mut summary = WtCenteringSummary {
        n_input_measurements: measurements.len(),
        n_non_finite_dropped: non_finite_dropped,
        n_dedup_measurements: dedup.len(),
        n_distinct_isolates: distinct_isolates.len(),
        n_distinct_drugs: distinct_drugs.len(),
        n_study_platform_strata: distinct_sp_strata.len(),
        ..WtCenteringSummary::default()
    };

    let mut centered = Vec::with_capacity(dedup.len());
    for r in dedup {
        let (wt_baseline_log2, baseline_source) = if let Some(&m) =
            med_sp.get(&(r.drug.clone(), r.study_group.clone(), r.platform.clone()))
        {
            summary.n_used_study_platform += 1;
            (m, WtBaselineSource::StudyPlatform)
        } else if let Some(&m) = med_study.get(&(r.drug.clone(), r.study_group.clone())) {
            summary.n_used_study_fallback += 1;
            (m, WtBaselineSource::Study)
        } else if let Some(&m) = med_plat.get(&(r.drug.clone(), r.platform.clone())) {
            summary.n_used_platform_fallback += 1;
            (m, WtBaselineSource::Platform)
        } else if let Some(&m) = med_drug.get(&r.drug) {
            summary.n_used_drug_global_fallback += 1;
            (m, WtBaselineSource::DrugGlobal)
        } else {
            summary.n_used_zero_fallback += 1;
            (0.0, WtBaselineSource::FallbackZero)
        };
        let delta_wells = r.log2_mic - wt_baseline_log2;
        let supported_min_delta = r.lower_bound_log2.map(|b| b - wt_baseline_log2);
        let supported_max_delta = r.upper_bound_log2.map(|b| b - wt_baseline_log2);
        centered.push(CenteredMeasurement {
            isolate_idx: r.isolate_idx,
            study_group: r.study_group,
            database_bucket: r.database_bucket,
            platform: r.platform,
            drug: r.drug,
            pharm_class: r.pharm_class,
            log2_mic: r.log2_mic,
            censor: r.censor,
            has_class_amr: r.has_class_amr,
            is_canonical_high_penetrance: r.is_canonical_high_penetrance,
            wt_baseline_log2,
            delta_wells,
            supported_min_delta,
            supported_max_delta,
            baseline_source,
        });
    }

    WtCenteringOutput { centered, summary }
}

// ============================================================================
// Tier 1: Same-Class Sister Conflict Flag
// ============================================================================

/// Outcome of the Tier 1 same-class sister drug conflict check on an unexplained
/// high-MIC spike (`!has_class_amr`, `delta_wells >= +3.0`, non-left-censored).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum SisterConflictStatus {
    /// Co-tested same-class sister drug(s) all sit at WT (`<= +0.5` wells,
    /// non-right-censored): flagged as high-probability single-drug error.
    SameClassSisterConflict,
    /// At least one co-tested same-class sister drug is also elevated
    /// (`>= +2.0` wells, non-left-censored): biologically corroborated.
    Corroborated,
    /// Sister drug(s) tested, but intermediate or right-censored at WT so neither
    /// corroborated nor decisively conflicting.
    Ambiguous,
    /// No co-tested same-class sister drug is present on this isolate's panel.
    NoSisterTested,
}

/// Per-spike Tier 1 evaluation keyed strictly by `isolate_idx`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Tier1SpikeEvaluation {
    pub isolate_idx: usize,
    pub drug: String,
    pub pharm_class: String,
    pub delta_wells: f64,
    pub n_sisters_tested: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sister_max_delta: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sister_min_delta: Option<f64>,
    pub status: SisterConflictStatus,
    pub flagged: bool,
}

/// Per-drug aggregate Tier 1 summary (zero isolate identifiers).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Tier1DrugSummary {
    pub drug: String,
    pub pharm_class: String,
    pub n_unexplained_spikes: usize,
    pub n_with_sister_tested: usize,
    pub n_flagged_conflict: usize,
    pub n_corroborated: usize,
    pub n_ambiguous: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conflict_rate_among_decided: Option<f64>,
}

/// Aggregate zero-ID Tier 1 same-class sister conflict summary.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Tier1AggregateSummary {
    pub n_unexplained_spikes: usize,
    pub n_with_sister_tested: usize,
    pub n_flagged_conflict: usize,
    pub n_corroborated: usize,
    pub n_ambiguous: usize,
    pub n_no_sister_tested: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conflict_rate_among_decided: Option<f64>,
    pub by_drug: Vec<Tier1DrugSummary>,
}

fn is_unexplained_spike(m: &CenteredMeasurement, cfg: &MultiDrugQaConfig) -> bool {
    !m.has_class_amr && m.is_supported_elevated(cfg.discordant_shift_wells)
}

/// Evaluates **Tier 1 — Same-Class Sister Conflict Flag** across WT-centered
/// panel measurements.
pub fn evaluate_tier1_sister_conflicts(
    centered: &[CenteredMeasurement],
    cfg: &MultiDrugQaConfig,
) -> (Vec<Tier1SpikeEvaluation>, Tier1AggregateSummary) {
    let mut by_isolate: BTreeMap<usize, Vec<&CenteredMeasurement>> = BTreeMap::new();
    for m in centered {
        by_isolate.entry(m.isolate_idx).or_default().push(m);
    }

    let mut evals = Vec::new();
    let mut drug_acc: BTreeMap<(String, String), Tier1DrugSummary> = BTreeMap::new();
    let mut agg = Tier1AggregateSummary::default();

    for (isolate_idx, items) in by_isolate {
        for m in &items {
            if !is_unexplained_spike(m, cfg) {
                continue;
            }
            let sisters: Vec<&CenteredMeasurement> = items
                .iter()
                .copied()
                .filter(|other| other.drug != m.drug && other.pharm_class == m.pharm_class)
                .collect();

            let n_sisters_tested = sisters.len();
            let sister_max_delta = sisters
                .iter()
                .map(|s| s.delta_wells)
                .fold(None::<f64>, |acc, v| Some(acc.map_or(v, |a| a.max(v))));
            let sister_min_delta = sisters
                .iter()
                .map(|s| s.delta_wells)
                .fold(None::<f64>, |acc, v| Some(acc.map_or(v, |a| a.min(v))));

            let status = if sisters.is_empty() {
                SisterConflictStatus::NoSisterTested
            } else if sisters
                .iter()
                .any(|s| s.is_supported_elevated(cfg.sister_corroboration_wells))
            {
                SisterConflictStatus::Corroborated
            } else if sisters
                .iter()
                .all(|s| s.is_supported_wt(cfg.wt_max_shift_wells))
            {
                SisterConflictStatus::SameClassSisterConflict
            } else {
                SisterConflictStatus::Ambiguous
            };
            let flagged = status == SisterConflictStatus::SameClassSisterConflict;

            agg.n_unexplained_spikes += 1;
            let d_entry = drug_acc
                .entry((m.drug.clone(), m.pharm_class.clone()))
                .or_insert_with(|| Tier1DrugSummary {
                    drug: m.drug.clone(),
                    pharm_class: m.pharm_class.clone(),
                    ..Tier1DrugSummary::default()
                });
            d_entry.n_unexplained_spikes += 1;
            if n_sisters_tested > 0 {
                agg.n_with_sister_tested += 1;
                d_entry.n_with_sister_tested += 1;
            }
            match status {
                SisterConflictStatus::SameClassSisterConflict => {
                    agg.n_flagged_conflict += 1;
                    d_entry.n_flagged_conflict += 1;
                }
                SisterConflictStatus::Corroborated => {
                    agg.n_corroborated += 1;
                    d_entry.n_corroborated += 1;
                }
                SisterConflictStatus::Ambiguous => {
                    agg.n_ambiguous += 1;
                    d_entry.n_ambiguous += 1;
                }
                SisterConflictStatus::NoSisterTested => {
                    agg.n_no_sister_tested += 1;
                }
            }

            evals.push(Tier1SpikeEvaluation {
                isolate_idx,
                drug: m.drug.clone(),
                pharm_class: m.pharm_class.clone(),
                delta_wells: m.delta_wells,
                n_sisters_tested,
                sister_max_delta,
                sister_min_delta,
                status,
                flagged,
            });
        }
    }

    let decided_tot = agg.n_flagged_conflict + agg.n_corroborated;
    agg.conflict_rate_among_decided =
        (decided_tot > 0).then(|| agg.n_flagged_conflict as f64 / decided_tot as f64);
    agg.by_drug = drug_acc
        .into_values()
        .map(|mut d| {
            let dec = d.n_flagged_conflict + d.n_corroborated;
            d.conflict_rate_among_decided =
                (dec > 0).then(|| d.n_flagged_conflict as f64 / dec as f64);
            d
        })
        .collect();

    (evals, agg)
}

// ============================================================================
// Tier 2: Multi-Class Linkage / Sample-Swap Quarantine Flag & Asymmetry Summary
// ============================================================================

/// Isolate-level Tier 2 multi-class linkage / sample-swap flag severity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum LinkageFlagLevel {
    /// Fewer than `linkage_warn_classes` (default 2) canonical classes discordant.
    Clean,
    /// `>= linkage_warn_classes` (default 2) and `< linkage_quarantine_classes` (default 3)
    /// canonical classes simultaneously discordant forward or reverse.
    Warning,
    /// `>= linkage_quarantine_classes` (default 3) canonical classes simultaneously
    /// discordant forward or reverse: quarantine candidate for plasmid loss or linkage swap.
    Quarantine,
}

/// Direction of simultaneous multi-class canonical discordance on an isolate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum LinkageDirection {
    None,
    /// Forward only (`AMR-`, `>= +3.0` wells).
    ForwardOnly,
    /// Reverse only (`AMR+`, `<= +0.5` wells WT).
    ReverseOnly,
    /// Both forward and reverse canonical discordances triggered.
    Bidirectional,
}

/// Study- or database-bucket-level forward-vs-reverse asymmetry readout.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum AsymmetryDiagnosis {
    /// Fewer than `min_bucket_isolates` isolates with sufficient canonical classes.
    #[default]
    InsufficientData,
    /// Multi-class forward and reverse mismatch rates both sit below clean thresholds.
    Clean,
    /// Elevated forward discordance (`fwd >> rev`, ratio `>= asymmetry_ratio_threshold`):
    /// signature of pre-WGS MDR plasmid loss rather than symmetric sample swaps.
    PlasmidLossAsymmetricFwd,
    /// Elevated symmetric forward and reverse discordance (`fwd ~ rev`):
    /// signature of BioSample-to-AST linkage swaps / metadata mispairing.
    LinkageSwapSymmetric,
    /// Elevated reverse discordance (`rev >> fwd`, ratio `>= asymmetry_ratio_threshold`):
    /// unexpressed/silenced AMR or one-way genotype-to-phenotype mislinkage.
    ReverseDiscordanceDominant,
}

/// Per-isolate Tier 2 canonical high-penetrance linkage evaluation.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Tier2IsolateEvaluation {
    pub isolate_idx: usize,
    pub study_group: String,
    pub database_bucket: String,
    pub n_canonical_classes_tested: usize,
    pub n_canonical_amr_classes: usize,
    pub n_forward_discordant_classes: usize,
    pub n_reverse_discordant_classes: usize,
    /// `true` when the isolate carries `>= 3` canonical AMR classes and ALL of
    /// them test phenotypically wild-type (`<= +0.5` wells, non-right-censored).
    pub all_amr_classes_wt_ge3: bool,
    pub flag_level: LinkageFlagLevel,
    pub direction: LinkageDirection,
}

/// Aggregate Tier 2 mismatch & forward-vs-reverse asymmetry summary for a cohort,
/// study group, or database bucket (zero isolate identifiers).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BucketAsymmetrySummary {
    pub bucket: String,
    pub n_isolates_evaluated: usize,
    pub n_fwd_ge2: usize,
    pub n_fwd_ge3: usize,
    pub n_rev_ge2: usize,
    pub n_rev_ge3: usize,
    pub n_warning: usize,
    pub n_quarantine: usize,
    pub n_ge3_amr_classes: usize,
    pub n_all_ge3_amr_classes_wt: usize,
    pub fwd_ge2_rate: f64,
    pub fwd_ge3_rate: f64,
    pub rev_ge2_rate: f64,
    pub rev_ge3_rate: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub all_ge3_amr_classes_wt_rate: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fwd_to_rev_ratio_ge2: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fwd_to_rev_ratio_ge3: Option<f64>,
    pub asymmetry_diagnosis: AsymmetryDiagnosis,
}

/// Aggregate zero-ID Tier 2 summary across overall cohort, database buckets,
/// and anonymized study groups.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Tier2AggregateSummary {
    pub n_isolates_with_canonical_data: usize,
    pub n_isolates_warning: usize,
    pub n_isolates_quarantine: usize,
    pub overall_bucket_summary: BucketAsymmetrySummary,
    pub by_database_bucket: Vec<BucketAsymmetrySummary>,
    pub by_study_group: Vec<BucketAsymmetrySummary>,
}

fn build_bucket_summary(
    bucket: String,
    evals: &[&Tier2IsolateEvaluation],
    cfg: &MultiDrugQaConfig,
) -> BucketAsymmetrySummary {
    let n = evals.len();
    let mut n_fwd_ge2 = 0usize;
    let mut n_fwd_ge3 = 0usize;
    let mut n_rev_ge2 = 0usize;
    let mut n_rev_ge3 = 0usize;
    let mut n_warning = 0usize;
    let mut n_quarantine = 0usize;
    let mut n_ge3_amr_classes = 0usize;
    let mut n_all_ge3_amr_classes_wt = 0usize;

    for e in evals {
        if e.n_forward_discordant_classes >= cfg.linkage_warn_classes {
            n_fwd_ge2 += 1;
        }
        if e.n_forward_discordant_classes >= cfg.linkage_quarantine_classes {
            n_fwd_ge3 += 1;
        }
        if e.n_reverse_discordant_classes >= cfg.linkage_warn_classes {
            n_rev_ge2 += 1;
        }
        if e.n_reverse_discordant_classes >= cfg.linkage_quarantine_classes {
            n_rev_ge3 += 1;
        }
        match e.flag_level {
            LinkageFlagLevel::Warning => n_warning += 1,
            LinkageFlagLevel::Quarantine => n_quarantine += 1,
            LinkageFlagLevel::Clean => {}
        }
        if e.n_canonical_amr_classes >= cfg.linkage_quarantine_classes {
            n_ge3_amr_classes += 1;
            if e.all_amr_classes_wt_ge3 {
                n_all_ge3_amr_classes_wt += 1;
            }
        }
    }

    let denom = n.max(1) as f64;
    let fwd_ge2_rate = if n > 0 { n_fwd_ge2 as f64 / denom } else { 0.0 };
    let fwd_ge3_rate = if n > 0 { n_fwd_ge3 as f64 / denom } else { 0.0 };
    let rev_ge2_rate = if n > 0 { n_rev_ge2 as f64 / denom } else { 0.0 };
    let rev_ge3_rate = if n > 0 { n_rev_ge3 as f64 / denom } else { 0.0 };
    let all_ge3_amr_classes_wt_rate =
        (n_ge3_amr_classes > 0).then(|| n_all_ge3_amr_classes_wt as f64 / n_ge3_amr_classes as f64);
    let fwd_to_rev_ratio_ge2 = (n_rev_ge2 > 0).then(|| n_fwd_ge2 as f64 / n_rev_ge2 as f64);
    let fwd_to_rev_ratio_ge3 = (n_rev_ge3 > 0).then(|| n_fwd_ge3 as f64 / n_rev_ge3 as f64);

    let asymmetry_diagnosis = if n < cfg.min_bucket_isolates {
        AsymmetryDiagnosis::InsufficientData
    } else if fwd_ge2_rate < cfg.clean_max_ge2_rate
        && rev_ge2_rate < cfg.clean_max_ge2_rate
        && fwd_ge3_rate < cfg.clean_max_ge3_rate
        && rev_ge3_rate < cfg.clean_max_ge3_rate
    {
        AsymmetryDiagnosis::Clean
    } else {
        // Prefer severe >=3-class counts when sufficiently supported; otherwise >=2-class counts.
        let (f_cnt, r_cnt) = if n_fwd_ge3 + n_rev_ge3 >= 3 {
            (n_fwd_ge3, n_rev_ge3)
        } else {
            (n_fwd_ge2, n_rev_ge2)
        };
        let ratio_thr = cfg.asymmetry_ratio_threshold.max(1.0);
        if f_cnt + r_cnt < 2 {
            AsymmetryDiagnosis::Clean
        } else if f_cnt > 0 && (r_cnt == 0 || (f_cnt as f64) / (r_cnt as f64) >= ratio_thr) {
            AsymmetryDiagnosis::PlasmidLossAsymmetricFwd
        } else if r_cnt > 0 && (f_cnt == 0 || (r_cnt as f64) / (f_cnt as f64) >= ratio_thr) {
            AsymmetryDiagnosis::ReverseDiscordanceDominant
        } else {
            AsymmetryDiagnosis::LinkageSwapSymmetric
        }
    };

    BucketAsymmetrySummary {
        bucket,
        n_isolates_evaluated: n,
        n_fwd_ge2,
        n_fwd_ge3,
        n_rev_ge2,
        n_rev_ge3,
        n_warning,
        n_quarantine,
        n_ge3_amr_classes,
        n_all_ge3_amr_classes_wt,
        fwd_ge2_rate,
        fwd_ge3_rate,
        rev_ge2_rate,
        rev_ge3_rate,
        all_ge3_amr_classes_wt_rate,
        fwd_to_rev_ratio_ge2,
        fwd_to_rev_ratio_ge3,
        asymmetry_diagnosis,
    }
}

/// Evaluates **Tier 2 — Multi-Class Linkage / Sample-Swap Quarantine Flag** and
/// computes study- and database-bucket forward-vs-reverse asymmetry summaries.
pub fn evaluate_tier2_linkage_audit(
    centered: &[CenteredMeasurement],
    cfg: &MultiDrugQaConfig,
) -> (Vec<Tier2IsolateEvaluation>, Tier2AggregateSummary) {
    let mut by_isolate: BTreeMap<usize, Vec<&CenteredMeasurement>> = BTreeMap::new();
    for m in centered {
        if m.is_canonical_high_penetrance {
            by_isolate.entry(m.isolate_idx).or_default().push(m);
        }
    }

    let mut evals = Vec::with_capacity(by_isolate.len());
    let mut n_isolates_warning = 0usize;
    let mut n_isolates_quarantine = 0usize;

    for (isolate_idx, items) in by_isolate {
        let first = items[0];
        let mut by_cls: BTreeMap<&str, Vec<&CenteredMeasurement>> = BTreeMap::new();
        for m in &items {
            by_cls.entry(m.pharm_class.as_str()).or_default().push(m);
        }

        let n_canonical_classes_tested = by_cls.len();
        let mut n_canonical_amr_classes = 0usize;
        let mut n_forward_discordant_classes = 0usize;
        let mut n_reverse_discordant_classes = 0usize;

        for clist in by_cls.values() {
            // Forward discordant in class: zero canonical AMR across class AND at least one
            // canonical drug has a supported elevation >= discordant_shift_wells.
            if clist.iter().all(|m| !m.has_class_amr)
                && clist
                    .iter()
                    .any(|m| m.is_supported_elevated(cfg.discordant_shift_wells))
            {
                n_forward_discordant_classes += 1;
            }
            // Reverse discordant in class: >= 1 drug has canonical AMR AND every AMR-positive
            // drug in the class has a supported upper bound <= wt_max_shift_wells.
            let amr_drugs: Vec<&CenteredMeasurement> =
                clist.iter().copied().filter(|m| m.has_class_amr).collect();
            if !amr_drugs.is_empty() {
                n_canonical_amr_classes += 1;
                if amr_drugs
                    .iter()
                    .all(|m| m.is_supported_wt(cfg.wt_max_shift_wells))
                {
                    n_reverse_discordant_classes += 1;
                }
            }
        }

        let fwd_warn = n_forward_discordant_classes >= cfg.linkage_warn_classes;
        let rev_warn = n_reverse_discordant_classes >= cfg.linkage_warn_classes;
        let fwd_quar = n_forward_discordant_classes >= cfg.linkage_quarantine_classes;
        let rev_quar = n_reverse_discordant_classes >= cfg.linkage_quarantine_classes;

        let flag_level = if fwd_quar || rev_quar {
            n_isolates_quarantine += 1;
            LinkageFlagLevel::Quarantine
        } else if fwd_warn || rev_warn {
            n_isolates_warning += 1;
            LinkageFlagLevel::Warning
        } else {
            LinkageFlagLevel::Clean
        };

        let direction = match (fwd_warn, rev_warn) {
            (false, false) => LinkageDirection::None,
            (true, false) => LinkageDirection::ForwardOnly,
            (false, true) => LinkageDirection::ReverseOnly,
            (true, true) => LinkageDirection::Bidirectional,
        };

        let all_amr_classes_wt_ge3 = n_canonical_amr_classes >= cfg.linkage_quarantine_classes
            && n_reverse_discordant_classes == n_canonical_amr_classes;

        evals.push(Tier2IsolateEvaluation {
            isolate_idx,
            study_group: first.study_group.clone(),
            database_bucket: first.database_bucket.clone(),
            n_canonical_classes_tested,
            n_canonical_amr_classes,
            n_forward_discordant_classes,
            n_reverse_discordant_classes,
            all_amr_classes_wt_ge3,
            flag_level,
            direction,
        });
    }

    // Aggregate bucket and study asymmetry summaries over isolates meeting the
    // canonical core-class denominator (`>= min_canonical_classes_for_bucket`).
    let eligible: Vec<&Tier2IsolateEvaluation> = evals
        .iter()
        .filter(|e| e.n_canonical_classes_tested >= cfg.min_canonical_classes_for_bucket)
        .collect();
    let overall_bucket_summary = build_bucket_summary("ALL".to_string(), &eligible, cfg);

    let mut by_db: BTreeMap<String, Vec<&Tier2IsolateEvaluation>> = BTreeMap::new();
    let mut by_study: BTreeMap<String, Vec<&Tier2IsolateEvaluation>> = BTreeMap::new();
    for &e in &eligible {
        by_db.entry(e.database_bucket.clone()).or_default().push(e);
        by_study.entry(e.study_group.clone()).or_default().push(e);
    }

    let by_database_bucket = by_db
        .into_iter()
        .map(|(k, v)| build_bucket_summary(k, &v, cfg))
        .collect();
    let by_study_group = by_study
        .into_iter()
        .map(|(k, v)| build_bucket_summary(k, &v, cfg))
        .collect();

    let agg = Tier2AggregateSummary {
        n_isolates_with_canonical_data: evals.len(),
        n_isolates_warning,
        n_isolates_quarantine,
        overall_bucket_summary,
        by_database_bucket,
        by_study_group,
    };

    (evals, agg)
}

// ============================================================================
// Tier 3: Cross-Class Efflux vs. MDR-Backbone Triage Router
// ============================================================================

/// Four mutually exclusive deterministic triage buckets from Study D for
/// unexplained high-MIC spikes (`!has_class_amr`, `delta_wells >= +3.0` wells).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum TriageBucket {
    /// Bucket A: `>= 2` other AMR-negative drug classes also jump `>= +3.0` wells
    /// (whole-MDR-plasmid loss before WGS, assembly dropout, or linkage swap).
    MultiClassPlasmidOrSwap,
    /// Bucket B: subtle broad cross-class elevation across other AMR-negative
    /// classes (`mean >= +0.75w`, OR `>= 2` classes `>= +2.0w`, OR `>= 2` classes
    /// `>= +1.0w` with `mean >= +0.50w`) — route to efflux/porin inspection.
    BroadEffluxOrPorinShift,
    /// Bucket C: other AMR-negative classes flat, on an MDR genetic/phenotypic
    /// backbone (`n_offtarget_amr_classes >= 2` or `>= 2` other classes `>= +3.0w`) —
    /// route to raw-read plasmid/cassette loss or catalog-gap recovery.
    IsolatedSpikeMdrBackbone,
    /// Bucket D: isolated single-drug spike on a clean genome backbone —
    /// uncatalogued single-drug locus or single-drug lab/unit/baseline artifact.
    IsolatedSpikeCleanBackbone,
}

/// Parsimonious 3-feature Study D cross-class + off-target AMR summary
/// (`LODB AUROC 0.771`, median within-study `0.752` across 47 cohorts).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TriageFeatures {
    /// Distinct non-intrinsic acquired AMR classes strictly excluding the
    /// trigger drug's pharmacological class.
    pub n_offtarget_amr_classes: usize,
    /// Class-averaged centered log2-MIC shift across other AMR-negative classes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_other_amr_neg_shift: Option<f64>,
    /// Class-averaged centered log2-MIC shift across ALL other tested classes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_other_all_shift: Option<f64>,
}

/// Per-spike Tier 3 triage routing record keyed strictly by `isolate_idx`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Tier3SpikeTriage {
    pub isolate_idx: usize,
    pub drug: String,
    pub pharm_class: String,
    pub delta_wells: f64,
    pub features: TriageFeatures,
    pub n_other_classes_tested: usize,
    pub n_other_amr_neg_classes: usize,
    pub n_other_amr_neg_classes_ge1: usize,
    pub n_other_amr_neg_classes_ge2: usize,
    pub n_other_amr_neg_classes_ge3: usize,
    pub n_other_all_classes_ge3: usize,
    /// `true` when at least `min_other_classes_for_triage` (default 2) other
    /// pharmacological classes were co-tested on the panel.
    pub sufficient_panel_context: bool,
    pub bucket: TriageBucket,
}

/// Aggregate count, share, and mean 3-feature profile for one [`TriageBucket`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TriageBucketStats {
    pub bucket: TriageBucket,
    pub count: usize,
    pub share: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_n_offtarget_amr_classes: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_other_amr_neg_shift: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_other_all_shift: Option<f64>,
}

/// Per-drug aggregate Tier 3 bucket counts (zero isolate identifiers).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Tier3DrugSummary {
    pub drug: String,
    pub pharm_class: String,
    pub n_spikes: usize,
    pub n_multi_class_plasmid_or_swap: usize,
    pub n_broad_efflux_or_porin_shift: usize,
    pub n_isolated_spike_mdr_backbone: usize,
    pub n_isolated_spike_clean_backbone: usize,
}

/// Aggregate zero-ID Tier 3 triage summary.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Tier3AggregateSummary {
    pub n_unexplained_spikes_triaged: usize,
    pub n_sufficient_panel_context: usize,
    pub buckets: Vec<TriageBucketStats>,
    pub by_drug: Vec<Tier3DrugSummary>,
}

/// Evaluates **Tier 3 — Cross-Class Efflux vs. MDR-Backbone Triage Router**
/// on WT-centered measurements.
///
/// `extra_acquired_amr_classes` optionally maps `isolate_idx` to the isolate's
/// full set of non-intrinsic acquired AMR pharmacological classes (including
/// classes not present on the MIC panel); when omitted or empty for an isolate,
/// off-target AMR classes are derived from other tested drugs with
/// `has_class_amr == true`.
pub fn evaluate_tier3_triage(
    centered: &[CenteredMeasurement],
    extra_acquired_amr_classes: Option<&BTreeMap<usize, BTreeSet<String>>>,
    cfg: &MultiDrugQaConfig,
) -> (Vec<Tier3SpikeTriage>, Tier3AggregateSummary) {
    let mut by_isolate: BTreeMap<usize, Vec<&CenteredMeasurement>> = BTreeMap::new();
    for m in centered {
        by_isolate.entry(m.isolate_idx).or_default().push(m);
    }

    let mut triaged = Vec::new();
    let mut drug_acc: BTreeMap<(String, String), Tier3DrugSummary> = BTreeMap::new();
    let mut n_sufficient_panel_context = 0usize;

    for (isolate_idx, items) in by_isolate {
        for m in &items {
            if !is_unexplained_spike(m, cfg) {
                continue;
            }

            let mut other_all_by_cls: BTreeMap<&str, Vec<&CenteredMeasurement>> = BTreeMap::new();
            let mut other_amrneg_by_cls: BTreeMap<&str, Vec<&CenteredMeasurement>> =
                BTreeMap::new();
            let mut offtarget_amr_classes: BTreeSet<String> = BTreeSet::new();

            if let Some(extra_map) = extra_acquired_amr_classes
                && let Some(extra_set) = extra_map.get(&isolate_idx)
            {
                for cls in extra_set {
                    let norm_cls = cls.trim().to_ascii_uppercase();
                    if !norm_cls.is_empty() && norm_cls != m.pharm_class {
                        offtarget_amr_classes.insert(norm_cls);
                    }
                }
            }

            for &other in &items {
                if other.pharm_class == m.pharm_class {
                    continue;
                }
                other_all_by_cls
                    .entry(other.pharm_class.as_str())
                    .or_default()
                    .push(other);
                if other.has_class_amr {
                    offtarget_amr_classes.insert(other.pharm_class.clone());
                } else {
                    other_amrneg_by_cls
                        .entry(other.pharm_class.as_str())
                        .or_default()
                        .push(other);
                }
            }

            let n_other_classes_tested = other_all_by_cls.len();
            let n_other_amr_neg_classes = other_amrneg_by_cls.len();
            let sufficient_panel_context =
                n_other_classes_tested >= cfg.min_other_classes_for_triage;
            if sufficient_panel_context {
                n_sufficient_panel_context += 1;
            }

            // Censor-aware class-averaged shifts across other AMR-negative classes:
            // exclude unsupported positive left-censored upper bounds (e.g. `AtMost(+2)`)
            // and contradictory mixed bounds so efflux routing only reflects supported shifts.
            let mut cls_means_amrneg = Vec::with_capacity(n_other_amr_neg_classes);
            let mut n_ge1 = 0usize;
            let mut n_ge2 = 0usize;
            let mut n_ge3 = 0usize;
            for clist in other_amrneg_by_cls.values() {
                let vals: Vec<f64> = clist
                    .iter()
                    .filter_map(|x| x.censor_safe_elevation_shift())
                    .collect();
                if let Some(cm) = mean_f64(&vals) {
                    cls_means_amrneg.push(cm);
                }
                if clist.iter().any(|x| x.is_supported_elevated(1.0)) {
                    n_ge1 += 1;
                }
                if clist.iter().any(|x| x.is_supported_elevated(2.0)) {
                    n_ge2 += 1;
                }
                if clist
                    .iter()
                    .any(|x| x.is_supported_elevated(cfg.discordant_shift_wells))
                {
                    n_ge3 += 1;
                }
            }
            let mean_other_amr_neg_shift = mean_f64(&cls_means_amrneg);

            // Censor-aware class-averaged shifts across ALL other tested classes.
            let mut cls_means_all = Vec::with_capacity(n_other_classes_tested);
            let mut n_all_ge3 = 0usize;
            for clist in other_all_by_cls.values() {
                let vals: Vec<f64> = clist
                    .iter()
                    .filter_map(|x| x.censor_safe_elevation_shift())
                    .collect();
                if let Some(cm) = mean_f64(&vals) {
                    cls_means_all.push(cm);
                }
                if clist
                    .iter()
                    .any(|x| x.is_supported_elevated(cfg.discordant_shift_wells))
                {
                    n_all_ge3 += 1;
                }
            }
            let mean_other_all_shift = mean_f64(&cls_means_all);
            let n_offtarget_amr_classes = offtarget_amr_classes.len();

            // Mutually exclusive 4-bucket Study D decision tree.
            let bucket = if n_ge3 >= 2 {
                TriageBucket::MultiClassPlasmidOrSwap
            } else if mean_other_amr_neg_shift.is_some_and(|v| v >= cfg.broad_efflux_mean_shift)
                || n_ge2 >= 2
                || (n_ge1 >= 2
                    && mean_other_amr_neg_shift
                        .is_some_and(|v| v >= cfg.broad_efflux_moderate_mean_shift))
            {
                TriageBucket::BroadEffluxOrPorinShift
            } else if n_offtarget_amr_classes >= cfg.mdr_backbone_min_offtarget_classes
                || n_all_ge3 >= 2
            {
                TriageBucket::IsolatedSpikeMdrBackbone
            } else {
                TriageBucket::IsolatedSpikeCleanBackbone
            };

            let d_entry = drug_acc
                .entry((m.drug.clone(), m.pharm_class.clone()))
                .or_insert_with(|| Tier3DrugSummary {
                    drug: m.drug.clone(),
                    pharm_class: m.pharm_class.clone(),
                    ..Tier3DrugSummary::default()
                });
            d_entry.n_spikes += 1;
            match bucket {
                TriageBucket::MultiClassPlasmidOrSwap => {
                    d_entry.n_multi_class_plasmid_or_swap += 1;
                }
                TriageBucket::BroadEffluxOrPorinShift => {
                    d_entry.n_broad_efflux_or_porin_shift += 1;
                }
                TriageBucket::IsolatedSpikeMdrBackbone => {
                    d_entry.n_isolated_spike_mdr_backbone += 1;
                }
                TriageBucket::IsolatedSpikeCleanBackbone => {
                    d_entry.n_isolated_spike_clean_backbone += 1;
                }
            }

            triaged.push(Tier3SpikeTriage {
                isolate_idx,
                drug: m.drug.clone(),
                pharm_class: m.pharm_class.clone(),
                delta_wells: m.delta_wells,
                features: TriageFeatures {
                    n_offtarget_amr_classes,
                    mean_other_amr_neg_shift,
                    mean_other_all_shift,
                },
                n_other_classes_tested,
                n_other_amr_neg_classes,
                n_other_amr_neg_classes_ge1: n_ge1,
                n_other_amr_neg_classes_ge2: n_ge2,
                n_other_amr_neg_classes_ge3: n_ge3,
                n_other_all_classes_ge3: n_all_ge3,
                sufficient_panel_context,
                bucket,
            });
        }
    }

    let total = triaged.len();
    let all_buckets = [
        TriageBucket::MultiClassPlasmidOrSwap,
        TriageBucket::BroadEffluxOrPorinShift,
        TriageBucket::IsolatedSpikeMdrBackbone,
        TriageBucket::IsolatedSpikeCleanBackbone,
    ];
    let buckets: Vec<TriageBucketStats> = all_buckets
        .into_iter()
        .map(|b| {
            let matching: Vec<&Tier3SpikeTriage> =
                triaged.iter().filter(|t| t.bucket == b).collect();
            let count = matching.len();
            let share = if total > 0 {
                count as f64 / total as f64
            } else {
                0.0
            };
            let offtarget_vals: Vec<f64> = matching
                .iter()
                .map(|t| t.features.n_offtarget_amr_classes as f64)
                .collect();
            let amrneg_vals: Vec<f64> = matching
                .iter()
                .filter_map(|t| t.features.mean_other_amr_neg_shift)
                .collect();
            let all_vals: Vec<f64> = matching
                .iter()
                .filter_map(|t| t.features.mean_other_all_shift)
                .collect();
            TriageBucketStats {
                bucket: b,
                count,
                share,
                mean_n_offtarget_amr_classes: mean_f64(&offtarget_vals),
                mean_other_amr_neg_shift: mean_f64(&amrneg_vals),
                mean_other_all_shift: mean_f64(&all_vals),
            }
        })
        .collect();

    let agg = Tier3AggregateSummary {
        n_unexplained_spikes_triaged: total,
        n_sufficient_panel_context,
        buckets,
        by_drug: drug_acc.into_values().collect(),
    };

    (triaged, agg)
}

// ============================================================================
// Unified 3-Tier Audit Entrypoint & Strictly Aggregate Zero-ID Report
// ============================================================================

/// Strictly aggregate, zero-ID report summarizing WT centering and all 3 tiers
/// of the multi-drug panel QA audit.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MultiDrugQaAggregateReport {
    pub schema: String,
    pub zero_id_enforced: bool,
    pub config: MultiDrugQaConfig,
    pub centering: WtCenteringSummary,
    pub tier1_sister_conflict: Tier1AggregateSummary,
    pub tier2_linkage_audit: Tier2AggregateSummary,
    pub tier3_triage: Tier3AggregateSummary,
}

impl MultiDrugQaAggregateReport {
    /// Verifies that the JSON serialization of this aggregate report contains
    /// zero BioSample, SRA/ENA, Assembly, BioProject, or GenBank accession IDs.
    pub fn verify_zero_ids(&self) -> Result<()> {
        let json = serde_json::to_string(self)?;
        ensure!(
            !contains_disallowed_identifier(&json),
            "zero-ID policy violation: disallowed accession identifier detected in aggregate multi-drug QA report"
        );
        Ok(())
    }
}

/// Complete output of [`audit_multidrug_panel`], pairing in-memory per-isolate
/// deterministic flags (keyed strictly by integer `isolate_idx`) with a
/// strictly aggregate zero-ID [`MultiDrugQaAggregateReport`].
#[derive(Clone, Debug, PartialEq)]
pub struct MultiDrugQaAuditResult {
    pub centered: Vec<CenteredMeasurement>,
    pub tier1: Vec<Tier1SpikeEvaluation>,
    pub tier2: Vec<Tier2IsolateEvaluation>,
    pub tier3: Vec<Tier3SpikeTriage>,
    pub aggregate: MultiDrugQaAggregateReport,
}

/// Runs the full 3-tier deterministic multi-drug panel QA audit (within-`(study,
/// platform)` WT centering + Tier 1 sister-drug conflict + Tier 2 multi-class
/// linkage/swap quarantine & asymmetry + Tier 3 efflux vs. MDR-backbone triage).
pub fn audit_multidrug_panel(
    measurements: &[PanelMeasurement],
    extra_acquired_amr_classes: Option<&BTreeMap<usize, BTreeSet<String>>>,
    cfg: &MultiDrugQaConfig,
) -> MultiDrugQaAuditResult {
    let wt = center_wt_log2_mics(measurements, cfg.min_wt_stratum);
    let (tier1, tier1_agg) = evaluate_tier1_sister_conflicts(&wt.centered, cfg);
    let (tier2, tier2_agg) = evaluate_tier2_linkage_audit(&wt.centered, cfg);
    let (tier3, tier3_agg) = evaluate_tier3_triage(&wt.centered, extra_acquired_amr_classes, cfg);

    let aggregate = MultiDrugQaAggregateReport {
        schema: MULTIDRUG_QA_SCHEMA.to_string(),
        zero_id_enforced: true,
        config: *cfg,
        centering: wt.summary,
        tier1_sister_conflict: tier1_agg,
        tier2_linkage_audit: tier2_agg,
        tier3_triage: tier3_agg,
    };

    MultiDrugQaAuditResult {
        centered: wt.centered,
        tier1,
        tier2,
        tier3,
        aggregate,
    }
}

/// Runs [`audit_multidrug_panel`] and enforces the strict zero-ID gate before
/// returning the strictly aggregate [`MultiDrugQaAggregateReport`], rejecting
/// any study, database, platform, or drug metadata carrying raw accession IDs.
pub fn audit_multidrug_panel_zero_id(
    measurements: &[PanelMeasurement],
    extra_acquired_amr_classes: Option<&BTreeMap<usize, BTreeSet<String>>>,
    cfg: &MultiDrugQaConfig,
) -> Result<MultiDrugQaAggregateReport> {
    let result = audit_multidrug_panel(measurements, extra_acquired_amr_classes, cfg);
    result.aggregate.verify_zero_ids()?;
    Ok(result.aggregate)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[allow(clippy::too_many_arguments)]
    fn pm(
        isolate_idx: usize,
        study: &str,
        bucket: &str,
        platform: &str,
        drug: &str,
        log2_mic: f64,
        censor: Censor,
        has_amr: bool,
        canonical: bool,
    ) -> PanelMeasurement {
        PanelMeasurement::new(
            isolate_idx,
            study,
            bucket,
            platform,
            drug,
            log2_mic,
            censor,
            has_amr,
            canonical,
        )
    }

    fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
        let n = xs.len() as f64;
        let mx = xs.iter().sum::<f64>() / n;
        let my = ys.iter().sum::<f64>() / n;
        let mut num = 0.0;
        let mut dx2 = 0.0;
        let mut dy2 = 0.0;
        for (&x, &y) in xs.iter().zip(ys) {
            let dx = x - mx;
            let dy = y - my;
            num += dx * dy;
            dx2 += dx * dx;
            dy2 += dy * dy;
        }
        if dx2 * dy2 <= 1e-18 {
            0.0
        } else {
            num / (dx2 * dy2).sqrt()
        }
    }

    #[test]
    fn wt_centering_removes_study_platform_assay_floor_inflation() {
        // Two studies with different plate censoring floors (Study A floor = -2.0,
        // Study B floor = +1.0) on two independent AMR-negative drugs from
        // different classes. Uncentered raw log2 MICs exhibit huge spurious
        // positive correlation (~0.95); within-(study, platform) WT centering
        // collapses that artificial floor correlation to ~0.0.
        let mut rows = Vec::new();
        for i in 0..40 {
            let (study, plat, floor) = if i < 20 {
                ("S001", "Sensititre", -2.0)
            } else {
                ("S002", "Vitek", 1.0)
            };
            // Orthogonal residual jitter within each stratum:
            // j_gen = [+0.5, 0.0, -0.5, 0.0], j_tet = [+0.5, -0.5, +0.5, -0.5] -> dot = 0.
            let j_gen = match i % 4 {
                0 => 0.5,
                2 => -0.5,
                _ => 0.0,
            };
            let j_tet = if i % 2 == 0 { 0.5 } else { -0.5 };
            rows.push(pm(
                i,
                study,
                "NARMS",
                plat,
                "gentamicin",
                floor + j_gen,
                Censor::Exact,
                false,
                true,
            ));
            rows.push(pm(
                i,
                study,
                "NARMS",
                plat,
                "tetracycline",
                floor + j_tet,
                Censor::Exact,
                false,
                true,
            ));
        }

        let wt = center_wt_log2_mics(&rows, DEFAULT_MIN_WT_STRATUM);
        assert_eq!(wt.summary.n_used_study_platform, 80);
        assert_eq!(wt.summary.n_used_study_fallback, 0);
        assert_eq!(wt.summary.n_distinct_isolates, 40);

        let mut raw_g = Vec::new();
        let mut raw_t = Vec::new();
        let mut cen_g = Vec::new();
        let mut cen_t = Vec::new();
        let mut by_iso: BTreeMap<usize, (f64, f64, f64, f64)> = BTreeMap::new();
        for c in &wt.centered {
            let e = by_iso.entry(c.isolate_idx).or_insert((0.0, 0.0, 0.0, 0.0));
            if c.drug == "gentamicin" {
                e.0 = c.log2_mic;
                e.2 = c.delta_wells;
            } else {
                e.1 = c.log2_mic;
                e.3 = c.delta_wells;
            }
        }
        for (rg, rt, cg, ct) in by_iso.into_values() {
            raw_g.push(rg);
            raw_t.push(rt);
            cen_g.push(cg);
            cen_t.push(ct);
        }

        let r_raw = pearson_r(&raw_g, &raw_t);
        let r_centered = pearson_r(&cen_g, &cen_t);
        assert!(
            r_raw > 0.85,
            "expected strong uncentered assay-floor correlation, got {r_raw:.3}"
        );
        assert!(
            r_centered.abs() < 0.05,
            "within-(study, platform) WT centering must eliminate assay-floor inflation, got {r_centered:.3}"
        );
    }

    #[test]
    fn wt_centering_fallback_hierarchy_and_deduplication() {
        let mut rows = Vec::new();
        // Study S001 + Sensititre has 10 WT rows for ciprofloxacin at log2 = -3.0.
        for i in 0..10 {
            rows.push(pm(
                i,
                "S001",
                "NARMS",
                "Sensititre",
                "ciprofloxacin",
                -3.0,
                Censor::Exact,
                false,
                true,
            ));
        }
        // Study S001 + Vitek has only 2 WT rows (below min_wt_stratum=10) -> falls back to Study (S001, -3.0).
        rows.push(pm(
            10,
            "S001",
            "NARMS",
            "Vitek",
            "ciprofloxacin",
            1.0,
            Censor::Exact,
            false,
            true,
        ));
        // Duplicate (isolate=10, ciprofloxacin): Exact row should win over AtMost row and be deduplicated.
        rows.push(pm(
            10,
            "S001",
            "NARMS",
            "Vitek",
            "CIPROFLOXACIN",
            -2.0,
            Censor::AtMost,
            false,
            true,
        ));
        // Study S002 + Sensititre has 1 WT row -> falls back to Platform (Sensititre, -3.0).
        rows.push(pm(
            11,
            "S002",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            0.0,
            Censor::Exact,
            false,
            true,
        ));
        // Study S003 + Agar has 1 WT row -> falls back to DrugGlobal.
        rows.push(pm(
            12,
            "S003",
            "NARMS",
            "Agar",
            "ciprofloxacin",
            2.0,
            Censor::Exact,
            false,
            true,
        ));
        // Drug with zero WT rows (all AMR+) -> FallbackZero.
        rows.push(pm(
            12,
            "S003",
            "NARMS",
            "Agar",
            "colistin",
            4.0,
            Censor::Exact,
            true,
            false,
        ));
        // Non-finite log2 MIC must be dropped cleanly without NaN propagation.
        rows.push(pm(
            13,
            "S003",
            "NARMS",
            "Agar",
            "colistin",
            f64::NAN,
            Censor::Exact,
            false,
            false,
        ));

        let wt = center_wt_log2_mics(&rows, 10);
        assert_eq!(wt.summary.n_non_finite_dropped, 1);
        assert_eq!(wt.summary.n_dedup_measurements, 14);
        assert_eq!(wt.summary.n_used_study_platform, 10);
        assert_eq!(wt.summary.n_used_study_fallback, 1);
        assert_eq!(wt.summary.n_used_platform_fallback, 1);
        assert_eq!(wt.summary.n_used_drug_global_fallback, 1);
        assert_eq!(wt.summary.n_used_zero_fallback, 1);

        let r10 = wt
            .centered
            .iter()
            .find(|c| c.isolate_idx == 10 && c.drug == "ciprofloxacin")
            .unwrap();
        assert_eq!(r10.censor, Censor::Exact);
        assert!((r10.log2_mic - 1.0).abs() < 1e-12);
        assert_eq!(r10.baseline_source, WtBaselineSource::Study);
        assert!((r10.delta_wells - 4.0).abs() < 1e-12);
    }

    #[test]
    fn tier1_same_class_sister_conflict_and_censoring_edge_cases() {
        let cfg = MultiDrugQaConfig {
            min_wt_stratum: 2,
            ..MultiDrugQaConfig::default()
        };
        let mut rows = Vec::new();
        // Majority WT anchor rows at 0.0 for ciprofloxacin, nalidixic acid, and colistin.
        for i in 0..10 {
            rows.push(pm(
                i,
                "S1",
                "NARMS",
                "Sensititre",
                "ciprofloxacin",
                0.0,
                Censor::Exact,
                false,
                true,
            ));
            rows.push(pm(
                i,
                "S1",
                "NARMS",
                "Sensititre",
                "nalidixic acid",
                0.0,
                Censor::Exact,
                false,
                false,
            ));
            rows.push(pm(
                i,
                "S1",
                "NARMS",
                "Sensititre",
                "colistin",
                0.0,
                Censor::Exact,
                false,
                false,
            ));
        }

        // Isolate 10: unexplained +4w ciprofloxacin spike, sister nalidixic acid at +0.0w WT -> FLAGGED CONFLICT.
        rows.push(pm(
            10,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            10,
            "S1",
            "NARMS",
            "Sensititre",
            "nalidixic acid",
            0.0,
            Censor::Exact,
            false,
            false,
        ));

        // Isolate 11: unexplained +4w ciprofloxacin spike, sister nalidixic acid at +3.0w -> CORROBORATED.
        rows.push(pm(
            11,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            11,
            "S1",
            "NARMS",
            "Sensititre",
            "nalidixic acid",
            3.0,
            Censor::Above,
            false,
            false,
        ));

        // Isolate 12: unexplained +4w ciprofloxacin spike, sister nalidixic acid is RIGHT-CENSORED at +0.5w
        // (cannot confirm WT!) -> AMBIGUOUS (must NOT falsely flag conflict!).
        rows.push(pm(
            12,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            12,
            "S1",
            "NARMS",
            "Sensititre",
            "nalidixic acid",
            0.5,
            Censor::Above,
            false,
            false,
        ));

        // Isolate 13: left-censored <= +4.0w on ciprofloxacin -> NOT an unexplained spike at all!
        rows.push(pm(
            13,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            4.0,
            Censor::AtMost,
            false,
            true,
        ));
        rows.push(pm(
            13,
            "S1",
            "NARMS",
            "Sensititre",
            "nalidixic acid",
            0.0,
            Censor::Exact,
            false,
            false,
        ));

        // Isolate 14: unexplained +4w colistin spike with NO same-class sister -> NoSisterTested.
        rows.push(pm(
            14,
            "S1",
            "NARMS",
            "Sensititre",
            "colistin",
            4.0,
            Censor::Exact,
            false,
            false,
        ));

        let res = audit_multidrug_panel(&rows, None, &cfg);
        assert_eq!(res.tier1.len(), 5); // iso 10 cip, iso 11 cip, iso 11 nal, iso 12 cip, iso 14 col
        let find_t1 = |iso: usize, drug: &str| {
            res.tier1
                .iter()
                .find(|t| t.isolate_idx == iso && t.drug == drug)
                .unwrap()
        };
        assert_eq!(
            find_t1(10, "ciprofloxacin").status,
            SisterConflictStatus::SameClassSisterConflict
        );
        assert!(find_t1(10, "ciprofloxacin").flagged);
        assert_eq!(
            find_t1(11, "ciprofloxacin").status,
            SisterConflictStatus::Corroborated
        );
        assert!(!find_t1(11, "ciprofloxacin").flagged);
        assert_eq!(
            find_t1(12, "ciprofloxacin").status,
            SisterConflictStatus::Ambiguous
        );
        assert!(!find_t1(12, "ciprofloxacin").flagged);
        assert!(res.tier1.iter().all(|t| t.isolate_idx != 13));
        assert_eq!(
            find_t1(14, "colistin").status,
            SisterConflictStatus::NoSisterTested
        );
        assert_eq!(res.aggregate.tier1_sister_conflict.n_flagged_conflict, 1);
        assert_eq!(res.aggregate.tier1_sister_conflict.n_corroborated, 2);
        assert_eq!(res.aggregate.tier1_sister_conflict.n_ambiguous, 1);
        assert_eq!(res.aggregate.tier1_sister_conflict.n_no_sister_tested, 1);
    }

    #[test]
    fn tier2_linkage_quarantine_and_bucket_asymmetry_diagnoses() {
        let cfg = MultiDrugQaConfig {
            min_wt_stratum: 5,
            min_bucket_isolates: 10,
            ..MultiDrugQaConfig::default()
        };
        let core_drugs = [
            "tetracycline",
            "ampicillin",
            "gentamicin",
            "chloramphenicol",
        ];
        let mut rows = Vec::new();
        let mut next_iso = 0usize;

        // Helper adding one isolate with 4 canonical classes.
        let mut push_iso = |study: &str, bucket: &str, specs: [(f64, Censor, bool); 4]| {
            let iso = next_iso;
            next_iso += 1;
            for (d, (val, cens, amr)) in core_drugs.iter().zip(specs) {
                rows.push(pm(
                    iso,
                    study,
                    bucket,
                    "Sensititre",
                    d,
                    val,
                    cens,
                    amr,
                    true,
                ));
            }
            iso
        };

        // Bucket 1 ("CLEAN_DB"): 15 completely concordant isolates.
        for _ in 0..15 {
            push_iso(
                "S_CLEAN",
                "CLEAN_DB",
                [
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                    (4.0, Censor::Exact, true),
                    (0.0, Censor::Exact, false),
                ],
            );
        }

        // Bucket 2 ("NARMS_LIKE"): 10 clean + 1 warning (fwd=2) + 4 quarantine (fwd=3) + 0 reverse -> PlasmidLossAsymmetricFwd.
        for _ in 0..10 {
            push_iso(
                "S_NARMS",
                "NARMS_LIKE",
                [
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                ],
            );
        }
        let warn_iso = push_iso(
            "S_NARMS",
            "NARMS_LIKE",
            [
                (4.0, Censor::Exact, false),
                (3.5, Censor::Exact, false),
                (0.0, Censor::Exact, false),
                (0.0, Censor::Exact, false),
            ],
        );
        let mut quar_fwd_iso = 0;
        for _ in 0..4 {
            quar_fwd_iso = push_iso(
                "S_NARMS",
                "NARMS_LIKE",
                [
                    (4.0, Censor::Exact, false),
                    (4.0, Censor::Above, false),
                    (3.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                ],
            );
        }

        // Bucket 3 ("SWAP_DB"): 10 clean + 3 fwd=3 quarantine + 3 rev=3 quarantine (all 3 AMR classes WT!) -> LinkageSwapSymmetric.
        for _ in 0..10 {
            push_iso(
                "S_SWAP",
                "SWAP_DB",
                [
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                ],
            );
        }
        for _ in 0..3 {
            push_iso(
                "S_SWAP",
                "SWAP_DB",
                [
                    (4.0, Censor::Exact, false),
                    (4.0, Censor::Exact, false),
                    (4.0, Censor::Exact, false),
                    (0.0, Censor::Exact, false),
                ],
            );
        }
        let mut quar_rev_iso = 0;
        for _ in 0..3 {
            quar_rev_iso = push_iso(
                "S_SWAP",
                "SWAP_DB",
                [
                    (0.0, Censor::Exact, true),
                    (0.5, Censor::AtMost, true),
                    (-0.5, Censor::Exact, true),
                    (0.0, Censor::Exact, false),
                ],
            );
        }

        let res = audit_multidrug_panel(&rows, None, &cfg);
        let find_t2 = |iso: usize| res.tier2.iter().find(|e| e.isolate_idx == iso).unwrap();
        assert_eq!(find_t2(warn_iso).flag_level, LinkageFlagLevel::Warning);
        assert_eq!(find_t2(warn_iso).direction, LinkageDirection::ForwardOnly);
        assert_eq!(
            find_t2(quar_fwd_iso).flag_level,
            LinkageFlagLevel::Quarantine
        );
        assert_eq!(
            find_t2(quar_rev_iso).flag_level,
            LinkageFlagLevel::Quarantine
        );
        assert_eq!(
            find_t2(quar_rev_iso).direction,
            LinkageDirection::ReverseOnly
        );
        assert!(find_t2(quar_rev_iso).all_amr_classes_wt_ge3);

        let by_bkt: BTreeMap<&str, &BucketAsymmetrySummary> = res
            .aggregate
            .tier2_linkage_audit
            .by_database_bucket
            .iter()
            .map(|b| (b.bucket.as_str(), b))
            .collect();
        assert_eq!(
            by_bkt["CLEAN_DB"].asymmetry_diagnosis,
            AsymmetryDiagnosis::Clean
        );
        assert_eq!(
            by_bkt["NARMS_LIKE"].asymmetry_diagnosis,
            AsymmetryDiagnosis::PlasmidLossAsymmetricFwd
        );
        assert_eq!(
            by_bkt["SWAP_DB"].asymmetry_diagnosis,
            AsymmetryDiagnosis::LinkageSwapSymmetric
        );
        assert_eq!(by_bkt["SWAP_DB"].n_all_ge3_amr_classes_wt, 3);
        assert!((by_bkt["SWAP_DB"].fwd_to_rev_ratio_ge3.unwrap() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn tier3_triage_routes_all_four_mutually_exclusive_buckets() {
        let cfg = MultiDrugQaConfig {
            min_wt_stratum: 2,
            ..MultiDrugQaConfig::default()
        };
        let panel = [
            "gentamicin",
            "tetracycline",
            "chloramphenicol",
            "ciprofloxacin",
        ];
        let mut rows = Vec::new();
        // Majority WT baseline anchors at 0.0 so stratum WT median equals 0.0.
        for iso in 0..10 {
            for d in panel {
                rows.push(pm(
                    iso,
                    "S1",
                    "NARMS",
                    "Sensititre",
                    d,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                ));
            }
        }

        // Isolate 100 -> Bucket A (MultiClassPlasmidOrSwap): gentamicin +4w AND 2 other AMR-neg classes >= +3w.
        rows.push(pm(
            100,
            "S1",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            100,
            "S1",
            "NARMS",
            "Sensititre",
            "tetracycline",
            3.5,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            100,
            "S1",
            "NARMS",
            "Sensititre",
            "chloramphenicol",
            3.0,
            Censor::Above,
            false,
            true,
        ));
        rows.push(pm(
            100,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            0.0,
            Censor::Exact,
            false,
            true,
        ));

        // Isolate 101 -> Bucket B (BroadEffluxOrPorinShift): gentamicin +4w, other AMR-neg classes shifted +1.0w each (mean = +1.0 >= 0.75).
        rows.push(pm(
            101,
            "S1",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            101,
            "S1",
            "NARMS",
            "Sensititre",
            "tetracycline",
            1.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            101,
            "S1",
            "NARMS",
            "Sensititre",
            "chloramphenicol",
            1.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            101,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            1.0,
            Censor::Exact,
            false,
            true,
        ));

        // Isolate 102 -> Bucket C (IsolatedSpikeMdrBackbone): gentamicin +4w, other AMR-neg flat (0.0w), but carries 2 off-target AMR classes (TET + PHENICOL).
        rows.push(pm(
            102,
            "S1",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            102,
            "S1",
            "NARMS",
            "Sensititre",
            "tetracycline",
            4.0,
            Censor::Exact,
            true,
            true,
        ));
        rows.push(pm(
            102,
            "S1",
            "NARMS",
            "Sensititre",
            "chloramphenicol",
            4.0,
            Censor::Exact,
            true,
            true,
        ));
        rows.push(pm(
            102,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            0.0,
            Censor::Exact,
            false,
            true,
        ));

        // Isolate 103 -> Bucket D (IsolatedSpikeCleanBackbone): gentamicin +4w, all other classes flat & AMR-negative.
        rows.push(pm(
            103,
            "S1",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            103,
            "S1",
            "NARMS",
            "Sensititre",
            "tetracycline",
            0.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            103,
            "S1",
            "NARMS",
            "Sensititre",
            "chloramphenicol",
            0.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            103,
            "S1",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            0.0,
            Censor::Exact,
            false,
            true,
        ));

        let res = audit_multidrug_panel(&rows, None, &cfg);
        let find_gen = |iso: usize| {
            res.tier3
                .iter()
                .find(|t| t.isolate_idx == iso && t.drug == "gentamicin")
                .unwrap()
        };

        let t100 = find_gen(100);
        assert_eq!(t100.bucket, TriageBucket::MultiClassPlasmidOrSwap);
        assert!(t100.sufficient_panel_context);

        let t101 = find_gen(101);
        assert_eq!(t101.bucket, TriageBucket::BroadEffluxOrPorinShift);
        assert!((t101.features.mean_other_amr_neg_shift.unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(t101.features.n_offtarget_amr_classes, 0);

        let t102 = find_gen(102);
        assert_eq!(t102.bucket, TriageBucket::IsolatedSpikeMdrBackbone);
        assert_eq!(t102.features.n_offtarget_amr_classes, 2);
        assert!((t102.features.mean_other_amr_neg_shift.unwrap() - 0.0).abs() < 1e-12);
        assert!((t102.features.mean_other_all_shift.unwrap() - 8.0 / 3.0).abs() < 1e-12);

        let t103 = find_gen(103);
        assert_eq!(t103.bucket, TriageBucket::IsolatedSpikeCleanBackbone);
        assert_eq!(t103.features.n_offtarget_amr_classes, 0);

        // Extra off-target acquired AMR classes not on the panel also route Bucket D -> Bucket C.
        let mut extra = BTreeMap::new();
        extra.insert(
            103usize,
            BTreeSet::from(["FOLATE".to_string(), "BETA_LACTAM".to_string()]),
        );
        let res_extra = audit_multidrug_panel(&rows, Some(&extra), &cfg);
        let t103_extra = res_extra
            .tier3
            .iter()
            .find(|t| t.isolate_idx == 103 && t.drug == "gentamicin")
            .unwrap();
        assert_eq!(t103_extra.bucket, TriageBucket::IsolatedSpikeMdrBackbone);
        assert_eq!(t103_extra.features.n_offtarget_amr_classes, 2);

        // Verify bucket shares sum to 1.0 (mutually exclusive & exhaustive).
        let share_sum: f64 = res
            .aggregate
            .tier3_triage
            .buckets
            .iter()
            .map(|b| b.share)
            .sum();
        assert!((share_sum - 1.0).abs() < 1e-12);
    }

    #[test]
    fn empty_input_and_zero_id_guard_behave_cleanly() {
        let cfg = MultiDrugQaConfig::default();
        let empty = audit_multidrug_panel_zero_id(&[], None, &cfg).unwrap();
        assert_eq!(empty.schema, MULTIDRUG_QA_SCHEMA);
        assert_eq!(empty.centering.n_input_measurements, 0);
        assert_eq!(empty.tier1_sister_conflict.n_unexplained_spikes, 0);
        assert_eq!(empty.tier2_linkage_audit.n_isolates_with_canonical_data, 0);
        assert_eq!(empty.tier3_triage.n_unexplained_spikes_triaged, 0);

        // Verify zero-ID scanner catches synthetic BioSample, SRA, Assembly, BioProject, and GenBank forms
        // built dynamically (no literal real IDs in source).
        let synthetic_ids = [
            format!("{}N00012345", "SAM"),
            format!("{}RR1234567", "S"),
            format!("{}RR9876543", "E"),
            format!("{}A_000123456", "GC"),
            format!("{}NA123456", "PRJ"),
            format!("{}_000913", "NC"),
        ];
        for bad in &synthetic_ids {
            assert!(
                contains_disallowed_identifier(bad),
                "zero-ID scanner missed synthetic pattern"
            );
        }
        for ok in [
            "S001",
            "NARMS",
            "PATRIC_MICROREACT",
            "Sensititre",
            "gentamicin",
            "BETA_LACTAM",
        ] {
            assert!(
                !contains_disallowed_identifier(ok),
                "false positive on benign aggregate label: {ok}"
            );
        }

        // Passing a synthetic BioProject label into study_group must be rejected by `audit_multidrug_panel_zero_id`.
        let leaked_label = format!("{}NA999999", "PRJ");
        let core = [
            "tetracycline",
            "ampicillin",
            "gentamicin",
            "chloramphenicol",
        ];
        let leaked_rows: Vec<PanelMeasurement> = core
            .iter()
            .map(|d| {
                pm(
                    0,
                    &leaked_label,
                    "NARMS",
                    "Sensititre",
                    d,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                )
            })
            .collect();
        assert!(audit_multidrug_panel_zero_id(&leaked_rows, None, &cfg).is_err());

        // Anonymized aggregate labels pass `verify_zero_ids()` cleanly.
        let clean_rows: Vec<PanelMeasurement> = core
            .iter()
            .map(|d| {
                pm(
                    0,
                    "S001",
                    "NARMS",
                    "Sensititre",
                    d,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                )
            })
            .collect();
        let clean_rep = audit_multidrug_panel_zero_id(&clean_rows, None, &cfg).unwrap();
        assert!(clean_rep.verify_zero_ids().is_ok());
    }

    #[test]
    fn tier2_and_tier3_edge_cases_censoring_class_averaging_and_diagnoses() {
        let cfg = MultiDrugQaConfig {
            min_wt_stratum: 2,
            min_bucket_isolates: 4,
            ..MultiDrugQaConfig::default()
        };

        // Verify drug-name normalization and canonical pharmacological classes.
        assert_eq!(canonical_pharm_class("TMP/SMX"), "FOLATE");
        assert_eq!(
            canonical_pharm_class("trimethoprim_sulfamethoxazole"),
            "FOLATE"
        );
        assert_eq!(canonical_pharm_class("Cefoxitin"), "BETA_LACTAM");
        assert_eq!(canonical_pharm_class("Florfenicol"), "PHENICOL");
        assert_eq!(canonical_pharm_class("unknown_agent"), "OTHER");

        let core = [
            "tetracycline",
            "ampicillin",
            "gentamicin",
            "chloramphenicol",
        ];
        let mut rows = Vec::new();
        // WT baseline anchors.
        for iso in 0..4 {
            for d in core {
                rows.push(pm(
                    iso,
                    "S_REV",
                    "REV_DB",
                    "Sensititre",
                    d,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                ));
            }
            // Extra beta-lactams to verify class averaging in Tier 3.
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "ceftriaxone",
                0.0,
                Censor::Exact,
                false,
                false,
            ));
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "cefoxitin",
                0.0,
                Censor::Exact,
                false,
                false,
            ));
        }

        // Isolate 20: censored edge cases in Tier 2 — AtMost +4w must NOT count as forward discordant,
        // and Above +0.5w must NOT count as reverse discordant!
        rows.push(pm(
            20,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "tetracycline",
            4.0,
            Censor::AtMost,
            false,
            true,
        ));
        rows.push(pm(
            20,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "ampicillin",
            4.0,
            Censor::AtMost,
            false,
            true,
        ));
        rows.push(pm(
            20,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "gentamicin",
            0.5,
            Censor::Above,
            true,
            true,
        ));
        rows.push(pm(
            20,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "chloramphenicol",
            0.5,
            Censor::Above,
            true,
            true,
        ));

        // Isolates 21..24: 3 reverse-discordant classes each -> ReverseDiscordanceDominant bucket.
        for iso in 21..24 {
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "tetracycline",
                0.0,
                Censor::Exact,
                true,
                true,
            ));
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "ampicillin",
                0.0,
                Censor::Exact,
                true,
                true,
            ));
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "gentamicin",
                0.0,
                Censor::Exact,
                true,
                true,
            ));
            rows.push(pm(
                iso,
                "S_REV",
                "REV_DB",
                "Sensititre",
                "chloramphenicol",
                0.0,
                Censor::Exact,
                false,
                true,
            ));
        }

        // Isolate 25: bidirectional (2 forward + 2 reverse canonical classes).
        rows.push(pm(
            25,
            "S_SMALL",
            "SMALL_DB",
            "Sensititre",
            "tetracycline",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            25,
            "S_SMALL",
            "SMALL_DB",
            "Sensititre",
            "ampicillin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            25,
            "S_SMALL",
            "SMALL_DB",
            "Sensititre",
            "gentamicin",
            0.0,
            Censor::Exact,
            true,
            true,
        ));
        rows.push(pm(
            25,
            "S_SMALL",
            "SMALL_DB",
            "Sensititre",
            "chloramphenicol",
            0.0,
            Censor::Exact,
            true,
            true,
        ));

        // Isolate 26: Tier 3 class-averaging check — 3 beta-lactams at +0.0w + 1 phenicol at +2.0w
        // must class-average to 0.5 * (0.0 + 2.0) = +1.0w (BroadEffluxOrPorinShift), NOT drug-average +0.5w!
        rows.push(pm(
            26,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            26,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "ampicillin",
            0.0,
            Censor::Exact,
            false,
            false,
        ));
        rows.push(pm(
            26,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "ceftriaxone",
            0.0,
            Censor::Exact,
            false,
            false,
        ));
        rows.push(pm(
            26,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "cefoxitin",
            0.0,
            Censor::Exact,
            false,
            false,
        ));
        rows.push(pm(
            26,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "chloramphenicol",
            2.0,
            Censor::Exact,
            false,
            false,
        ));

        // Isolate 27: single-drug panel -> sufficient_panel_context == false, IsolatedSpikeCleanBackbone.
        rows.push(pm(
            27,
            "S_REV",
            "REV_DB",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));

        let res = audit_multidrug_panel(&rows, None, &cfg);
        let find_t2 = |iso: usize| res.tier2.iter().find(|e| e.isolate_idx == iso).unwrap();
        assert_eq!(find_t2(20).flag_level, LinkageFlagLevel::Clean);
        assert_eq!(find_t2(20).n_forward_discordant_classes, 0);
        assert_eq!(find_t2(20).n_reverse_discordant_classes, 0);
        assert_eq!(find_t2(25).flag_level, LinkageFlagLevel::Warning);
        assert_eq!(find_t2(25).direction, LinkageDirection::Bidirectional);

        let by_bkt: BTreeMap<&str, &BucketAsymmetrySummary> = res
            .aggregate
            .tier2_linkage_audit
            .by_database_bucket
            .iter()
            .map(|b| (b.bucket.as_str(), b))
            .collect();
        assert_eq!(
            by_bkt["REV_DB"].asymmetry_diagnosis,
            AsymmetryDiagnosis::ReverseDiscordanceDominant
        );
        assert_eq!(
            by_bkt["SMALL_DB"].asymmetry_diagnosis,
            AsymmetryDiagnosis::InsufficientData
        );

        let t26 = res
            .tier3
            .iter()
            .find(|t| t.isolate_idx == 26 && t.drug == "gentamicin")
            .unwrap();
        assert!((t26.features.mean_other_amr_neg_shift.unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(t26.bucket, TriageBucket::BroadEffluxOrPorinShift);

        let t27 = res
            .tier3
            .iter()
            .find(|t| t.isolate_idx == 27 && t.drug == "gentamicin")
            .unwrap();
        assert!(!t27.sufficient_panel_context);
        assert_eq!(t27.features.mean_other_amr_neg_shift, None);
        assert_eq!(t27.features.mean_other_all_shift, None);
        assert_eq!(t27.bucket, TriageBucket::IsolatedSpikeCleanBackbone);
    }

    #[test]
    fn mixed_direction_dedup_embedded_ids_and_censored_efflux_guards() {
        // 1. Embedded accession IDs inside compound underscore-delimited labels must be rejected.
        let embedded_bs = format!("study_{}00012345", "SAMN");
        let embedded_asm = format!("grp_{}_000123456", "GCA");
        let embedded_prj = format!("cohort_{}12345_v1", "PRJNA");
        let embedded_sra = format!("run_{}9876543", "SRR");
        assert!(contains_disallowed_identifier(&embedded_bs));
        assert!(contains_disallowed_identifier(&embedded_asm));
        assert!(contains_disallowed_identifier(&embedded_prj));
        assert!(contains_disallowed_identifier(&embedded_sra));
        assert!(!contains_disallowed_identifier("PATRIC_MICROREACT"));
        assert!(!contains_disallowed_identifier("NCBI_NDARO"));
        assert!(!contains_disallowed_identifier("S001_BATCH_A"));

        let cfg = MultiDrugQaConfig {
            min_wt_stratum: 3,
            min_bucket_isolates: 1,
            ..MultiDrugQaConfig::default()
        };

        // Embedded BioSample in study_group must fail closed in zero-ID audit.
        let mut leak_rows = Vec::new();
        for iso in 0..4 {
            for drug in [
                "gentamicin",
                "ciprofloxacin",
                "tetracycline",
                "chloramphenicol",
            ] {
                leak_rows.push(pm(
                    iso,
                    &embedded_bs,
                    "NARMS",
                    "Sensititre",
                    drug,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                ));
            }
        }
        assert!(audit_multidrug_panel_zero_id(&leak_rows, None, &cfg).is_err());

        // 2. Mixed-direction duplicates (`Above(0)` + `AtMost(8)`) must NOT manufacture an
        // unsupported `Above(4)` high-MIC spike, whereas supported (`Above(4)` + `AtMost(8)`)
        // preserves the supported +4w lower bound, and contradictory (`Above(4)` + `AtMost(0)`)
        // triggers neither forward spike nor reverse WT discordance.
        let mut rows = Vec::new();
        for iso in 0..4 {
            for drug in [
                "gentamicin",
                "ciprofloxacin",
                "tetracycline",
                "chloramphenicol",
            ] {
                rows.push(pm(
                    iso,
                    "S001",
                    "NARMS",
                    "Sensititre",
                    drug,
                    0.0,
                    Censor::Exact,
                    false,
                    true,
                ));
            }
        }
        // Isolate 10: duplicate `>0` and `<=8` on gentamicin (WT=0) -> interval (0, 8], NO spike.
        rows.push(pm(
            10,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            0.0,
            Censor::Above,
            false,
            true,
        ));
        rows.push(pm(
            10,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            8.0,
            Censor::AtMost,
            false,
            true,
        ));
        // Isolate 11: duplicate `>4` and `<=8` on gentamicin -> interval (4, 8], valid +4w spike.
        rows.push(pm(
            11,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Above,
            false,
            true,
        ));
        rows.push(pm(
            11,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            8.0,
            Censor::AtMost,
            false,
            true,
        ));
        // Isolate 12: contradictory `>4` and `<=0` -> neither forward spike nor reverse WT.
        rows.push(pm(
            12,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Above,
            false,
            true,
        ));
        rows.push(pm(
            12,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            0.0,
            Censor::AtMost,
            false,
            true,
        ));
        rows.push(pm(
            12,
            "S001",
            "NARMS",
            "Sensititre",
            "tetracycline",
            4.0,
            Censor::Above,
            true,
            true,
        ));
        rows.push(pm(
            12,
            "S001",
            "NARMS",
            "Sensititre",
            "tetracycline",
            0.0,
            Censor::AtMost,
            true,
            true,
        ));

        // 3. Left-censored positive upper bounds (`AtMost(+2)`) on other AMR-negative classes
        // must NOT inflate `mean_other_amr_neg_shift` into `BroadEffluxOrPorinShift`.
        rows.push(pm(
            13,
            "S001",
            "NARMS",
            "Sensititre",
            "gentamicin",
            4.0,
            Censor::Exact,
            false,
            true,
        ));
        rows.push(pm(
            13,
            "S001",
            "NARMS",
            "Sensititre",
            "ciprofloxacin",
            2.0,
            Censor::AtMost,
            false,
            true,
        ));
        rows.push(pm(
            13,
            "S001",
            "NARMS",
            "Sensititre",
            "tetracycline",
            2.0,
            Censor::AtMost,
            false,
            true,
        ));

        let _agg = audit_multidrug_panel_zero_id(&rows, None, &cfg).expect("zero-ID clean");
        let res = audit_multidrug_panel(&rows, None, &cfg);
        assert!(!res.tier1.iter().any(|e| e.isolate_idx == 10));
        assert!(
            res.tier1
                .iter()
                .any(|e| e.isolate_idx == 11 && e.drug == "gentamicin")
        );
        assert!(!res.tier1.iter().any(|e| e.isolate_idx == 12));
        let t2_12 = res.tier2.iter().find(|e| e.isolate_idx == 12).unwrap();
        assert_eq!(t2_12.n_forward_discordant_classes, 0);
        assert_eq!(t2_12.n_reverse_discordant_classes, 0);

        let t3_13 = res
            .tier3
            .iter()
            .find(|t| t.isolate_idx == 13 && t.drug == "gentamicin")
            .unwrap();
        assert_eq!(t3_13.features.mean_other_amr_neg_shift, None);
        assert_eq!(t3_13.bucket, TriageBucket::IsolatedSpikeCleanBackbone);
    }
}
