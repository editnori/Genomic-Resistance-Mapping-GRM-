//! Four-layer antimicrobial resistance calibration, gene-intactness/epistasis
//! encoding, raw-read triage, and two-sideways historical surveillance
//! (`grm surveillance`).
//!
//! Integrates four experimentally validated extensions cleanly on top of GRM's
//! core assembly and Tobit MIC machinery without altering default
//! `crate::curate` outputs or `crate::analysis::EVALUATION_REVISION`:
//!
//! 1. **Layer 1 — Zero-R-label wild-type baseline recalibration
//!    ([`recalibrate_wt_baseline`]):** Anchors a model transferred to a new
//!    hospital, farm, or AST platform strictly using normal susceptible
//!    (wild-type) isolates (`0` resistant training labels needed), preserving
//!    genetic step sizes while flagging true genotypic domain shift when even
//!    an oracle shift cannot rescue `R^2`.
//! 2. **Layer 2 — Intactness, upstream on-switch, repressor polarity, and
//!    pairwise epistasis encoding ([`encode_assembly_profile`]):** Separates
//!    `Intact` genes from internal breaks (`InternalStop`, `PartialInternal`,
//!    `Frameshift`, `PromoterDeleted`) and assembly contig-edge tears
//!    (`PartialContigEnd`, which retains effector weight and triggers raw-read
//!    escalation), flips polarity for transcriptional repressors (`mecI`,
//!    `mtrR`, `ramR`, `acrR`), evaluates curated pairwise epistasis rules
//!    (`dfr x sul` AND-gate, `gyrA x parC` synergy, `gyrA x qnr` ceiling
//!    saturation), and summarizes gene-level private within-host burden.
//! 3. **Layer 3 — Raw-read triage and single-molecule architecture classifier
//!    ([`triage_raw_read_sample`]):** Enforces a single-copy housekeeping
//!    negative-control QC gate (catching degraded runs and mixed-strain
//!    superinfections), then classifies unassembled small plasmids (`qnrB19`),
//!    long-read `IS26` tandem concatemers vs. free small circular plasmids
//!    (emitting an ONT small-plasmid dropout guard), heteroresistant minority
//!    alleles, confirmed promoter/gene silencing, contig-edge intact rescues,
//!    and clean unexplained outliers ready for blind discovery or RNA-seq.
//! 4. **Layer 4 — Joint two-sideways historical surveillance
//!    ([`evaluate_two_sideways_series`]):** Pairs wild-type-calibrated
//!    measurable-well MIC drift (`>= +2.5` doubling steps above each year's
//!    wild-type median, clearing 1-well plate-floor jitter) with evolutionary
//!    stepping-stone / marker tracking to separate `ConfirmedWave`,
//!    `UnexplainedMicCreep` (Sideways A glowing without Sideways B),
//!    `SilentGenotypicPriming`, and `Calm` windows with zero calm-year alert
//!    fatigue.

use crate::curate::Censor;
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Schema version tag for `grm surveillance` JSON reports.
pub const SURVEILLANCE_PIPELINE_FORMAT: &str = "grm-surveillance-pipeline-v1";

/// Default minimum wild-type samples required for Layer 1 baseline anchoring.
pub const DEFAULT_MIN_WT_ANCHOR: usize = 5;

/// Default minimum core promoter / leader breadth (`%`) required for an active
/// upstream on-switch in Layer 2 and Layer 3.
pub const DEFAULT_MIN_PROMOTER_BREADTH_PCT: f64 = 80.0;

/// Default minimum core housekeeping sequencing depth for Layer 3 raw-read QC.
pub const DEFAULT_MIN_CORE_DEPTH: f64 = 15.0;

/// Default maximum heterozygous housekeeping minor-allele sites permitted
/// before flagging a mixed-strain superinfection in Layer 3.
pub const DEFAULT_MAX_HK_MINOR_SITES: usize = 5;

/// Default trailing baseline window (years) for Layer 4 two-sideways monitoring.
pub const DEFAULT_SURVEILLANCE_TRAILING_YEARS: usize = 3;

/// Default minimum WT-calibrated measurable-well elevation increase (percentage
/// points) over the trailing baseline to trigger Sideways A.
pub const DEFAULT_CAL_MIC_STEP_PP: f64 = 3.0;

/// Default minimum stepping-stone + high-state marker prevalence increase
/// (percentage points) over the trailing baseline to trigger Sideways B.
pub const DEFAULT_MARKER_STEP_PP: f64 = 2.0;

// ============================================================================
// Layer 1: Zero-R-Label Wild-Type Baseline Recalibration
// ============================================================================

/// One isolate in a target lab, platform, or reservoir used to evaluate
/// Layer 1 zero-R-label wild-type baseline recalibration.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CalibrationSample {
    /// Observed MIC on the `log2(mg/L)` scale.
    pub observed_log2_mic: f64,
    /// Raw model prediction from the source reservoir/lab (`log2(mg/L)`).
    pub raw_predicted_log2_mic: f64,
    /// Interval censoring direction (`Exact`, `AtMost`, `Above`).
    #[serde(default = "default_censor")]
    pub censor: Censor,
    /// True when the isolate carries no known resistance markers for this drug
    /// (used exclusively to anchor the wild-type baseline intercept).
    pub is_wild_type: bool,
}

fn default_censor() -> Censor {
    Censor::Exact
}

/// Summary metrics for raw, WT-recalibrated, or oracle-shifted predictions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TransferMetrics {
    /// Number of evaluated isolates.
    pub n: usize,
    /// Censoring-aware Essential Agreement (`%` within `+-1.0` doubling step).
    pub ea_pct: f64,
    /// Mean absolute error in `log2` doubling steps (point-level).
    pub mae_wells: f64,
    /// Coefficient of determination (`1 - SSE / SST`) on `log2` MIC.
    pub r2: f64,
}

/// High-level diagnostic verdict for a cross-lab or cross-reservoir transfer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TransferVerdict {
    /// Wild-type baseline anchoring rescued or preserved predictive transfer.
    CalibratedPortable,
    /// Even an oracle intercept shift yields `R^2 <= 0`, isolating true
    /// genotypic domain shift (unseen resistance alleles in the target cohort).
    GenotypicDomainShift,
    /// Too few non-ceiling wild-type isolates were available to anchor the shift.
    InsufficientWildTypeAnchor,
}

/// Output of [`recalibrate_wt_baseline`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WtRecalibrationReport {
    /// Optional cohort identifier (e.g., `"E. coli | ciprofloxacin | H->NonClin"`).
    #[serde(default)]
    pub label: String,
    /// Number of wild-type non-ceiling isolates used to estimate the shift.
    pub n_wt_anchor: usize,
    /// Estimated wild-type intercept shift (`log2` doubling steps) added to raw
    /// predictions.
    pub wt_shift_log2: f64,
    /// Oracle mean residual shift across all isolates (diagnostic reference).
    pub oracle_shift_log2: f64,
    /// Performance prior to baseline anchoring.
    pub raw: TransferMetrics,
    /// Performance after adding `wt_shift_log2` (strictly zero resistant labels).
    pub wt_recalibrated: TransferMetrics,
    /// Upper-bound intercept-only performance using `oracle_shift_log2`.
    pub oracle_shifted: TransferMetrics,
    /// Diagnostic transfer verdict.
    pub verdict: TransferVerdict,
}

/// Estimate a single scalar baseline intercept strictly from wild-type
/// (marker-negative, non-right-censored) target isolates and evaluate raw vs.
/// wild-type-recalibrated vs. oracle-shifted transfer performance.
pub fn recalibrate_wt_baseline(
    label: &str,
    samples: &[CalibrationSample],
    min_wt_anchor: usize,
) -> Result<WtRecalibrationReport> {
    ensure!(
        !samples.is_empty(),
        "recalibrate_wt_baseline requires at least one sample"
    );
    for (idx, s) in samples.iter().enumerate() {
        ensure!(
            s.observed_log2_mic.is_finite() && s.raw_predicted_log2_mic.is_finite(),
            "non-finite MIC value at sample index {idx}"
        );
    }

    let mut wt_residuals: Vec<f64> = samples
        .iter()
        .filter(|s| s.is_wild_type && !matches!(s.censor, Censor::Above))
        .map(|s| s.observed_log2_mic - s.raw_predicted_log2_mic)
        .collect();

    let n_wt_anchor = wt_residuals.len();
    let wt_shift_log2 = if n_wt_anchor >= min_wt_anchor.max(1) {
        median_in_place(&mut wt_residuals)
    } else {
        0.0
    };

    let oracle_shift_log2 = samples
        .iter()
        .map(|s| s.observed_log2_mic - s.raw_predicted_log2_mic)
        .sum::<f64>()
        / samples.len() as f64;

    let raw = score_transfer(samples, 0.0);
    let wt_recalibrated = score_transfer(samples, wt_shift_log2);
    let oracle_shifted = score_transfer(samples, oracle_shift_log2);

    let verdict = if n_wt_anchor < min_wt_anchor.max(1) {
        TransferVerdict::InsufficientWildTypeAnchor
    } else if oracle_shifted.r2 <= 0.0 {
        TransferVerdict::GenotypicDomainShift
    } else {
        TransferVerdict::CalibratedPortable
    };

    Ok(WtRecalibrationReport {
        label: label.to_string(),
        n_wt_anchor,
        wt_shift_log2: round4(wt_shift_log2),
        oracle_shift_log2: round4(oracle_shift_log2),
        raw,
        wt_recalibrated,
        oracle_shifted,
        verdict,
    })
}

fn score_transfer(samples: &[CalibrationSample], shift: f64) -> TransferMetrics {
    let n = samples.len();
    let y_mean = samples.iter().map(|s| s.observed_log2_mic).sum::<f64>() / n as f64;
    let mut ea_hits = 0usize;
    let mut abs_err_sum = 0.0_f64;
    let mut sse = 0.0_f64;
    let mut sst = 0.0_f64;

    for s in samples {
        let pred = s.raw_predicted_log2_mic + shift;
        let obs = s.observed_log2_mic;
        let in_ea = match s.censor {
            Censor::Exact => (pred - obs).abs() <= 1.0 + 1e-9,
            Censor::AtMost => pred <= obs + 1.0 + 1e-9,
            Censor::Above => pred >= obs - 1.0 - 1e-9,
        };
        if in_ea {
            ea_hits += 1;
        }
        let err = pred - obs;
        abs_err_sum += err.abs();
        sse += err * err;
        let dy = obs - y_mean;
        sst += dy * dy;
    }

    let r2 = if sst > 1e-12 {
        1.0 - sse / sst
    } else if sse <= 1e-12 {
        1.0
    } else {
        0.0
    };

    TransferMetrics {
        n,
        ea_pct: round4(100.0 * ea_hits as f64 / n as f64),
        mae_wells: round4(abs_err_sum / n as f64),
        r2: round4(r2),
    }
}

// ============================================================================
// Layer 2: Intactness, On-Switch, Polarity & Pairwise Epistasis Encoding
// ============================================================================

/// Structural intactness state of an assembled AMR locus (preserving
/// AMRFinderPlus-style distinctions rather than flattening to `1/0`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntactnessState {
    Absent,
    Intact,
    /// Cut at an assembly contig boundary (`PARTIAL_CONTIG_ENDP`): typically an
    /// intact gene torn by short-read assembly, warranting raw-read escalation.
    PartialContigEnd,
    /// Internally truncated inside a continuous contig (`PARTIALP`).
    PartialInternal,
    /// Premature stop codon inside the coding frame (`INTERNAL_STOP`).
    InternalStop,
    /// Non-multiple-of-3 coding insertion or deletion.
    Frameshift,
    /// Coding sequence intact, but conserved upstream promoter/leader switch is
    /// deleted or disrupted.
    PromoterDeleted,
}

impl IntactnessState {
    /// Parse an AMRFinderPlus `method` string (e.g. `EXACTP`, `ALLELEP`,
    /// `BLASTP`, `PARTIAL_CONTIG_ENDP`, `PARTIALP`, `INTERNAL_STOP`).
    pub fn from_amrfinder_method(method: &str) -> Self {
        match method.trim().to_ascii_uppercase().as_str() {
            "" | "ABSENT" => Self::Absent,
            "PARTIAL_CONTIG_ENDP" | "PARTIAL_CONTIG_ENDX" => Self::PartialContigEnd,
            "PARTIALP" | "PARTIALX" => Self::PartialInternal,
            "INTERNAL_STOP" => Self::InternalStop,
            "FRAMESHIFT" => Self::Frameshift,
            "PROMOTER_DELETED" => Self::PromoterDeleted,
            _ => Self::Intact,
        }
    }

    /// True if the coding frame or upstream switch is genuinely disrupted.
    pub fn is_biologically_disrupted(self) -> bool {
        matches!(
            self,
            Self::PartialInternal | Self::InternalStop | Self::Frameshift | Self::PromoterDeleted
        )
    }
}

/// Functional polarity of an AMR locus.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LocusPolarity {
    /// Direct resistance determinant (enzyme, target protection, efflux pump):
    /// intact = resistance ON, disrupted = silenced OFF.
    Effector,
    /// Negative transcriptional regulator / brake (`mecI`, `mtrR`, `ramR`,
    /// `acrR`): intact = brake ON, disrupted = derepressed resistance ON.
    Repressor,
}

/// One locus call observed in an assembly.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AssemblyLocusCall {
    /// Canonical locus or family key (e.g. `"tet(M)"`, `"mecI"`, `"dfr"`, `"sul"`, `"gyrA"`).
    pub locus: String,
    /// Structural intactness state from annotation.
    pub state: IntactnessState,
    /// Functional polarity (`Effector` or `Repressor`).
    #[serde(default = "default_polarity")]
    pub polarity: LocusPolarity,
    /// Optional coverage breadth (`0..=100%`) of the conserved upstream core
    /// promoter or leader sequence (e.g., `-100..-1 bp` for `mecA`, `Tn916`
    /// leader for `tet(M)`).
    #[serde(default)]
    pub promoter_breadth_pct: Option<f64>,
    /// Additive effect size in `log2` doubling steps when functionally active.
    #[serde(default)]
    pub step_wells: f64,
}

fn default_polarity() -> LocusPolarity {
    LocusPolarity::Effector
}

/// Epistatic interaction form between two functionally active loci.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EpistasisKind {
    /// Positive synergy / AND-gate (`dfr x sul` on TMP-SMX, `gyrA x parC` on CIP).
    SynergyAndGate,
    /// Sub-additive ceiling saturation (`gyrA x qnr` on fluoroquinolones).
    CeilingSaturation,
}

/// Curated pairwise epistasis term (`locus_a x locus_b`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EpistasisRule {
    pub name: String,
    pub locus_a: String,
    pub locus_b: String,
    pub kind: EpistasisKind,
    /// Non-additive interaction shift in `log2` doubling steps when both loci
    /// are functionally active.
    pub interaction_wells: f64,
}

/// Optional within-host / private rare-variant burden count in an adaptive
/// target gene (e.g., *S. aureus* `mprF`, `stp1`, `walK`, `walR`, `vraS`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PrivateBurdenGene {
    pub gene: String,
    pub nonsyn_or_truncating_count: usize,
    #[serde(default)]
    pub weight_wells: f64,
}

/// Per-locus encoded decision produced by [`encode_assembly_profile`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EncodedLocusDecision {
    pub locus: String,
    pub polarity: LocusPolarity,
    pub effective_state: IntactnessState,
    /// `1.0` if functionally driving resistance, `0.0` otherwise.
    pub active_feature_value: f64,
    /// True when an effector was silenced by a stop, truncation, frameshift, or
    /// upstream on-switch deletion.
    pub silenced_effector: bool,
    /// True when disruption of a repressor derepressed resistance.
    pub derepressed_repressor: bool,
    /// True when an assembly contig-edge cut warrants Layer 3 raw-read check.
    pub escalate_raw_read: bool,
}

/// Encoded Layer 2 assembly feature report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AssemblyProfileReport {
    pub loci: Vec<EncodedLocusDecision>,
    /// Names of epistatic rules triggered because both partner loci are active.
    pub triggered_epistasis: Vec<String>,
    /// Active private-burden genes (`nonsyn_or_truncating_count >= 1`).
    pub active_private_burden_genes: Vec<String>,
    /// Additive main-effect shift (`log2` doubling steps).
    pub additive_delta_wells: f64,
    /// Non-additive epistatic shift (`log2` doubling steps).
    pub epistasis_delta_wells: f64,
    /// Rare/private within-host gene-burden shift (`log2` doubling steps).
    pub private_burden_delta_wells: f64,
    /// Total predicted shift (`log2` doubling steps above wild-type baseline).
    pub total_delta_wells: f64,
    /// True if any locus hit an assembly contig edge requiring raw-read check.
    pub needs_raw_read_escalation: bool,
}

/// Built-in experimentally validated epistasis rules from EMBL-EBI CABBAGE
/// audits (`S. enterica`/`E. coli` TMP-SMX `dfr x sul`, `E. coli` CIP
/// `gyrA x parC`, and `K. pneumoniae`/`S. enterica` `gyrA x qnr` saturation).
pub fn default_epistasis_rules() -> Vec<EpistasisRule> {
    vec![
        EpistasisRule {
            name: "tmp_smx_dfr_x_sul_and_gate".to_string(),
            locus_a: "dfr".to_string(),
            locus_b: "sul".to_string(),
            kind: EpistasisKind::SynergyAndGate,
            interaction_wells: 3.60,
        },
        EpistasisRule {
            name: "cip_gyrA_x_parC_synergy".to_string(),
            locus_a: "gyrA".to_string(),
            locus_b: "parC".to_string(),
            kind: EpistasisKind::SynergyAndGate,
            interaction_wells: 2.14,
        },
        EpistasisRule {
            name: "fq_gyrA_x_qnr_ceiling_saturation".to_string(),
            locus_a: "gyrA".to_string(),
            locus_b: "qnr".to_string(),
            kind: EpistasisKind::CeilingSaturation,
            interaction_wells: -0.81,
        },
    ]
}

/// Encode an isolate's assembled AMR loci with intactness, upstream on-switch
/// gating, repressor polarity, pairwise epistasis, and private-variant burden.
pub fn encode_assembly_profile(
    loci: &[AssemblyLocusCall],
    epistasis_rules: &[EpistasisRule],
    private_burden: &[PrivateBurdenGene],
    min_promoter_breadth_pct: f64,
) -> AssemblyProfileReport {
    let mut encoded = Vec::with_capacity(loci.len());
    let mut active_set = BTreeSet::new();
    let mut additive_delta = 0.0_f64;
    let mut escalate_any = false;

    for call in loci {
        let promoter_broken = call
            .promoter_breadth_pct
            .is_some_and(|b| b < min_promoter_breadth_pct);
        let effective_state = if matches!(call.state, IntactnessState::Intact) && promoter_broken {
            IntactnessState::PromoterDeleted
        } else {
            call.state
        };

        let escalate_raw_read = matches!(effective_state, IntactnessState::PartialContigEnd);
        if escalate_raw_read {
            escalate_any = true;
        }

        let (active, silenced_effector, derepressed_repressor) = match call.polarity {
            LocusPolarity::Effector => match effective_state {
                IntactnessState::Intact | IntactnessState::PartialContigEnd => (true, false, false),
                IntactnessState::Absent => (false, false, false),
                _ => (false, true, false),
            },
            LocusPolarity::Repressor => {
                if effective_state.is_biologically_disrupted() {
                    (true, false, true)
                } else {
                    (false, false, false)
                }
            }
        };

        if active {
            active_set.insert(call.locus.clone());
            additive_delta += call.step_wells;
        }

        encoded.push(EncodedLocusDecision {
            locus: call.locus.clone(),
            polarity: call.polarity,
            effective_state,
            active_feature_value: if active { 1.0 } else { 0.0 },
            silenced_effector,
            derepressed_repressor,
            escalate_raw_read,
        });
    }

    let mut triggered_epistasis = Vec::new();
    let mut epistasis_delta = 0.0_f64;
    for rule in epistasis_rules {
        if active_set.contains(&rule.locus_a) && active_set.contains(&rule.locus_b) {
            triggered_epistasis.push(rule.name.clone());
            epistasis_delta += rule.interaction_wells;
        }
    }

    let mut active_private_burden_genes = Vec::new();
    let mut burden_delta = 0.0_f64;
    for b in private_burden {
        if b.nonsyn_or_truncating_count > 0 {
            active_private_burden_genes.push(b.gene.clone());
            burden_delta += b.weight_wells;
        }
    }

    AssemblyProfileReport {
        loci: encoded,
        triggered_epistasis,
        active_private_burden_genes,
        additive_delta_wells: round4(additive_delta),
        epistasis_delta_wells: round4(epistasis_delta),
        private_burden_delta_wells: round4(burden_delta),
        total_delta_wells: round4(additive_delta + epistasis_delta + burden_delta),
        needs_raw_read_escalation: escalate_any,
    }
}

// ============================================================================
// Layer 3: Raw-Read Triage & Single-Molecule Architecture Classifier
// ============================================================================

/// Sequencing platform provenance for raw-read copy-number checks.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RawReadPlatform {
    IlluminaShortRead,
    OntLongReadOnly,
    PairedIlluminaAndOnt,
}

/// Built-in single-copy housekeeping negative-control metrics for one sample.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HousekeepingQc {
    /// Median read depth across normalization housekeeping genes.
    pub core_depth: f64,
    /// Normalized copy number of held-out single-copy housekeeping controls
    /// (expected near `1.0x`).
    pub neg_ctrl_cn: f64,
    /// Number of false stop/frameshift/deletion calls across held-out
    /// housekeeping genes (must be `0` for valid disruption calling).
    #[serde(default)]
    pub hk_lof_count: usize,
    /// Number of clean heterozygous minor-allele sites (`5%..=45%` AF) across
    /// housekeeping genes (`>= 5` flags mixed-strain superinfection).
    #[serde(default)]
    pub hk_minor_sites: usize,
}

/// Raw-read locus evidence measured from direct FASTQ streaming.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RawReadLocusEvidence {
    pub locus: String,
    #[serde(default = "default_polarity")]
    pub polarity: LocusPolarity,
    /// What the consensus assembly reported prior to raw-read triage.
    pub assembly_state: IntactnessState,
    /// Percent of the coding gene covered at `>= 5x` depth in raw reads.
    pub raw_breadth_5x_pct: f64,
    /// Short-read (or primary) normalized copy number relative to `core_depth`.
    pub short_read_cn: f64,
    /// Optional ONT long-read normalized copy number on the exact same isolate.
    #[serde(default)]
    pub ont_read_cn: Option<f64>,
    /// Optional assembled replicon length in kb (e.g., `< 20 kb` small ring or
    /// collapsed repeat vs. `>= 20 kb` large plasmid / chromosome).
    #[serde(default)]
    pub replicon_len_kb: Option<f64>,
    /// Number of single ONT molecules spanning `>= 2` distinct non-overlapping
    /// copies of this locus (direct tandem concatemer proof).
    #[serde(default)]
    pub ont_multicopy_reads: usize,
    /// Percent of ONT locus-bearing reads physically co-carrying `IS26`.
    #[serde(default)]
    pub ont_pct_with_is26: Option<f64>,
    /// Highest minor-allele fraction (`0.015..0.50`) at a canonical resistance
    /// codon, if observed with `>= 3` alt reads.
    #[serde(default)]
    pub minor_allele_af: Option<f64>,
    #[serde(default)]
    pub minor_allele_alt_reads: usize,
    /// Raw-read consensus internal stop or non-3x frameshift observed inside
    /// the coding sequence.
    #[serde(default)]
    pub raw_internal_stop_or_frameshift: bool,
    /// Optional conserved core promoter / leader breadth (`0..=100%`) in raw
    /// reads.
    #[serde(default)]
    pub raw_promoter_breadth_pct: Option<f64>,
}

/// Complete Layer 3 raw-read triage input for one isolate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RawReadTriageInput {
    pub platform: RawReadPlatform,
    pub qc: HousekeepingQc,
    pub loci: Vec<RawReadLocusEvidence>,
}

/// Mechanistic classification assigned by [`triage_raw_read_sample`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RawReadMechanism {
    FailedQc,
    MixedStrainSuperinfection,
    UnassembledDroppedPlasmid,
    Is26TandemConcatemer,
    FreeSmallCircularPlasmid,
    HighCopyAmplification,
    HeteroresistantMinorAllele,
    ConfirmedGeneOrSwitchSilencing,
    ContigEdgeIntactRescue,
    CleanRawDnaUnexplained,
}

/// Output of [`triage_raw_read_sample`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RawReadTriageReport {
    pub qc_passed: bool,
    pub primary_mechanism: RawReadMechanism,
    pub matched_loci: Vec<String>,
    /// True when ONT-only input or severe ONT/Illumina small-plasmid dropout
    /// (`ratio < 0.25`) is detected, warning against ONT-only CN false negatives.
    pub ont_small_plasmid_dropout_warning: bool,
    /// Concise human-readable diagnostic summary.
    pub notes: Vec<String>,
}

/// Triage an isolate's raw-read evidence with strict housekeeping negative-control
/// gating and single-molecule architecture resolution.
pub fn triage_raw_read_sample(input: &RawReadTriageInput) -> RawReadTriageReport {
    let mut notes = Vec::new();

    // 1. Housekeeping QC gate (must pass before making biological claims)
    if input.qc.hk_minor_sites >= DEFAULT_MAX_HK_MINOR_SITES {
        notes.push(format!(
            "Mixed-strain superinfection flagged by {} heterozygous housekeeping sites (>= {})",
            input.qc.hk_minor_sites, DEFAULT_MAX_HK_MINOR_SITES
        ));
        return RawReadTriageReport {
            qc_passed: false,
            primary_mechanism: RawReadMechanism::MixedStrainSuperinfection,
            matched_loci: Vec::new(),
            ont_small_plasmid_dropout_warning: false,
            notes,
        };
    }

    if input.qc.core_depth < DEFAULT_MIN_CORE_DEPTH
        || input.qc.hk_lof_count > 0
        || !(0.45..=2.20).contains(&input.qc.neg_ctrl_cn)
    {
        notes.push(format!(
            "Failed housekeeping QC (core_depth={:.1}x, neg_ctrl_cn={:.2}x, hk_lof={})",
            input.qc.core_depth, input.qc.neg_ctrl_cn, input.qc.hk_lof_count
        ));
        return RawReadTriageReport {
            qc_passed: false,
            primary_mechanism: RawReadMechanism::FailedQc,
            matched_loci: Vec::new(),
            ont_small_plasmid_dropout_warning: false,
            notes,
        };
    }

    let mut ont_dropout_warn = matches!(input.platform, RawReadPlatform::OntLongReadOnly);
    for l in &input.loci {
        if let Some(ont_cn) = l.ont_read_cn
            && l.short_read_cn >= 5.0
            && ont_cn / l.short_read_cn < 0.25
        {
            ont_dropout_warn = true;
            notes.push(format!(
                "Severe ONT small-plasmid dropout on {}: Illumina {:.1}x vs ONT {:.2}x",
                l.locus, l.short_read_cn, ont_cn
            ));
        }
    }

    // 2. Unassembled dropped plasmid (e.g., tiny 2.7 kb ColE1 qnrB19 dropped by short-read assembly)
    let dropped: Vec<String> = input
        .loci
        .iter()
        .filter(|l| {
            matches!(l.assembly_state, IntactnessState::Absent)
                && l.raw_breadth_5x_pct >= 65.0
                && l.short_read_cn >= 0.20
        })
        .map(|l| l.locus.clone())
        .collect();
    if !dropped.is_empty() {
        notes.push(format!(
            "Rescued unassembled plasmid locus missing from consensus assembly: {}",
            dropped.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::UnassembledDroppedPlasmid,
            matched_loci: dropped,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    // 3. Single-molecule IS26 tandem concatemer (direct ONT multi-copy molecules + IS26 linkage)
    let tandem: Vec<String> = input
        .loci
        .iter()
        .filter(|l| l.ont_multicopy_reads >= 3 && l.ont_pct_with_is26.unwrap_or(0.0) >= 50.0)
        .map(|l| l.locus.clone())
        .collect();
    if !tandem.is_empty() {
        notes.push(format!(
            "Direct single-molecule ONT IS26 tandem concatemer confirmed on {}",
            tandem.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::Is26TandemConcatemer,
            matched_loci: tandem,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    // 4. Free small circular plasmid (<20 kb high-CN with informative ONT architecture
    // evidence ruling out collapsed tandem repeats) vs generic high-CN
    let has_ont_arch_evidence = |l: &RawReadLocusEvidence| -> bool {
        let platform_has_ont = matches!(
            input.platform,
            RawReadPlatform::PairedIlluminaAndOnt | RawReadPlatform::OntLongReadOnly
        );
        let ont_dropout_signal = l
            .ont_read_cn
            .is_some_and(|ont_cn| l.short_read_cn > 0.0 && ont_cn / l.short_read_cn < 0.25);
        let is26_measured_low = l.ont_pct_with_is26.is_some_and(|pct| pct < 50.0);
        platform_has_ont && (ont_dropout_signal || is26_measured_low)
    };
    let free_small: Vec<String> = input
        .loci
        .iter()
        .filter(|l| {
            l.short_read_cn >= 2.5
                && l.replicon_len_kb.is_some_and(|kb| kb > 0.0 && kb < 20.0)
                && l.ont_multicopy_reads < 3
                && l.ont_pct_with_is26.unwrap_or(0.0) < 50.0
                && has_ont_arch_evidence(l)
        })
        .map(|l| l.locus.clone())
        .collect();
    if !free_small.is_empty() {
        ont_dropout_warn = true;
        notes.push(format!(
            "High-copy free small circular plasmid (<20 kb, non-tandem) on {}; subject to ONT ligation dropout",
            free_small.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::FreeSmallCircularPlasmid,
            matched_loci: free_small,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    let high_cn: Vec<String> = input
        .loci
        .iter()
        .filter(|l| l.short_read_cn >= 2.5 && l.raw_breadth_5x_pct >= 80.0)
        .map(|l| l.locus.clone())
        .collect();
    if !high_cn.is_empty() {
        notes.push(format!(
            "Elevated copy-number amplification (>=2.5x) on {}",
            high_cn.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::HighCopyAmplification,
            matched_loci: high_cn,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    // 5. Heteroresistant minority allele (1.5%..50% AF, >=3 alt reads)
    let hetero: Vec<String> = input
        .loci
        .iter()
        .filter(|l| {
            l.minor_allele_af
                .is_some_and(|af| (0.015..0.50).contains(&af))
                && l.minor_allele_alt_reads >= 3
        })
        .map(|l| l.locus.clone())
        .collect();
    if !hetero.is_empty() {
        notes.push(format!(
            "Minor-allele heteroresistance detected below consensus assembly floor on {}",
            hetero.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::HeteroresistantMinorAllele,
            matched_loci: hetero,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    // 6. Confirmed gene or upstream on-switch silencing
    let silenced: Vec<String> = input
        .loci
        .iter()
        .filter(|l| {
            l.raw_internal_stop_or_frameshift
                || l.raw_promoter_breadth_pct
                    .is_some_and(|b| b < DEFAULT_MIN_PROMOTER_BREADTH_PCT)
        })
        .map(|l| l.locus.clone())
        .collect();
    if !silenced.is_empty() {
        notes.push(format!(
            "Raw reads confirmed coding disruption or deleted upstream on-switch on {}",
            silenced.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::ConfirmedGeneOrSwitchSilencing,
            matched_loci: silenced,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    // 7. Contig-edge assembly tear rescued as full-length intact gene in raw reads
    let contig_rescued: Vec<String> = input
        .loci
        .iter()
        .filter(|l| {
            matches!(l.assembly_state, IntactnessState::PartialContigEnd)
                && l.raw_breadth_5x_pct >= 95.0
                && !l.raw_internal_stop_or_frameshift
        })
        .map(|l| l.locus.clone())
        .collect();
    if !contig_rescued.is_empty() {
        notes.push(format!(
            "Assembly contig-edge break confirmed intact full-length in raw reads: {}",
            contig_rescued.join(", ")
        ));
        return RawReadTriageReport {
            qc_passed: true,
            primary_mechanism: RawReadMechanism::ContigEdgeIntactRescue,
            matched_loci: contig_rescued,
            ont_small_plasmid_dropout_warning: ont_dropout_warn,
            notes,
        };
    }

    notes.push(
        "Raw DNA clean across targeted panel and housekeeping controls; route to assay re-test, blind raw-read k-mer discovery, or RNA-seq"
            .to_string(),
    );
    RawReadTriageReport {
        qc_passed: true,
        primary_mechanism: RawReadMechanism::CleanRawDnaUnexplained,
        matched_loci: Vec::new(),
        ont_small_plasmid_dropout_warning: ont_dropout_warn,
        notes,
    }
}

// ============================================================================
// Layer 3b (v17 Opt-In): Two-Tier Raw-Read Plasmid State & Drug-Gated rRNA
// ============================================================================

/// Default minimum gene coverage breadth (`0.0..=1.0`) for a confirmed dropped
/// plasmid locus (`>= 0.85`).
pub const DEFAULT_CONFIRMED_PLASMID_MIN_BREADTH: f64 = 0.85;

/// Default minimum depth relative to chromosomal median (`depth / core_median`)
/// for a confirmed dropped plasmid locus (`>= 0.25`).
pub const DEFAULT_CONFIRMED_PLASMID_MIN_REL_DEPTH: f64 = 0.25;

/// Default minimum gene coverage breadth (`0.0..=1.0`) for a trace plasmid
/// review flag (`0.10..0.85`).
pub const DEFAULT_TRACE_PLASMID_MIN_BREADTH: f64 = 0.10;

/// Default minimum depth relative to chromosomal median for a trace plasmid
/// review flag (`0.02..0.25`).
pub const DEFAULT_TRACE_PLASMID_MIN_REL_DEPTH: f64 = 0.02;

/// Default minimum minor-allele fraction (`AF >= 0.15`) for multi-copy rRNA
/// variant calling under drug-gated ribosomal target filtering.
pub const DEFAULT_MIN_RRNA_AF: f64 = 0.15;

/// Default minimum supporting alternate reads for a multi-copy rRNA variant.
pub const DEFAULT_MIN_RRNA_ALT_READS: usize = 6;

/// Default minimum total read depth for a multi-copy rRNA variant site.
pub const DEFAULT_MIN_RRNA_DEPTH: usize = 20;

fn default_absent_intactness() -> IntactnessState {
    IntactnessState::Absent
}

/// Two-tier raw-read plasmid classification separating confirmed assembly
/// dropouts from trace hits requiring index-hopping / heteroresistance review.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TwoTierPlasmidState {
    /// No raw-read plasmid evidence above trace thresholds (or locus already
    /// present in consensus assembly).
    Absent,
    /// Full-breadth (`>= 0.85`) and substantial-depth (`>= 0.25` of chromosomal
    /// median) dropped plasmid locus absent from the consensus assembly.
    ConfirmedDroppedPlasmid,
    /// Sub-threshold trace plasmid hit (`breadth` in `0.10..0.85` OR
    /// `relative_depth` in `0.02..0.25`), requiring index-hopping / plasmid-loss
    /// review rather than a hard binary label flip.
    TracePlasmidReviewFlag,
}

/// Threshold configuration for [`classify_two_tier_plasmid_hit_with_config`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TwoTierPlasmidConfig {
    pub confirmed_min_breadth: f64,
    pub confirmed_min_rel_depth: f64,
    pub trace_min_breadth: f64,
    pub trace_min_rel_depth: f64,
}

impl Default for TwoTierPlasmidConfig {
    fn default() -> Self {
        Self {
            confirmed_min_breadth: DEFAULT_CONFIRMED_PLASMID_MIN_BREADTH,
            confirmed_min_rel_depth: DEFAULT_CONFIRMED_PLASMID_MIN_REL_DEPTH,
            trace_min_breadth: DEFAULT_TRACE_PLASMID_MIN_BREADTH,
            trace_min_rel_depth: DEFAULT_TRACE_PLASMID_MIN_REL_DEPTH,
        }
    }
}

/// Per-locus raw-read plasmid evidence evaluated by
/// [`classify_two_tier_plasmid_hit`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoTierPlasmidEvidence {
    pub locus: String,
    /// Assembly state prior to raw-read triage (defaults to `Absent`).
    #[serde(default = "default_absent_intactness")]
    pub assembly_state: IntactnessState,
    /// Fraction of reference coding sequence covered (`0.0..=1.0`).
    pub coverage_breadth: f64,
    /// Mean locus depth divided by chromosomal median depth.
    pub relative_depth: f64,
    /// Optional count of mapped reads supporting this locus.
    #[serde(default)]
    pub mapped_reads: usize,
    /// Optional co-occurring integron or plasmid-loss scar loci detected in the
    /// same isolate (e.g. `qacE`, `intI1`, `sul1`).
    #[serde(default)]
    pub integron_scar_loci: Vec<String>,
}

/// Classification result emitted by [`classify_two_tier_plasmid_hit`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct TwoTierPlasmidDecision {
    pub locus: String,
    pub state: TwoTierPlasmidState,
    /// `true` only for [`TwoTierPlasmidState::ConfirmedDroppedPlasmid`]; trace
    /// hits never authorize a hard binary label flip.
    pub hard_label_flip_eligible: bool,
    /// `true` for [`TwoTierPlasmidState::TracePlasmidReviewFlag`], signaling an
    /// index-hopping / minor-subpopulation review check.
    pub index_hopping_review_required: bool,
    /// Deduplicated co-occurring integron/scar annotations (e.g. `qacE`, `intI1`).
    pub integron_scar_cooccurrence: Vec<String>,
    pub note: String,
}

/// Classify a single raw-read plasmid locus hit into
/// [`TwoTierPlasmidState::ConfirmedDroppedPlasmid`],
/// [`TwoTierPlasmidState::TracePlasmidReviewFlag`], or
/// [`TwoTierPlasmidState::Absent`].
pub fn classify_two_tier_plasmid_hit_with_config(
    ev: &TwoTierPlasmidEvidence,
    cfg: &TwoTierPlasmidConfig,
) -> TwoTierPlasmidDecision {
    let mut scars: Vec<String> = ev
        .integron_scar_loci
        .iter()
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect();
    scars.sort();
    scars.dedup();

    if !matches!(ev.assembly_state, IntactnessState::Absent)
        || !ev.coverage_breadth.is_finite()
        || !ev.relative_depth.is_finite()
        || ev.coverage_breadth < 0.0
        || ev.relative_depth < 0.0
    {
        return TwoTierPlasmidDecision {
            locus: ev.locus.clone(),
            state: TwoTierPlasmidState::Absent,
            hard_label_flip_eligible: false,
            index_hopping_review_required: false,
            integron_scar_cooccurrence: scars,
            note: "no dropped-plasmid triage event (already assembled or invalid metrics)"
                .to_string(),
        };
    }

    let breadth = ev.coverage_breadth;
    let rel_depth = ev.relative_depth;

    if breadth >= cfg.confirmed_min_breadth - 1e-12
        && rel_depth >= cfg.confirmed_min_rel_depth - 1e-12
    {
        let scar_suffix = if scars.is_empty() {
            String::new()
        } else {
            format!("; integron scars: {}", scars.join(", "))
        };
        return TwoTierPlasmidDecision {
            locus: ev.locus.clone(),
            state: TwoTierPlasmidState::ConfirmedDroppedPlasmid,
            hard_label_flip_eligible: true,
            index_hopping_review_required: false,
            integron_scar_cooccurrence: scars,
            note: format!(
                "confirmed dropped plasmid locus {} (breadth={:.2}, rel_depth={:.3}{scar_suffix})",
                ev.locus, breadth, rel_depth
            ),
        };
    }

    let trace_breadth =
        breadth >= cfg.trace_min_breadth - 1e-12 && breadth < cfg.confirmed_min_breadth - 1e-12;
    let trace_depth = rel_depth >= cfg.trace_min_rel_depth - 1e-12
        && rel_depth < cfg.confirmed_min_rel_depth - 1e-12;

    if trace_breadth || trace_depth {
        let scar_suffix = if scars.is_empty() {
            String::new()
        } else {
            format!("; integron-scar co-occurrence: {}", scars.join(", "))
        };
        return TwoTierPlasmidDecision {
            locus: ev.locus.clone(),
            state: TwoTierPlasmidState::TracePlasmidReviewFlag,
            hard_label_flip_eligible: false,
            index_hopping_review_required: true,
            integron_scar_cooccurrence: scars,
            note: format!(
                "trace plasmid review flag on {} (breadth={:.2}, rel_depth={:.3}{scar_suffix}); requires index-hopping / plasmid-loss check instead of binary label flip",
                ev.locus, breadth, rel_depth
            ),
        };
    }

    TwoTierPlasmidDecision {
        locus: ev.locus.clone(),
        state: TwoTierPlasmidState::Absent,
        hard_label_flip_eligible: false,
        index_hopping_review_required: false,
        integron_scar_cooccurrence: scars,
        note: format!(
            "below trace thresholds on {} (breadth={:.2}, rel_depth={:.3})",
            ev.locus, breadth, rel_depth
        ),
    }
}

/// Convenience wrapper for [`classify_two_tier_plasmid_hit_with_config`] using
/// [`TwoTierPlasmidConfig::default`].
pub fn classify_two_tier_plasmid_hit(ev: &TwoTierPlasmidEvidence) -> TwoTierPlasmidDecision {
    classify_two_tier_plasmid_hit_with_config(ev, &TwoTierPlasmidConfig::default())
}

/// Allowed inclusive 1-based coordinate interval on an rRNA gene for a
/// ribosomal-targeting antibiotic.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RrnaTargetRange {
    /// Canonical rRNA locus label (e.g. `"23S_rRNA"`, `"16S_rRNA"`).
    pub rrna_locus: String,
    /// Inclusive 1-based start coordinate.
    pub start_pos: u32,
    /// Inclusive 1-based end coordinate.
    pub end_pos: u32,
}

/// One candidate multi-copy rRNA variant call measured from raw reads.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RrnaVariantCall {
    pub rrna_locus: String,
    pub position: u32,
    pub ref_base: String,
    pub alt_base: String,
    pub allele_fraction: f64,
    pub total_depth: usize,
    pub alt_reads: usize,
}

/// Threshold configuration for [`filter_drug_gated_rrna_calls_with_targets`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct RrnaGateConfig {
    /// Minimum alternate allele fraction (`AF >= 0.15` for multi-copy operons).
    pub min_allele_fraction: f64,
    /// Minimum supporting alternate read count (default `6`).
    pub min_alt_reads: usize,
    /// Minimum total read depth at the rRNA position (default `20`).
    pub min_total_depth: usize,
}

impl Default for RrnaGateConfig {
    fn default() -> Self {
        Self {
            min_allele_fraction: DEFAULT_MIN_RRNA_AF,
            min_alt_reads: DEFAULT_MIN_RRNA_ALT_READS,
            min_total_depth: DEFAULT_MIN_RRNA_DEPTH,
        }
    }
}

/// Result of drug-gated ribosomal rRNA target filtering.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RrnaGateDecision {
    pub drug: String,
    /// `true` iff `drug` explicitly maps to at least one known ribosomal target
    /// range.
    pub drug_is_ribosomal: bool,
    pub eligible_calls: Vec<RrnaVariantCall>,
    pub rejected_non_ribosomal_drug: usize,
    pub rejected_out_of_target_range: usize,
    pub rejected_below_af_or_depth: usize,
}

fn normalize_rrna_locus(raw: &str) -> String {
    let compact: String = raw
        .trim()
        .to_ascii_uppercase()
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    if compact.starts_with("23S") {
        "23S_RRNA".to_string()
    } else if compact.starts_with("16S") {
        "16S_RRNA".to_string()
    } else {
        compact
    }
}

/// Return curated ribosomal rRNA target ranges for drugs whose mechanism of
/// action directly targets the bacterial ribosome.
///
/// Non-ribosomal drug classes (e.g. folate antagonists such as
/// trimethoprim-sulfamethoxazole, fluoroquinolones, beta-lactams,
/// glycopeptides, polymyxins, rifamycins) return an empty vector so low-AF rRNA
/// polymorphisms are never falsely attributed to them.
pub fn default_ribosomal_rrna_targets(drug: &str) -> Vec<RrnaTargetRange> {
    let key: String = drug
        .trim()
        .to_ascii_lowercase()
        .chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect();
    match key.as_str() {
        // Macrolides and lincosamides: 23S rRNA domain V (e.g. A2058/A2059,
        // Campylobacter A2075G / A2080G, and C2611T).
        "azithromycin" | "erythromycin" | "clarithromycin" | "telithromycin" | "tilmicosin"
        | "tulathromycin" | "tylosin" | "clindamycin" | "lincomycin" => vec![
            RrnaTargetRange {
                rrna_locus: "23S_rRNA".to_string(),
                start_pos: 2040,
                end_pos: 2110,
            },
            RrnaTargetRange {
                rrna_locus: "23S_rRNA".to_string(),
                start_pos: 2600,
                end_pos: 2625,
            },
        ],
        // Oxazolidinones: 23S rRNA peptidyl transferase center (G2576T, G2505A).
        "linezolid" | "tedizolid" => vec![RrnaTargetRange {
            rrna_locus: "23S_rRNA".to_string(),
            start_pos: 2440,
            end_pos: 2585,
        }],
        // Aminoglycosides: 16S rRNA decoding A-site & 530-loop.
        "amikacin" | "kanamycin" | "gentamicin" | "tobramycin" | "neomycin" | "apramycin" => {
            vec![RrnaTargetRange {
                rrna_locus: "16S_rRNA".to_string(),
                start_pos: 1400,
                end_pos: 1500,
            }]
        }
        "streptomycin" => vec![
            RrnaTargetRange {
                rrna_locus: "16S_rRNA".to_string(),
                start_pos: 500,
                end_pos: 540,
            },
            RrnaTargetRange {
                rrna_locus: "16S_rRNA".to_string(),
                start_pos: 880,
                end_pos: 920,
            },
        ],
        "spectinomycin" => vec![RrnaTargetRange {
            rrna_locus: "16S_rRNA".to_string(),
            start_pos: 1185,
            end_pos: 1205,
        }],
        // Tetracyclines: 16S rRNA primary Tet-1 binding pocket (965-967, G1058C).
        "tetracycline" | "doxycycline" | "minocycline" | "tigecycline" => {
            vec![RrnaTargetRange {
                rrna_locus: "16S_rRNA".to_string(),
                start_pos: 960,
                end_pos: 1065,
            }]
        }
        _ => Vec::new(),
    }
}

/// Filter candidate low-AF rRNA variant calls using an explicit slice of
/// allowed ribosomal target ranges (`targets`).
///
/// When `targets` is empty (non-ribosomal drug class), every call is rejected
/// with `drug_is_ribosomal = false`.
pub fn filter_drug_gated_rrna_calls_with_targets(
    drug: &str,
    calls: &[RrnaVariantCall],
    targets: &[RrnaTargetRange],
    cfg: &RrnaGateConfig,
) -> RrnaGateDecision {
    if targets.is_empty() {
        return RrnaGateDecision {
            drug: drug.to_string(),
            drug_is_ribosomal: false,
            eligible_calls: Vec::new(),
            rejected_non_ribosomal_drug: calls.len(),
            rejected_out_of_target_range: 0,
            rejected_below_af_or_depth: 0,
        };
    }

    let norm_targets: Vec<(String, u32, u32)> = targets
        .iter()
        .map(|t| (normalize_rrna_locus(&t.rrna_locus), t.start_pos, t.end_pos))
        .collect();

    let mut eligible = Vec::new();
    let mut rejected_range = 0usize;
    let mut rejected_af_depth = 0usize;

    for call in calls {
        let locus_key = normalize_rrna_locus(&call.rrna_locus);
        let in_range = norm_targets.iter().any(|(t_loc, lo, hi)| {
            *t_loc == locus_key && call.position >= *lo && call.position <= *hi
        });
        if !in_range {
            rejected_range += 1;
            continue;
        }
        let passes_qc = call.allele_fraction.is_finite()
            && call.allele_fraction >= cfg.min_allele_fraction - 1e-12
            && call.allele_fraction <= 1.0 + 1e-12
            && call.alt_reads >= cfg.min_alt_reads
            && call.total_depth >= cfg.min_total_depth;
        if !passes_qc {
            rejected_af_depth += 1;
            continue;
        }
        eligible.push(call.clone());
    }

    RrnaGateDecision {
        drug: drug.to_string(),
        drug_is_ribosomal: true,
        eligible_calls: eligible,
        rejected_non_ribosomal_drug: 0,
        rejected_out_of_target_range: rejected_range,
        rejected_below_af_or_depth: rejected_af_depth,
    }
}

/// Filter candidate low-AF rRNA variant calls using the built-in curated
/// [`default_ribosomal_rrna_targets`] map and [`RrnaGateConfig::default`].
pub fn filter_drug_gated_rrna_calls(drug: &str, calls: &[RrnaVariantCall]) -> RrnaGateDecision {
    let targets = default_ribosomal_rrna_targets(drug);
    filter_drug_gated_rrna_calls_with_targets(drug, calls, &targets, &RrnaGateConfig::default())
}

// ============================================================================
// Layer 4: Zero-FPR Joint Two-Sideways Historical Surveillance Monitor
// ============================================================================

/// Annual uniform-platform cohort metrics fed into Layer 4 monitoring.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct YearCohortPoint {
    pub year: i32,
    pub n_isolates: usize,
    /// Median `log2(mg/L)` MIC of wild-type (marker-negative) isolates in this year.
    pub wt_median_log2_mic: f64,
    /// Sideways A: `%` of isolates sitting `>= +2.5` doubling steps above this
    /// year's wild-type median (clears 1-well plate-floor jitter).
    pub pct_cal_elev_ge2_5w: f64,
    /// Sideways B (stepping stones): `%` carrying sub-breakpoint/primed markers
    /// (e.g., single `gyrA`, `qnr`, `sul`-only, `blaCMY-2`).
    pub pct_stepping_stone: f64,
    /// Sideways B (high-level state): `%` carrying full-resistance multi-step or
    /// HGT markers (e.g., `gyrA+parC`, `dfr+sul`, `blaCTX-M`).
    pub pct_high_state: f64,
    /// Binary clinical `% R` for comparison.
    #[serde(default)]
    pub pct_binary_r: f64,
}

/// Configuration thresholds for [`evaluate_two_sideways_series`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoSidewaysConfig {
    pub trailing_years: usize,
    pub min_cal_mic_step_pp: f64,
    pub min_marker_step_pp: f64,
    pub min_priming_only_step_pp: f64,
}

impl Default for TwoSidewaysConfig {
    fn default() -> Self {
        Self {
            trailing_years: DEFAULT_SURVEILLANCE_TRAILING_YEARS,
            min_cal_mic_step_pp: DEFAULT_CAL_MIC_STEP_PP,
            min_marker_step_pp: DEFAULT_MARKER_STEP_PP,
            min_priming_only_step_pp: 3.0,
        }
    }
}

/// Per-year surveillance state emitted by [`evaluate_two_sideways_series`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SurveillanceAlertState {
    /// Inside the initial trailing warmup window.
    BaselineWarmup,
    /// Neither calibrated MIC nor marker burden surged above trailing baseline.
    Calm,
    /// Both Sideways A (WT-calibrated MIC) and Sideways B (markers) surged
    /// together: high-precision confirmed resistance wave.
    ConfirmedWave,
    /// Sideways A surged while Sideways B stayed quiet: unexplained MIC creep
    /// automatically routed to Layer 3 raw-read / blind discovery triage.
    UnexplainedMicCreep,
    /// Sideways B stepping stones or gene swaps rose without a calibrated MIC
    /// jump yet (e.g., `sul`-only priming or `blaCMY -> blaCTX-M` swap).
    SilentGenotypicPriming,
}

/// Evaluated alert record for one calendar year.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct YearSurveillanceAlert {
    pub year: i32,
    pub state: SurveillanceAlertState,
    pub delta_cal_mic_pp: Option<f64>,
    /// Effective marker delta (`max(delta_combined_pp, delta_high_state_pp)`) so
    /// stepping-stone-to-high-state replacements are never canceled out.
    pub delta_marker_pp: Option<f64>,
    #[serde(default)]
    pub delta_high_state_pp: Option<f64>,
    pub pct_binary_r: f64,
}

/// Full Layer 4 surveillance series report.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TwoSidewaysReport {
    #[serde(default)]
    pub label: String,
    pub n_years: usize,
    /// Contemporaneous Pearson `r` between Sideways A (`pct_cal_elev_ge2_5w`)
    /// and Sideways B (`pct_stepping_stone + pct_high_state`).
    pub sideways_a_vs_b_pearson_r: Option<f64>,
    pub state_counts: BTreeMap<String, usize>,
    pub yearly: Vec<YearSurveillanceAlert>,
}

/// Evaluate a multi-year uniform-platform surveillance series with the joint
/// two-sideways detector.
pub fn evaluate_two_sideways_series(
    label: &str,
    points: &[YearCohortPoint],
    cfg: &TwoSidewaysConfig,
) -> Result<TwoSidewaysReport> {
    ensure!(
        !points.is_empty(),
        "evaluate_two_sideways_series requires at least one year"
    );
    ensure!(cfg.trailing_years >= 1, "trailing_years must be at least 1");

    let mut sorted: Vec<&YearCohortPoint> = points.iter().collect();
    sorted.sort_by_key(|p| p.year);

    let side_a: Vec<f64> = sorted.iter().map(|p| p.pct_cal_elev_ge2_5w).collect();
    let side_high: Vec<f64> = sorted.iter().map(|p| p.pct_high_state).collect();
    let side_b: Vec<f64> = sorted
        .iter()
        .map(|p| p.pct_stepping_stone + p.pct_high_state)
        .collect();
    let sideways_r = pearson_r(&side_a, &side_b).map(round4);

    let mut yearly = Vec::with_capacity(sorted.len());
    let mut state_counts: BTreeMap<String, usize> = BTreeMap::new();

    for i in 0..sorted.len() {
        let cur = sorted[i];
        let (state, d_cal, d_mk, d_high) = if i < cfg.trailing_years {
            (SurveillanceAlertState::BaselineWarmup, None, None, None)
        } else {
            let prev_a =
                side_a[i - cfg.trailing_years..i].iter().sum::<f64>() / cfg.trailing_years as f64;
            let prev_b =
                side_b[i - cfg.trailing_years..i].iter().sum::<f64>() / cfg.trailing_years as f64;
            let prev_high = side_high[i - cfg.trailing_years..i].iter().sum::<f64>()
                / cfg.trailing_years as f64;
            let da = side_a[i] - prev_a;
            let db_combined = side_b[i] - prev_b;
            let db_high = side_high[i] - prev_high;
            let db_effective = db_combined.max(db_high);

            let a_on = da >= cfg.min_cal_mic_step_pp;
            let b_on = db_effective >= cfg.min_marker_step_pp;
            let st = match (a_on, b_on) {
                (true, true) => SurveillanceAlertState::ConfirmedWave,
                (true, false) => SurveillanceAlertState::UnexplainedMicCreep,
                (false, true) if db_effective >= cfg.min_priming_only_step_pp => {
                    SurveillanceAlertState::SilentGenotypicPriming
                }
                _ => SurveillanceAlertState::Calm,
            };
            (
                st,
                Some(round4(da)),
                Some(round4(db_effective)),
                Some(round4(db_high)),
            )
        };

        let key = format!("{state:?}");
        *state_counts.entry(key).or_insert(0) += 1;
        yearly.push(YearSurveillanceAlert {
            year: cur.year,
            state,
            delta_cal_mic_pp: d_cal,
            delta_marker_pp: d_mk,
            delta_high_state_pp: d_high,
            pct_binary_r: round4(cur.pct_binary_r),
        });
    }

    Ok(TwoSidewaysReport {
        label: label.to_string(),
        n_years: sorted.len(),
        sideways_a_vs_b_pearson_r: sideways_r,
        state_counts,
        yearly,
    })
}

// ============================================================================
// Unified CLI Specification & Runner (`grm surveillance`)
// ============================================================================

/// Standalone JSON specification accepted by `grm surveillance --input <json>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SurveillanceCliSpec {
    #[serde(default)]
    pub label: String,
    #[serde(default)]
    pub calibration_samples: Option<Vec<CalibrationSample>>,
    #[serde(default = "default_min_wt_anchor")]
    pub min_wt_anchor: usize,
    #[serde(default)]
    pub assembly_loci: Option<Vec<AssemblyLocusCall>>,
    #[serde(default)]
    pub epistasis_rules: Option<Vec<EpistasisRule>>,
    #[serde(default)]
    pub private_burden: Option<Vec<PrivateBurdenGene>>,
    #[serde(default = "default_min_promoter_breadth")]
    pub min_promoter_breadth_pct: f64,
    #[serde(default)]
    pub raw_read_triage: Option<RawReadTriageInput>,
    #[serde(default)]
    pub historical_series: Option<Vec<YearCohortPoint>>,
    #[serde(default)]
    pub surveillance_config: TwoSidewaysConfig,
}

fn default_min_wt_anchor() -> usize {
    DEFAULT_MIN_WT_ANCHOR
}

fn default_min_promoter_breadth() -> f64 {
    DEFAULT_MIN_PROMOTER_BREADTH_PCT
}

/// Deterministic JSON output written by `grm surveillance`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SurveillanceCliReport {
    pub format: String,
    pub label: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer1_calibration: Option<WtRecalibrationReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer2_assembly: Option<AssemblyProfileReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer3_raw_read: Option<RawReadTriageReport>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layer4_surveillance: Option<TwoSidewaysReport>,
}

/// Execute any combination of Layers 1-4 from a [`SurveillanceCliSpec`].
pub fn run_cli_spec(spec: &SurveillanceCliSpec) -> Result<SurveillanceCliReport> {
    let layer1 = match &spec.calibration_samples {
        Some(samples) => Some(recalibrate_wt_baseline(
            &spec.label,
            samples,
            spec.min_wt_anchor,
        )?),
        None => None,
    };

    let layer2 = spec.assembly_loci.as_ref().map(|loci| {
        let rules = spec
            .epistasis_rules
            .clone()
            .unwrap_or_else(default_epistasis_rules);
        let burden = spec.private_burden.as_deref().unwrap_or(&[]);
        encode_assembly_profile(loci, &rules, burden, spec.min_promoter_breadth_pct)
    });

    let layer3 = spec.raw_read_triage.as_ref().map(triage_raw_read_sample);

    let layer4 = match &spec.historical_series {
        Some(series) => Some(evaluate_two_sideways_series(
            &spec.label,
            series,
            &spec.surveillance_config,
        )?),
        None => None,
    };

    ensure!(
        layer1.is_some() || layer2.is_some() || layer3.is_some() || layer4.is_some(),
        "SurveillanceCliSpec must supply at least one layer input"
    );

    Ok(SurveillanceCliReport {
        format: SURVEILLANCE_PIPELINE_FORMAT.to_string(),
        label: spec.label.clone(),
        layer1_calibration: layer1,
        layer2_assembly: layer2,
        layer3_raw_read: layer3,
        layer4_surveillance: layer4,
    })
}

fn median_in_place(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let m = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[m]
    } else {
        0.5 * (vals[m - 1] + vals[m])
    }
}

fn pearson_r(xs: &[f64], ys: &[f64]) -> Option<f64> {
    if xs.len() != ys.len() || xs.len() < 3 {
        return None;
    }
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
        None
    } else {
        Some((num / denom).clamp(-1.0, 1.0))
    }
}

fn round4(v: f64) -> f64 {
    (v * 10_000.0).round() / 10_000.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layer1_wt_recalibration_rescues_panel_floor_shift_and_flags_domain_shift() {
        // Human panel predicts -2.0 (0.25 mg/L) for WT, +2.0 for gyrA, +6.0 for gyrA+parC;
        // NARMS target panel starts 4 wells lower (-6.0 = 0.015 mg/L) with identical genetic steps.
        let mut samples = Vec::new();
        for _ in 0..12 {
            samples.push(CalibrationSample {
                observed_log2_mic: -6.0,
                raw_predicted_log2_mic: -2.0,
                censor: Censor::AtMost,
                is_wild_type: true,
            });
        }
        for _ in 0..6 {
            samples.push(CalibrationSample {
                observed_log2_mic: -2.0,
                raw_predicted_log2_mic: 2.0,
                censor: Censor::Exact,
                is_wild_type: false,
            });
        }
        for _ in 0..4 {
            samples.push(CalibrationSample {
                observed_log2_mic: 2.0,
                raw_predicted_log2_mic: 6.0,
                censor: Censor::Above,
                is_wild_type: false,
            });
        }

        let rep = recalibrate_wt_baseline("E. coli CIP H->NonClin", &samples, 5).unwrap();
        assert_eq!(rep.verdict, TransferVerdict::CalibratedPortable);
        assert_eq!(rep.n_wt_anchor, 12);
        assert!((rep.wt_shift_log2 - (-4.0)).abs() < 1e-6);
        assert!(rep.raw.ea_pct < 25.0);
        assert_eq!(rep.wt_recalibrated.ea_pct, 100.0);
        assert!(rep.wt_recalibrated.r2 > 0.99);

        // True genotypic domain shift: target resistant bugs carry unseen alleles so raw preds are inverted.
        let shifted = vec![
            CalibrationSample {
                observed_log2_mic: -2.0,
                raw_predicted_log2_mic: -2.0,
                censor: Censor::Exact,
                is_wild_type: true,
            },
            CalibrationSample {
                observed_log2_mic: -2.0,
                raw_predicted_log2_mic: -2.0,
                censor: Censor::Exact,
                is_wild_type: true,
            },
            CalibrationSample {
                observed_log2_mic: 5.0,
                raw_predicted_log2_mic: -2.0,
                censor: Censor::Exact,
                is_wild_type: false,
            },
            CalibrationSample {
                observed_log2_mic: -2.0,
                raw_predicted_log2_mic: 5.0,
                censor: Censor::Exact,
                is_wild_type: false,
            },
        ];
        let rep_bad = recalibrate_wt_baseline("E. coli CIP NonClin->H", &shifted, 2).unwrap();
        assert_eq!(rep_bad.verdict, TransferVerdict::GenotypicDomainShift);
        assert!(rep_bad.oracle_shifted.r2 <= 0.0);
    }

    #[test]
    fn layer2_intactness_promoter_repressor_and_epistasis_rules() {
        let loci = vec![
            // Silenced effector via deleted upstream on-switch (tet(M) Tn916 leader)
            AssemblyLocusCall {
                locus: "tet(M)".to_string(),
                state: IntactnessState::Intact,
                polarity: LocusPolarity::Effector,
                promoter_breadth_pct: Some(61.0),
                step_wells: 4.0,
            },
            // Assembly contig-edge cut retains effector weight + triggers raw-read escalation
            AssemblyLocusCall {
                locus: "blaTEM".to_string(),
                state: IntactnessState::from_amrfinder_method("PARTIAL_CONTIG_ENDP"),
                polarity: LocusPolarity::Effector,
                promoter_breadth_pct: None,
                step_wells: 2.0,
            },
            // Repressor stop flips polarity ON (mecI stop -> +8 steps oxacillin)
            AssemblyLocusCall {
                locus: "mecI".to_string(),
                state: IntactnessState::from_amrfinder_method("INTERNAL_STOP"),
                polarity: LocusPolarity::Repressor,
                promoter_breadth_pct: None,
                step_wells: 8.0,
            },
            // TMP-SMX dfr x sul AND-gate
            AssemblyLocusCall {
                locus: "dfr".to_string(),
                state: IntactnessState::Intact,
                polarity: LocusPolarity::Effector,
                promoter_breadth_pct: None,
                step_wells: 0.5,
            },
            AssemblyLocusCall {
                locus: "sul".to_string(),
                state: IntactnessState::Intact,
                polarity: LocusPolarity::Effector,
                promoter_breadth_pct: None,
                step_wells: 0.5,
            },
        ];
        let burden = vec![PrivateBurdenGene {
            gene: "mprF".to_string(),
            nonsyn_or_truncating_count: 1,
            weight_wells: 2.0,
        }];

        let rep = encode_assembly_profile(
            &loci,
            &default_epistasis_rules(),
            &burden,
            DEFAULT_MIN_PROMOTER_BREADTH_PCT,
        );
        assert!(rep.needs_raw_read_escalation);
        assert!(rep.loci[0].silenced_effector);
        assert_eq!(
            rep.loci[0].effective_state,
            IntactnessState::PromoterDeleted
        );
        assert_eq!(rep.loci[0].active_feature_value, 0.0);
        assert!(rep.loci[1].escalate_raw_read);
        assert_eq!(rep.loci[1].active_feature_value, 1.0);
        assert!(rep.loci[2].derepressed_repressor);
        assert_eq!(rep.loci[2].active_feature_value, 1.0);
        assert_eq!(rep.triggered_epistasis, vec!["tmp_smx_dfr_x_sul_and_gate"]);
        assert_eq!(rep.active_private_burden_genes, vec!["mprF"]);
        // Additive = blaTEM(2) + mecI(8) + dfr(0.5) + sul(0.5) = 11.0; epistasis = 3.6; burden = 2.0
        assert!((rep.additive_delta_wells - 11.0).abs() < 1e-6);
        assert!((rep.epistasis_delta_wells - 3.6).abs() < 1e-6);
        assert!((rep.total_delta_wells - 16.6).abs() < 1e-6);
    }

    #[test]
    fn layer3_triage_separates_qnrb19_tandem_free_ring_superinfection_and_silencing() {
        let clean_qc = HousekeepingQc {
            core_depth: 26.0,
            neg_ctrl_cn: 1.04,
            hk_lof_count: 0,
            hk_minor_sites: 0,
        };

        // 1. Unassembled qnrB19 plasmid rescue
        let qnr_res = triage_raw_read_sample(&RawReadTriageInput {
            platform: RawReadPlatform::IlluminaShortRead,
            qc: clean_qc.clone(),
            loci: vec![RawReadLocusEvidence {
                locus: "qnrB19".to_string(),
                polarity: LocusPolarity::Effector,
                assembly_state: IntactnessState::Absent,
                raw_breadth_5x_pct: 100.0,
                short_read_cn: 41.8,
                ont_read_cn: None,
                replicon_len_kb: Some(2.7),
                ont_multicopy_reads: 0,
                ont_pct_with_is26: None,
                minor_allele_af: None,
                minor_allele_alt_reads: 0,
                raw_internal_stop_or_frameshift: false,
                raw_promoter_breadth_pct: None,
            }],
        });
        assert!(qnr_res.qc_passed);
        assert_eq!(
            qnr_res.primary_mechanism,
            RawReadMechanism::UnassembledDroppedPlasmid
        );

        // 2. IS26 tandem concatemer vs free small circular plasmid (with ONT dropout guard!)
        let tandem_res = triage_raw_read_sample(&RawReadTriageInput {
            platform: RawReadPlatform::PairedIlluminaAndOnt,
            qc: clean_qc.clone(),
            loci: vec![RawReadLocusEvidence {
                locus: "blaTEM".to_string(),
                polarity: LocusPolarity::Effector,
                assembly_state: IntactnessState::Intact,
                raw_breadth_5x_pct: 100.0,
                short_read_cn: 28.0,
                ont_read_cn: Some(17.1),
                replicon_len_kb: Some(7.94),
                ont_multicopy_reads: 63,
                ont_pct_with_is26: Some(91.9),
                minor_allele_af: None,
                minor_allele_alt_reads: 0,
                raw_internal_stop_or_frameshift: false,
                raw_promoter_breadth_pct: None,
            }],
        });
        assert_eq!(
            tandem_res.primary_mechanism,
            RawReadMechanism::Is26TandemConcatemer
        );
        assert!(!tandem_res.ont_small_plasmid_dropout_warning);

        let free_ring_res = triage_raw_read_sample(&RawReadTriageInput {
            platform: RawReadPlatform::PairedIlluminaAndOnt,
            qc: clean_qc.clone(),
            loci: vec![RawReadLocusEvidence {
                locus: "blaTEM".to_string(),
                polarity: LocusPolarity::Effector,
                assembly_state: IntactnessState::Intact,
                raw_breadth_5x_pct: 100.0,
                short_read_cn: 66.1,
                ont_read_cn: Some(0.55),
                replicon_len_kb: Some(8.27),
                ont_multicopy_reads: 0,
                ont_pct_with_is26: Some(0.0),
                minor_allele_af: None,
                minor_allele_alt_reads: 0,
                raw_internal_stop_or_frameshift: false,
                raw_promoter_breadth_pct: None,
            }],
        });
        assert_eq!(
            free_ring_res.primary_mechanism,
            RawReadMechanism::FreeSmallCircularPlasmid
        );
        assert!(free_ring_res.ont_small_plasmid_dropout_warning);

        // 2b. Illumina-only high-CN short replicon without ONT architecture evidence
        // must NOT claim FreeSmallCircularPlasmid (could be a collapsed tandem repeat).
        let illumina_only_short = triage_raw_read_sample(&RawReadTriageInput {
            platform: RawReadPlatform::IlluminaShortRead,
            qc: clean_qc.clone(),
            loci: vec![RawReadLocusEvidence {
                locus: "blaTEM".to_string(),
                polarity: LocusPolarity::Effector,
                assembly_state: IntactnessState::Intact,
                raw_breadth_5x_pct: 100.0,
                short_read_cn: 28.0,
                ont_read_cn: None,
                replicon_len_kb: Some(7.94),
                ont_multicopy_reads: 0,
                ont_pct_with_is26: None,
                minor_allele_af: None,
                minor_allele_alt_reads: 0,
                raw_internal_stop_or_frameshift: false,
                raw_promoter_breadth_pct: None,
            }],
        });
        assert_eq!(
            illumina_only_short.primary_mechanism,
            RawReadMechanism::HighCopyAmplification
        );
        assert!(!illumina_only_short.ont_small_plasmid_dropout_warning);

        // 3. Mixed-strain superinfection blocked by HK negative-control gate
        let mixed_res = triage_raw_read_sample(&RawReadTriageInput {
            platform: RawReadPlatform::IlluminaShortRead,
            qc: HousekeepingQc {
                core_depth: 140.0,
                neg_ctrl_cn: 1.05,
                hk_lof_count: 0,
                hk_minor_sites: 28,
            },
            loci: Vec::new(),
        });
        assert!(!mixed_res.qc_passed);
        assert_eq!(
            mixed_res.primary_mechanism,
            RawReadMechanism::MixedStrainSuperinfection
        );
    }

    #[test]
    fn layer4_two_sideways_distinguishes_calm_wave_unexplained_and_priming() {
        let series = vec![
            YearCohortPoint {
                year: 2013,
                n_isolates: 400,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 2.0,
                pct_stepping_stone: 2.0,
                pct_high_state: 0.0,
                pct_binary_r: 0.2,
            },
            YearCohortPoint {
                year: 2014,
                n_isolates: 500,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 2.5,
                pct_stepping_stone: 2.2,
                pct_high_state: 0.2,
                pct_binary_r: 0.3,
            },
            YearCohortPoint {
                year: 2015,
                n_isolates: 600,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 2.3,
                pct_stepping_stone: 2.1,
                pct_high_state: 0.2,
                pct_binary_r: 0.3,
            },
            // Calm year
            YearCohortPoint {
                year: 2016,
                n_isolates: 650,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 2.8,
                pct_stepping_stone: 2.4,
                pct_high_state: 0.2,
                pct_binary_r: 0.4,
            },
            // Unexplained MIC creep (Sideways A jumps +6pp while markers stay flat -> escalate!)
            YearCohortPoint {
                year: 2017,
                n_isolates: 700,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 9.0,
                pct_stepping_stone: 2.6,
                pct_high_state: 0.3,
                pct_binary_r: 0.5,
            },
            // Confirmed wave (both Sideways A and Sideways B surge together!)
            YearCohortPoint {
                year: 2018,
                n_isolates: 800,
                wt_median_log2_mic: -6.0,
                pct_cal_elev_ge2_5w: 16.0,
                pct_stepping_stone: 14.0,
                pct_high_state: 1.5,
                pct_binary_r: 1.6,
            },
        ];

        let rep =
            evaluate_two_sideways_series("S. enterica CIP", &series, &TwoSidewaysConfig::default())
                .unwrap();
        assert_eq!(rep.yearly[0].state, SurveillanceAlertState::BaselineWarmup);
        assert_eq!(rep.yearly[3].state, SurveillanceAlertState::Calm);
        assert_eq!(
            rep.yearly[4].state,
            SurveillanceAlertState::UnexplainedMicCreep
        );
        assert_eq!(rep.yearly[5].state, SurveillanceAlertState::ConfirmedWave);
        assert!(rep.sideways_a_vs_b_pearson_r.unwrap() > 0.85);

        // Replacement transition: stepping-stone falls 10%->0% while high-state climbs 0%->10%.
        // Summing both would yield db=0; tracking high-state separately preserves the alert.
        let replacement_flat_mic = vec![
            YearCohortPoint {
                year: 2010,
                n_isolates: 300,
                wt_median_log2_mic: -2.0,
                pct_cal_elev_ge2_5w: 10.0,
                pct_stepping_stone: 10.0,
                pct_high_state: 0.0,
                pct_binary_r: 10.0,
            },
            YearCohortPoint {
                year: 2011,
                n_isolates: 300,
                wt_median_log2_mic: -2.0,
                pct_cal_elev_ge2_5w: 10.0,
                pct_stepping_stone: 10.0,
                pct_high_state: 0.0,
                pct_binary_r: 10.0,
            },
            YearCohortPoint {
                year: 2012,
                n_isolates: 300,
                wt_median_log2_mic: -2.0,
                pct_cal_elev_ge2_5w: 10.0,
                pct_stepping_stone: 10.0,
                pct_high_state: 0.0,
                pct_binary_r: 10.0,
            },
            YearCohortPoint {
                year: 2013,
                n_isolates: 300,
                wt_median_log2_mic: -2.0,
                pct_cal_elev_ge2_5w: 10.0,
                pct_stepping_stone: 0.0,
                pct_high_state: 10.0,
                pct_binary_r: 10.0,
            },
            YearCohortPoint {
                year: 2014,
                n_isolates: 300,
                wt_median_log2_mic: -2.0,
                pct_cal_elev_ge2_5w: 16.0,
                pct_stepping_stone: 0.0,
                pct_high_state: 12.0,
                pct_binary_r: 12.0,
            },
        ];
        let rep_swap = evaluate_two_sideways_series(
            "S. enterica CRO replacement",
            &replacement_flat_mic,
            &TwoSidewaysConfig::default(),
        )
        .unwrap();
        assert_eq!(
            rep_swap.yearly[3].state,
            SurveillanceAlertState::SilentGenotypicPriming
        );
        assert_eq!(rep_swap.yearly[3].delta_high_state_pp, Some(10.0));
        assert_eq!(
            rep_swap.yearly[4].state,
            SurveillanceAlertState::ConfirmedWave
        );
    }

    #[test]
    fn v17_two_tier_plasmid_separates_confirmed_trace_with_scars_and_absent() {
        // 1. Confirmed dropped plasmid: breadth >= 0.85 AND rel_depth >= 0.25
        let confirmed = classify_two_tier_plasmid_hit(&TwoTierPlasmidEvidence {
            locus: "qnrB19".to_string(),
            assembly_state: IntactnessState::Absent,
            coverage_breadth: 0.98,
            relative_depth: 5.44,
            mapped_reads: 420,
            integron_scar_loci: Vec::new(),
        });
        assert_eq!(
            confirmed.state,
            TwoTierPlasmidState::ConfirmedDroppedPlasmid
        );
        assert!(confirmed.hard_label_flip_eligible);
        assert!(!confirmed.index_hopping_review_required);

        // 2. Trace plasmid review flag (low relative depth 0.05 with full breadth, plus qacE/intI1 scars)
        let trace_depth = classify_two_tier_plasmid_hit(&TwoTierPlasmidEvidence {
            locus: "sul2".to_string(),
            assembly_state: IntactnessState::Absent,
            coverage_breadth: 0.92,
            relative_depth: 0.05,
            mapped_reads: 12,
            integron_scar_loci: vec!["qacE".to_string(), "intI1".to_string(), "qacE".to_string()],
        });
        assert_eq!(
            trace_depth.state,
            TwoTierPlasmidState::TracePlasmidReviewFlag
        );
        assert!(!trace_depth.hard_label_flip_eligible);
        assert!(trace_depth.index_hopping_review_required);
        assert_eq!(
            trace_depth.integron_scar_cooccurrence,
            vec!["intI1", "qacE"]
        );

        // 3. Trace plasmid review flag via partial breadth (0.35 in 0.10..0.85)
        let trace_breadth = classify_two_tier_plasmid_hit(&TwoTierPlasmidEvidence {
            locus: "aac(3)-VIa".to_string(),
            assembly_state: IntactnessState::Absent,
            coverage_breadth: 0.35,
            relative_depth: 0.11,
            mapped_reads: 8,
            integron_scar_loci: Vec::new(),
        });
        assert_eq!(
            trace_breadth.state,
            TwoTierPlasmidState::TracePlasmidReviewFlag
        );
        assert!(!trace_breadth.hard_label_flip_eligible);
        assert!(trace_breadth.index_hopping_review_required);

        // 4. Below trace floor -> Absent
        let absent = classify_two_tier_plasmid_hit(&TwoTierPlasmidEvidence {
            locus: "dfrA17".to_string(),
            assembly_state: IntactnessState::Absent,
            coverage_breadth: 0.04,
            relative_depth: 0.005,
            mapped_reads: 1,
            integron_scar_loci: Vec::new(),
        });
        assert_eq!(absent.state, TwoTierPlasmidState::Absent);
        assert!(!absent.hard_label_flip_eligible);
        assert!(!absent.index_hopping_review_required);

        // 5. Already intact in assembly -> Absent (not a dropped plasmid)
        let intact = classify_two_tier_plasmid_hit(&TwoTierPlasmidEvidence {
            locus: "sul1".to_string(),
            assembly_state: IntactnessState::Intact,
            coverage_breadth: 1.0,
            relative_depth: 1.5,
            mapped_reads: 300,
            integron_scar_loci: Vec::new(),
        });
        assert_eq!(intact.state, TwoTierPlasmidState::Absent);
    }

    #[test]
    fn v17_drug_gated_rrna_blocks_non_ribosomal_and_out_of_range_calls() {
        let calls = vec![
            // Valid macrolide 23S domain V call at low multi-copy AF (0.28 >= 0.15)
            RrnaVariantCall {
                rrna_locus: "23S_rRNA".to_string(),
                position: 2075,
                ref_base: "A".to_string(),
                alt_base: "G".to_string(),
                allele_fraction: 0.28,
                total_depth: 120,
                alt_reads: 34,
            },
            // Out-of-range 23S polymorphism
            RrnaVariantCall {
                rrna_locus: "23S_rRNA".to_string(),
                position: 500,
                ref_base: "C".to_string(),
                alt_base: "T".to_string(),
                allele_fraction: 0.50,
                total_depth: 100,
                alt_reads: 50,
            },
            // In-range 23S call but below AF floor (0.08 < 0.15)
            RrnaVariantCall {
                rrna_locus: "23S_rRNA".to_string(),
                position: 2080,
                ref_base: "A".to_string(),
                alt_base: "G".to_string(),
                allele_fraction: 0.08,
                total_depth: 100,
                alt_reads: 8,
            },
            // Spurious 16S serovar polymorphism (e.g. T997A)
            RrnaVariantCall {
                rrna_locus: "16S_rRNA".to_string(),
                position: 997,
                ref_base: "T".to_string(),
                alt_base: "A".to_string(),
                allele_fraction: 0.65,
                total_depth: 150,
                alt_reads: 98,
            },
        ];

        // 1. Azithromycin (macrolide): keeps ONLY 23S A2075G
        let azm = filter_drug_gated_rrna_calls("azithromycin", &calls);
        assert!(azm.drug_is_ribosomal);
        assert_eq!(azm.eligible_calls.len(), 1);
        assert_eq!(azm.eligible_calls[0].position, 2075);
        assert_eq!(azm.rejected_non_ribosomal_drug, 0);
        assert_eq!(azm.rejected_out_of_target_range, 2);
        assert_eq!(azm.rejected_below_af_or_depth, 1);

        // 2. Non-ribosomal drugs (TMP-SMX, ciprofloxacin, ceftriaxone): reject ALL calls
        for non_ribo in [
            "trimethoprim-sulfamethoxazole",
            "ciprofloxacin",
            "ceftriaxone",
            "ampicillin",
        ] {
            let dec = filter_drug_gated_rrna_calls(non_ribo, &calls);
            assert!(!dec.drug_is_ribosomal, "{non_ribo} must not be ribosomal");
            assert!(dec.eligible_calls.is_empty());
            assert_eq!(dec.rejected_non_ribosomal_drug, calls.len());
        }
    }
}
