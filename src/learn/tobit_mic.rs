//! Interval-censored Tobit MIC regression and Laplace-EM crossed random-effects
//! Tobit (site/plate + lineage random effects, optional heteroskedastic assay
//! quality scales).
//!
//! Pure Rust `f64` implementation with zero external numerical crates:
//! - High-accuracy Gaussian primitives (`erfc`, `erfcx`, `norm_pdf`,
//!   `norm_logpdf`, `norm_cdf`, `norm_logcdf`, `norm_logsf`, `norm_inv_cdf`,
//!   `norm_inv_logcdf`) using Cody's (1969) rational Chebyshev approximation
//!   and Acklam's rational quantile approximation with Halley refinement,
//!   accurate deep into both tails (`|z| >= 30`) without underflow or NaN.
//! - Exact interval-censored Gaussian log-probability and analytic gradients
//!   `(logp, d_mu, d_log_sigma)` supporting left-censored, right-censored,
//!   interval-censored, and point-exact observations.
//! - Exact conditional moments `(E[Y* | lo < Y* <= hi], Var[Y* | lo < Y* <= hi])`
//!   and opt-in L1-optimal closed-form truncated conditional median
//!   (`truncated_normal_median`) for truncated normals with tail-stable clamping.
//! - Opt-in asymmetric uncertainty-aware Bayes VME/ME decision calibration
//!   (`asymmetric_bayes_vme_decision`) pairing `(mu, sigma)` with clinical
//!   breakpoints and explicit VME-to-ME cost ratios.
//! - L2-regularized interval-censored Tobit MLE (`TobitL2Model`, `fit_tobit_l2`,
//!   `fit_tobit_l2_dense`) jointly optimizing `(intercept, weights, log_sigma)`
//!   via deterministic L-BFGS with safeguarded Armijo backtracking.
//! - Laplace-EM crossed random-effects Tobit (`CrossedReTobitModel`,
//!   `fit_tobit_re_crossed`) jointly estimating fixed effects `beta`, crossed
//!   site/plate random effects `u_site`, lineage random effects `v_lin`, and
//!   quality-stratified residual scales `sigma_resid[q]` via Louis' missing
//!   information identity and SPD Cholesky factorization.
//! - Zero-retraining breakpoint portability: `P(Y* >= threshold_log2 | x)` for
//!   any shifted clinical breakpoint without refitting the model.

use super::binary_metrics;
use crate::bits::{self, BitMatrix, Bits};
use crate::curate::{Call, Censor, Mic, call_from_mic};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::{FRAC_1_SQRT_2, LN_2};
use std::time::Instant;

/// Candidate L2 penalty grid for Tobit models tuned on grouped validation
/// holdouts, in ascending deterministic tie-break order.
pub const TOBIT_LAMBDAS: [f64; 6] = [1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0];

/// Standard clinical breakpoint shifts (in log2 dilutions) evaluated for
/// zero-retraining breakpoint portability.
pub const BREAKPOINT_SHIFTS: [i32; 4] = [-2, -1, 0, 1];

/// Format tag for standalone `grm tobit` CLI JSON reports.
pub const TOBIT_REPORT_FORMAT: &str = "grm-tobit-report-v1";

/// Maximum number of distinct active in-mask quality tier codes permitted in
/// per-quality-tier scale estimation and standalone `grm tobit` specs.
pub const MAX_DISTINCT_QUALITY_CODES: usize = 1024;

const LOG_SIGMA_MIN: f64 = -4.0;
const LOG_SIGMA_MAX: f64 = 4.0;

const DEFAULT_MIN_QUALITY_COUNT: usize = 25;
const MIN_QUALITY_UNCENSORED: usize = 5;
const QUALITY_SCALE_PRIOR_WEIGHT: f64 = 8.0;
const RESID_SIGMA_MIN: f64 = 0.05;
const RESID_SIGMA_MAX: f64 = 8.0;
const RESID_VAR_MAX: f64 = RESID_SIGMA_MAX * RESID_SIGMA_MAX;

/// Recommended minimum residual SD floor (`>= 0.50` log2 dilutions) in
/// calibrated / heavy-censoring Tobit mode.
pub const CALIBRATED_MIN_SIGMA_RESID: f64 = 0.50;

/// Default censoring fraction threshold (`60%`) above which censoring-adaptive
/// intercept and site regularization ramps up smoothly.
pub const DEFAULT_CENSORING_REG_THRESHOLD: f64 = 0.60;

/// Default lower and upper bounds on damped LOSO affine recalibration slope.
pub const DEFAULT_CALIBRATION_SLOPE_MIN: f64 = 0.50;
pub const DEFAULT_CALIBRATION_SLOPE_MAX: f64 = 1.50;

/// Default symmetric VME-to-ME cost ratio (`1.0`, equal VME and ME weights)
/// for [`asymmetric_bayes_vme_decision`].
pub const DEFAULT_VME_WEIGHT: f64 = 1.0;
const RE_VAR_MIN: f64 = 1e-6;
const RE_VAR_MAX: f64 = 64.0;
const RE_SD_BOUNDARY_MULT: f64 = 1.05;
const ALIASING_ASSOC_THRESH: f64 = 0.95;
const COLLINEAR_R2_THRESH: f64 = 0.85;

const LN_2PI: f64 = 1.837_877_066_409_345_6;
const INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;
const SQRT_2_OVER_PI: f64 = 2.0 * INV_SQRT_2PI;
const MAX_FINITE_GRAD: f64 = 1e150;

const LBFGS_HISTORY: usize = 10;
const LBFGS_MAX_ITERS: usize = 250;
const LBFGS_GRAD_INF_TOL: f64 = 1e-8;
const ARMIJO_C1: f64 = 1e-4;
const ARMIJO_BETA: f64 = 0.5;
const ARMIJO_MAX_STEPS: usize = 60;

// ============================================================================
// Cody (1969) rational Chebyshev approximation for erfc / erfcx
// ============================================================================

const CODY_THRESH: f64 = 0.46875;
const CODY_SQRPI: f64 = 5.641_895_835_477_563e-1; // 1 / sqrt(pi)

const CODY_A: [f64; 5] = [
    3.161_123_743_870_565_6e00,
    1.138_641_541_510_501_6e02,
    3.774_852_376_853_02e2,
    3.209_377_589_138_469_5e03,
    1.857_777_061_846_031_5e-1,
];
const CODY_B: [f64; 4] = [
    2.360_129_095_234_412_1e01,
    2.440_246_379_344_441_7e02,
    1.282_616_526_077_372_3e03,
    2.844_236_833_439_171e3,
];
const CODY_C: [f64; 9] = [
    5.641_884_969_886_701e-1,
    8.883_149_794_388_375,
    6.611_919_063_714_163e1,
    2.986_351_381_974_001e2,
    8.819_522_212_417_69e2,
    1.712_047_612_634_070_6e03,
    2.051_078_377_826_071_5e03,
    1.230_339_354_797_997_3e03,
    2.153_115_354_744_038_5e-8,
];
const CODY_D: [f64; 8] = [
    1.574_492_611_070_983_5e01,
    1.176_939_508_913_125e2,
    5.371_811_018_620_099e2,
    1.621_389_574_566_690_2e03,
    3.290_799_235_733_459_6e03,
    4.362_619_090_143_247e3,
    3.439_367_674_143_721_6e03,
    1.230_339_354_803_749_4e03,
];
const CODY_P: [f64; 6] = [
    3.053_266_349_612_323_4e-1,
    3.603_448_999_498_044_4e-1,
    1.257_817_261_112_292_5e-1,
    1.608_378_514_874_228e-2,
    6.587_491_615_298_378e-4,
    1.631_538_713_730_209_8e-2,
];
const CODY_Q: [f64; 5] = [
    2.568_520_192_289_822,
    1.872_952_849_923_460_5e00,
    5.279_051_029_514_285e-1,
    6.051_834_131_244_132e-2,
    2.335_204_976_268_691_9e-3,
];

#[inline]
fn cody_erf_small(x: f64) -> f64 {
    let ysq = x * x;
    let mut xnum = CODY_A[4] * ysq;
    let mut xden = ysq;
    for i in 0..3 {
        xnum = (xnum + CODY_A[i]) * ysq;
        xden = (xden + CODY_B[i]) * ysq;
    }
    x * (xnum + CODY_A[3]) / (xden + CODY_B[3])
}

#[inline]
fn erfcx_nonneg(y: f64) -> f64 {
    if y.is_infinite() {
        return 0.0;
    }
    if y <= CODY_THRESH {
        return (y * y).exp() * (1.0 - cody_erf_small(y));
    }
    if y <= 4.0 {
        let mut xnum = CODY_C[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + CODY_C[i]) * y;
            xden = (xden + CODY_D[i]) * y;
        }
        (xnum + CODY_C[7]) / (xden + CODY_D[7])
    } else {
        let inv_y = 1.0 / y;
        let ysq = inv_y * inv_y;
        let mut xnum = CODY_P[5] * ysq;
        let mut xden = ysq;
        for i in 0..4 {
            xnum = (xnum + CODY_P[i]) * ysq;
            xden = (xden + CODY_Q[i]) * ysq;
        }
        let corr = ysq * (xnum + CODY_P[4]) / (xden + CODY_Q[4]);
        (CODY_SQRPI - corr) * inv_y
    }
}

/// Scaled complementary error function `erfcx(x) = exp(x^2) * erfc(x)`,
/// accurate to `< 1e-15` relative error across the full `f64` range via
/// Cody's (1969) rational Chebyshev approximation.
#[inline]
pub fn erfcx(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x >= 0.0 {
        return erfcx_nonneg(x);
    }
    let y = -x;
    if y <= CODY_THRESH {
        (y * y).exp() * (1.0 - cody_erf_small(x))
    } else {
        let pos = erfcx_nonneg(y);
        2.0 * (y * y).exp() - pos
    }
}

/// Complementary error function `erfc(x) = 1 - erf(x)`, accurate to `< 1e-15`
/// relative error across the full `f64` range via Cody's (1969) rational
/// Chebyshev approximation.
#[inline]
pub fn erfc(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let y = x.abs();
    if y <= CODY_THRESH {
        return 1.0 - cody_erf_small(x);
    }
    if y >= 28.0 {
        return if x < 0.0 { 2.0 } else { 0.0 };
    }
    let ex = erfcx_nonneg(y);
    let ysq = (y * 16.0).floor() / 16.0;
    let del = (y - ysq) * (y + ysq);
    let res = (-ysq * ysq).exp() * (-del).exp() * ex;
    if x < 0.0 { 2.0 - res } else { res }
}

/// Standard normal probability density `phi(z)`.
#[inline]
pub fn norm_pdf(z: f64) -> f64 {
    (-0.5 * z * z).exp() * INV_SQRT_2PI
}

/// Standard normal log probability density `ln phi(z)`.
#[inline]
pub fn norm_logpdf(z: f64) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    let half_z2 = 0.5 * z * z;
    if !half_z2.is_finite() {
        return f64::NEG_INFINITY;
    }
    -0.5 * LN_2PI - half_z2
}

/// Standard normal cumulative distribution function `Phi(z)`.
#[inline]
pub fn norm_cdf(z: f64) -> f64 {
    0.5 * erfc(-z * FRAC_1_SQRT_2)
}

/// Standard normal log-CDF `ln Phi(z)`, exact deep into both tails (`|z| >= 30`)
/// with zero underflow or NaN.
#[inline]
pub fn norm_logcdf(z: f64) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    if z == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    if z == f64::INFINITY {
        return 0.0;
    }
    if z <= 0.0 {
        let half_z2 = 0.5 * z * z;
        if !half_z2.is_finite() {
            return f64::NEG_INFINITY;
        }
        let x = -z * FRAC_1_SQRT_2;
        (0.5 * erfcx_nonneg(x)).ln() - half_z2
    } else {
        (-0.5 * erfc(z * FRAC_1_SQRT_2)).ln_1p()
    }
}

/// Standard normal log survival function `ln(1 - Phi(z)) = ln Phi(-z)`.
#[inline]
pub fn norm_logsf(z: f64) -> f64 {
    norm_logcdf(-z)
}

// Acklam (2003) rational approximation constants for the standard normal quantile
// function (`< 1.15e-9` relative error before Halley refinement, `< 1e-14` after).
const ACKLAM_A: [f64; 6] = [
    -3.969_683_028_665_376e+01,
    2.209_460_984_245_205e+02,
    -2.759_285_104_469_687e+02,
    1.383_577_518_672_69e2,
    -3.066_479_806_614_716e+01,
    2.506_628_277_459_239e+00,
];
const ACKLAM_B: [f64; 5] = [
    -5.447_609_879_822_406e+01,
    1.615_858_368_580_409e+02,
    -1.556_989_798_598_866e+02,
    6.680_131_188_771_972e+01,
    -1.328_068_155_288_572e+01,
];
const ACKLAM_C: [f64; 6] = [
    -7.784_894_002_430_293e-03,
    -3.223_964_580_411_365e-01,
    -2.400_758_277_161_838e+00,
    -2.549_732_539_343_734e+00,
    4.374_664_141_464_968e+00,
    2.938_163_982_698_783e+00,
];
const ACKLAM_D: [f64; 4] = [
    7.784_695_709_041_462e-03,
    3.224_671_290_700_398e-01,
    2.445_134_137_142_996e+00,
    3.754_408_661_907_416e+00,
];
const ACKLAM_P_LOW: f64 = 0.02425;

/// Left-half inverse standard normal CDF `Phi^{-1}(p)` for `0.0 < p <= 0.5`.
fn norm_inv_cdf_left(p: f64) -> f64 {
    if p == 0.5 {
        return 0.0;
    }
    if p < 1e-12 {
        return norm_inv_logcdf(p.ln());
    }
    let mut z = if p < ACKLAM_P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        let num = ((((ACKLAM_C[0] * q + ACKLAM_C[1]) * q + ACKLAM_C[2]) * q + ACKLAM_C[3]) * q
            + ACKLAM_C[4])
            * q
            + ACKLAM_C[5];
        let den = (((ACKLAM_D[0] * q + ACKLAM_D[1]) * q + ACKLAM_D[2]) * q + ACKLAM_D[3]) * q + 1.0;
        num / den
    } else {
        let q = p - 0.5;
        let r = q * q;
        let num = (((((ACKLAM_A[0] * r + ACKLAM_A[1]) * r + ACKLAM_A[2]) * r + ACKLAM_A[3]) * r
            + ACKLAM_A[4])
            * r
            + ACKLAM_A[5])
            * q;
        let den = ((((ACKLAM_B[0] * r + ACKLAM_B[1]) * r + ACKLAM_B[2]) * r + ACKLAM_B[3]) * r
            + ACKLAM_B[4])
            * r
            + 1.0;
        num / den
    };
    // Halley refinement against Cody's 15-digit `norm_cdf` / `norm_pdf`.
    for _ in 0..2 {
        let err = norm_cdf(z) - p;
        let pdf = norm_pdf(z);
        if pdf == 0.0 || !err.is_finite() {
            break;
        }
        let u = err / pdf;
        let denom = 1.0 + 0.5 * z * u;
        if denom > 0.25 && denom.is_finite() {
            z -= u / denom;
        } else {
            z -= u;
        }
    }
    z
}

/// Inverse standard normal log-CDF solving `norm_logcdf(z) = log_p` for
/// `log_p <= 0.0`, accurate deep into the tails (`|z| >= 30`) where
/// `exp(log_p)` would underflow to `0.0`.
pub fn norm_inv_logcdf(log_p: f64) -> f64 {
    if log_p.is_nan() || log_p > 0.0 {
        return f64::NAN;
    }
    if log_p == 0.0 {
        return f64::INFINITY;
    }
    if log_p == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    if log_p == -LN_2 {
        return 0.0;
    }
    if log_p > -LN_2 {
        let q = -log_p.exp_m1();
        return if q > 0.0 && q < 0.5 {
            -norm_inv_cdf_left(q)
        } else if q == 0.0 {
            f64::INFINITY
        } else {
            0.0
        };
    }
    if log_p >= -27.0 {
        return norm_inv_cdf_left(log_p.exp());
    }

    // Asymptotic initialization + Halley refinement in log-CDF space.
    let t = -2.0 * log_p;
    let mut z = if t.is_finite() {
        let inner = t - t.ln() - LN_2PI;
        if inner > 1.0 {
            -inner.sqrt()
        } else {
            -t.sqrt()
        }
    } else {
        -(-log_p).sqrt() * std::f64::consts::SQRT_2
    };
    for _ in 0..8 {
        let f = norm_logcdf(z) - log_p;
        if !f.is_finite() || f == 0.0 {
            break;
        }
        let r = inv_mills_left(z);
        if r <= 0.0 || !r.is_finite() {
            break;
        }
        let dz = f / r;
        let excess = if z < -30.0 {
            inv_mills_excess(-z)
        } else {
            (z + r).max(0.0)
        };
        let denom = 1.0 + 0.5 * dz * excess;
        let step = if denom > 0.25 && denom.is_finite() {
            dz / denom
        } else {
            dz
        };
        let z_next = z - step;
        if !z_next.is_finite() {
            break;
        }
        let done = step.abs() <= 1e-14 * z.abs().max(1.0);
        z = z_next;
        if done {
            break;
        }
    }
    z
}

/// Inverse standard normal cumulative distribution function `Phi^{-1}(p)` using
/// Acklam's rational approximation refined with Halley iterations against Cody's
/// 15-digit `norm_cdf` (and log-space refinement in deep tails), achieving
/// `< 1e-13` error across `[1e-12, 1 - 1e-12]` and remaining finite with zero
/// `NaN`/`inf` for all `0.0 < p < 1.0`.
#[inline]
pub fn norm_inv_cdf(p: f64) -> f64 {
    if p.is_nan() || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }
    if p < 0.5 {
        norm_inv_cdf_left(p)
    } else {
        -norm_inv_cdf_left(1.0 - p)
    }
}

/// Computes `ln(1 - exp(-u))` accurately for any `u > 0` (Maechler 2012).
#[inline]
fn log1mexp(u: f64) -> f64 {
    if u <= LN_2 {
        (-(-u).exp_m1()).ln()
    } else {
        (-(-u).exp()).ln_1p()
    }
}

/// Clamps a non-NaN gradient quantity to `[-MAX_FINITE_GRAD, MAX_FINITE_GRAD]`
/// so extreme finite tails (`|z| > 1e150`) never overflow to `+/-inf`.
#[inline]
fn clamp_grad(v: f64) -> f64 {
    v.clamp(-MAX_FINITE_GRAD, MAX_FINITE_GRAD)
}

/// Overflow-safe product clamped to `[-MAX_FINITE_GRAD, MAX_FINITE_GRAD]`,
/// returning `0.0` immediately when either factor is `0.0` (avoiding `0.0 * inf = NaN`).
#[inline]
fn safe_mul_grad(x: f64, y: f64) -> f64 {
    if x == 0.0 || y == 0.0 {
        0.0
    } else {
        clamp_grad(x * y)
    }
}

/// Overflow-free left inverse Mills ratio `phi(z) / Phi(z)` across the full
/// `f64` range (including extreme tails `|z| > 1e154` where `0.5 * z * z`
/// overflows `f64::MAX`), avoiding `(-inf) - (-inf) = NaN`.
#[inline]
fn inv_mills_left(z: f64) -> f64 {
    if z < -30.0 {
        if !z.is_finite() {
            return MAX_FINITE_GRAD;
        }
        let inv_z = 1.0 / z;
        let inv_z2 = inv_z * inv_z;
        let r = -z - inv_z * (1.0 - inv_z2 * (2.0 - inv_z2 * (10.0 - 74.0 * inv_z2)));
        if r.is_finite() { r } else { MAX_FINITE_GRAD }
    } else if z <= 0.0 {
        SQRT_2_OVER_PI / erfcx_nonneg(-z * FRAC_1_SQRT_2)
    } else if z <= 40.0 {
        norm_pdf(z) / norm_cdf(z)
    } else {
        0.0
    }
}

/// Overflow-free right inverse Mills ratio `phi(z) / Phi(-z) = inv_mills_left(-z)`.
#[inline]
fn inv_mills_right(z: f64) -> f64 {
    inv_mills_left(-z)
}

/// Cancellation-free excess `inv_mills_right(t) - t = phi(t) / Phi(-t) - t`
/// for deep tails `t > 30.0` (`1/t - 2/t^3 + 10/t^5 - 74/t^7`).
#[inline]
fn inv_mills_excess(t: f64) -> f64 {
    if !t.is_finite() {
        return 0.0;
    }
    let inv_t = 1.0 / t;
    let inv_t2 = inv_t * inv_t;
    (inv_t * (1.0 - inv_t2 * (2.0 - inv_t2 * (10.0 - 74.0 * inv_t2)))).max(0.0)
}

/// Converts a rounded log2 MIC value and censoring flag to latent interval
/// bounds `(lo, hi)`:
/// - `point_exact = false` (default for 2-fold dilution bins):
///   - `Exact(v)` -> `(v - 0.5, v + 0.5)`
///   - `AtMost(v)` -> `(-inf, v + 0.5)`
///   - `Above(v)` -> `(v + 0.5, +inf)`
/// - `point_exact = true` (classical point-exact Tobit):
///   - `Exact(v)` -> `(v, v)`
///   - `AtMost(v)` -> `(-inf, v)`
///   - `Above(v)` -> `(v, +inf)`
#[inline]
pub fn mic_to_interval(value: f64, censor: Censor, point_exact: bool) -> (f64, f64) {
    if point_exact {
        match censor {
            Censor::Exact => (value, value),
            Censor::AtMost => (f64::NEG_INFINITY, value),
            Censor::Above => (value, f64::INFINITY),
        }
    } else {
        match censor {
            Censor::Exact => (value - 0.5, value + 0.5),
            Censor::AtMost => (f64::NEG_INFINITY, value + 0.5),
            Censor::Above => (value + 0.5, f64::INFINITY),
        }
    }
}

/// Converts `(value, censor)` slices into parallel `(lo, hi)` vectors.
pub fn mics_to_intervals(
    value: &[f64],
    censor: &[Censor],
    point_exact: bool,
) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(value.len(), censor.len());
    let mut lo = Vec::with_capacity(value.len());
    let mut hi = Vec::with_capacity(value.len());
    for (&v, &c) in value.iter().zip(censor) {
        let (l, h) = mic_to_interval(v, c, point_exact);
        lo.push(l);
        hi.push(h);
    }
    (lo, hi)
}

/// Probability `P(Y* >= threshold_log2 | Y* ~ N(mu, sigma^2))` for zero-retraining
/// breakpoint portability: `1 - Phi((threshold_log2 - mu) / sigma) = Phi((mu - threshold_log2) / sigma)`.
#[inline]
pub fn prob_ge(mu: f64, sigma: f64, threshold_log2: f64) -> f64 {
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    norm_cdf((mu - threshold_log2) / sigma)
}

/// Structured output of the opt-in asymmetric uncertainty-aware Bayes VME/ME
/// decision rule for `Y* ~ N(mu, sigma^2)` at a clinical log2 breakpoint.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct AsymmetricBayesDecision {
    /// Posterior probability of resistance `P(Y* >= breakpoint_log2 | mu, sigma)`.
    pub p_resistant: f64,
    /// Bayes-optimal resistant call (`p_resistant >= prob_threshold`).
    pub is_resistant: bool,
    /// Bayes probability cutoff `1 / (1 + vme_weight)`.
    pub prob_threshold: f64,
    /// Applied VME-to-ME cost ratio (`vme_weight > 0`; `1.0` = symmetric).
    pub vme_weight: f64,
    /// Nominal clinical breakpoint in log2 dilutions.
    pub breakpoint_log2: f64,
    /// Effective uncertainty-shifted location threshold on `mu`:
    /// `breakpoint_log2 + sigma * Phi^{-1}(1 / (1 + vme_weight))`.
    pub effective_threshold_log2: f64,
}

/// Opt-in asymmetric uncertainty-aware Bayes VME/ME decision rule.
///
/// Given predictive latent log2 MIC parameters `(mu, sigma)`, clinical
/// `breakpoint_log2`, and asymmetric cost ratio `vme_weight = C_VME / C_ME`
/// (`vme_weight > 0`; default `1.0`, values `> 1.0` penalize missed Resistant
/// calls more heavily than false Resistant calls), computes:
/// - `p_resistant = 1 - Phi((breakpoint_log2 - mu) / sigma) = Phi((mu - breakpoint_log2) / sigma)`
/// - `prob_threshold = 1 / (1 + vme_weight)`
/// - `is_resistant = p_resistant >= prob_threshold`
/// - `effective_threshold_log2 = breakpoint_log2 + sigma * Phi^{-1}(prob_threshold)`
///
/// Under higher predictive uncertainty `sigma` (e.g., unseen lineages or OOD
/// studies), `vme_weight > 1.0` smoothly shifts `effective_threshold_log2`
/// below `breakpoint_log2`, counteracting OOD tail compression without
/// retraining the underlying Tobit model.
pub fn asymmetric_bayes_vme_decision(
    mu: f64,
    sigma: f64,
    breakpoint_log2: f64,
    vme_weight: f64,
) -> AsymmetricBayesDecision {
    assert!(mu.is_finite(), "mu must be finite");
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    assert!(
        breakpoint_log2.is_finite(),
        "breakpoint_log2 must be finite"
    );
    assert!(
        vme_weight.is_finite() && vme_weight > 0.0,
        "vme_weight must be finite and positive"
    );
    let p_resistant = prob_ge(mu, sigma, breakpoint_log2);
    let prob_threshold = 1.0 / (1.0 + vme_weight);
    let z_thr = norm_inv_cdf(prob_threshold);
    let effective_threshold_log2 = breakpoint_log2 + sigma * z_thr;
    let is_resistant = p_resistant >= prob_threshold;
    AsymmetricBayesDecision {
        p_resistant,
        is_resistant,
        prob_threshold,
        vme_weight,
        breakpoint_log2,
        effective_threshold_log2,
    }
}

/// Batch helper evaluating [`asymmetric_bayes_vme_decision`] over parallel
/// `(mu, sigmas)` slices.
pub fn asymmetric_bayes_vme_decisions(
    mu: &[f64],
    sigmas: &[f64],
    breakpoint_log2: f64,
    vme_weight: f64,
) -> Vec<AsymmetricBayesDecision> {
    assert_eq!(mu.len(), sigmas.len(), "mu and sigmas lengths must match");
    mu.iter()
        .zip(sigmas)
        .map(|(&m, &s)| asymmetric_bayes_vme_decision(m, s, breakpoint_log2, vme_weight))
        .collect()
}

/// Cancellation-free log survival ratio `ln(Phi(-t1) / Phi(-(t1 + d)))` for
/// deep right-tail `t1 > 30.0` and offset `d >= 0.0`.
#[inline]
fn deep_tail_log_ratio(t1: f64, d: f64) -> f64 {
    let t2 = t1 + d;
    let r1 = inv_mills_right(t1);
    let e1 = inv_mills_excess(t1);
    let e2 = inv_mills_excess(t2);
    let mill_log = ((d + e2 - e1) / r1).max(-0.5).ln_1p();
    d * (t1 + 0.5 * d) + mill_log
}

/// Solves for the exact standardized median offset `delta in (0, w)` of
/// `Z | t1 <= Z <= t1 + w` when `t1 > 30.0` (`w = +inf` allowed for one-sided
/// truncation), without subtracting large log-tail probabilities.
fn deep_right_tail_median_offset(t1: f64, w: f64) -> f64 {
    if !t1.is_finite() || w <= 0.0 {
        return 0.0;
    }
    let target = if !w.is_finite() {
        LN_2
    } else {
        let u = deep_tail_log_ratio(t1, w);
        if !u.is_finite() || u > 50.0 {
            LN_2
        } else {
            -(0.5 * (-u).exp_m1()).ln_1p()
        }
    };
    let disc = (t1 * t1 + 2.0 * target).sqrt();
    let mut delta = if disc.is_finite() {
        (2.0 * target) / (t1 + disc)
    } else {
        target / t1
    };
    if w.is_finite() {
        delta = delta.clamp(0.0, w);
    } else {
        delta = delta.max(0.0);
    }

    let mut lo_d: f64 = 0.0;
    let mut hi_d = w;
    for _ in 0..8 {
        let g = deep_tail_log_ratio(t1, delta);
        if !g.is_finite() {
            break;
        }
        let err = g - target;
        if err < 0.0 {
            lo_d = lo_d.max(delta);
        } else {
            hi_d = hi_d.min(delta);
        }
        if err.abs() <= 1e-14 * target.max(1.0) {
            break;
        }
        let gp = inv_mills_right(t1 + delta);
        if gp <= 0.0 || !gp.is_finite() {
            break;
        }
        let mut cand = delta - err / gp;
        if !cand.is_finite() || cand <= lo_d || (hi_d.is_finite() && cand >= hi_d) {
            if hi_d.is_finite() {
                cand = 0.5 * (lo_d + hi_d);
            } else {
                break;
            }
        }
        let done = (cand - delta).abs() <= 1e-14 * delta.abs().max(1e-15);
        delta = cand;
        if done {
            break;
        }
    }
    if w.is_finite() {
        delta.clamp(0.0, w)
    } else {
        delta.max(0.0)
    }
}

/// Opt-in L1-optimal closed-form **Truncated Conditional Median** for a latent
/// normal variable `Y* ~ N(mu, sigma^2)` conditioned on measurable plate bounds
/// `lo <= Y* <= hi`:
///
/// `y_hat_exact = mu + sigma * Phi^{-1}(0.5 * (Phi((lo - mu)/sigma) + Phi((hi - mu)/sigma)))`
///
/// Numerically stable across central, narrow, one-sided, and extreme same-tail
/// regimes (`|z| >= 30`) via complementary-tail symmetry reflection and
/// log-space inverse-CDF refinement (never returning `NaN`/`inf` for finite
/// inputs). Falls back cleanly to clamped `mu` when `sigma <= 0`, `!sigma.is_finite()`,
/// or `lo >= hi`.
///
/// Use this opt-in point estimator strictly for on-scale measurable well point
/// prediction; keep unclamped `(mu, sigma)` intact for censored NLL, conformal
/// intervals, and breakpoint exceedance `P(Y* >= breakpoint)`.
pub fn truncated_normal_median(lo: f64, hi: f64, mu: f64, sigma: f64) -> f64 {
    if mu.is_nan() || lo.is_nan() || hi.is_nan() || sigma.is_nan() {
        return f64::NAN;
    }
    if lo >= hi {
        if lo == hi {
            return if lo.is_finite() { lo } else { mu };
        }
        return mu.clamp(hi, lo);
    }
    if !mu.is_finite() || !sigma.is_finite() || sigma <= 0.0 {
        return mu.clamp(lo, hi);
    }

    let lo_inf = lo.is_infinite() && lo.is_sign_negative();
    let hi_inf = hi.is_infinite() && hi.is_sign_positive();
    if lo_inf && hi_inf {
        return mu;
    }
    if lo_inf {
        let b = (hi - mu) / sigma;
        if b < -30.0 {
            let delta = deep_right_tail_median_offset(-b, f64::INFINITY);
            let y = hi - sigma * delta;
            return if y.is_finite() { y.min(hi) } else { hi };
        }
        let log_m = norm_logcdf(b) - LN_2;
        return (mu + sigma * norm_inv_logcdf(log_m)).min(hi);
    }
    if hi_inf {
        let a = (lo - mu) / sigma;
        if a > 30.0 {
            let delta = deep_right_tail_median_offset(a, f64::INFINITY);
            let y = lo + sigma * delta;
            return if y.is_finite() { y.max(lo) } else { lo };
        }
        let log_sf = norm_logsf(a) - LN_2;
        return (mu - sigma * norm_inv_logcdf(log_sf)).max(lo);
    }

    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let w = (hi - lo) / sigma;
    if !a.is_finite() || !b.is_finite() || !w.is_finite() {
        return mu.clamp(lo, hi);
    }
    if a > 30.0 {
        let delta = deep_right_tail_median_offset(a, w);
        let y = lo + sigma * delta;
        return if y.is_finite() { y.clamp(lo, hi) } else { lo };
    }
    if b < -30.0 {
        let delta = deep_right_tail_median_offset(-b, w);
        let y = hi - sigma * delta;
        return if y.is_finite() { y.clamp(lo, hi) } else { hi };
    }
    if w < 1e-5 {
        let m = 0.5 * (a + b);
        let z_med = (m - 0.125 * m * w * w).clamp(a, b);
        return (mu + sigma * z_med).clamp(lo, hi);
    }
    if b <= 0.0 {
        let lc_a = norm_logcdf(a);
        let lc_b = norm_logcdf(b);
        let log_m = lc_b + (lc_a - lc_b).exp().ln_1p() - LN_2;
        let z_med = norm_inv_logcdf(log_m).clamp(a, b);
        return (mu + sigma * z_med).clamp(lo, hi);
    }
    if a >= 0.0 {
        let ls_a = norm_logsf(a);
        let ls_b = norm_logsf(b);
        let log_sf = ls_a + (ls_b - ls_a).exp().ln_1p() - LN_2;
        let z_med = (-norm_inv_logcdf(log_sf)).clamp(a, b);
        return (mu + sigma * z_med).clamp(lo, hi);
    }

    // Straddling zero (`a < 0.0 < b`): `p_mid` is guaranteed in `(0.25, 0.75)`.
    let xa = -a * FRAC_1_SQRT_2;
    let xb = b * FRAC_1_SQRT_2;
    let p_mid = if xa <= CODY_THRESH && xb <= CODY_THRESH {
        0.5 + 0.25 * (cody_erf_small(xb) - cody_erf_small(xa))
    } else {
        0.5 + 0.25 * (erfc(xa) - erfc(xb))
    };
    let z_med = norm_inv_cdf(p_mid).clamp(a, b);
    (mu + sigma * z_med).clamp(lo, hi)
}

/// Default 21-point descending probability threshold grid (`1.00` down to `0.00`
/// in steps of `0.05`) used by [`fit_tobit_prob_gate_default`].
pub const DEFAULT_TOBIT_GATE_TAU_GRID: [f64; 21] = [
    1.00, 0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55, 0.50, 0.45, 0.40, 0.35, 0.30, 0.25,
    0.20, 0.15, 0.10, 0.05, 0.00,
];

/// Default minimum all-row censored-hinge MAE improvement (in log2 dilutions)
/// required before [`fit_tobit_prob_gate_default`] activates a threshold
/// `tau < 1.0` instead of keeping conservative `hard_plate_clamp` (`tau = 1.0`).
pub const DEFAULT_TOBIT_GATE_MIN_IMPROVEMENT: f64 = 1e-4;

/// Probability `P(lo < Y* < hi | Y* ~ N(mu, sigma^2))` that a latent MIC falls
/// strictly inside measurable plate bounds `(lo, hi)`.
///
/// Uses complementary-tail reflection in both tails to prevent catastrophic
/// `1.0 - 1.0` cancellation when `a, b > 0`. Returns `0.0` when `lo >= hi`
/// (including degenerate intervals), handles infinite one-sided or two-sided
/// bounds cleanly, and returns `NaN` if any input is `NaN`.
#[inline]
pub fn tobit_exact_interval_prob(lo: f64, hi: f64, mu: f64, sigma: f64) -> f64 {
    if lo.is_nan() || hi.is_nan() || mu.is_nan() || sigma.is_nan() {
        return f64::NAN;
    }
    if lo >= hi {
        return 0.0;
    }
    if !mu.is_finite() || !sigma.is_finite() || sigma <= 0.0 {
        return if mu > lo && mu < hi { 1.0 } else { 0.0 };
    }
    let lo_inf = lo.is_infinite() && lo.is_sign_negative();
    let hi_inf = hi.is_infinite() && hi.is_sign_positive();
    if lo_inf && hi_inf {
        return 1.0;
    }
    if lo_inf {
        return norm_cdf((hi - mu) / sigma).clamp(0.0, 1.0);
    }
    if hi_inf {
        return norm_cdf((mu - lo) / sigma).clamp(0.0, 1.0);
    }
    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let p = if a >= 0.0 {
        // Both endpoints in the right tail: Phi(-a) - Phi(-b) avoids 1 - 1 cancellation.
        norm_cdf(-a) - norm_cdf(-b)
    } else if b <= 0.0 {
        // Both endpoints in the left tail.
        norm_cdf(b) - norm_cdf(a)
    } else {
        // Straddling zero (`a < 0 < b`): 1 - Phi(a) - Phi(-b).
        1.0 - norm_cdf(a) - norm_cdf(-b)
    };
    p.clamp(0.0, 1.0)
}

/// Censored-hinge L1 absolute error (in log2 dilutions) of point prediction
/// `pred` against an observed censoring interval `[obs_lo, obs_hi]`:
/// - Exact (`obs_lo == obs_hi`, finite): `|pred - obs_lo|`
/// - Interval (`obs_lo < obs_hi`, both finite): `0.0` inside `[obs_lo, obs_hi]`,
///   else distance to nearest endpoint
/// - Left-censored (`obs_lo = -inf`, `obs_hi` finite): `max(0.0, pred - obs_hi)`
/// - Right-censored (`obs_lo` finite, `obs_hi = +inf`): `max(0.0, obs_lo - pred)`
/// - Unconstrained (`obs_lo = -inf`, `obs_hi = +inf`): `0.0`
#[inline]
pub fn censored_hinge_l1_error(pred: f64, obs_lo: f64, obs_hi: f64) -> f64 {
    if pred.is_nan() || obs_lo.is_nan() || obs_hi.is_nan() {
        return f64::NAN;
    }
    let (lo, hi) = if obs_lo <= obs_hi {
        (obs_lo, obs_hi)
    } else {
        (obs_hi, obs_lo)
    };
    let lower_pen = if lo.is_finite() {
        (lo - pred).max(0.0)
    } else {
        0.0
    };
    let upper_pen = if hi.is_finite() {
        (pred - hi).max(0.0)
    } else {
        0.0
    };
    lower_pen.max(upper_pen)
}

/// Structured output of [`tobit_prob_gated_point_prediction`], an opt-in
/// leakage-free two-stage point predictor that routes isolates predicted to
/// fall inside the measurable plate (`p_exact >= tau`) to
/// [`truncated_normal_median`] and routes likely-censored isolates to
/// `hard_plate_clamp`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TobitGateDecision {
    /// Final gated point prediction in log2 dilutions.
    pub y_pred: f64,
    /// Latent Tobit probability `P(lo < Y* < hi | mu, sigma)`.
    pub p_exact: f64,
    /// Whether this isolate was routed to [`truncated_normal_median`] (`true`)
    /// or kept at `hard_plate_clamp` (`false`).
    pub used_truncated_median: bool,
    /// Hard-clamped point prediction `mu.clamp(lo, hi)`.
    pub y_hard_clamp: f64,
    /// Interior conditional median `truncated_normal_median(lo, hi, mu, sigma)`.
    pub y_truncated_median: f64,
    /// Gate threshold `tau` applied (`>= 1.0` disables gating completely).
    pub tau: f64,
}

/// Opt-in two-stage Tobit probability-gated point predictor (`v17.2`).
///
/// Computes `p_exact = P(lo < Y* < hi | mu, sigma)` strictly from the latent
/// Tobit distribution (zero extra classifier and zero test-outcome leakage):
/// - When `tau >= 1.0`: always returns `hard_plate_clamp` (`used_truncated_median = false`),
///   guaranteeing exact fallback parity with default Revision 14 clamping.
/// - When `tau <= 0.0`: always returns [`truncated_normal_median`] (`used_truncated_median = true`).
/// - Otherwise: returns [`truncated_normal_median`] iff `p_exact >= tau`, else
///   `hard_plate_clamp`.
#[inline]
pub fn tobit_prob_gated_point_prediction(
    lo: f64,
    hi: f64,
    mu: f64,
    sigma: f64,
    tau: f64,
) -> TobitGateDecision {
    assert!(tau.is_finite(), "tau must be finite");
    let (p_lo, p_hi) = if lo <= hi { (lo, hi) } else { (hi, lo) };
    let y_hard_clamp = if mu.is_nan() || p_lo.is_nan() || p_hi.is_nan() {
        f64::NAN
    } else {
        mu.clamp(p_lo, p_hi)
    };
    let y_truncated_median = truncated_normal_median(p_lo, p_hi, mu, sigma);
    let p_exact = tobit_exact_interval_prob(p_lo, p_hi, mu, sigma);
    let used_truncated_median = if tau >= 1.0 {
        false
    } else if tau <= 0.0 {
        true
    } else {
        p_exact.is_finite() && p_exact >= tau
    };
    let y_pred = if used_truncated_median {
        y_truncated_median
    } else {
        y_hard_clamp
    };
    TobitGateDecision {
        y_pred,
        p_exact,
        used_truncated_median,
        y_hard_clamp,
        y_truncated_median,
        tau,
    }
}

/// Fitted opt-in Tobit exact-probability gate threshold selected strictly on
/// inner out-of-fold (OOF) training predictions to minimize all-row
/// censored-hinge L1 MAE.
///
/// When `hard_plate_clamp` is already Bayes-optimal (well-calibrated Tobit) or
/// when `sigma` is over-inflated relative to plate width, [`fit_tobit_prob_gate_threshold`]
/// automatically selects `selected_tau = 1.0`, cleanly disabling gating with
/// zero degradation relative to `hard_plate_clamp`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TobitGateCalibration {
    /// Selected probability cutoff `tau` (`1.0` = gate disabled / pure hard clamp).
    pub selected_tau: f64,
    /// OOF all-row censored-hinge MAE of `hard_plate_clamp` (`tau = 1.0`).
    pub oof_hard_clamp_mae: f64,
    /// OOF all-row censored-hinge MAE at `selected_tau`.
    pub oof_selected_mae: f64,
    /// OOF all-row censored-hinge MAE of unconditional `truncated_normal_median` (`tau = 0.0`).
    pub oof_trunc_median_mae: f64,
    /// Fraction of OOF isolates routed to `truncated_normal_median` at `selected_tau`.
    pub oof_routed_fraction: f64,
    /// Minimum OOF MAE improvement margin required to beat `hard_plate_clamp`.
    pub min_improvement_margin: f64,
    /// Number of OOF training observations evaluated.
    pub n_oof: usize,
}

impl TobitGateCalibration {
    /// Returns `true` iff inner-CV tuning activated gating (`selected_tau < 1.0`).
    #[inline]
    pub fn is_active(&self) -> bool {
        self.selected_tau < 1.0
    }

    /// Applies the fitted gate threshold to a new isolate's `(mu, sigma)` on
    /// plate bounds `(lo, hi)`.
    #[inline]
    pub fn apply(&self, lo: f64, hi: f64, mu: f64, sigma: f64) -> TobitGateDecision {
        tobit_prob_gated_point_prediction(lo, hi, mu, sigma, self.selected_tau)
    }
}

/// Selects the scalar probability gate threshold `tau` strictly on inner
/// out-of-fold (OOF) training predictions `(oof_mu, oof_sigma)` and true
/// training censoring intervals `(obs_lo, obs_hi)` to minimize all-row
/// censored-hinge MAE.
///
/// Conservative tie-breaking: `tau = 1.0` (`hard_plate_clamp`) is always
/// evaluated as the baseline anchor, and a candidate `tau < 1.0` replaces the
/// current best only when its OOF MAE beats the baseline (and prior best) by
/// strictly more than `min_improvement_margin` (`>= 0.0`). Passing test-fold
/// observations to this function violates zero-leakage validation; always pass
/// strictly training inner-CV predictions.
#[allow(clippy::too_many_arguments)]
pub fn fit_tobit_prob_gate_threshold(
    oof_mu: &[f64],
    oof_sigma: &[f64],
    oof_plate_lo: &[f64],
    oof_plate_hi: &[f64],
    obs_lo: &[f64],
    obs_hi: &[f64],
    tau_grid: &[f64],
    min_improvement_margin: f64,
) -> TobitGateCalibration {
    let n = oof_mu.len();
    assert_eq!(oof_sigma.len(), n, "oof_sigma length mismatch");
    assert_eq!(oof_plate_lo.len(), n, "oof_plate_lo length mismatch");
    assert_eq!(oof_plate_hi.len(), n, "oof_plate_hi length mismatch");
    assert_eq!(obs_lo.len(), n, "obs_lo length mismatch");
    assert_eq!(obs_hi.len(), n, "obs_hi length mismatch");
    assert!(
        min_improvement_margin.is_finite() && min_improvement_margin >= 0.0,
        "min_improvement_margin must be finite and non-negative"
    );
    if n == 0 {
        return TobitGateCalibration {
            selected_tau: 1.0,
            oof_hard_clamp_mae: 0.0,
            oof_selected_mae: 0.0,
            oof_trunc_median_mae: 0.0,
            oof_routed_fraction: 0.0,
            min_improvement_margin,
            n_oof: 0,
        };
    }

    let mut p_ex = Vec::with_capacity(n);
    let mut err_hc = Vec::with_capacity(n);
    let mut err_tm = Vec::with_capacity(n);
    let mut sum_hc = 0.0;
    let mut sum_tm = 0.0;

    for i in 0..n {
        let (p_lo, p_hi) = if oof_plate_lo[i] <= oof_plate_hi[i] {
            (oof_plate_lo[i], oof_plate_hi[i])
        } else {
            (oof_plate_hi[i], oof_plate_lo[i])
        };
        let hc = oof_mu[i].clamp(p_lo, p_hi);
        let tm = truncated_normal_median(p_lo, p_hi, oof_mu[i], oof_sigma[i]);
        let pe = tobit_exact_interval_prob(p_lo, p_hi, oof_mu[i], oof_sigma[i]);
        let eh = censored_hinge_l1_error(hc, obs_lo[i], obs_hi[i]);
        let et = censored_hinge_l1_error(tm, obs_lo[i], obs_hi[i]);
        p_ex.push(pe);
        err_hc.push(eh);
        err_tm.push(et);
        sum_hc += eh;
        sum_tm += et;
    }

    let inv_n = 1.0 / n as f64;
    let oof_hard_clamp_mae = sum_hc * inv_n;
    let oof_trunc_median_mae = sum_tm * inv_n;

    // Sort candidate thresholds descending (most conservative -> most aggressive).
    let mut candidates: Vec<f64> = tau_grid
        .iter()
        .copied()
        .filter(|t| t.is_finite() && *t < 1.0)
        .collect();
    candidates.sort_by(|a, b| b.total_cmp(a));
    candidates.dedup();

    let mut best_tau = 1.0;
    let mut best_mae = oof_hard_clamp_mae;
    let mut best_routed = 0.0;

    for tau in candidates {
        let mut sum_err = 0.0;
        let mut routed = 0usize;
        for ((&pe, &et), &eh) in p_ex.iter().zip(&err_tm).zip(&err_hc) {
            let use_tm = if tau <= 0.0 {
                true
            } else {
                pe.is_finite() && pe >= tau
            };
            if use_tm {
                sum_err += et;
                routed += 1;
            } else {
                sum_err += eh;
            }
        }
        let mae = sum_err * inv_n;
        let beats_baseline = mae + min_improvement_margin < oof_hard_clamp_mae;
        let beats_current = if best_tau >= 1.0 {
            beats_baseline
        } else {
            mae + 1e-12 < best_mae
        };
        if mae.is_finite() && beats_baseline && beats_current {
            best_tau = tau;
            best_mae = mae;
            best_routed = routed as f64 * inv_n;
        }
    }

    TobitGateCalibration {
        selected_tau: best_tau,
        oof_hard_clamp_mae,
        oof_selected_mae: best_mae,
        oof_trunc_median_mae,
        oof_routed_fraction: best_routed,
        min_improvement_margin,
        n_oof: n,
    }
}

/// Convenience wrapper around [`fit_tobit_prob_gate_threshold`] using
/// [`DEFAULT_TOBIT_GATE_TAU_GRID`] (`1.00..=0.00` in steps of `0.05`) and
/// [`DEFAULT_TOBIT_GATE_MIN_IMPROVEMENT`] (`1e-4` log2 dilutions).
pub fn fit_tobit_prob_gate_default(
    oof_mu: &[f64],
    oof_sigma: &[f64],
    oof_plate_lo: &[f64],
    oof_plate_hi: &[f64],
    obs_lo: &[f64],
    obs_hi: &[f64],
) -> TobitGateCalibration {
    fit_tobit_prob_gate_threshold(
        oof_mu,
        oof_sigma,
        oof_plate_lo,
        oof_plate_hi,
        obs_lo,
        obs_hi,
        &DEFAULT_TOBIT_GATE_TAU_GRID,
        DEFAULT_TOBIT_GATE_MIN_IMPROVEMENT,
    )
}

/// Log-probability and analytic gradients `(logp, d_mu, d_log_sigma)` of a
/// Gaussian observation `Y* ~ N(mu, sigma^2)` constrained to `(lo, hi]`:
/// - Left-censored (`lo = -inf`, `hi` finite): `P(Y* <= hi) = Phi(b)`.
/// - Right-censored (`lo` finite, `hi = +inf`): `P(Y* > lo) = Phi(-a)`.
/// - Interval-censored (`lo < hi`, both finite): `P(lo < Y* <= hi) = Phi(b) - Phi(a)`.
/// - Point-exact (`lo == hi`, both finite): Gaussian log-density `ln phi(z) - ln sigma`.
/// - Unconstrained (`lo = -inf`, `hi = +inf`): `(0.0, 0.0, 0.0)`.
pub fn interval_logprob_and_grad(lo: f64, hi: f64, mu: f64, sigma: f64) -> (f64, f64, f64) {
    interval_logprob_and_grad_with_mode(lo, hi, mu, sigma, true)
}

/// Deep right-tail (`a > 30.0`) interval log-probability and gradients for
/// `a <= b` with standardized interval width `w = (hi - lo) / sigma >= 0`.
/// Avoids catastrophic cancellation and `(-inf) - (-inf) = NaN` even when
/// `a, b > 1e154`.
fn deep_right_interval_logprob_and_grad(a: f64, b: f64, w: f64, sigma: f64) -> (f64, f64, f64) {
    if !a.is_finite() {
        return (f64::NEG_INFINITY, MAX_FINITE_GRAD, MAX_FINITE_GRAD);
    }
    if !b.is_finite() || !w.is_finite() {
        let lp = norm_logsf(a);
        let ra = inv_mills_right(a);
        return (lp, clamp_grad(ra / sigma), safe_mul_grad(ra, a));
    }
    let m = 0.5 * a + 0.5 * b;
    let delta = w * m;
    let ra_mills = inv_mills_right(a);
    let inv_a = 1.0 / a;
    let inv_b = 1.0 / b;
    let inv_ab = inv_a * inv_b;
    let d_mills = w * (1.0 - inv_ab + 2.0 * inv_ab * (inv_a * inv_a + inv_ab + inv_b * inv_b));
    let eps = (d_mills / ra_mills).max(0.0).ln_1p();
    let u = delta + eps;
    if u < 1e-6 {
        let lp = if w > 0.0 {
            norm_logpdf(m) + w.ln() + (delta * delta - w * w) / 24.0
        } else {
            f64::NEG_INFINITY
        };
        let e_z = m - delta * w / 12.0;
        let d_mu = clamp_grad(e_z / sigma);
        let raw_d_ls = safe_mul_grad(m, m) - 1.0 - (2.0 * delta * delta - w * w) / 12.0;
        let d_ls = clamp_grad(raw_d_ls);
        return (lp, d_mu, d_ls);
    }
    let lp = norm_logsf(a) + log1mexp(u);
    let denom = -(-u).exp_m1();
    let num_diff = -(-delta).exp_m1();
    let r_diff = ra_mills * (num_diff / denom);
    let exp_neg_delta = (-delta).exp();
    let w_rb = if exp_neg_delta == 0.0 {
        0.0
    } else {
        (w * ra_mills) * (exp_neg_delta / denom)
    };
    let d_mu = clamp_grad(r_diff / sigma);
    let d_ls = clamp_grad(safe_mul_grad(a, r_diff) - w_rb);
    (lp, d_mu, d_ls)
}

/// Deep right-tail (`a > 30.0`) conditional moments `(E[Z - a], Var[Z])` for
/// `a <= b` with standardized width `w = (hi - lo) / sigma >= 0`.
fn deep_right_interval_moments(a: f64, b: f64, w: f64) -> (f64, f64) {
    if !a.is_finite() {
        return (0.0, 1e-8);
    }
    if !b.is_finite() || !w.is_finite() {
        let inv_a = 1.0 / a;
        let inv_a2 = inv_a * inv_a;
        let var_z = (inv_a2 * (1.0 - 4.0 * inv_a2)).clamp(1e-8, 1.0);
        return (inv_mills_excess(a), var_z);
    }
    let m = 0.5 * a + 0.5 * b;
    let delta = w * m;
    let ez_offset = if delta < 1e-4 {
        (w * (0.5 - delta / 12.0)).clamp(0.0, w)
    } else if delta > 40.0 {
        inv_mills_excess(a).clamp(0.0, w)
    } else {
        let ra_mills = inv_mills_right(a);
        let rb_mills = inv_mills_right(b);
        let excess = inv_mills_excess(a);
        let inv_a = 1.0 / a;
        let inv_b = 1.0 / b;
        let inv_ab = inv_a * inv_b;
        let d_mills = w * (1.0 - inv_ab + 2.0 * inv_ab * (inv_a * inv_a + inv_ab + inv_b * inv_b));
        let eps = (d_mills / ra_mills).max(0.0).ln_1p();
        let u = delta + eps;
        let denom = -(-u).exp_m1();
        let num = excess * (-(-delta).exp_m1()) - (a / rb_mills) * d_mills * (-delta).exp();
        (num / denom).clamp(0.0, w)
    };
    let var_z = truncated_exp_var(a, w).clamp(1e-8, 1.0);
    (ez_offset, var_z)
}

/// Like `interval_logprob_and_grad`, with an explicit `point_exact` toggle
/// controlling whether finite `lo == hi` evaluates the point Gaussian density.
pub fn interval_logprob_and_grad_with_mode(
    lo: f64,
    hi: f64,
    mu: f64,
    sigma: f64,
    point_exact: bool,
) -> (f64, f64, f64) {
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    assert!(mu.is_finite(), "mu must be finite");
    assert!(!lo.is_nan() && !hi.is_nan(), "bounds must not be NaN");
    assert!(
        lo <= hi,
        "lower bound {lo} must not exceed upper bound {hi}"
    );
    assert!(
        !(lo.is_infinite() && lo == hi),
        "degenerate infinite interval ({lo}, {hi})"
    );

    let lo_inf = lo.is_infinite() && lo.is_sign_negative();
    let hi_inf = hi.is_infinite() && hi.is_sign_positive();

    if lo_inf && hi_inf {
        return (0.0, 0.0, 0.0);
    }
    if lo_inf {
        let b = (hi - mu) / sigma;
        let lp = norm_logcdf(b);
        let r = inv_mills_left(b);
        return (lp, clamp_grad(-r / sigma), safe_mul_grad(-r, b));
    }
    if hi_inf {
        let a = (lo - mu) / sigma;
        let lp = norm_logsf(a);
        let r = inv_mills_right(a);
        return (lp, clamp_grad(r / sigma), safe_mul_grad(r, a));
    }
    if lo == hi {
        assert!(
            point_exact,
            "zero-width interval lo == hi == {lo} requires point_exact = true"
        );
        let z = (lo - mu) / sigma;
        let lp = norm_logpdf(z) - sigma.ln();
        return (
            lp,
            clamp_grad(z / sigma),
            clamp_grad(safe_mul_grad(z, z) - 1.0),
        );
    }

    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let w = (hi - lo) / sigma;
    if a > 30.0 {
        return deep_right_interval_logprob_and_grad(a, b, w, sigma);
    }
    if b < -30.0 {
        let (lp, d_mu_mir, d_ls) = deep_right_interval_logprob_and_grad(-b, -a, w, sigma);
        return (lp, -d_mu_mir, d_ls);
    }
    if w < 1e-5 {
        let m = 0.5 * a + 0.5 * b;
        let lp = if w > 0.0 {
            norm_logpdf(m) + w.ln() + (m * m - 1.0) * w * w / 24.0
        } else {
            f64::NEG_INFINITY
        };
        let d_mu = clamp_grad((m - m * w * w / 12.0) / sigma);
        let d_ls = clamp_grad(m * m - 1.0 - (2.0 * m * m - 1.0) * w * w / 12.0);
        return (lp, d_mu, d_ls);
    }

    let lp = if a <= 0.0 {
        let lc_a = norm_logcdf(a);
        let lc_b = norm_logcdf(b);
        let u = lc_b - lc_a;
        if u > 1e-12 {
            lc_b + log1mexp(u)
        } else {
            let m = 0.5 * a + 0.5 * b;
            let lp = if w > 0.0 {
                norm_logpdf(m) + w.ln()
            } else {
                f64::NEG_INFINITY
            };
            return (lp, clamp_grad(m / sigma), clamp_grad(m * m - 1.0));
        }
    } else {
        let ls_a = norm_logsf(a);
        let ls_b = norm_logsf(b);
        let u = ls_a - ls_b;
        if u > 1e-12 {
            ls_a + log1mexp(u)
        } else {
            let m = 0.5 * a + 0.5 * b;
            let lp = if w > 0.0 {
                norm_logpdf(m) + w.ln()
            } else {
                f64::NEG_INFINITY
            };
            return (lp, clamp_grad(m / sigma), clamp_grad(m * m - 1.0));
        }
    };
    let ra = if a < -50.0 {
        0.0
    } else {
        (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp()
    };
    let rb = if b > 50.0 {
        0.0
    } else {
        (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp()
    };
    let d_mu = clamp_grad((ra - rb) / sigma);
    let d_ls = clamp_grad(safe_mul_grad(ra, a) - safe_mul_grad(rb, b));
    (lp, d_mu, d_ls)
}

/// Exact conditional moments `(E[Y* | lo < Y* <= hi], Var[Y* | lo < Y* <= hi])`
/// for `Y* ~ N(mu, sigma^2)`, with tail-stable clamping `var_z in [1e-8, 1.0]`
/// for non-degenerate intervals and `(lo, 0.0)` for point-exact `lo == hi`.
pub fn truncated_normal_moments(lo: f64, hi: f64, mu: f64, sigma: f64) -> (f64, f64) {
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    assert!(mu.is_finite(), "mu must be finite");
    assert!(!lo.is_nan() && !hi.is_nan(), "bounds must not be NaN");
    assert!(
        lo <= hi,
        "lower bound {lo} must not exceed upper bound {hi}"
    );
    assert!(
        !(lo.is_infinite() && lo == hi),
        "degenerate infinite interval ({lo}, {hi})"
    );

    let lo_inf = lo.is_infinite() && lo.is_sign_negative();
    let hi_inf = hi.is_infinite() && hi.is_sign_positive();
    let s2 = sigma * sigma;

    if lo_inf && hi_inf {
        return (mu, s2);
    }
    if !lo_inf && !hi_inf && lo == hi {
        return (lo, 0.0);
    }
    if lo_inf {
        let b = (hi - mu) / sigma;
        if b < -30.0 {
            let excess = inv_mills_excess(-b);
            let raw_mean = hi - sigma * excess;
            let mean = if raw_mean.is_finite() {
                raw_mean.min(hi)
            } else {
                hi
            };
            let inv_b = 1.0 / (-b);
            let inv_b2 = inv_b * inv_b;
            let var_z = (inv_b2 * (1.0 - 4.0 * inv_b2)).clamp(1e-8, 1.0);
            return (mean, s2 * var_z);
        }
        let rb = inv_mills_left(b);
        let e_z = (-rb).min(b);
        let var_z = if b < -25.0 {
            let inv_b = 1.0 / (-b);
            let inv_b2 = inv_b * inv_b;
            inv_b2 * (1.0 - 4.0 * inv_b2)
        } else if rb == 0.0 {
            1.0
        } else {
            1.0 - rb * (rb + b)
        }
        .clamp(1e-8, 1.0);
        return ((mu + sigma * e_z).min(hi), s2 * var_z);
    }
    if hi_inf {
        let a = (lo - mu) / sigma;
        if a > 30.0 {
            let excess = inv_mills_excess(a);
            let raw_mean = lo + sigma * excess;
            let mean = if raw_mean.is_finite() {
                raw_mean.max(lo)
            } else {
                lo
            };
            let inv_a = 1.0 / a;
            let inv_a2 = inv_a * inv_a;
            let var_z = (inv_a2 * (1.0 - 4.0 * inv_a2)).clamp(1e-8, 1.0);
            return (mean, s2 * var_z);
        }
        let ra = inv_mills_right(a);
        let e_z = ra.max(a);
        let var_z = if a > 25.0 {
            let inv_a = 1.0 / a;
            let inv_a2 = inv_a * inv_a;
            inv_a2 * (1.0 - 4.0 * inv_a2)
        } else if ra == 0.0 {
            1.0
        } else {
            1.0 - ra * (ra - a)
        }
        .clamp(1e-8, 1.0);
        return ((mu + sigma * e_z).max(lo), s2 * var_z);
    }

    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let w = (hi - lo) / sigma;
    if a > 30.0 {
        let (ez_offset, var_z) = deep_right_interval_moments(a, b, w);
        let raw_mean = lo + sigma * ez_offset;
        let mean = if raw_mean.is_finite() {
            raw_mean.clamp(lo, hi)
        } else {
            lo
        };
        return (mean, s2 * var_z);
    }
    if b < -30.0 {
        let (ez_offset, var_z) = deep_right_interval_moments(-b, -a, w);
        let raw_mean = hi - sigma * ez_offset;
        let mean = if raw_mean.is_finite() {
            raw_mean.clamp(lo, hi)
        } else {
            hi
        };
        return (mean, s2 * var_z);
    }
    if w < 1e-5 {
        let m = 0.5 * a + 0.5 * b;
        let e_z = (m - m * w * w / 12.0).clamp(a, b);
        let var_z = (w * w / 12.0).clamp(1e-8, 1.0);
        return ((mu + sigma * e_z).clamp(lo, hi), s2 * var_z);
    }

    let (lp, ok) = if a <= 0.0 {
        let lc_a = norm_logcdf(a);
        let lc_b = norm_logcdf(b);
        let u = lc_b - lc_a;
        if u > 1e-12 {
            (lc_b + log1mexp(u), true)
        } else {
            (0.0, false)
        }
    } else {
        let ls_a = norm_logsf(a);
        let ls_b = norm_logsf(b);
        let u = ls_a - ls_b;
        if u > 1e-12 {
            (ls_a + log1mexp(u), true)
        } else {
            (0.0, false)
        }
    };

    if !ok {
        let m = 0.5 * a + 0.5 * b;
        let e_z = (m - m * w * w / 12.0).clamp(a, b);
        let var_z = (w * w / 12.0).clamp(1e-8, 1.0);
        return ((mu + sigma * e_z).clamp(lo, hi), s2 * var_z);
    }

    let ra = if a < -50.0 {
        0.0
    } else {
        (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp()
    };
    let rb = if b > 50.0 {
        0.0
    } else {
        (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp()
    };
    let e_z = (ra - rb).clamp(a, b);
    let term_a = if ra == 0.0 { 0.0 } else { ra * (ra - a) };
    let term_b = if rb == 0.0 { 0.0 } else { rb * (rb + b) };
    // Algebraically identical to `1 + a*ra - b*rb - (ra - rb)^2`, rearranged
    // to preserve digits when `ra ~ a` (deep right tail) or `rb ~ -b` (deep left tail).
    let var_z = (1.0 - term_a - term_b + 2.0 * ra * rb).clamp(1e-8, 1.0);

    ((mu + sigma * e_z).clamp(lo, hi), s2 * var_z)
}

/// Variance of `Exp(rate)` truncated to `[0, w]`, used for deep-tail finite
/// intervals where `Z - a | a < Z <= a + w` approaches `TruncExp(a, w)`.
fn truncated_exp_var(rate: f64, w: f64) -> f64 {
    if !rate.is_finite() || w <= 0.0 {
        return 0.0;
    }
    let rw = rate * w;
    if rw > 50.0 {
        let inv_r = 1.0 / rate;
        inv_r * inv_r
    } else if rw < 1e-4 {
        (w * w / 12.0) * (1.0 - (rw * rw) / 20.0)
    } else {
        let inv_r = 1.0 / rate;
        let e = (-rw).exp();
        let denom = -(-rw).exp_m1();
        let ratio = w / denom;
        (inv_r * inv_r - ratio * ratio * e).max(0.0)
    }
}

/// Mean interval-censored Gaussian negative log-likelihood on `mask`.
pub fn mean_censored_nll(lo: &[f64], hi: &[f64], mu: &[f64], sigma: f64, mask: &Bits) -> f64 {
    assert_eq!(lo.len(), hi.len());
    assert_eq!(lo.len(), mu.len());
    assert_eq!(lo.len(), mask.len());
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let (lp, _, _) = interval_logprob_and_grad(lo[i], hi[i], mu[i], sigma);
        sum -= lp;
        count += 1;
    }
    if count == 0 { 0.0 } else { sum / count as f64 }
}

/// Mean interval-censored Gaussian NLL with per-sample residual scales
/// `sigma_by_quality[quality_codes[i]]` on `mask`.
pub fn mean_censored_nll_heteroskedastic(
    lo: &[f64],
    hi: &[f64],
    mu: &[f64],
    sigmas: &[f64],
    mask: &Bits,
) -> f64 {
    assert_eq!(lo.len(), hi.len());
    assert_eq!(lo.len(), mu.len());
    assert_eq!(lo.len(), sigmas.len());
    assert_eq!(lo.len(), mask.len());
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let (lp, _, _) = interval_logprob_and_grad(lo[i], hi[i], mu[i], sigmas[i]);
        sum -= lp;
        count += 1;
    }
    if count == 0 { 0.0 } else { sum / count as f64 }
}

/// Censored RMSE on `mask` for `(value, censor)` MIC observations, matching
/// GRM's `Objective::Censored` bound residuals (`Exact`: `pred - v`,
/// `AtMost`: `max(pred - v, 0)`, `Above`: `max(v + 1 - pred, 0)`).
pub fn censored_rmse_mic(pred: &[f64], value: &[f64], censor: &[Censor], mask: &Bits) -> f64 {
    assert_eq!(pred.len(), value.len());
    assert_eq!(pred.len(), censor.len());
    assert_eq!(pred.len(), mask.len());
    let (mut sum_sq, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let d = match censor[i] {
            Censor::Exact => pred[i] - value[i],
            Censor::AtMost => (pred[i] - value[i]).max(0.0),
            Censor::Above => (value[i] + 1.0 - pred[i]).max(0.0),
        };
        sum_sq += d * d;
        count += 1;
    }
    if count == 0 {
        0.0
    } else {
        (sum_sq / count as f64).sqrt()
    }
}

/// Censored RMSE on `mask` for general `(lo, hi)` interval bounds:
/// finite `[lo, hi]` uses distance to bin midpoint `0.5*(lo + hi)`,
/// left-censored `(-inf, hi]` uses `max(pred - hi, 0)`,
/// right-censored `[lo, +inf)` uses `max(lo - pred, 0)`.
pub fn censored_rmse_bounds(pred: &[f64], lo: &[f64], hi: &[f64], mask: &Bits) -> f64 {
    assert_eq!(pred.len(), lo.len());
    assert_eq!(pred.len(), hi.len());
    assert_eq!(pred.len(), mask.len());
    let (mut sum_sq, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let d = match (lo[i].is_finite(), hi[i].is_finite()) {
            (true, true) => pred[i] - 0.5 * (lo[i] + hi[i]),
            (false, true) => (pred[i] - hi[i]).max(0.0),
            (true, false) => (lo[i] - pred[i]).max(0.0),
            (false, false) => 0.0,
        };
        sum_sq += d * d;
        count += 1;
    }
    if count == 0 {
        0.0
    } else {
        (sum_sq / count as f64).sqrt()
    }
}

/// Essential agreement within +/- 1 doubling dilution on exact rows in `mask`:
/// share of exact rows with `|round(pred[i]) - value[i]| <= 1`. Returns `None`
/// when `mask` has no exact rows.
pub fn essential_agreement_1dil(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
) -> Option<f64> {
    assert_eq!(pred.len(), value.len());
    assert_eq!(pred.len(), censor.len());
    assert_eq!(pred.len(), mask.len());
    let (mut hit, mut exact) = (0usize, 0usize);
    for i in mask.iter_ones() {
        if censor[i] == Censor::Exact {
            exact += 1;
            if (pred[i].round() - value[i]).abs() <= 1.0 {
                hit += 1;
            }
        }
    }
    (exact > 0).then(|| hit as f64 / exact as f64)
}

/// Mean interval-violation MAE on `mask` for general `(lo, hi)` bounds:
/// `0.0` whenever `lo <= pred <= hi`, and `max(lo - pred, pred - hi)` outside.
pub fn interval_mae_bounds(pred: &[f64], lo: &[f64], hi: &[f64], mask: &Bits) -> f64 {
    assert_eq!(pred.len(), lo.len());
    assert_eq!(pred.len(), hi.len());
    assert_eq!(pred.len(), mask.len());
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let viol_lo = if lo[i].is_finite() {
            (lo[i] - pred[i]).max(0.0)
        } else {
            0.0
        };
        let viol_hi = if hi[i].is_finite() {
            (pred[i] - hi[i]).max(0.0)
        } else {
            0.0
        };
        sum += viol_lo.max(viol_hi);
        count += 1;
    }
    if count == 0 { 0.0 } else { sum / count as f64 }
}

/// Censored MAE on `mask` (L1 analogue of [`censored_rmse_bounds`]): finite
/// `[lo, hi]` uses `|pred - 0.5*(lo + hi)|`, left-censored `(-inf, hi]` uses
/// `max(pred - hi, 0)`, right-censored `[lo, +inf)` uses `max(lo - pred, 0)`.
pub fn censored_mae_bounds(pred: &[f64], lo: &[f64], hi: &[f64], mask: &Bits) -> f64 {
    assert_eq!(pred.len(), lo.len());
    assert_eq!(pred.len(), hi.len());
    assert_eq!(pred.len(), mask.len());
    let (mut sum, mut count) = (0.0, 0usize);
    for i in mask.iter_ones() {
        let d = match (lo[i].is_finite(), hi[i].is_finite()) {
            (true, true) => (pred[i] - 0.5 * (lo[i] + hi[i])).abs(),
            (false, true) => (pred[i] - hi[i]).max(0.0),
            (true, false) => (lo[i] - pred[i]).max(0.0),
            (false, false) => 0.0,
        };
        sum += d;
        count += 1;
    }
    if count == 0 { 0.0 } else { sum / count as f64 }
}

/// Empirical interval coverage on `mask`: share of isolates whose predictive
/// interval `[lo_pred[i], hi_pred[i]]` intersects the observed MIC interval
/// `[lo_obs[i], hi_obs[i]]` (`lo_pred <= hi_obs && hi_pred >= lo_obs`).
pub fn interval_coverage_bounds(
    lo_pred: &[f64],
    hi_pred: &[f64],
    lo_obs: &[f64],
    hi_obs: &[f64],
    mask: &Bits,
) -> f64 {
    assert_eq!(lo_pred.len(), hi_pred.len());
    assert_eq!(lo_pred.len(), lo_obs.len());
    assert_eq!(lo_pred.len(), hi_obs.len());
    assert_eq!(lo_pred.len(), mask.len());
    let (mut hit, mut count) = (0usize, 0usize);
    for i in mask.iter_ones() {
        let lo_ok = !hi_obs[i].is_finite() || lo_pred[i] <= hi_obs[i] + 1e-12;
        let hi_ok = !lo_obs[i].is_finite() || hi_pred[i] >= lo_obs[i] - 1e-12;
        if lo_ok && hi_ok {
            hit += 1;
        }
        count += 1;
    }
    if count == 0 {
        0.0
    } else {
        hit as f64 / count as f64
    }
}

/// Mean Brier score `mean((p_i - y_i)^2)` for binary outcomes `truth` and
/// predicted resistance probabilities `probs`.
pub fn brier_score(truth: &[bool], probs: &[f64]) -> f64 {
    assert_eq!(truth.len(), probs.len());
    if truth.is_empty() {
        return 0.0;
    }
    let sum: f64 = truth
        .iter()
        .zip(probs)
        .map(|(&t, &p)| {
            let y = if t { 1.0 } else { 0.0 };
            let d = p.clamp(0.0, 1.0) - y;
            d * d
        })
        .sum();
    sum / truth.len() as f64
}

/// Equal-width Expected Calibration Error (ECE) over `n_bins` probability bins
/// in `[0, 1]`.
pub fn expected_calibration_error(truth: &[bool], probs: &[f64], n_bins: usize) -> f64 {
    assert_eq!(truth.len(), probs.len());
    if truth.is_empty() {
        return 0.0;
    }
    let bins = n_bins.max(1);
    let mut counts = vec![0usize; bins];
    let mut sum_p = vec![0.0; bins];
    let mut sum_y = vec![0.0; bins];
    for (&t, &p_raw) in truth.iter().zip(probs) {
        let p = p_raw.clamp(0.0, 1.0);
        let b = ((p * bins as f64).floor() as usize).min(bins - 1);
        counts[b] += 1;
        sum_p[b] += p;
        if t {
            sum_y[b] += 1.0;
        }
    }
    let n = truth.len() as f64;
    let mut ece = 0.0;
    for b in 0..bins {
        if counts[b] > 0 {
            let c = counts[b] as f64;
            ece += (c / n) * (sum_y[b] / c - sum_p[b] / c).abs();
        }
    }
    ece
}

/// Zero-retraining classification and probabilistic calibration metrics at a
/// shifted clinical breakpoint (`r_above = base_r_above + shift_dilutions`,
/// continuous cutoff `threshold_log2 = r_above + 0.5`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BreakpointShiftMetrics {
    pub shift_dilutions: i32,
    pub r_above: i32,
    pub threshold_log2: f64,
    pub n_decided: usize,
    pub n_resistant: usize,
    pub n_susceptible: usize,
    pub accuracy: f64,
    pub balanced_accuracy: f64,
    pub vme: f64,
    pub me: f64,
    pub brier: f64,
    pub log_loss: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub auroc: Option<f64>,
}

/// Evaluates zero-retraining breakpoint portability at shifts `shifts` around
/// `base_r_above` using Gaussian survival probabilities
/// `P(Y* >= r_above + 0.5 | mu, sigma)`.
pub fn evaluate_breakpoint_portability(
    mu: &[f64],
    sigma: f64,
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
    base_r_above: i32,
    shifts: &[i32],
) -> Vec<BreakpointShiftMetrics> {
    assert_eq!(mu.len(), value.len());
    assert_eq!(mu.len(), censor.len());
    assert_eq!(mu.len(), mask.len());
    let mut out = Vec::with_capacity(shifts.len());
    for &shift in shifts {
        let r_above = base_r_above + shift;
        let threshold_log2 = r_above as f64 + 0.5;
        let mut truth = Vec::new();
        let mut probs = Vec::new();
        for i in mask.iter_ones() {
            let m = Mic {
                log2: value[i].round() as i32,
                censor: censor[i],
            };
            if let Some(call) = call_from_mic(m, r_above) {
                truth.push(call == Call::R);
                probs.push(prob_ge(mu[i], sigma, threshold_log2));
            }
        }
        let n_decided = truth.len();
        if n_decided == 0 {
            out.push(BreakpointShiftMetrics {
                shift_dilutions: shift,
                r_above,
                threshold_log2,
                ..Default::default()
            });
            continue;
        }
        let bm = binary_metrics(&truth, &probs, 0.5, true);
        let n_resistant = truth.iter().filter(|&&t| t).count();
        let n_susceptible = n_decided - n_resistant;
        let mut brier_sum = 0.0;
        let mut ll_sum = 0.0;
        for (&t, &p) in truth.iter().zip(&probs) {
            let y = if t { 1.0 } else { 0.0 };
            let diff = p - y;
            brier_sum += diff * diff;
            let pc = p.clamp(1e-15, 1.0 - 1e-15);
            ll_sum -= if t { pc.ln() } else { (1.0 - pc).ln() };
        }
        out.push(BreakpointShiftMetrics {
            shift_dilutions: shift,
            r_above,
            threshold_log2,
            n_decided,
            n_resistant,
            n_susceptible,
            accuracy: bm.accuracy,
            balanced_accuracy: bm.balanced_accuracy,
            vme: bm.vme,
            me: bm.me,
            brier: brier_sum / n_decided as f64,
            log_loss: ll_sum / n_decided as f64,
            auroc: bm.auroc,
        });
    }
    out
}

// ============================================================================
// L2-Regularized Interval-Censored Tobit MLE (`TobitL2Model`)
// ============================================================================

/// Fitted L2-regularized interval-censored Tobit MLE model.
///
/// Predicts latent log2 MIC location
/// `mu_i = intercept + sum_j weights[j] * (x_{features[j], i} - means[j]) * inv_stds[j]`
/// with jointly estimated Gaussian residual standard deviation `sigma = exp(log_sigma)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TobitL2Model {
    pub intercept: f64,
    pub features: Vec<u32>,
    pub means: Vec<f64>,
    pub inv_stds: Vec<f64>,
    pub weights: Vec<f64>,
    pub log_sigma: f64,
    pub sigma: f64,
    pub lambda: f64,
    pub iterations: usize,
    pub converged: bool,
}

impl TobitL2Model {
    /// Intercept converted back to the unstandardized input feature scale.
    pub fn raw_intercept(&self) -> f64 {
        let mut offset = self.intercept;
        for ((&w, &mean), &inv_std) in self.weights.iter().zip(&self.means).zip(&self.inv_stds) {
            offset -= w * mean * inv_std;
        }
        offset
    }

    /// Unstandardized feature weights in the order of `self.features`.
    pub fn raw_weights(&self) -> Vec<f64> {
        self.weights
            .iter()
            .zip(&self.inv_stds)
            .map(|(&w, &inv_std)| w * inv_std)
            .collect()
    }

    /// Unstandardized weights expanded to a full vector of length `n_features`
    /// (constant/dropped features receive `0.0`).
    pub fn raw_beta(&self, n_features: usize) -> Vec<f64> {
        let mut beta = vec![0.0; n_features];
        for ((&f, &w), &inv_std) in self.features.iter().zip(&self.weights).zip(&self.inv_stds) {
            beta[f as usize] = w * inv_std;
        }
        beta
    }

    /// Predicts latent log2 MIC location `mu` for every column in `x`.
    pub fn predict_mu(&self, x: &BitMatrix) -> Vec<f64> {
        assert!(
            self.features.len() == self.weights.len()
                && self.features.len() == self.means.len()
                && self.features.len() == self.inv_stds.len(),
            "Tobit parameter lengths must match"
        );
        let mut out = vec![self.raw_intercept(); x.cols];
        for ((&f, &w), &inv_std) in self.features.iter().zip(&self.weights).zip(&self.inv_stds) {
            let step = w * inv_std;
            for (wi, &word) in x.row(f as usize).iter().enumerate() {
                let mut bits_w = word;
                while bits_w != 0 {
                    let i = wi * 64 + bits_w.trailing_zeros() as usize;
                    if i < x.cols {
                        out[i] += step;
                    }
                    bits_w &= bits_w - 1;
                }
            }
        }
        out
    }

    /// Predicts latent log2 MIC location `mu` for every row of a dense design
    /// matrix `x` (`n x p`).
    pub fn predict_mu_dense(&self, x: &[Vec<f64>]) -> Vec<f64> {
        assert!(
            self.features.len() == self.weights.len()
                && self.features.len() == self.means.len()
                && self.features.len() == self.inv_stds.len(),
            "Tobit parameter lengths must match"
        );
        let offset = self.raw_intercept();
        let raw_w = self.raw_weights();
        x.iter()
            .map(|row| {
                let mut mu = offset;
                for (&f, &rw) in self.features.iter().zip(&raw_w) {
                    mu += rw * row[f as usize];
                }
                mu
            })
            .collect()
    }

    /// Zero-retraining resistant probability `P(Y* >= threshold_log2)` on a `BitMatrix`.
    pub fn predict_prob_ge(&self, x: &BitMatrix, threshold_log2: f64) -> Vec<f64> {
        self.predict_mu(x)
            .into_iter()
            .map(|mu| prob_ge(mu, self.sigma, threshold_log2))
            .collect()
    }

    /// Zero-retraining resistant probability `P(Y* >= threshold_log2)` on a dense matrix.
    pub fn predict_prob_ge_dense(&self, x: &[Vec<f64>], threshold_log2: f64) -> Vec<f64> {
        self.predict_mu_dense(x)
            .into_iter()
            .map(|mu| prob_ge(mu, self.sigma, threshold_log2))
            .collect()
    }

    /// Opt-in L1-optimal truncated conditional median point predictions inside
    /// measurable plate bounds `[plate_lo, plate_hi]` on a `BitMatrix`,
    /// leaving unclamped `predict_mu` and `predict_prob_ge` unchanged.
    pub fn predict_truncated_median(
        &self,
        x: &BitMatrix,
        plate_lo: f64,
        plate_hi: f64,
    ) -> Vec<f64> {
        self.predict_mu(x)
            .into_iter()
            .map(|mu| truncated_normal_median(plate_lo, plate_hi, mu, self.sigma))
            .collect()
    }

    /// Opt-in L1-optimal truncated conditional median point predictions inside
    /// measurable plate bounds `[plate_lo, plate_hi]` on a dense matrix.
    pub fn predict_truncated_median_dense(
        &self,
        x: &[Vec<f64>],
        plate_lo: f64,
        plate_hi: f64,
    ) -> Vec<f64> {
        self.predict_mu_dense(x)
            .into_iter()
            .map(|mu| truncated_normal_median(plate_lo, plate_hi, mu, self.sigma))
            .collect()
    }

    /// Opt-in asymmetric uncertainty-aware Bayes VME/ME decisions on a `BitMatrix`.
    pub fn predict_asymmetric_bayes_decisions(
        &self,
        x: &BitMatrix,
        breakpoint_log2: f64,
        vme_weight: f64,
    ) -> Vec<AsymmetricBayesDecision> {
        self.predict_mu(x)
            .into_iter()
            .map(|mu| asymmetric_bayes_vme_decision(mu, self.sigma, breakpoint_log2, vme_weight))
            .collect()
    }

    /// Opt-in asymmetric uncertainty-aware Bayes VME/ME decisions on a dense matrix.
    pub fn predict_asymmetric_bayes_decisions_dense(
        &self,
        x: &[Vec<f64>],
        breakpoint_log2: f64,
        vme_weight: f64,
    ) -> Vec<AsymmetricBayesDecision> {
        self.predict_mu_dense(x)
            .into_iter()
            .map(|mu| asymmetric_bayes_vme_decision(mu, self.sigma, breakpoint_log2, vme_weight))
            .collect()
    }

    /// Mean interval-censored Gaussian NLL of predicted means `mu` under this
    /// model's fitted `sigma`, strictly on `mask`.
    pub fn mean_censored_nll(&self, lo: &[f64], hi: &[f64], mu: &[f64], mask: &Bits) -> f64 {
        mean_censored_nll(lo, hi, mu, self.sigma, mask)
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

/// Validates interval bounds on `fit_indices` and computes finite initialization
/// `(mu0, log_sigma0, has_lower, has_upper)`.
fn init_bounds_stats(lo: &[f64], hi: &[f64]) -> (f64, f64, bool, bool) {
    let mut reps = Vec::with_capacity(lo.len());
    let mut has_lower = false;
    let mut has_upper = false;
    for (&l, &h) in lo.iter().zip(hi) {
        assert!(
            !l.is_nan() && !h.is_nan(),
            "bounds on fit_mask must not be NaN"
        );
        assert!(
            l <= h,
            "lower bound {l} exceeds upper bound {h} on fit_mask"
        );
        assert!(
            !(l.is_infinite() && l == h),
            "degenerate infinite interval ({l}, {h}) on fit_mask"
        );
        let lf = l.is_finite();
        let hf = h.is_finite();
        has_lower |= lf;
        has_upper |= hf;
        match (lf, hf) {
            (true, true) => reps.push(0.5 * (l + h)),
            (false, true) => reps.push(h),
            (true, false) => reps.push(l),
            (false, false) => {}
        }
    }
    if reps.is_empty() {
        return (0.0, 0.0, has_lower, has_upper);
    }
    let mean = reps.iter().sum::<f64>() / reps.len() as f64;
    let var = reps
        .iter()
        .map(|&r| {
            let d = r - mean;
            d * d
        })
        .sum::<f64>()
        / reps.len() as f64;
    let sigma0 = if var > 1e-4 && var.is_finite() {
        var.sqrt().clamp(0.5, 4.0)
    } else {
        1.0
    };
    (
        mean,
        sigma0.ln().clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX),
        has_lower,
        has_upper,
    )
}

/// Deterministic projected L-BFGS with Armijo backtracking minimizing an objective
/// over `theta[0..d_len]` where the final coordinate `theta[d_len - 1]` (`log_sigma`)
/// is box-constrained to `[LOG_SIGMA_MIN, LOG_SIGMA_MAX]`.
fn optimize_tobit_lbfgs<F>(theta_init: Vec<f64>, eval_obj_grad: F) -> (Vec<f64>, usize, bool)
where
    F: Fn(&[f64]) -> (f64, Vec<f64>),
{
    let d_len = theta_init.len();
    let ls_idx = d_len - 1;
    let mut theta = theta_init;
    theta[ls_idx] = theta[ls_idx].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);

    let projected_grad = |th: &[f64], g: &[f64]| -> Vec<f64> {
        let mut pg = g.to_vec();
        let ls = th[ls_idx];
        if (ls <= LOG_SIGMA_MIN && pg[ls_idx] > 0.0) || (ls >= LOG_SIGMA_MAX && pg[ls_idx] < 0.0) {
            pg[ls_idx] = 0.0;
        }
        pg
    };

    let (mut f_val, mut g) = eval_obj_grad(&theta);
    let mut hist: VecDeque<(Vec<f64>, Vec<f64>, f64)> = VecDeque::with_capacity(LBFGS_HISTORY);
    let mut iterations = 0usize;
    let mut converged = false;

    let line_search =
        |th: &[f64], f_cur: f64, g_cur: &[f64], d: &[f64]| -> Option<(Vec<f64>, f64, Vec<f64>)> {
            let mut step = 1.0;
            let mut th_try = vec![0.0; d_len];
            for _ in 0..ARMIJO_MAX_STEPS {
                for i in 0..d_len {
                    th_try[i] = th[i] + step * d[i];
                }
                th_try[ls_idx] = th_try[ls_idx].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
                let mut g_dot_delta = 0.0;
                for i in 0..d_len {
                    g_dot_delta += g_cur[i] * (th_try[i] - th[i]);
                }
                if !g_dot_delta.is_finite() || g_dot_delta >= 0.0 {
                    step *= ARMIJO_BETA;
                    continue;
                }
                let (f_try, g_try) = eval_obj_grad(&th_try);
                if f_try.is_finite()
                    && g_try.iter().all(|v| v.is_finite())
                    && f_try <= f_cur + ARMIJO_C1 * g_dot_delta
                {
                    return Some((th_try, f_try, g_try));
                }
                step *= ARMIJO_BETA;
            }
            None
        };

    for iter in 0..LBFGS_MAX_ITERS {
        let pg = projected_grad(&theta, &g);
        let g_inf = pg.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if g_inf <= LBFGS_GRAD_INF_TOL {
            converged = true;
            break;
        }

        let mut used_lbfgs = !hist.is_empty();
        let mut d: Vec<f64> = if hist.is_empty() {
            pg.iter().map(|&gi| -gi).collect()
        } else {
            let mut q = pg.clone();
            let mut alphas = vec![0.0; hist.len()];
            for k in (0..hist.len()).rev() {
                let (s, y, rho) = &hist[k];
                let a = *rho * dot(s, &q);
                alphas[k] = a;
                for i in 0..d_len {
                    q[i] -= a * y[i];
                }
            }
            let (s_last, y_last, _) = hist.back().unwrap();
            let sy_last = dot(s_last, y_last);
            let yy_last = dot(y_last, y_last);
            let gamma = if sy_last > 0.0 && yy_last > 0.0 {
                (sy_last / yy_last).clamp(1e-12, 1e12)
            } else {
                1.0
            };
            let mut r: Vec<f64> = q.iter().map(|&qi| gamma * qi).collect();
            for (k, (s, y, rho)) in hist.iter().enumerate() {
                let b = *rho * dot(y, &r);
                let diff = alphas[k] - b;
                for i in 0..d_len {
                    r[i] += s[i] * diff;
                }
            }
            let mut dir: Vec<f64> = r.into_iter().map(|ri| -ri).collect();
            if (theta[ls_idx] <= LOG_SIGMA_MIN && dir[ls_idx] < 0.0)
                || (theta[ls_idx] >= LOG_SIGMA_MAX && dir[ls_idx] > 0.0)
            {
                dir[ls_idx] = 0.0;
            }
            dir
        };

        let mut dg = dot(&d, &g);
        if !dg.is_finite() || dg >= 0.0 {
            for i in 0..d_len {
                d[i] = -pg[i];
            }
            hist.clear();
            used_lbfgs = false;
            dg = dot(&d, &g);
        }
        if !dg.is_finite() || dg >= 0.0 {
            break;
        }

        let accepted = match line_search(&theta, f_val, &g, &d) {
            Some(next) => Some(next),
            None if used_lbfgs => {
                hist.clear();
                for i in 0..d_len {
                    d[i] = -pg[i];
                }
                let dg_sd = dot(&d, &g);
                if dg_sd.is_finite() && dg_sd < 0.0 {
                    line_search(&theta, f_val, &g, &d)
                } else {
                    None
                }
            }
            None => None,
        };

        let Some((theta_new, f_new, g_new)) = accepted else {
            break;
        };

        iterations = iter + 1;
        let s: Vec<f64> = theta_new.iter().zip(&theta).map(|(&a, &b)| a - b).collect();
        let y: Vec<f64> = g_new.iter().zip(&g).map(|(&a, &b)| a - b).collect();
        let sy = dot(&s, &y);
        let s_norm = dot(&s, &s).sqrt();
        if s_norm == 0.0 {
            converged = true;
            theta = theta_new;
            break;
        }
        let y_norm = dot(&y, &y).sqrt();
        if sy.is_finite()
            && s_norm.is_finite()
            && y_norm.is_finite()
            && sy > 1e-12 * s_norm * y_norm
        {
            if hist.len() == LBFGS_HISTORY {
                hist.pop_front();
            }
            hist.push_back((s, y, 1.0 / sy));
        }

        theta = theta_new;
        f_val = f_new;
        g = g_new;
    }

    if !converged {
        let pg = projected_grad(&theta, &g);
        let g_inf = pg.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        converged = g_inf <= LBFGS_GRAD_INF_TOL;
    }

    assert!(
        theta.iter().all(|v| v.is_finite()),
        "Tobit L-BFGS optimization produced non-finite parameter"
    );
    (theta, iterations, converged)
}

/// Fits an L2-regularized interval-censored Tobit MLE directly on a `BitMatrix`,
/// strictly reading ONLY samples in `fit_mask`.
///
/// Jointly optimizes `(intercept, w_1..w_p, log_sigma)` minimizing:
/// `(1/m) * sum_{i in fit_mask} (-log P(lo_i < Y_i <= hi_i | mu_i, sigma)) + (lambda / 2) * sum_j w_j^2`
/// with unpenalized intercept and `log_sigma` (clamped safely to `[-4.0, 4.0]`).
pub fn fit_tobit_l2(
    x: &BitMatrix,
    lo: &[f64],
    hi: &[f64],
    fit_mask: &Bits,
    features: &[u32],
    lambda: f64,
) -> TobitL2Model {
    assert!(
        lambda.is_finite() && lambda >= 0.0,
        "lambda must be finite and non-negative"
    );
    assert_eq!(lo.len(), x.cols, "lo length must match sample count");
    assert_eq!(hi.len(), x.cols, "hi length must match sample count");
    assert_eq!(
        fit_mask.len(),
        x.cols,
        "fit_mask length must match sample count"
    );

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    let fit_lo: Vec<f64> = fit_indices.iter().map(|&i| lo[i]).collect();
    let fit_hi: Vec<f64> = fit_indices.iter().map(|&i| hi[i]).collect();
    let (mu0, ls0, has_lower, has_upper) = init_bounds_stats(&fit_lo, &fit_hi);

    if fit_indices.is_empty() || !has_lower || !has_upper {
        return TobitL2Model {
            intercept: mu0,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights: Vec::new(),
            log_sigma: 0.0,
            sigma: 1.0,
            lambda,
            iterations: 0,
            converged: false,
        };
    }

    let m_len = fit_indices.len();
    let inv_m = 1.0 / m_len as f64;

    let mut kept_features = Vec::new();
    let mut means = Vec::new();
    let mut inv_stds = Vec::new();
    let mut carriers_local: Vec<Vec<usize>> = Vec::new();

    for &f in features {
        let row = x.row(f as usize);
        let count = bits::and_count(row, fit_mask.words()) as usize;
        if count == 0 || count == m_len {
            continue;
        }
        let mean = count as f64 * inv_m;
        let std = (mean * (1.0 - mean)).sqrt();
        if std <= 0.0 || !std.is_finite() {
            continue;
        }
        let mut carriers = Vec::with_capacity(count);
        for (local_k, &global_i) in fit_indices.iter().enumerate() {
            if bits::get(row, global_i) {
                carriers.push(local_k);
            }
        }
        kept_features.push(f);
        means.push(mean);
        inv_stds.push(1.0 / std);
        carriers_local.push(carriers);
    }

    let p = kept_features.len();
    let d_len = p + 2;
    let mut theta0 = vec![0.0; d_len];
    theta0[0] = mu0;
    theta0[1 + p] = ls0;

    let eval_obj_grad = |params: &[f64]| -> (f64, Vec<f64>) {
        let b0 = params[0];
        let w = &params[1..1 + p];
        let log_sigma = params[1 + p].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
        let sigma = log_sigma.exp();

        let mut offset = b0;
        let mut reg = 0.0;
        for j in 0..p {
            offset -= w[j] * means[j] * inv_stds[j];
            reg += w[j] * w[j];
        }
        let mut mu = vec![offset; m_len];
        for j in 0..p {
            let step = w[j] * inv_stds[j];
            for &k in &carriers_local[j] {
                mu[k] += step;
            }
        }

        let mut nll_sum = 0.0;
        let mut r_mu = vec![0.0; m_len];
        let mut grad_b0 = 0.0;
        let mut grad_ls = 0.0;
        for k in 0..m_len {
            let (lp, d_mu, d_ls) = interval_logprob_and_grad(fit_lo[k], fit_hi[k], mu[k], sigma);
            nll_sum -= lp;
            let gk = -d_mu * inv_m;
            r_mu[k] = gk;
            grad_b0 += gk;
            grad_ls += -d_ls * inv_m;
        }

        let obj = nll_sum * inv_m + 0.5 * lambda * reg;
        let mut grad = vec![0.0; d_len];
        grad[0] = grad_b0;
        for j in 0..p {
            let mut sum_pos = 0.0;
            for &k in &carriers_local[j] {
                sum_pos += r_mu[k];
            }
            grad[1 + j] = (sum_pos - means[j] * grad_b0) * inv_stds[j] + lambda * w[j];
        }
        grad[1 + p] = grad_ls;
        (obj, grad)
    };

    let (theta, iterations, converged) = optimize_tobit_lbfgs(theta0, eval_obj_grad);
    let log_sigma = theta[1 + p].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);

    TobitL2Model {
        intercept: theta[0],
        features: kept_features,
        means,
        inv_stds,
        weights: theta[1..1 + p].to_vec(),
        log_sigma,
        sigma: log_sigma.exp(),
        lambda,
        iterations,
        converged,
    }
}

/// Fits an L2-regularized interval-censored Tobit MLE on a dense `n x p` design
/// matrix `x`, strictly reading ONLY rows in `fit_mask`.
pub fn fit_tobit_l2_dense(
    x: &[Vec<f64>],
    lo: &[f64],
    hi: &[f64],
    fit_mask: &Bits,
    lambda: f64,
) -> TobitL2Model {
    assert!(
        lambda.is_finite() && lambda >= 0.0,
        "lambda must be finite and non-negative"
    );
    let n = x.len();
    assert_eq!(lo.len(), n, "lo length must match row count");
    assert_eq!(hi.len(), n, "hi length must match row count");
    assert_eq!(fit_mask.len(), n, "fit_mask length must match row count");

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    let fit_lo: Vec<f64> = fit_indices.iter().map(|&i| lo[i]).collect();
    let fit_hi: Vec<f64> = fit_indices.iter().map(|&i| hi[i]).collect();
    let (mu0, ls0, has_lower, has_upper) = init_bounds_stats(&fit_lo, &fit_hi);

    if fit_indices.is_empty() || !has_lower || !has_upper {
        return TobitL2Model {
            intercept: mu0,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights: Vec::new(),
            log_sigma: 0.0,
            sigma: 1.0,
            lambda,
            iterations: 0,
            converged: false,
        };
    }

    let p_in = x[fit_indices[0]].len();
    for &i in &fit_indices {
        assert_eq!(x[i].len(), p_in, "dense design rows must have equal width");
        assert!(
            x[i].iter().all(|v| v.is_finite()),
            "dense design features on fit_mask must be finite"
        );
    }

    let m_len = fit_indices.len();
    let inv_m = 1.0 / m_len as f64;

    let mut kept_features = Vec::new();
    let mut means = Vec::new();
    let mut inv_stds = Vec::new();
    let mut x_std_cols: Vec<Vec<f64>> = Vec::new();

    // Column-wise standardization over `fit_indices`: `j` indexes feature columns `x[i][j]`.
    #[allow(clippy::needless_range_loop)]
    for j in 0..p_in {
        let mean: f64 = fit_indices.iter().map(|&i| x[i][j]).sum::<f64>() * inv_m;
        let var: f64 = fit_indices
            .iter()
            .map(|&i| {
                let d = x[i][j] - mean;
                d * d
            })
            .sum::<f64>()
            * inv_m;
        let std = var.sqrt();
        if std <= 1e-12 || !std.is_finite() {
            continue;
        }
        let inv_std = 1.0 / std;
        let col: Vec<f64> = fit_indices
            .iter()
            .map(|&i| (x[i][j] - mean) * inv_std)
            .collect();
        kept_features.push(j as u32);
        means.push(mean);
        inv_stds.push(inv_std);
        x_std_cols.push(col);
    }

    let p = kept_features.len();
    let d_len = p + 2;
    let mut theta0 = vec![0.0; d_len];
    theta0[0] = mu0;
    theta0[1 + p] = ls0;

    let eval_obj_grad = |params: &[f64]| -> (f64, Vec<f64>) {
        let b0 = params[0];
        let w = &params[1..1 + p];
        let log_sigma = params[1 + p].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
        let sigma = log_sigma.exp();

        let mut mu = vec![b0; m_len];
        let mut reg = 0.0;
        for j in 0..p {
            let wj = w[j];
            reg += wj * wj;
            if wj != 0.0 {
                for (mk, &xjk) in mu.iter_mut().zip(&x_std_cols[j]) {
                    *mk += wj * xjk;
                }
            }
        }

        let mut nll_sum = 0.0;
        let mut r_mu = vec![0.0; m_len];
        let mut grad_b0 = 0.0;
        let mut grad_ls = 0.0;
        for k in 0..m_len {
            let (lp, d_mu, d_ls) = interval_logprob_and_grad(fit_lo[k], fit_hi[k], mu[k], sigma);
            nll_sum -= lp;
            let gk = -d_mu * inv_m;
            r_mu[k] = gk;
            grad_b0 += gk;
            grad_ls += -d_ls * inv_m;
        }

        let obj = nll_sum * inv_m + 0.5 * lambda * reg;
        let mut grad = vec![0.0; d_len];
        grad[0] = grad_b0;
        for j in 0..p {
            grad[1 + j] = dot(&x_std_cols[j], &r_mu) + lambda * w[j];
        }
        grad[1 + p] = grad_ls;
        (obj, grad)
    };

    let (theta, iterations, converged) = optimize_tobit_lbfgs(theta0, eval_obj_grad);
    let log_sigma = theta[1 + p].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);

    TobitL2Model {
        intercept: theta[0],
        features: kept_features,
        means,
        inv_stds,
        weights: theta[1..1 + p].to_vec(),
        log_sigma,
        sigma: log_sigma.exp(),
        lambda,
        iterations,
        converged,
    }
}

/// Optimizes a scalar `log_sigma` minimizing mean interval-censored NLL (with an
/// optional Gaussian Empirical Bayes prior on `log_sigma` around `prior_ls` with
/// effective pseudo-count `prior_weight`) over the provided sample indices,
/// returning `sigma` clamped to `[RESID_SIGMA_MIN, RESID_SIGMA_MAX]`.
fn fit_scalar_sigma_penalized(
    lo: &[f64],
    hi: &[f64],
    mu: &[f64],
    indices: &[usize],
    prior_log_sigma: Option<(f64, f64)>,
) -> f64 {
    if indices.is_empty() {
        return 1.0;
    }
    let inv_m = 1.0 / indices.len() as f64;
    let eval = |ls: f64| -> (f64, f64) {
        let ls_c = ls.clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
        let s = ls_c.exp();
        let mut nll = 0.0;
        let mut grad = 0.0;
        for &i in indices {
            let (lp, _, d_ls) = interval_logprob_and_grad(lo[i], hi[i], mu[i], s);
            nll -= lp;
            grad -= d_ls;
        }
        if let Some((prior_ls, prior_weight)) = prior_log_sigma
            && prior_weight > 0.0
        {
            let diff = ls_c - prior_ls;
            nll += prior_weight * diff * diff;
            grad += 2.0 * prior_weight * diff;
        }
        (nll * inv_m, grad * inv_m)
    };

    // Coarse scan over [-3, 2] to pick a strong basin before 1D polishing.
    let mut best_ls = prior_log_sigma.map_or(0.0, |(pls, _)| pls);
    let mut best_f = f64::INFINITY;
    for step in -12..=8 {
        let ls = step as f64 * 0.25;
        let (fv, _) = eval(ls);
        if fv.is_finite() && fv < best_f {
            best_f = fv;
            best_ls = ls;
        }
    }

    let (theta, _, _) = optimize_tobit_lbfgs(vec![best_ls], |p| {
        let (fv, gv) = eval(p[0]);
        (fv, vec![gv])
    });
    theta[0]
        .clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX)
        .exp()
        .clamp(RESID_SIGMA_MIN, RESID_SIGMA_MAX)
}

/// Dense per-quality-tier residual scale estimates indexed by sorted unique
/// active in-mask `quality_codes`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TobitQualityScales {
    /// Sorted unique active in-mask quality tier codes (parallel to `sigmas`).
    #[serde(default)]
    pub quality_codes: Vec<usize>,
    /// Fitted residual standard deviation per active quality tier.
    pub sigmas: Vec<f64>,
    /// Global pooled residual standard deviation across all active fit samples.
    pub global_sigma: f64,
}

impl TobitQualityScales {
    /// Looks up the fitted residual standard deviation for `raw_quality_id`,
    /// mapping through `quality_codes` when present (or dense `0..K` indexing
    /// when `quality_codes` is empty) and falling back to `self.global_sigma`
    /// for unseen codes.
    pub fn quality_sigma_for(&self, raw_quality_id: usize) -> f64 {
        if !self.quality_codes.is_empty() {
            self.quality_codes
                .binary_search(&raw_quality_id)
                .ok()
                .and_then(|idx| self.sigmas.get(idx).copied())
                .unwrap_or(self.global_sigma)
        } else {
            self.sigmas
                .get(raw_quality_id)
                .copied()
                .unwrap_or(self.global_sigma)
        }
    }
}

/// Fits per-quality-tier residual scales `sigma_q` strictly on `mask` for fixed
/// mean predictions `mu`, remapping active in-mask `quality_codes` densely via
/// a sorted unique map (`O(distinct codes)` memory) and rejecting specs with
/// more than [`MAX_DISTINCT_QUALITY_CODES`] distinct active in-mask codes.
///
/// Samples outside `mask` are never inspected. Any quality tier with fewer than
/// `25` fit observations, fewer than `5` uncensored finite-interval observations,
/// or fewer than `5` scale-informative observations (intervals not strictly
/// containing `mu`) pools back to `global_sigma`. Qualifying tiers are estimated
/// with Empirical Bayes log-scale shrinkage toward the global scale and clamped
/// to `[0.05, 8.0]`.
pub fn fit_tobit_quality_scales_mapped(
    lo: &[f64],
    hi: &[f64],
    mu: &[f64],
    quality_codes: &[usize],
    mask: &Bits,
) -> Result<TobitQualityScales> {
    ensure!(
        lo.len() == hi.len()
            && lo.len() == mu.len()
            && lo.len() == quality_codes.len()
            && lo.len() == mask.len(),
        "input slice lengths must match mask length"
    );
    let fit_all: Vec<usize> = mask.iter_ones().collect();
    if fit_all.is_empty() {
        return Ok(TobitQualityScales {
            quality_codes: Vec::new(),
            sigmas: Vec::new(),
            global_sigma: 1.0,
        });
    }
    let mut by_q: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &i in &fit_all {
        let code = quality_codes[i];
        if !by_q.contains_key(&code) && by_q.len() >= MAX_DISTINCT_QUALITY_CODES {
            bail!("distinct in-mask quality_codes exceeds cap {MAX_DISTINCT_QUALITY_CODES}");
        }
        by_q.entry(code).or_default().push(i);
    }
    let global_sigma = fit_scalar_sigma_penalized(lo, hi, mu, &fit_all, None);
    let global_ls = global_sigma.ln();
    let mut codes = Vec::with_capacity(by_q.len());
    let mut sigmas = Vec::with_capacity(by_q.len());
    for (code, idxs) in &by_q {
        let n_uncens = idxs
            .iter()
            .filter(|&&i| lo[i].is_finite() && hi[i].is_finite())
            .count();
        let n_informative = idxs
            .iter()
            .filter(|&&i| {
                (lo[i].is_finite() && mu[i] <= lo[i]) || (hi[i].is_finite() && mu[i] >= hi[i])
            })
            .count();
        let sigma = if idxs.len() < DEFAULT_MIN_QUALITY_COUNT
            || n_uncens < MIN_QUALITY_UNCENSORED
            || n_informative < MIN_QUALITY_UNCENSORED
        {
            global_sigma
        } else {
            fit_scalar_sigma_penalized(
                lo,
                hi,
                mu,
                idxs,
                Some((global_ls, QUALITY_SCALE_PRIOR_WEIGHT)),
            )
        };
        codes.push(*code);
        sigmas.push(sigma);
    }
    Ok(TobitQualityScales {
        quality_codes: codes,
        sigmas,
        global_sigma,
    })
}

/// Fits per-quality-tier residual scales `sigma_q` strictly on `mask` for fixed
/// mean predictions `mu`.
///
/// Remaps active in-mask quality codes densely in ascending sorted order
/// (`O(distinct codes)` memory, matching dense `0..K` indexing when codes are
/// contiguous `0..K`, and empty when `mask` has no active samples). Samples
/// outside `mask` are never inspected. Use [`fit_tobit_quality_scales_mapped`]
/// to retain the sorted `quality_codes` mapping and fallible cap check for
/// arbitrary sparse quality IDs.
pub fn fit_tobit_quality_scales(
    lo: &[f64],
    hi: &[f64],
    mu: &[f64],
    quality_codes: &[usize],
    mask: &Bits,
) -> Vec<f64> {
    assert_eq!(lo.len(), hi.len());
    assert_eq!(lo.len(), mu.len());
    assert_eq!(lo.len(), quality_codes.len());
    assert_eq!(lo.len(), mask.len());
    fit_tobit_quality_scales_mapped(lo, hi, mu, quality_codes, mask)
        .expect("fit_tobit_quality_scales exceeded maximum distinct quality codes")
        .sigmas
}

// ============================================================================
// SPD Cholesky factorization, solve, and inverse (pure Rust f64)
// ============================================================================

/// Computes lower-triangular Cholesky factor `L` such that `L * L^T = A`
/// (flat `d x d` row-major). Returns `None` if `A` is not numerically SPD.
fn cholesky_decompose(a: &[f64], d: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; d * d];
    for i in 0..d {
        let row_i = i * d;
        for j in 0..=i {
            let row_j = j * d;
            let mut sum = a[row_i + j];
            for k in 0..j {
                sum -= l[row_i + k] * l[row_j + k];
            }
            if i == j {
                if !sum.is_finite() || sum <= 1e-15 {
                    return None;
                }
                l[row_i + j] = sum.sqrt();
            } else {
                l[row_i + j] = sum / l[row_j + j];
            }
        }
    }
    Some(l)
}

/// Cholesky decomposition with escalating tiny diagonal jitter fallback if the
/// matrix is nearly singular.
fn cholesky_with_jitter(a: &[f64], d: usize) -> Vec<f64> {
    if let Some(l) = cholesky_decompose(a, d) {
        return l;
    }
    let mut mat = a.to_vec();
    for jitter in [1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0] {
        for i in 0..d {
            mat[i * d + i] = a[i * d + i] + jitter;
        }
        if let Some(l) = cholesky_decompose(&mat, d) {
            return l;
        }
    }
    panic!("SPD Cholesky failed even after diagonal stabilization");
}

/// Solves `(L * L^T) * x = b` given lower-triangular `L`.
fn cholesky_solve(l: &[f64], b: &[f64], d: usize) -> Vec<f64> {
    let mut y = vec![0.0; d];
    for i in 0..d {
        let row = i * d;
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[row + k] * y[k];
        }
        y[i] = sum / l[row + i];
    }
    let mut x = vec![0.0; d];
    for i in (0..d).rev() {
        let mut sum = y[i];
        for k in (i + 1)..d {
            sum -= l[k * d + i] * x[k];
        }
        x[i] = sum / l[i * d + i];
    }
    x
}

/// Inverts SPD matrix `A = L * L^T` returning symmetric `A^{-1} = L^{-T} L^{-1}`.
fn cholesky_inverse(l: &[f64], d: usize) -> Vec<f64> {
    let mut l_inv = vec![0.0; d * d];
    for j in 0..d {
        let diag = 1.0 / l[j * d + j];
        l_inv[j * d + j] = diag;
        for i in (j + 1)..d {
            let row_i = i * d;
            let mut sum = 0.0;
            for k in j..i {
                sum += l[row_i + k] * l_inv[k * d + j];
            }
            l_inv[row_i + j] = -sum / l[row_i + i];
        }
    }
    // Accumulate upper triangle of `L_inv^T * L_inv` via contiguous outer products.
    let mut inv = vec![0.0; d * d];
    for k in 0..d {
        let row_k = &l_inv[k * d..k * d + k + 1];
        for i in 0..=k {
            let rki = row_k[i];
            let dst = &mut inv[i * d..i * d + k + 1];
            for j in i..=k {
                dst[j] += rki * row_k[j];
            }
        }
    }
    // Mirror upper triangle to lower triangle.
    for i in 0..d {
        for j in (i + 1)..d {
            inv[j * d + i] = inv[i * d + j];
        }
    }
    inv
}

// ============================================================================
// Laplace-EM Crossed Random-Effects Tobit (`CrossedReTobitModel`)
// ============================================================================

/// Configuration for Laplace-EM crossed random-effects Tobit (`fit_tobit_re_crossed`).
///
/// When `x_fixed` has a constant `1.0` intercept in column 0 that is unpenalized
/// (`unpenalized_intercept == true` or `fixed_ridge == 0.0`), the fitter applies
/// group-level (unweighted) intercept centering after each mode update: the
/// unweighted group means `(1/S) * sum_s u_s` and `(1/L) * sum_l v_l` across
/// distinct active groups on `fit_mask` are subtracted from `u_site` and `v_lin`
/// and absorbed into `beta[0]`, enforcing the exact normal-equation prior-mean
/// invariant `sum_s u_s = 0` and `sum_l v_l = 0` so unseen held-out sites and
/// lineages receive exact `0.0` random offset while leaving conditional
/// predictions unchanged.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct CrossedReConfig {
    /// Optional L2 ridge penalty on fixed effects (added to `H_comp` and `H_obs`
    /// diagonals). Default `0.0` (exact unpenalized fixed effects).
    pub fixed_ridge: f64,
    /// If `true` and `fixed_ridge > 0`, column 0 of `x_fixed` (intercept) is
    /// left unpenalized (which also enables group-level unweighted centering of
    /// `u_site` and `v_lin` into `beta[0]` when column 0 is constant `1.0`).
    /// Default `true`.
    pub unpenalized_intercept: bool,
    /// If `true`, every non-intercept fixed-effect column near-collinear
    /// (`R^2 > 0.85`) with active lineage or site indicators on `fit_mask`
    /// unconditionally receives an automatic per-column L2 ridge penalty
    /// (`m_fit * var_j * R^2 / max(1 - R^2, 1e-3)`). When `false` (default),
    /// collinear columns are still detected and reported in
    /// `CrossedReTobitModel::collinear_fixed_warning`, genuine single-lineage
    /// fixed effects are preserved when random effects do not oppose them, and
    /// the collinear ridge activates automatically only for columns that split
    /// into opposite-sign canceling offsets with their group random effect.
    #[serde(default)]
    pub collinear_ridge: bool,
    /// Maximum Laplace-EM iterations. Default `200`.
    pub max_iters: usize,
    /// Stopping tolerance on max change in fixed effects and variance-component
    /// standard deviations. Default `1e-5`.
    pub tol: f64,
    /// Stopping tolerance on relative/absolute change in the Laplace marginal
    /// log-likelihood (`|ll_new - ll_old| / (1 + |ll_old|) < ll_tol`).
    /// Default `1e-5`.
    pub ll_tol: f64,
    /// Minimum number of fit observations in a quality tier before estimating
    /// an independent heteroskedastic residual scale. Tiers with fewer fit
    /// observations (or fewer than 5 uncensored observations) are pooled into
    /// `sigma_resid_pooled`. Default `25`.
    pub min_quality_count: usize,
    /// Minimum residual standard deviation floor (`>= 0.05`, e.g. `0.50` in
    /// calibrated mode). Default `0.05` preserves exact backward compatibility.
    pub min_sigma_resid: f64,
    /// When `true`, enables censoring-adaptive regularization of `beta[0]`
    /// (anchored to training `mu0`) and site random effects when the training
    /// censoring fraction exceeds `censoring_reg_threshold`, preventing
    /// open-tail drift under heavy (`>= 60%`) left/right censoring.
    /// Default `false` preserves exact backward compatibility.
    pub censoring_adaptive_reg: bool,
    /// Training censoring fraction threshold above which censoring-adaptive
    /// regularization smoothly activates. Default `0.60`.
    pub censoring_reg_threshold: f64,
    /// Strength multiplier for censoring-adaptive intercept and site ridge
    /// regularization when `censoring_adaptive_reg` is `true`. Default `1.0`.
    pub censoring_reg_strength: f64,
}

impl Default for CrossedReConfig {
    fn default() -> Self {
        Self {
            fixed_ridge: 0.0,
            unpenalized_intercept: true,
            collinear_ridge: false,
            max_iters: 200,
            tol: 1e-5,
            ll_tol: 1e-5,
            min_quality_count: DEFAULT_MIN_QUALITY_COUNT,
            min_sigma_resid: RESID_SIGMA_MIN,
            censoring_adaptive_reg: false,
            censoring_reg_threshold: DEFAULT_CENSORING_REG_THRESHOLD,
            censoring_reg_strength: 1.0,
        }
    }
}

impl CrossedReConfig {
    /// Returns a calibration-hardened configuration with `min_sigma_resid = 0.50`,
    /// `fixed_ridge = 1.0`, and censoring-adaptive regularization enabled
    /// (`censoring_reg_threshold = 0.60`, `censoring_reg_strength = 1.0`).
    pub fn calibrated() -> Self {
        Self {
            fixed_ridge: 1.0,
            min_sigma_resid: CALIBRATED_MIN_SIGMA_RESID,
            censoring_adaptive_reg: true,
            censoring_reg_threshold: DEFAULT_CENSORING_REG_THRESHOLD,
            censoring_reg_strength: 1.0,
            ..Self::default()
        }
    }
}

/// Fitted Laplace-EM crossed site/plate + lineage random-effects interval-censored
/// Tobit model:
/// `Y_i* = X_fixed_i @ beta + u_{site(i)} + v_{lin(i)} + eps_i`,
/// `u_s ~ N(0, sigma_site^2)`, `v_l ~ N(0, sigma_lineage^2)`,
/// `eps_i ~ N(0, sigma_resid[q_i]^2)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CrossedReTobitModel {
    pub beta: Vec<f64>,
    /// Active site IDs seen on `fit_mask`, sorted ascending (parallel to `u_site`).
    pub site_levels: Vec<usize>,
    pub u_site: Vec<f64>,
    /// Active lineage IDs seen on `fit_mask`, sorted ascending (parallel to `v_lin`).
    pub lineage_levels: Vec<usize>,
    pub v_lin: Vec<f64>,
    /// Active quality tier codes seen on `fit_mask`, sorted ascending (parallel to `sigma_resid`).
    pub quality_levels: Vec<usize>,
    /// Fit observation counts per active quality tier (parallel to `quality_levels`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_counts: Vec<usize>,
    /// Whether each active quality tier was pooled into `sigma_resid_pooled`
    /// (parallel to `quality_levels`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_pooled: Vec<bool>,
    pub sigma_site: f64,
    pub sigma_lineage: f64,
    /// Whether `sigma_site` sits at the numerical variance floor (`SD <= floor * 1.05`).
    #[serde(default)]
    pub site_at_boundary: bool,
    /// Whether `sigma_lineage` sits at the numerical variance floor (`SD <= floor * 1.05`).
    #[serde(default)]
    pub lineage_at_boundary: bool,
    pub sigma_resid: Vec<f64>,
    /// Pooled fit-weighted residual standard deviation used as fallback for unseen quality tiers.
    pub sigma_resid_pooled: f64,
    pub site_icc: f64,
    pub lineage_icc: f64,
    pub iters: usize,
    pub converged: bool,
    /// Diagnostic warning when active `site_ids` and `lineage_ids` are aliased or
    /// nested on `fit_mask`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aliasing_warning: Option<String>,
    /// Diagnostic warning when non-intercept fixed-effect columns are near-collinear (`R^2 > 0.85`)
    /// with active lineage or site indicators on `fit_mask`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub collinear_fixed_warning: Option<String>,
}

impl CrossedReTobitModel {
    /// Looks up BLUP `u_site` for `site_id`, returning `0.0` for unseen sites.
    pub fn site_effect(&self, site_id: usize) -> f64 {
        self.site_levels
            .binary_search(&site_id)
            .map_or(0.0, |idx| self.u_site[idx])
    }

    /// Looks up BLUP `v_lin` for `lineage_id`, returning `0.0` for unseen lineages.
    pub fn lineage_effect(&self, lineage_id: usize) -> f64 {
        self.lineage_levels
            .binary_search(&lineage_id)
            .map_or(0.0, |idx| self.v_lin[idx])
    }

    /// Looks up residual standard deviation for `quality_code`, falling back to
    /// `self.sigma_resid_pooled` for unseen tiers.
    pub fn resid_sigma(&self, quality_code: usize) -> f64 {
        self.quality_levels
            .binary_search(&quality_code)
            .map_or(self.sigma_resid_pooled, |idx| self.sigma_resid[idx])
    }

    /// Alias for [`Self::resid_sigma`] mapping a raw quality ID back through
    /// `quality_levels` with fallback to `sigma_resid_pooled`.
    pub fn quality_sigma_for(&self, raw_quality_id: usize) -> f64 {
        self.resid_sigma(raw_quality_id)
    }

    /// Population marginal standard deviation
    /// `sqrt(sigma_site^2 + sigma_lineage^2 + sigma_resid_pooled^2)` for an
    /// isolate from an unseen site and lineage.
    pub fn marginal_sigma(&self) -> f64 {
        (self.sigma_site * self.sigma_site
            + self.sigma_lineage * self.sigma_lineage
            + self.sigma_resid_pooled * self.sigma_resid_pooled)
            .sqrt()
            .max(1e-4)
    }

    /// Population marginal standard deviation for a given assay quality tier.
    pub fn marginal_sigma_for_quality(&self, quality_code: usize) -> f64 {
        let sr = self.resid_sigma(quality_code);
        (self.sigma_site * self.sigma_site + self.sigma_lineage * self.sigma_lineage + sr * sr)
            .sqrt()
            .max(1e-4)
    }

    /// Population fixed-effects prediction `X_fixed @ beta`, stripping site/plate
    /// and lineage random-effect nuisance bias.
    pub fn predict_population_mu(&self, x_fixed: &[Vec<f64>]) -> Vec<f64> {
        x_fixed
            .iter()
            .map(|row| {
                assert_eq!(
                    row.len(),
                    self.beta.len(),
                    "x_fixed column width must match beta length"
                );
                dot(row, &self.beta)
            })
            .collect()
    }

    /// Conditional prediction `X_fixed @ beta + u_{site} + v_{lin}` (unseen
    /// site or lineage IDs contribute `0.0`).
    pub fn predict_conditional_mu(
        &self,
        x_fixed: &[Vec<f64>],
        site_ids: &[usize],
        lineage_ids: &[usize],
    ) -> Vec<f64> {
        self.predict_mu_with_groups(x_fixed, Some(site_ids), Some(lineage_ids))
    }

    /// Flexible group-aware prediction `X_fixed @ beta + u_{site} + v_{lin}`,
    /// selectively including random-effect BLUPs for provided group slices and
    /// setting omitted or unseen groups to `0.0` (e.g., pass `site_ids = None`
    /// and `lineage_ids = Some(lins)` for site-averaged within-lineage
    /// prediction).
    pub fn predict_mu_with_groups(
        &self,
        x_fixed: &[Vec<f64>],
        site_ids: Option<&[usize]>,
        lineage_ids: Option<&[usize]>,
    ) -> Vec<f64> {
        if let Some(sites) = site_ids {
            assert_eq!(x_fixed.len(), sites.len());
        }
        if let Some(lins) = lineage_ids {
            assert_eq!(x_fixed.len(), lins.len());
        }
        x_fixed
            .iter()
            .enumerate()
            .map(|(i, row)| {
                assert_eq!(
                    row.len(),
                    self.beta.len(),
                    "x_fixed column width must match beta length"
                );
                let mut mu = dot(row, &self.beta);
                if let Some(sites) = site_ids {
                    mu += self.site_effect(sites[i]);
                }
                if let Some(lins) = lineage_ids {
                    mu += self.lineage_effect(lins[i]);
                }
                mu
            })
            .collect()
    }

    /// Zero-retraining population resistant probability
    /// `P(Y* >= threshold_log2 | X_fixed)` marginalized over site and lineage
    /// random effects (`sigma = marginal_sigma()`).
    pub fn predict_population_prob_ge(
        &self,
        x_fixed: &[Vec<f64>],
        threshold_log2: f64,
    ) -> Vec<f64> {
        let sigma_marg = self.marginal_sigma();
        self.predict_population_mu(x_fixed)
            .into_iter()
            .map(|mu| prob_ge(mu, sigma_marg, threshold_log2))
            .collect()
    }

    /// Zero-retraining population resistant probability using per-sample assay
    /// quality tiers (`marginal_sigma_for_quality(q_i)`).
    pub fn predict_population_prob_ge_with_quality(
        &self,
        x_fixed: &[Vec<f64>],
        threshold_log2: f64,
        quality_codes: &[usize],
    ) -> Vec<f64> {
        assert_eq!(x_fixed.len(), quality_codes.len());
        self.predict_population_mu(x_fixed)
            .into_iter()
            .zip(quality_codes)
            .map(|(mu, &q)| prob_ge(mu, self.marginal_sigma_for_quality(q), threshold_log2))
            .collect()
    }

    /// Opt-in L1-optimal truncated conditional median population predictions
    /// inside measurable plate bounds `[plate_lo, plate_hi]` (using
    /// `marginal_sigma_for_quality` when `quality_codes` is provided, else
    /// `marginal_sigma()`), leaving unclamped `predict_population_mu` unchanged.
    pub fn predict_population_truncated_median(
        &self,
        x_fixed: &[Vec<f64>],
        quality_codes: Option<&[usize]>,
        plate_lo: f64,
        plate_hi: f64,
    ) -> Vec<f64> {
        if let Some(qs) = quality_codes {
            assert_eq!(x_fixed.len(), qs.len());
        }
        let mu_pop = self.predict_population_mu(x_fixed);
        mu_pop
            .into_iter()
            .enumerate()
            .map(|(i, mu)| {
                let sigma = match quality_codes {
                    Some(qs) => self.marginal_sigma_for_quality(qs[i]),
                    None => self.marginal_sigma(),
                };
                truncated_normal_median(plate_lo, plate_hi, mu, sigma)
            })
            .collect()
    }

    /// Opt-in asymmetric uncertainty-aware Bayes VME/ME population decisions
    /// marginalized over site and lineage random effects.
    pub fn predict_population_asymmetric_bayes_decisions(
        &self,
        x_fixed: &[Vec<f64>],
        quality_codes: Option<&[usize]>,
        breakpoint_log2: f64,
        vme_weight: f64,
    ) -> Vec<AsymmetricBayesDecision> {
        if let Some(qs) = quality_codes {
            assert_eq!(x_fixed.len(), qs.len());
        }
        let mu_pop = self.predict_population_mu(x_fixed);
        mu_pop
            .into_iter()
            .enumerate()
            .map(|(i, mu)| {
                let sigma = match quality_codes {
                    Some(qs) => self.marginal_sigma_for_quality(qs[i]),
                    None => self.marginal_sigma(),
                };
                asymmetric_bayes_vme_decision(mu, sigma, breakpoint_log2, vme_weight)
            })
            .collect()
    }
}

/// Maps raw IDs on `fit_indices` to sorted unique active levels and dense local
/// indices `0..levels.len()`. Never reads IDs outside `fit_indices`.
fn compact_active_levels(ids: &[usize], fit_indices: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let mut levels: Vec<usize> = fit_indices.iter().map(|&i| ids[i]).collect();
    levels.sort_unstable();
    levels.dedup();
    let local: Vec<usize> = fit_indices
        .iter()
        .map(|&i| levels.binary_search(&ids[i]).unwrap())
        .collect();
    (levels, local)
}

/// Accumulates symmetric matrix `H = A^T W A + G_inv` (flat `d x d`) exploiting
/// sparse one-hot `Z_site` and `Z_lin`, using per-column fixed-effect ridge
/// penalties `fixed_ridges` (length `p_fix`).
#[allow(clippy::too_many_arguments)]
fn accumulate_precision(
    fit_x: &[&[f64]],
    fit_site: &[usize],
    fit_lin: &[usize],
    weights: &[f64],
    fixed_ridges: &[f64],
    n_sites: usize,
    n_lins: usize,
    s2_site: f64,
    site_extra_ridge: f64,
    s2_lin: f64,
) -> Vec<f64> {
    let p_fix = fixed_ridges.len();
    let off_u = p_fix;
    let off_v = p_fix + n_sites;
    let d = off_v + n_lins;
    let mut h = vec![0.0; d * d];

    for (k, &wk) in weights.iter().enumerate() {
        let xk = fit_x[k];
        let s = if n_sites > 0 {
            Some(off_u + fit_site[k])
        } else {
            None
        };
        let l = if n_lins > 0 {
            Some(off_v + fit_lin[k])
        } else {
            None
        };

        // (beta, beta) upper triangle + (beta, u) + (beta, v)
        for a in 0..p_fix {
            let xka = xk[a];
            if xka == 0.0 {
                continue;
            }
            let wxa = wk * xka;
            let row_a = a * d;
            for b in a..p_fix {
                h[row_a + b] += wxa * xk[b];
            }
            if let Some(su) = s {
                h[row_a + su] += wxa;
            }
            if let Some(lv) = l {
                h[row_a + lv] += wxa;
            }
        }
        // (u, u) diagonal
        if let Some(su) = s {
            h[su * d + su] += wk;
        }
        // (v, v) diagonal
        if let Some(lv) = l {
            h[lv * d + lv] += wk;
        }
        // (u, v) single entry
        if let (Some(su), Some(lv)) = (s, l) {
            h[su * d + lv] += wk;
        }
    }

    // Add G_inv on the diagonal
    for (j, &ridge) in fixed_ridges.iter().enumerate() {
        if ridge > 0.0 {
            h[j * d + j] += ridge;
        }
    }
    if n_sites > 0 {
        let inv_s2_site = 1.0 / s2_site + site_extra_ridge;
        for s in 0..n_sites {
            let idx = off_u + s;
            h[idx * d + idx] += inv_s2_site;
        }
    }
    if n_lins > 0 {
        let inv_s2_lin = 1.0 / s2_lin;
        for l in 0..n_lins {
            let idx = off_v + l;
            h[idx * d + idx] += inv_s2_lin;
        }
    }

    // Mirror upper triangle to lower triangle
    for i in 0..d {
        for j in (i + 1)..d {
            h[j * d + i] = h[i * d + j];
        }
    }
    h
}

/// Checks whether active `site_ids` and `lineage_ids` on `fit_mask` are nested
/// or near-perfectly aliased (`cramers_v > 0.95` or `nmi > 0.95`).
fn detect_site_lineage_aliasing(
    fit_site: &[usize],
    fit_lin: &[usize],
    n_sites: usize,
    n_lins: usize,
) -> Option<String> {
    if n_sites < 2 || n_lins < 2 || fit_site.is_empty() {
        return None;
    }
    let m = fit_site.len() as f64;
    let mut cell_counts: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut row_sums = vec![0usize; n_sites];
    let mut col_sums = vec![0usize; n_lins];
    for (&s, &l) in fit_site.iter().zip(fit_lin) {
        *cell_counts.entry((s, l)).or_insert(0) += 1;
        row_sums[s] += 1;
        col_sums[l] += 1;
    }

    let mut lins_per_site = vec![0usize; n_sites];
    let mut sites_per_lin = vec![0usize; n_lins];
    let mut chi2_pos = 0.0;
    let mut mi = 0.0;
    for (&(s, l), &cnt) in &cell_counts {
        lins_per_site[s] += 1;
        sites_per_lin[l] += 1;
        let c = cnt as f64;
        let rs = row_sums[s] as f64;
        let cs = col_sums[l] as f64;
        let expected = rs * cs / m;
        chi2_pos += (c * c) / expected;
        mi += (c / m) * ((c * m) / (rs * cs)).ln();
    }

    let every_lin_one_site = sites_per_lin.iter().all(|&k| k <= 1);
    let every_site_one_lin = lins_per_site.iter().all(|&k| k <= 1);
    let chi2 = (chi2_pos - m).max(0.0);
    let min_dim = (n_sites.min(n_lins) - 1) as f64;
    let cramers_v = (chi2 / (m * min_dim)).max(0.0).sqrt().min(1.0);

    let entropy = |sums: &[usize]| -> f64 {
        sums.iter()
            .filter(|&&cnt| cnt > 0)
            .map(|&cnt| {
                let p = cnt as f64 / m;
                -p * p.ln()
            })
            .sum()
    };
    let h_site = entropy(&row_sums);
    let h_lin = entropy(&col_sums);
    let nmi = if h_site > 1e-12 && h_lin > 1e-12 {
        (mi / (h_site * h_lin).sqrt()).clamp(0.0, 1.0)
    } else {
        0.0
    };

    if every_lin_one_site
        || every_site_one_lin
        || cramers_v > ALIASING_ASSOC_THRESH
        || nmi > ALIASING_ASSOC_THRESH
    {
        let reason = match (every_lin_one_site, every_site_one_lin) {
            (true, true) => "1-to-1 site/lineage aliasing",
            (true, false) => "every lineage occurs in a single site",
            (false, true) => "every site contains a single lineage",
            (false, false) => "near-perfect site/lineage association",
        };
        Some(format!(
            "site ({n_sites} levels) and lineage ({n_lins} levels) aliased on fit_mask: \
             {reason} (cramers_v={cramers_v:.3}, nmi={nmi:.3})"
        ))
    } else {
        None
    }
}

/// Metadata for one fixed-effect column near-collinear (`R^2 > COLLINEAR_R2_THRESH`)
/// with active lineage or site indicators on `fit_mask`.
#[derive(Clone, Debug)]
struct CollinearColumnInfo {
    col: usize,
    group_is_lineage: bool,
    r2_max: f64,
    extra_ridge: f64,
    centered_group_means: Vec<f64>,
    denom: f64,
}

/// Builds per-column fixed-effect ridge penalties and detects non-intercept
/// columns near-collinear (`R^2 > COLLINEAR_R2_THRESH`) with active lineage or
/// site indicators strictly on `fit_mask`.
fn build_fixed_ridges_and_collinearity_warning(
    fit_x: &[&[f64]],
    fit_site: &[usize],
    fit_lin: &[usize],
    site_counts: &[usize],
    lin_counts: &[usize],
    has_intercept_col0: bool,
    cfg: &CrossedReConfig,
) -> (Vec<f64>, Vec<CollinearColumnInfo>, Option<String>) {
    let m_len = fit_x.len();
    let p_fix = fit_x.first().map_or(0, |r| r.len());
    let mut fixed_ridges = vec![cfg.fixed_ridge; p_fix];
    if cfg.unpenalized_intercept && p_fix > 0 {
        fixed_ridges[0] = 0.0;
    }
    let n_sites = site_counts.len();
    let n_lins = lin_counts.len();
    if m_len == 0 || (n_sites < 2 && n_lins < 2) {
        return (fixed_ridges, Vec::new(), None);
    }

    let inv_m = 1.0 / m_len as f64;
    let start_col = usize::from(has_intercept_col0);
    let mut infos: Vec<CollinearColumnInfo> = Vec::new();
    let mut flagged: Vec<String> = Vec::new();
    let mut site_sums = vec![0.0; n_sites];
    let mut lin_sums = vec![0.0; n_lins];

    for j in start_col..p_fix {
        let mean_j = fit_x.iter().map(|row| row[j]).sum::<f64>() * inv_m;
        let var_j = fit_x
            .iter()
            .map(|row| {
                let d = row[j] - mean_j;
                d * d
            })
            .sum::<f64>()
            * inv_m;
        if !var_j.is_finite() || var_j <= 1e-12 {
            continue;
        }
        let r2_lin = if n_lins >= 2 {
            lin_sums.fill(0.0);
            for (row, &l) in fit_x.iter().zip(fit_lin) {
                lin_sums[l] += row[j];
            }
            let var_between: f64 = lin_sums
                .iter()
                .zip(lin_counts)
                .filter(|&(_, &cnt)| cnt > 0)
                .map(|(&sum, &cnt)| {
                    let diff = sum / cnt as f64 - mean_j;
                    cnt as f64 * diff * diff
                })
                .sum::<f64>()
                * inv_m;
            (var_between / var_j).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let r2_site = if n_sites >= 2 {
            site_sums.fill(0.0);
            for (row, &s) in fit_x.iter().zip(fit_site) {
                site_sums[s] += row[j];
            }
            let var_between: f64 = site_sums
                .iter()
                .zip(site_counts)
                .filter(|&(_, &cnt)| cnt > 0)
                .map(|(&sum, &cnt)| {
                    let diff = sum / cnt as f64 - mean_j;
                    cnt as f64 * diff * diff
                })
                .sum::<f64>()
                * inv_m;
            (var_between / var_j).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let r2_max = r2_lin.max(r2_site);
        if r2_max > COLLINEAR_R2_THRESH {
            let extra_ridge = m_len as f64 * var_j * (r2_max / (1.0 - r2_max).max(1e-3));
            if cfg.collinear_ridge {
                fixed_ridges[j] = fixed_ridges[j].max(extra_ridge);
            }
            let group_is_lineage = r2_lin >= r2_site;
            let (sums, counts) = if group_is_lineage {
                (&lin_sums, lin_counts)
            } else {
                (&site_sums, site_counts)
            };
            let centered_group_means: Vec<f64> = sums
                .iter()
                .zip(counts)
                .map(|(&sum, &cnt)| {
                    if cnt > 0 {
                        sum / cnt as f64 - mean_j
                    } else {
                        0.0
                    }
                })
                .collect();
            let denom: f64 = centered_group_means
                .iter()
                .zip(counts)
                .map(|(&cm, &cnt)| cnt as f64 * cm * cm)
                .sum();
            infos.push(CollinearColumnInfo {
                col: j,
                group_is_lineage,
                r2_max,
                extra_ridge,
                centered_group_means,
                denom,
            });
            let group_kind = if group_is_lineage { "lineage" } else { "site" };
            flagged.push(format!("col[{j}]({group_kind} R^2={r2_max:.3})"));
        }
    }

    let warning = (!flagged.is_empty()).then(|| {
        let action = if cfg.collinear_ridge {
            "regularized (collinear_ridge=true)"
        } else {
            "detected (no RE cancellation)"
        };
        format!(
            "near-collinear fixed-effect columns {action} on fit_mask: {}",
            flagged.join(", ")
        )
    });
    (fixed_ridges, infos, warning)
}

/// Per-variance-component log-space damping and safeguarded Aitken acceleration
/// state for Laplace-EM updates.
struct VarDampState {
    prev_delta: f64,
    damp: f64,
    just_accel: bool,
}

impl VarDampState {
    fn new() -> Self {
        Self {
            prev_delta: 0.0,
            damp: 1.0,
            just_accel: false,
        }
    }

    /// Updates a positive variance component in log-space, returning
    /// `(new_var, raw_log_delta, oscillating)`.
    fn update(
        &mut self,
        old_v: f64,
        raw_v: f64,
        lo_v: f64,
        hi_v: f64,
        tol: f64,
    ) -> (f64, f64, bool) {
        if old_v <= 0.0 {
            return (raw_v, 0.0, false);
        }
        let old_c = old_v.max(lo_v);
        let raw_c = raw_v.max(lo_v);
        let lv_old = old_c.ln();
        let delta = raw_c.ln() - lv_old;
        let sd_jump = (raw_c.sqrt() - old_c.sqrt()).abs();
        let mut oscillating = false;

        let step = if self.just_accel {
            if self.prev_delta * delta < 0.0 && delta.abs() > 1e-6 {
                self.damp = (self.damp * 0.5).max(0.2);
                oscillating = sd_jump > 0.5 * tol;
            } else if self.prev_delta * delta > 0.0 {
                self.damp = (self.damp * 1.15).min(1.0);
            }
            self.just_accel = false;
            self.prev_delta = delta;
            (self.damp * delta).clamp(-1.5, 1.0)
        } else if self.prev_delta * delta < 0.0 && delta.abs() > 1e-6 {
            self.damp = (self.damp * 0.5).max(0.15);
            oscillating = sd_jump > 0.5 * tol;
            self.prev_delta = delta;
            (self.damp * delta).clamp(-1.5, 1.0)
        } else if self.prev_delta * delta > 0.0 && delta.abs() > 1e-6 && self.damp >= 0.5 {
            let r = delta / self.prev_delta;
            if (0.25..1.0).contains(&r) {
                let accel = (1.0 / (1.0 - r).max(5e-3)).min(200.0);
                self.just_accel = true;
                (accel * self.damp * delta).clamp(-2.5, 1.5)
            } else if r >= 1.0 && delta < 0.0 {
                self.just_accel = true;
                (16.0 * self.damp * delta).clamp(-2.5, 0.0)
            } else {
                self.damp = (self.damp * 1.15).min(1.0);
                self.prev_delta = delta;
                (self.damp * delta).clamp(-1.5, 1.0)
            }
        } else {
            if self.prev_delta * delta > 0.0 {
                self.damp = (self.damp * 1.15).min(1.0);
            }
            self.prev_delta = delta;
            (self.damp * delta).clamp(-1.5, 1.0)
        };

        let new_v = (lv_old + step).exp().clamp(lo_v, hi_v);
        (new_v, delta, oscillating)
    }
}

/// Harville effective-degrees-of-freedom fixed-point update for a random-effect
/// variance component, sharing the exact fixed point of `(sq_sum + tr_cov) / n`
/// while avoiding sublinear stall under heavy censoring or near-zero variance.
fn harville_re_var(sq_sum: f64, tr_cov: f64, n_groups: usize, s2_old: f64) -> f64 {
    let s2_em = ((sq_sum + tr_cov) / n_groups as f64).max(RE_VAR_MIN);
    let df_eff = n_groups as f64 - tr_cov / s2_old;
    if df_eff > 1e-9 {
        let s2_h = (sq_sum / df_eff).max(RE_VAR_MIN);
        if (s2_h - s2_old) * (s2_em - s2_old) >= 0.0 {
            return s2_h;
        }
    }
    s2_em
}

/// Returns a copy of `theta_raw` with group-level (unweighted) means of `u_site`
/// and `v_lin` absorbed into `beta[0]` when an unpenalized intercept column exists,
/// enforcing the exact prior-mean normal-equation invariant `sum_s u_s = 0` and
/// `sum_l v_l = 0` so an unseen held-out site or lineage receives exact `0.0` offset.
fn center_theta_into_intercept(
    theta_raw: &[f64],
    p_fix: usize,
    n_sites: usize,
    n_lins: usize,
    center_intercept: bool,
) -> Vec<f64> {
    let mut centered = theta_raw.to_vec();
    if !center_intercept || p_fix == 0 {
        return centered;
    }
    let off_u = p_fix;
    let off_v = off_u + n_sites;

    if n_sites > 0 {
        let u_mean = centered[off_u..off_v].iter().sum::<f64>() / n_sites as f64;
        for u in &mut centered[off_u..off_v] {
            *u -= u_mean;
        }
        centered[0] += u_mean;
    }
    if n_lins > 0 {
        let v_mean = centered[off_v..off_v + n_lins].iter().sum::<f64>() / n_lins as f64;
        for v in &mut centered[off_v..off_v + n_lins] {
            *v -= v_mean;
        }
        centered[0] += v_mean;
    }
    centered
}

/// Evaluates the penalized conditional log-likelihood
/// `sum_k log P(lo_k < Y_k* <= hi_k | eta_k, sigma_q) - 0.5 * theta^T G_inv theta`
/// on `fit_mask` for canonical parameter vector `theta_raw`.
#[allow(clippy::too_many_arguments)]
fn penalized_conditional_ll(
    fit_x: &[&[f64]],
    fit_lo: &[f64],
    fit_hi: &[f64],
    fit_site: &[usize],
    fit_lin: &[usize],
    fit_qual: &[usize],
    theta_raw: &[f64],
    fixed_ridges: &[f64],
    intercept_anchor: Option<f64>,
    n_sites: usize,
    n_lins: usize,
    s2_site: f64,
    site_extra_ridge: f64,
    s2_lin: f64,
    s2_res: &[f64],
) -> f64 {
    let p_fix = fixed_ridges.len();
    let off_u = p_fix;
    let off_v = p_fix + n_sites;
    let mut ll = 0.0;
    for k in 0..fit_x.len() {
        let mut eta = dot(fit_x[k], &theta_raw[..p_fix]);
        if n_sites > 0 {
            eta += theta_raw[off_u + fit_site[k]];
        }
        if n_lins > 0 {
            eta += theta_raw[off_v + fit_lin[k]];
        }
        let sigma_q = s2_res[fit_qual[k]].sqrt();
        ll += interval_logprob_and_grad(fit_lo[k], fit_hi[k], eta, sigma_q).0;
    }
    for (j, (&r, &b)) in fixed_ridges.iter().zip(&theta_raw[..p_fix]).enumerate() {
        if r > 0.0 {
            let diff = if j == 0 {
                if let Some(target) = intercept_anchor {
                    b - target
                } else {
                    b
                }
            } else {
                b
            };
            ll -= 0.5 * r * diff * diff;
        }
    }
    if n_sites > 0 {
        let inv_s2_site = 1.0 / s2_site + site_extra_ridge;
        let u_sq: f64 = theta_raw[off_u..off_v].iter().map(|&u| u * u).sum();
        ll -= 0.5 * u_sq * inv_s2_site;
    }
    if n_lins > 0 {
        let d_end = off_v + n_lins;
        let v_sq: f64 = theta_raw[off_v..d_end].iter().map(|&v| v * v).sum();
        ll -= 0.5 * v_sq / s2_lin;
    }
    ll
}

/// Fits a Laplace-EM crossed site/plate + lineage random-effects interval-censored
/// Tobit model strictly on `fit_mask`.
///
/// Uses default `CrossedReConfig` (unpenalized fixed effects, 200 max iterations,
/// `tol = 1e-5`, `ll_tol = 1e-5`, `min_quality_count = 25`). Call
/// `fit_tobit_re_crossed_with_config` for custom fixed-effect ridge regularization
/// or iteration budgets.
pub fn fit_tobit_re_crossed(
    x_fixed: &[Vec<f64>],
    lo: &[f64],
    hi: &[f64],
    site_ids: &[usize],
    lineage_ids: &[usize],
    quality_codes: &[usize],
    fit_mask: &Bits,
) -> CrossedReTobitModel {
    fit_tobit_re_crossed_with_config(
        x_fixed,
        lo,
        hi,
        site_ids,
        lineage_ids,
        quality_codes,
        fit_mask,
        &CrossedReConfig::default(),
    )
}

/// Fits a Laplace-EM crossed random-effects interval-censored Tobit model
/// strictly on `fit_mask` with explicit `CrossedReConfig`.
#[allow(clippy::too_many_arguments)]
pub fn fit_tobit_re_crossed_with_config(
    x_fixed: &[Vec<f64>],
    lo: &[f64],
    hi: &[f64],
    site_ids: &[usize],
    lineage_ids: &[usize],
    quality_codes: &[usize],
    fit_mask: &Bits,
    cfg: &CrossedReConfig,
) -> CrossedReTobitModel {
    let n = x_fixed.len();
    assert_eq!(lo.len(), n, "lo length must match sample count");
    assert_eq!(hi.len(), n, "hi length must match sample count");
    assert_eq!(site_ids.len(), n, "site_ids length must match sample count");
    assert_eq!(
        lineage_ids.len(),
        n,
        "lineage_ids length must match sample count"
    );
    assert_eq!(
        quality_codes.len(),
        n,
        "quality_codes length must match sample count"
    );
    assert_eq!(fit_mask.len(), n, "fit_mask length must match sample count");
    assert!(
        cfg.fixed_ridge.is_finite() && cfg.fixed_ridge >= 0.0,
        "fixed_ridge must be finite and non-negative"
    );
    assert!(
        cfg.tol.is_finite() && cfg.tol >= 0.0,
        "tol must be finite and non-negative"
    );
    assert!(
        cfg.ll_tol.is_finite() && cfg.ll_tol >= 0.0,
        "ll_tol must be finite and non-negative"
    );
    assert!(
        cfg.min_sigma_resid.is_finite()
            && cfg.min_sigma_resid >= 0.0
            && cfg.min_sigma_resid <= RESID_SIGMA_MAX,
        "min_sigma_resid must be finite and in [0, {RESID_SIGMA_MAX}]"
    );
    assert!(
        cfg.censoring_reg_threshold.is_finite()
            && (0.0..1.0).contains(&cfg.censoring_reg_threshold),
        "censoring_reg_threshold must be finite and in [0, 1)"
    );
    assert!(
        cfg.censoring_reg_strength.is_finite() && cfg.censoring_reg_strength >= 0.0,
        "censoring_reg_strength must be finite and non-negative"
    );

    let sigma_resid_min = cfg.min_sigma_resid.max(RESID_SIGMA_MIN);
    let var_resid_min = sigma_resid_min * sigma_resid_min;

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    let fit_lo: Vec<f64> = fit_indices.iter().map(|&i| lo[i]).collect();
    let fit_hi: Vec<f64> = fit_indices.iter().map(|&i| hi[i]).collect();
    let (mu0, ls0, has_lower, has_upper) = init_bounds_stats(&fit_lo, &fit_hi);

    let p_fix = fit_indices.first().map_or_else(
        || x_fixed.first().map_or(0, Vec::len),
        |&i| x_fixed[i].len(),
    );
    for &i in &fit_indices {
        assert_eq!(
            x_fixed[i].len(),
            p_fix,
            "x_fixed rows on fit_mask must share equal width"
        );
        assert!(
            x_fixed[i].iter().all(|v| v.is_finite()),
            "x_fixed values on fit_mask must be finite"
        );
    }

    if fit_indices.is_empty() || !has_lower || !has_upper {
        let mut beta = vec![0.0; p_fix];
        if p_fix > 0 {
            beta[0] = mu0;
        }
        return CrossedReTobitModel {
            beta,
            site_levels: Vec::new(),
            u_site: Vec::new(),
            lineage_levels: Vec::new(),
            v_lin: Vec::new(),
            quality_levels: vec![0],
            quality_counts: vec![fit_indices.len()],
            quality_pooled: vec![true],
            sigma_site: 0.0,
            sigma_lineage: 0.0,
            site_at_boundary: false,
            lineage_at_boundary: false,
            sigma_resid: vec![1.0_f64.max(sigma_resid_min)],
            sigma_resid_pooled: 1.0_f64.max(sigma_resid_min),
            site_icc: 0.0,
            lineage_icc: 0.0,
            iters: 0,
            converged: false,
            aliasing_warning: None,
            collinear_fixed_warning: None,
        };
    }

    let m_len = fit_indices.len();
    let fit_x: Vec<&[f64]> = fit_indices.iter().map(|&i| x_fixed[i].as_slice()).collect();

    let (raw_site_levels, fit_site) = compact_active_levels(site_ids, &fit_indices);
    let (raw_lin_levels, fit_lin) = compact_active_levels(lineage_ids, &fit_indices);
    let (quality_levels, fit_qual) = compact_active_levels(quality_codes, &fit_indices);

    // Only include a random-effect block when at least 2 distinct levels exist
    // on fit_mask (1 level is fully confounded with the intercept).
    let (site_levels, n_sites) = if raw_site_levels.len() >= 2 {
        let len = raw_site_levels.len();
        (raw_site_levels, len)
    } else {
        (Vec::new(), 0)
    };
    let (lineage_levels, n_lins) = if raw_lin_levels.len() >= 2 {
        let len = raw_lin_levels.len();
        (raw_lin_levels, len)
    } else {
        (Vec::new(), 0)
    };
    let n_quals = quality_levels.len();

    let mut site_counts = vec![0usize; n_sites];
    if n_sites > 0 {
        for &s in &fit_site {
            site_counts[s] += 1;
        }
    }
    let mut lin_counts = vec![0usize; n_lins];
    if n_lins > 0 {
        for &l in &fit_lin {
            lin_counts[l] += 1;
        }
    }

    let mut qual_counts = vec![0usize; n_quals];
    let mut qual_uncensored = vec![0usize; n_quals];
    for k in 0..m_len {
        let q = fit_qual[k];
        qual_counts[q] += 1;
        if fit_lo[k].is_finite() && fit_hi[k].is_finite() {
            qual_uncensored[q] += 1;
        }
    }
    let quality_pooled: Vec<bool> = qual_counts
        .iter()
        .zip(&qual_uncensored)
        .map(|(&cnt, &unc)| cnt < cfg.min_quality_count || unc < MIN_QUALITY_UNCENSORED)
        .collect();
    let n_unpooled = quality_pooled.iter().filter(|&&pooled| !pooled).count();

    let aliasing_warning = detect_site_lineage_aliasing(&fit_site, &fit_lin, n_sites, n_lins);
    let has_intercept_col0 = p_fix > 0 && fit_x.iter().all(|row| (row[0] - 1.0).abs() <= 1e-12);
    let (mut fixed_ridges, collinear_infos, mut collinear_fixed_warning) =
        build_fixed_ridges_and_collinearity_warning(
            &fit_x,
            &fit_site,
            &fit_lin,
            &site_counts,
            &lin_counts,
            has_intercept_col0,
            cfg,
        );

    let n_censored = fit_lo
        .iter()
        .zip(&fit_hi)
        .filter(|&(&l, &h)| !l.is_finite() || !h.is_finite())
        .count();
    let censor_frac = n_censored as f64 / m_len.max(1) as f64;
    let censor_excess = if cfg.censoring_adaptive_reg
        && cfg.censoring_reg_strength > 0.0
        && censor_frac > cfg.censoring_reg_threshold
    {
        ((censor_frac - cfg.censoring_reg_threshold) / (1.0 - cfg.censoring_reg_threshold))
            .clamp(0.0, 1.0)
    } else {
        0.0
    };
    let censor_ramp = if censor_excess > 0.0 {
        cfg.censoring_reg_strength * (0.25 * censor_excess + 0.75 * censor_excess * censor_excess)
    } else {
        0.0
    };
    let intercept_anchor = if has_intercept_col0 && censor_ramp > 0.0 {
        fixed_ridges[0] = fixed_ridges[0].max(m_len as f64 * 0.12 * censor_ramp);
        Some(mu0)
    } else {
        None
    };
    if censor_ramp > 0.0 {
        let slope_extra_ridge = m_len as f64 * 0.04 * censor_ramp;
        for ridge in fixed_ridges
            .iter_mut()
            .skip(usize::from(has_intercept_col0))
        {
            *ridge = ridge.max(slope_extra_ridge);
        }
    }
    let site_extra_ridge = if n_sites > 0 && censor_ramp > 0.0 {
        (m_len as f64 / n_sites as f64).max(1.0) * 0.30 * censor_ramp
    } else {
        0.0
    };
    let center_intercept = has_intercept_col0
        && (cfg.unpenalized_intercept || cfg.fixed_ridge == 0.0)
        && intercept_anchor.is_none();

    let off_u = p_fix;
    let off_v = p_fix + n_sites;
    let d = off_v + n_lins;

    if d == 0 {
        let init_sigma = ls0.exp().clamp(sigma_resid_min, RESID_SIGMA_MAX);
        return CrossedReTobitModel {
            beta: Vec::new(),
            site_levels,
            u_site: Vec::new(),
            lineage_levels,
            v_lin: Vec::new(),
            quality_levels,
            quality_counts: qual_counts,
            quality_pooled,
            sigma_site: 0.0,
            sigma_lineage: 0.0,
            site_at_boundary: false,
            lineage_at_boundary: false,
            sigma_resid: vec![init_sigma; n_quals],
            sigma_resid_pooled: init_sigma,
            site_icc: 0.0,
            lineage_icc: 0.0,
            iters: 0,
            converged: false,
            aliasing_warning,
            collinear_fixed_warning,
        };
    }

    // Initial state & adaptive opposite-sign RE cancellation guard.
    // Under the default `collinear_ridge = false`, run EM once with base
    // `fixed_ridges`; if any collinear column splits into opposite-sign
    // canceling offsets with its group random effect, regularize only those
    // canceling columns and refit (preserving non-canceling single-lineage
    // causal genes intact).
    const MAX_CANCEL_REFITS: usize = 2;
    const CANCEL_FRAC_THRESH: f64 = 0.35;
    const CANCEL_MIN_ABS: f64 = 0.25;

    let init_var = (ls0.exp()).powi(2).max(0.25);
    let init_res_var = (0.5 * init_var).clamp(var_resid_min.max(0.1), RESID_VAR_MAX);
    let mut theta_prev_cent = vec![0.0; d];
    let mut s2_site = 0.0_f64;
    let mut s2_lin = 0.0_f64;
    let mut s2_res = vec![init_res_var; n_quals];
    let mut iters = 0usize;
    let mut converged = false;
    let nu0 = cfg.min_quality_count as f64;
    let mut cancel_regularized = vec![false; collinear_infos.len()];
    let mut cancel_fracs = vec![0.0_f64; collinear_infos.len()];

    let mut m_vec = vec![0.0; m_len];
    let mut v_vec = vec![0.0; m_len];
    let mut w_comp = vec![0.0; m_len];
    let mut w_obs = vec![0.0; m_len];
    let mut eta_cur = vec![0.0; m_len];

    for _refit_round in 0..=MAX_CANCEL_REFITS {
        let mut theta_raw = vec![0.0; d];
        if p_fix > 0 {
            theta_raw[0] = mu0;
        }
        theta_prev_cent = theta_raw.clone();
        s2_site = if n_sites > 0 {
            (0.25 * init_var).clamp(0.05, RE_VAR_MAX)
        } else {
            0.0
        };
        s2_lin = if n_lins > 0 {
            (0.25 * init_var).clamp(0.05, RE_VAR_MAX)
        } else {
            0.0
        };
        s2_res.fill(init_res_var);

        let mut ds_state = VarDampState::new();
        let mut dl_state = VarDampState::new();
        let mut dr_states: Vec<VarDampState> = (0..n_quals).map(|_| VarDampState::new()).collect();
        let mut prev_ll: Option<f64> = None;

        iters = 0;
        converged = false;

        for iter in 1..=cfg.max_iters {
            iters = iter;

            // 1. E-step: truncated normal conditional moments strictly on fit_mask.
            for k in 0..m_len {
                let mut ek = dot(fit_x[k], &theta_raw[..p_fix]);
                if n_sites > 0 {
                    ek += theta_raw[off_u + fit_site[k]];
                }
                if n_lins > 0 {
                    ek += theta_raw[off_v + fit_lin[k]];
                }
                eta_cur[k] = ek;
                let s2q = s2_res[fit_qual[k]];
                let (mk, vk) = truncated_normal_moments(fit_lo[k], fit_hi[k], ek, s2q.sqrt());
                m_vec[k] = mk;
                v_vec[k] = vk;
                w_comp[k] = 1.0 / s2q;
                w_obs[k] = ((1.0 - vk / s2q).max(1e-4)) / s2q;
            }

            // 2. Safeguarded Newton step on the concave penalized conditional
            // log-likelihood using Louis' observed Hessian H_obs (with EM fallback).
            let h_obs_cur = accumulate_precision(
                &fit_x,
                &fit_site,
                &fit_lin,
                &w_obs,
                &fixed_ridges,
                n_sites,
                n_lins,
                s2_site,
                site_extra_ridge,
                s2_lin,
            );
            let l_obs_cur = cholesky_with_jitter(&h_obs_cur, d);
            let mut grad = vec![0.0; d];
            for k in 0..m_len {
                let r = w_comp[k] * (m_vec[k] - eta_cur[k]);
                let xk = fit_x[k];
                for a in 0..p_fix {
                    grad[a] += r * xk[a];
                }
                if n_sites > 0 {
                    grad[off_u + fit_site[k]] += r;
                }
                if n_lins > 0 {
                    grad[off_v + fit_lin[k]] += r;
                }
            }
            for (j, &ridge) in fixed_ridges.iter().enumerate() {
                if ridge > 0.0 {
                    let target = if j == 0 {
                        intercept_anchor.unwrap_or(0.0)
                    } else {
                        0.0
                    };
                    grad[j] -= ridge * (theta_raw[j] - target);
                }
            }
            if n_sites > 0 {
                let inv_s2_site = 1.0 / s2_site + site_extra_ridge;
                for s in 0..n_sites {
                    let idx = off_u + s;
                    grad[idx] -= theta_raw[idx] * inv_s2_site;
                }
            }
            if n_lins > 0 {
                let inv_s2_lin = 1.0 / s2_lin;
                for l in 0..n_lins {
                    let idx = off_v + l;
                    grad[idx] -= theta_raw[idx] * inv_s2_lin;
                }
            }

            let step_dir = cholesky_solve(&l_obs_cur, &grad, d);
            let mut theta_new_raw: Option<Vec<f64>> = None;
            if step_dir.iter().all(|v| v.is_finite()) {
                let j_cur = penalized_conditional_ll(
                    &fit_x,
                    &fit_lo,
                    &fit_hi,
                    &fit_site,
                    &fit_lin,
                    &fit_qual,
                    &theta_raw,
                    &fixed_ridges,
                    intercept_anchor,
                    n_sites,
                    n_lins,
                    s2_site,
                    site_extra_ridge,
                    s2_lin,
                    &s2_res,
                );
                let mut alpha = 1.0;
                let mut cand = vec![0.0; d];
                for _ in 0..12 {
                    for i in 0..d {
                        cand[i] = theta_raw[i] + alpha * step_dir[i];
                    }
                    if cand.iter().all(|v| v.is_finite()) {
                        let j_cand = penalized_conditional_ll(
                            &fit_x,
                            &fit_lo,
                            &fit_hi,
                            &fit_site,
                            &fit_lin,
                            &fit_qual,
                            &cand,
                            &fixed_ridges,
                            intercept_anchor,
                            n_sites,
                            n_lins,
                            s2_site,
                            site_extra_ridge,
                            s2_lin,
                            &s2_res,
                        );
                        if j_cand.is_finite() && j_cand >= j_cur - 1e-10 {
                            theta_new_raw = Some(cand);
                            break;
                        }
                    }
                    alpha *= 0.5;
                }
            }
            let theta_new_raw = theta_new_raw.unwrap_or_else(|| {
                let h_comp = accumulate_precision(
                    &fit_x,
                    &fit_site,
                    &fit_lin,
                    &w_comp,
                    &fixed_ridges,
                    n_sites,
                    n_lins,
                    s2_site,
                    site_extra_ridge,
                    s2_lin,
                );
                let mut rhs = vec![0.0; d];
                for k in 0..m_len {
                    let wm = w_comp[k] * m_vec[k];
                    let xk = fit_x[k];
                    for a in 0..p_fix {
                        rhs[a] += wm * xk[a];
                    }
                    if n_sites > 0 {
                        rhs[off_u + fit_site[k]] += wm;
                    }
                    if n_lins > 0 {
                        rhs[off_v + fit_lin[k]] += wm;
                    }
                }
                if let Some(target) = intercept_anchor
                    && p_fix > 0
                    && fixed_ridges[0] > 0.0
                {
                    rhs[0] += fixed_ridges[0] * target;
                }
                let l_comp = cholesky_with_jitter(&h_comp, d);
                cholesky_solve(&l_comp, &rhs, d)
            });

            // 3. Re-evaluate conditional moments and Louis observed information inverse
            // at the updated mode `theta_new_raw`.
            for k in 0..m_len {
                let mut ek = dot(fit_x[k], &theta_new_raw[..p_fix]);
                if n_sites > 0 {
                    ek += theta_new_raw[off_u + fit_site[k]];
                }
                if n_lins > 0 {
                    ek += theta_new_raw[off_v + fit_lin[k]];
                }
                eta_cur[k] = ek;
                let s2q = s2_res[fit_qual[k]];
                let (mk, vk) = truncated_normal_moments(fit_lo[k], fit_hi[k], ek, s2q.sqrt());
                m_vec[k] = mk;
                v_vec[k] = vk;
                w_obs[k] = ((1.0 - vk / s2q).max(1e-4)) / s2q;
            }
            let h_obs = accumulate_precision(
                &fit_x,
                &fit_site,
                &fit_lin,
                &w_obs,
                &fixed_ridges,
                n_sites,
                n_lins,
                s2_site,
                site_extra_ridge,
                s2_lin,
            );
            let l_obs = cholesky_with_jitter(&h_obs, d);
            let sigma_obs = cholesky_inverse(&l_obs, d);

            // 4. Variance component updates (Harville effective-DF fixed-point +
            // Empirical Bayes quality-stratum pooling/shrinkage + log-space damping).
            let s2_site_raw = if n_sites > 0 {
                let mut u_sq = 0.0;
                let mut tr_uu = 0.0;
                for s in 0..n_sites {
                    let idx = off_u + s;
                    let us = theta_new_raw[idx];
                    u_sq += us * us;
                    tr_uu += sigma_obs[idx * d + idx];
                }
                let s2_site_eff = 1.0 / (1.0 / s2_site + site_extra_ridge);
                harville_re_var(u_sq, tr_uu, n_sites, s2_site_eff)
            } else {
                0.0
            };

            let s2_lin_raw = if n_lins > 0 {
                let mut v_sq = 0.0;
                let mut tr_vv = 0.0;
                for l in 0..n_lins {
                    let idx = off_v + l;
                    let vl = theta_new_raw[idx];
                    v_sq += vl * vl;
                    tr_vv += sigma_obs[idx * d + idx];
                }
                harville_re_var(v_sq, tr_vv, n_lins, s2_lin)
            } else {
                0.0
            };

            let mut res_em_acc = vec![0.0; n_quals];
            let mut res_num_acc = vec![0.0; n_quals];
            let mut res_df_acc = vec![0.0; n_quals];
            for k in 0..m_len {
                let xk = fit_x[k];
                let s_idx = if n_sites > 0 {
                    Some(off_u + fit_site[k])
                } else {
                    None
                };
                let l_idx = if n_lins > 0 {
                    Some(off_v + fit_lin[k])
                } else {
                    None
                };

                // Compute a_k^T Sigma_obs a_k exploiting sparse one-hot Z_site, Z_lin.
                let mut quad = 0.0;
                for a in 0..p_fix {
                    let xka = xk[a];
                    if xka == 0.0 {
                        continue;
                    }
                    let row_a = a * d;
                    quad += xka * xka * sigma_obs[row_a + a];
                    for b in (a + 1)..p_fix {
                        let xkb = xk[b];
                        if xkb != 0.0 {
                            quad += 2.0 * xka * xkb * sigma_obs[row_a + b];
                        }
                    }
                    if let Some(su) = s_idx {
                        quad += 2.0 * xka * sigma_obs[row_a + su];
                    }
                    if let Some(lv) = l_idx {
                        quad += 2.0 * xka * sigma_obs[row_a + lv];
                    }
                }
                if let Some(su) = s_idx {
                    quad += sigma_obs[su * d + su];
                }
                if let Some(lv) = l_idx {
                    quad += sigma_obs[lv * d + lv];
                }
                if let (Some(su), Some(lv)) = (s_idx, l_idx) {
                    quad += 2.0 * sigma_obs[su * d + lv];
                }
                let q = fit_qual[k];
                let diff = m_vec[k] - eta_cur[k];
                let dq = diff * diff + quad.max(0.0);
                res_em_acc[q] += dq + v_vec[k];
                res_num_acc[q] += dq;
                res_df_acc[q] += (1.0 - v_vec[k] / s2_res[q]).max(0.0);
            }

            let mut oscillating = false;
            let (s2_site_new, ds_raw) = if n_sites > 0 {
                let (nv, d_raw, osc) =
                    ds_state.update(s2_site, s2_site_raw, RE_VAR_MIN, RE_VAR_MAX, cfg.tol);
                oscillating |= osc;
                (nv, d_raw)
            } else {
                (0.0, 0.0)
            };
            let (s2_lin_new, dl_raw) = if n_lins > 0 {
                let (nv, d_raw, osc) =
                    dl_state.update(s2_lin, s2_lin_raw, RE_VAR_MIN, RE_VAR_MAX, cfg.tol);
                oscillating |= osc;
                (nv, d_raw)
            } else {
                (0.0, 0.0)
            };

            let s2_res_new = if n_unpooled == 0 {
                let old_pooled: f64 = qual_counts
                    .iter()
                    .zip(&s2_res)
                    .map(|(&c, &v)| c as f64 * v)
                    .sum::<f64>()
                    / m_len as f64;
                let tot_em = res_em_acc.iter().sum::<f64>() / m_len as f64;
                let tot_df: f64 = res_df_acc.iter().sum();
                let s2_pooled_raw = if tot_df > 1e-6 {
                    let s2_p_h = res_num_acc.iter().sum::<f64>() / tot_df;
                    if (s2_p_h - old_pooled) * (tot_em - old_pooled) >= 0.0 {
                        s2_p_h
                    } else {
                        tot_em
                    }
                } else {
                    tot_em
                };
                let s2_pooled = s2_pooled_raw.clamp(var_resid_min, RESID_VAR_MAX);
                let (nv, _, osc) = dr_states[0].update(
                    s2_res[0],
                    s2_pooled,
                    var_resid_min,
                    RESID_VAR_MAX,
                    cfg.tol,
                );
                oscillating |= osc;
                vec![nv; n_quals]
            } else {
                // Compute the empirical-Bayes shrinkage target strictly from
                // well-supported (unpooled) strata so singleton or tiny censored
                // outlier strata cannot distort the pooled variance estimate.
                let mut unpooled_n = 0.0;
                let mut pooled_sum = 0.0;
                for q in 0..n_quals {
                    if quality_pooled[q] {
                        continue;
                    }
                    let nq = qual_counts[q] as f64;
                    let vq_em_own = res_em_acc[q] / nq;
                    let vq_own = if res_df_acc[q] > 1e-6 {
                        let vq_h_own = res_num_acc[q] / res_df_acc[q];
                        if (vq_h_own - s2_res[q]) * (vq_em_own - s2_res[q]) >= 0.0 {
                            vq_h_own
                        } else {
                            vq_em_own
                        }
                    } else {
                        vq_em_own
                    };
                    pooled_sum += nq * vq_own;
                    unpooled_n += nq;
                }
                let s2_pooled = (pooled_sum / unpooled_n).clamp(var_resid_min, RESID_VAR_MAX);

                let mut out = vec![0.0; n_quals];
                let mut weighted_unpooled_new = 0.0;
                for q in 0..n_quals {
                    if quality_pooled[q] {
                        continue;
                    }
                    let vq_em = (res_em_acc[q] + nu0 * s2_pooled) / (qual_counts[q] as f64 + nu0);
                    let vq = if res_df_acc[q] > 1e-6 {
                        let vq_h = (res_num_acc[q] + nu0 * s2_pooled) / (res_df_acc[q] + nu0);
                        if (vq_h - s2_res[q]) * (vq_em - s2_res[q]) >= 0.0 {
                            vq_h
                        } else {
                            vq_em
                        }
                    } else {
                        vq_em
                    };
                    let raw_q = vq.clamp(var_resid_min, RESID_VAR_MAX);
                    let (nv, _, osc) = dr_states[q].update(
                        s2_res[q],
                        raw_q,
                        var_resid_min,
                        RESID_VAR_MAX,
                        cfg.tol,
                    );
                    oscillating |= osc;
                    out[q] = nv;
                    weighted_unpooled_new += qual_counts[q] as f64 * nv;
                }
                let s2_pooled_new =
                    (weighted_unpooled_new / unpooled_n).clamp(var_resid_min, RESID_VAR_MAX);
                for q in 0..n_quals {
                    if quality_pooled[q] {
                        out[q] = s2_pooled_new;
                    }
                }
                out
            };

            // 5. Center u_site and v_lin to unweighted group mean 0 into beta[0].
            let theta_new_cent = center_theta_into_intercept(
                &theta_new_raw,
                p_fix,
                n_sites,
                n_lins,
                center_intercept,
            );

            // 6. Convergence check: parameter step, Laplace marginal log-likelihood,
            // non-oscillating variance components, and no slow boundary crawl.
            let mut max_diff = 0.0_f64;
            for (&a, &b) in theta_new_cent[..p_fix]
                .iter()
                .zip(&theta_prev_cent[..p_fix])
            {
                max_diff = max_diff.max((a - b).abs());
            }
            if n_sites > 0 {
                max_diff = max_diff.max((s2_site_new.sqrt() - s2_site.sqrt()).abs());
            }
            if n_lins > 0 {
                max_diff = max_diff.max((s2_lin_new.sqrt() - s2_lin.sqrt()).abs());
            }
            for (&a, &b) in s2_res_new.iter().zip(&s2_res) {
                max_diff = max_diff.max((a.sqrt() - b.sqrt()).abs());
            }

            let rel_var_moving =
                (n_sites > 0 && s2_site_new > 2.0 * RE_VAR_MIN && ds_raw.abs() > 0.02)
                    || (n_lins > 0 && s2_lin_new > 2.0 * RE_VAR_MIN && dl_raw.abs() > 0.02);

            let mut cur_ll = penalized_conditional_ll(
                &fit_x,
                &fit_lo,
                &fit_hi,
                &fit_site,
                &fit_lin,
                &fit_qual,
                &theta_new_raw,
                &fixed_ridges,
                intercept_anchor,
                n_sites,
                n_lins,
                s2_site_new,
                site_extra_ridge,
                s2_lin_new,
                &s2_res_new,
            );
            if n_sites > 0 {
                if site_extra_ridge > 0.0 {
                    cur_ll += 0.5 * n_sites as f64 * (1.0 / s2_site_new + site_extra_ridge).ln();
                } else {
                    cur_ll -= 0.5 * n_sites as f64 * s2_site_new.ln();
                }
            }
            if n_lins > 0 {
                cur_ll -= 0.5 * n_lins as f64 * s2_lin_new.ln();
            }
            for i in 0..d {
                cur_ll -= l_obs[i * d + i].max(1e-15).ln();
            }
            let ll_ok = prev_ll.is_some_and(|prev| {
                prev.is_finite()
                    && cur_ll.is_finite()
                    && (cur_ll - prev).abs() < cfg.ll_tol * (1.0 + prev.abs())
            });

            theta_raw = theta_new_raw;
            theta_prev_cent = theta_new_cent;
            s2_site = s2_site_new;
            s2_lin = s2_lin_new;
            s2_res = s2_res_new;
            prev_ll = Some(cur_ll);

            if iter >= 2 && max_diff < cfg.tol && ll_ok && !oscillating && !rel_var_moving {
                converged = true;
                break;
            }
        }

        if cfg.collinear_ridge || collinear_infos.is_empty() || cfg.max_iters < 2 {
            break;
        }
        let mut newly_flagged = false;
        for (idx, info) in collinear_infos.iter().enumerate() {
            if cancel_regularized[idx] || info.denom <= 1e-12 {
                continue;
            }
            let beta_j = theta_prev_cent[info.col];
            let (w_grp, grp_counts): (&[f64], &[usize]) = if info.group_is_lineage {
                (&theta_prev_cent[off_v..d], &lin_counts)
            } else {
                (&theta_prev_cent[off_u..off_v], &site_counts)
            };
            let numer: f64 = info
                .centered_group_means
                .iter()
                .zip(w_grp)
                .zip(grp_counts)
                .map(|((&cm, &wg), &cnt)| cnt as f64 * cm * wg)
                .sum();
            let p_j = numer / info.denom;
            if beta_j.is_finite()
                && p_j.is_finite()
                && beta_j * p_j < 0.0
                && beta_j.abs() >= CANCEL_MIN_ABS
                && p_j.abs() >= CANCEL_MIN_ABS
            {
                let cancel_frac = (-p_j) / beta_j;
                if cancel_frac >= CANCEL_FRAC_THRESH {
                    fixed_ridges[info.col] = fixed_ridges[info.col].max(info.extra_ridge);
                    cancel_regularized[idx] = true;
                    cancel_fracs[idx] = cancel_frac;
                    newly_flagged = true;
                }
            }
        }
        if !newly_flagged {
            break;
        }
    }

    if !cfg.collinear_ridge && !collinear_infos.is_empty() {
        let any_canceled = cancel_regularized.iter().any(|&c| c);
        let desc: Vec<String> = collinear_infos
            .iter()
            .enumerate()
            .map(|(idx, info)| {
                let kind = if info.group_is_lineage {
                    "lineage"
                } else {
                    "site"
                };
                if cancel_regularized[idx] {
                    format!(
                        "col[{}]({} R^2={:.3}, cancel={:.2})",
                        info.col, kind, info.r2_max, cancel_fracs[idx]
                    )
                } else {
                    format!("col[{}]({} R^2={:.3})", info.col, kind, info.r2_max)
                }
            })
            .collect();
        let action = if any_canceled {
            "regularized (opposite-sign RE cancellation)"
        } else {
            "detected (no RE cancellation)"
        };
        collinear_fixed_warning = Some(format!(
            "near-collinear fixed-effect columns {action} on fit_mask: {}",
            desc.join(", ")
        ));
    }

    let sigma_site = s2_site.sqrt();
    let sigma_lineage = s2_lin.sqrt();
    let re_sd_boundary = RE_VAR_MIN.sqrt() * RE_SD_BOUNDARY_MULT;
    let site_at_boundary = n_sites > 0 && sigma_site <= re_sd_boundary;
    let lineage_at_boundary = n_lins > 0 && sigma_lineage <= re_sd_boundary;
    let sigma_resid: Vec<f64> = s2_res.iter().copied().map(f64::sqrt).collect();
    let s2_res_pooled: f64 = qual_counts
        .iter()
        .zip(&s2_res)
        .map(|(&c, &v)| c as f64 * v)
        .sum::<f64>()
        / m_len as f64;
    let pooled_sd = s2_res_pooled.sqrt();
    let sigma_resid_pooled = pooled_sd.clamp(sigma_resid_min, RESID_SIGMA_MAX);
    let total_var = s2_site + s2_lin + s2_res_pooled;
    let (site_icc, lineage_icc) = if total_var > 0.0 {
        (s2_site / total_var, s2_lin / total_var)
    } else {
        (0.0, 0.0)
    };

    CrossedReTobitModel {
        beta: theta_prev_cent[..p_fix].to_vec(),
        site_levels,
        u_site: theta_prev_cent[off_u..off_v].to_vec(),
        lineage_levels,
        v_lin: theta_prev_cent[off_v..d].to_vec(),
        quality_levels,
        quality_counts: qual_counts,
        quality_pooled,
        sigma_site,
        sigma_lineage,
        site_at_boundary,
        lineage_at_boundary,
        sigma_resid,
        sigma_resid_pooled,
        site_icc,
        lineage_icc,
        iters,
        converged,
        aliasing_warning,
        collinear_fixed_warning,
    }
}

// ============================================================================
// LOSO Post-Hoc Calibration Suite (`TobitCalibration`, `fit_loso_calibration`)
// ============================================================================

/// Configuration for leave-one-site-out (LOSO) post-hoc Tobit calibration:
/// censoring-adaptive crossed-RE fitting, damped affine point recalibration
/// with training plate-range clamping, finite-sample conformal predictive
/// intervals (`q80`, `q90`), and optional monotone Platt S/R probability &
/// balanced-accuracy threshold calibration.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct CalibrationConfig {
    /// Crossed-RE Tobit configuration used for both the full training fit and
    /// each internal LOSO fold fit. Defaults to [`CrossedReConfig::calibrated`].
    pub re_config: CrossedReConfig,
    /// Lower bound on damped affine point recalibration slope `a`. Default `0.50`.
    pub slope_min: f64,
    /// Upper bound on damped affine point recalibration slope `a`. Default `1.50`.
    pub slope_max: f64,
    /// Quadratic ridge damping pulling `(a, b)` smoothly toward identity
    /// `(1.0, 0.0)` in censored least-squares recalibration. Default `10.0`.
    pub affine_ridge: f64,
    /// Minimum effective scale floor `sigma_eff` (`>= 0.50` default) used to
    /// normalize conformal interval-conformity scores and emit predictive bands.
    pub min_sigma_eff: f64,
    /// Margin (in log2 dilutions) outside observed finite training bounds
    /// `[obs_min, obs_max]` defining `[plate_lo, plate_hi]`. Default `0.50`.
    pub plate_range_margin: f64,
    /// Optional continuous log2 clinical breakpoint (`e.g. r_above + 0.5`).
    /// When `Some(bp)`, fits monotone Platt S/R probabilities and optimal
    /// balanced-accuracy threshold strictly on training LOSO predictions.
    pub breakpoint_log2: Option<f64>,
    /// L2 regularization on centered Platt slope `w` (and `0.01 * platt_ridge`
    /// on centered intercept). Default `1e-2`.
    pub platt_ridge: f64,
    /// Maximum number of site-disjoint LOSO folds executed during calibration.
    /// When active training sites `<= max_loso_folds`, exact leave-one-site-out
    /// is performed. Default `12`.
    pub max_loso_folds: usize,
}

impl Default for CalibrationConfig {
    fn default() -> Self {
        Self {
            re_config: CrossedReConfig::calibrated(),
            slope_min: DEFAULT_CALIBRATION_SLOPE_MIN,
            slope_max: DEFAULT_CALIBRATION_SLOPE_MAX,
            affine_ridge: 10.0,
            min_sigma_eff: CALIBRATED_MIN_SIGMA_RESID,
            plate_range_margin: 0.50,
            breakpoint_log2: None,
            platt_ridge: 1e-2,
            max_loso_folds: 12,
        }
    }
}

/// Monotone Platt logistic S/R probability calibration
/// (`p_R = sigmoid(slope * y_cal + intercept)`, `slope >= 0.0`) and
/// balanced-accuracy optimal decision cutoff `threshold_p`, fitted strictly on
/// training LOSO out-of-site predictions.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlattCalibration {
    pub breakpoint_log2: f64,
    pub slope: f64,
    pub intercept: f64,
    pub threshold_p: f64,
    pub n_decided: usize,
    pub oof_brier: f64,
    pub oof_ece: f64,
    pub oof_balanced_accuracy: f64,
}

impl PlattCalibration {
    /// Calibrated probability of resistance `P(R) = sigmoid(slope * y_cal + intercept)`.
    #[inline]
    pub fn predict_prob(&self, y_cal: f64) -> f64 {
        sigmoid_stable(self.slope * y_cal + self.intercept)
    }

    /// Calibrated binary resistance call (`predict_prob(y_cal) >= threshold_p`).
    #[inline]
    pub fn predict_call(&self, y_cal: f64) -> bool {
        self.predict_prob(y_cal) >= self.threshold_p
    }
}

/// Training-only LOSO post-hoc calibration artifact for a Tobit MIC model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TobitCalibration {
    pub slope: f64,
    pub intercept: f64,
    pub plate_lo: f64,
    pub plate_hi: f64,
    pub min_sigma_eff: f64,
    pub sigma_eff: f64,
    pub q80: f64,
    pub q90: f64,
    pub n_oof: usize,
    pub n_folds: usize,
    pub train_censoring_fraction: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub platt: Option<PlattCalibration>,
}

impl TobitCalibration {
    /// Applies affine point recalibration and training plate-range clamping to
    /// a raw population prediction `mu_raw`.
    #[inline]
    pub fn recalibrate_point(&self, mu_raw: f64) -> f64 {
        (self.slope * mu_raw + self.intercept).clamp(self.plate_lo, self.plate_hi)
    }

    /// Applies full post-hoc calibration (point recalibration + clamping,
    /// 80%/90% conformal predictive intervals, and optional monotone Platt S/R
    /// probability & binary call) to `(mu_raw, sigma_raw)`.
    ///
    /// Platt S/R probabilities are evaluated on the unclamped affine score
    /// `slope * mu_raw + intercept` so plate-boundary clamping of `y_cal`
    /// never creates flat ties that collapse binary S/R ranking AUC.
    pub fn apply(&self, mu_raw: f64, sigma_raw: f64) -> CalibratedPrediction {
        let y_lin = self.slope * mu_raw + self.intercept;
        let y_cal = y_lin.clamp(self.plate_lo, self.plate_hi);
        let sigma_eff = if sigma_raw.is_finite() && sigma_raw > 0.0 {
            sigma_raw.max(self.min_sigma_eff)
        } else {
            self.sigma_eff.max(self.min_sigma_eff)
        };
        let half80 = self.q80 * sigma_eff;
        let half90 = self.q90 * sigma_eff;
        let (prob_r, call_r) = match &self.platt {
            Some(platt) => {
                let p = platt.predict_prob(y_lin);
                (Some(p), Some(p >= platt.threshold_p))
            }
            None => (None, None),
        };
        CalibratedPrediction {
            mu_raw,
            y_cal,
            y_unclamped: Some(y_lin),
            sigma_eff,
            lo80: y_cal - half80,
            hi80: y_cal + half80,
            lo90: y_cal - half90,
            hi90: y_cal + half90,
            prob_r,
            call_r,
        }
    }

    /// Opt-in L1-optimal truncated conditional median point recalibration inside
    /// `[self.plate_lo, self.plate_hi]`, avoiding hard boundary pinning while
    /// leaving default [`Self::recalibrate_point`] unchanged.
    #[inline]
    pub fn recalibrate_point_truncated_median(&self, mu_raw: f64, sigma_raw: f64) -> f64 {
        let y_lin = self.slope * mu_raw + self.intercept;
        let sigma_eff = if sigma_raw.is_finite() && sigma_raw > 0.0 {
            sigma_raw.max(self.min_sigma_eff)
        } else {
            self.sigma_eff.max(self.min_sigma_eff)
        };
        truncated_normal_median(self.plate_lo, self.plate_hi, y_lin, sigma_eff)
    }

    /// Opt-in post-hoc calibration variant using [`truncated_normal_median`] for
    /// the on-scale point estimate `y_cal` inside `[plate_lo, plate_hi]`, while
    /// preserving unclamped `y_unclamped = Some(slope * mu_raw + intercept)`,
    /// `sigma_eff`, conformal predictive bands, and unclamped Platt S/R
    /// probabilities & calls.
    pub fn apply_truncated_median(&self, mu_raw: f64, sigma_raw: f64) -> CalibratedPrediction {
        let y_lin = self.slope * mu_raw + self.intercept;
        let sigma_eff = if sigma_raw.is_finite() && sigma_raw > 0.0 {
            sigma_raw.max(self.min_sigma_eff)
        } else {
            self.sigma_eff.max(self.min_sigma_eff)
        };
        let y_cal = truncated_normal_median(self.plate_lo, self.plate_hi, y_lin, sigma_eff);
        let half80 = self.q80 * sigma_eff;
        let half90 = self.q90 * sigma_eff;
        let (prob_r, call_r) = match &self.platt {
            Some(platt) => {
                let p = platt.predict_prob(y_lin);
                (Some(p), Some(p >= platt.threshold_p))
            }
            None => (None, None),
        };
        CalibratedPrediction {
            mu_raw,
            y_cal,
            y_unclamped: Some(y_lin),
            sigma_eff,
            lo80: y_lin - half80,
            hi80: y_lin + half80,
            lo90: y_lin - half90,
            hi90: y_lin + half90,
            prob_r,
            call_r,
        }
    }

    /// Opt-in `v17.2` point recalibration using [`tobit_prob_gated_point_prediction`]
    /// on `[self.plate_lo, self.plate_hi]`:
    /// - `tau >= 1.0` matches default [`Self::recalibrate_point`] (`hard_plate_clamp`).
    /// - `tau <= 0.0` matches [`Self::recalibrate_point_truncated_median`].
    #[inline]
    pub fn recalibrate_point_prob_gated(&self, mu_raw: f64, sigma_raw: f64, tau: f64) -> f64 {
        let y_lin = self.slope * mu_raw + self.intercept;
        let sigma_eff = if sigma_raw.is_finite() && sigma_raw > 0.0 {
            sigma_raw.max(self.min_sigma_eff)
        } else {
            self.sigma_eff.max(self.min_sigma_eff)
        };
        tobit_prob_gated_point_prediction(self.plate_lo, self.plate_hi, y_lin, sigma_eff, tau)
            .y_pred
    }

    /// Opt-in `v17.2` post-hoc calibration variant gating `y_cal` between
    /// default hard plate clamping and [`truncated_normal_median`] using
    /// `P(plate_lo < Y* < plate_hi | y_lin, sigma_eff) >= tau`, while preserving
    /// unclamped `y_unclamped`, `sigma_eff`, conformal bands, and Platt calls.
    pub fn apply_prob_gated(&self, mu_raw: f64, sigma_raw: f64, tau: f64) -> CalibratedPrediction {
        let y_lin = self.slope * mu_raw + self.intercept;
        let sigma_eff = if sigma_raw.is_finite() && sigma_raw > 0.0 {
            sigma_raw.max(self.min_sigma_eff)
        } else {
            self.sigma_eff.max(self.min_sigma_eff)
        };
        let y_cal =
            tobit_prob_gated_point_prediction(self.plate_lo, self.plate_hi, y_lin, sigma_eff, tau)
                .y_pred;
        let half80 = self.q80 * sigma_eff;
        let half90 = self.q90 * sigma_eff;
        let (prob_r, call_r) = match &self.platt {
            Some(platt) => {
                let p = platt.predict_prob(y_lin);
                (Some(p), Some(p >= platt.threshold_p))
            }
            None => (None, None),
        };
        CalibratedPrediction {
            mu_raw,
            y_cal,
            y_unclamped: Some(y_lin),
            sigma_eff,
            lo80: y_lin - half80,
            hi80: y_lin + half80,
            lo90: y_lin - half90,
            hi90: y_lin + half90,
            prob_r,
            call_r,
        }
    }
}

/// Calibrated point, conformal interval, and optional S/R probability
/// prediction for one isolate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CalibratedPrediction {
    pub mu_raw: f64,
    pub y_cal: f64,
    /// Unclamped affine recalibrated score `slope * mu_raw + intercept` used for
    /// order-preserving binary S/R ranking (AUC) and Platt probability scaling
    /// so plate-boundary clamping on `y_cal` never creates flat ceiling ties.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_unclamped: Option<f64>,
    pub sigma_eff: f64,
    pub lo80: f64,
    pub hi80: f64,
    pub lo90: f64,
    pub hi90: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub prob_r: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub call_r: Option<bool>,
}

/// One active feature's exact additive well contribution on a single isolate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FeatureContribution {
    pub feature_index: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    pub value: f64,
    pub weight: f64,
    pub contribution: f64,
}

/// Exact counterfactual shift from dropping one active feature on a single isolate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CounterfactualDrop {
    pub feature_index: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// Change in predicted log2(MIC) caused by removing this feature (`-contribution`).
    pub delta_mic: f64,
    /// Population log2(MIC) prediction with this feature set to zero.
    pub mu_without_feature: f64,
}

/// Verifiable per-isolate additive well breakdown for Tobit MIC predictions.
///
/// Exact additive invariants:
/// - `baseline + sum(feature_effects.contribution) == mu_population` (within `reconstruction_error`)
/// - `mu_population + lab_site_offset + lineage_offset == mu_conditional`
/// - When calibrated: `mu_population + calibration_affine_delta == y_unclamped`
///   and `y_unclamped + plate_clamp_delta == y_final`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IsolateTobitBreakdown {
    pub sample_index: usize,
    pub baseline: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub feature_effects: Vec<FeatureContribution>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub site_id: Option<usize>,
    #[serde(default)]
    pub site_seen_in_train: bool,
    pub lab_site_offset: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lab_site_offset_z: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lineage_id: Option<usize>,
    #[serde(default)]
    pub lineage_seen_in_train: bool,
    pub lineage_offset: f64,
    pub mu_population: f64,
    pub mu_conditional: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibration_affine_delta: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_unclamped: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plate_clamp_delta: Option<f64>,
    pub y_final: f64,
    pub sigma_eff: f64,
    /// Censoring-aware standardized residual `E[(Y* - y_final) / sigma_eff | lo < Y* <= hi]`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residual_z: Option<f64>,
    /// Absolute difference `|(baseline + sum(feature_effects)) - mu_population|`.
    pub reconstruction_error: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub top_counterfactual_drops: Vec<CounterfactualDrop>,
}

fn censoring_aware_residual_z(lo: f64, hi: f64, y_final: f64, sigma_eff: f64) -> Option<f64> {
    if !y_final.is_finite() || !sigma_eff.is_finite() || sigma_eff <= 0.0 {
        return None;
    }
    if lo.is_nan() || hi.is_nan() || lo > hi {
        return None;
    }
    if lo.is_infinite() && lo.is_sign_negative() && hi.is_infinite() && hi.is_sign_positive() {
        return None;
    }
    let (e_y, _) = truncated_normal_moments(lo, hi, y_final, sigma_eff);
    let z = (e_y - y_final) / sigma_eff;
    z.is_finite().then_some(z)
}

/// Builds verifiable per-isolate additive well breakdowns for a dense L2 Tobit model.
#[allow(clippy::too_many_arguments)]
pub fn explain_l2_predictions(
    model: &TobitL2Model,
    x: &[Vec<f64>],
    mu: &[f64],
    lo: &[f64],
    hi: &[f64],
    feature_names: Option<&[String]>,
    quality_codes: Option<&[usize]>,
    quality_levels: Option<&[usize]>,
    quality_sigmas: Option<&[f64]>,
) -> Vec<IsolateTobitBreakdown> {
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    let baseline = model.raw_intercept();
    let raw_beta = model.raw_beta(p);
    let mut out = Vec::with_capacity(n);

    for i in 0..n {
        let mut effects = Vec::new();
        let mut sum_eff = 0.0;
        for j in 0..p {
            let val = x[i][j];
            let w = raw_beta[j];
            let contrib = val * w;
            if contrib.abs() > 1e-12 {
                sum_eff += contrib;
                effects.push(FeatureContribution {
                    feature_index: j,
                    name: feature_names.and_then(|ns| ns.get(j).cloned()),
                    value: val,
                    weight: w,
                    contribution: contrib,
                });
            }
        }
        effects.sort_by(|a, b| {
            b.contribution
                .abs()
                .total_cmp(&a.contribution.abs())
                .then_with(|| a.feature_index.cmp(&b.feature_index))
        });

        let mu_pop = mu[i];
        let reconstruction_error = ((baseline + sum_eff) - mu_pop).abs();
        let sigma_eff = match (quality_codes, quality_levels, quality_sigmas) {
            (Some(qcs), Some(lvls), Some(sigs)) => lvls
                .binary_search(&qcs[i])
                .ok()
                .and_then(|idx| sigs.get(idx).copied())
                .unwrap_or(model.sigma),
            _ => model.sigma,
        };
        let residual_z = censoring_aware_residual_z(lo[i], hi[i], mu_pop, sigma_eff);
        let top_counterfactual_drops = effects
            .iter()
            .take(5)
            .map(|e| CounterfactualDrop {
                feature_index: e.feature_index,
                name: e.name.clone(),
                delta_mic: -e.contribution,
                mu_without_feature: mu_pop - e.contribution,
            })
            .collect();

        out.push(IsolateTobitBreakdown {
            sample_index: i,
            baseline,
            feature_effects: effects,
            site_id: None,
            site_seen_in_train: false,
            lab_site_offset: 0.0,
            lab_site_offset_z: None,
            lineage_id: None,
            lineage_seen_in_train: false,
            lineage_offset: 0.0,
            mu_population: mu_pop,
            mu_conditional: mu_pop,
            calibration_affine_delta: None,
            y_unclamped: None,
            plate_clamp_delta: None,
            y_final: mu_pop,
            sigma_eff,
            residual_z,
            reconstruction_error,
            top_counterfactual_drops,
        });
    }
    out
}

/// Builds verifiable per-isolate additive well breakdowns for a crossed random-effects
/// Tobit model (optionally paired with LOSO [`CalibratedPrediction`] outputs).
#[allow(clippy::too_many_arguments)]
pub fn explain_re_predictions(
    model: &CrossedReTobitModel,
    x_fixed: &[Vec<f64>],
    has_intercept_in_input: bool,
    mu_population: &[f64],
    site_ids: &[usize],
    lineage_ids: &[usize],
    quality_codes: &[usize],
    lo: &[f64],
    hi: &[f64],
    feature_names: Option<&[String]>,
    calibrated_predictions: Option<&[CalibratedPrediction]>,
) -> Vec<IsolateTobitBreakdown> {
    let n = x_fixed.len();
    let p_fixed = model.beta.len();
    let mut out = Vec::with_capacity(n);

    for i in 0..n {
        let row = &x_fixed[i];
        let baseline = if p_fixed > 0 {
            row[0] * model.beta[0]
        } else {
            0.0
        };
        let mut effects = Vec::new();
        let mut sum_eff = 0.0;
        for (col, (&val, &w)) in row.iter().zip(model.beta.iter()).enumerate().skip(1) {
            let contrib = val * w;
            if contrib.abs() > 1e-12 {
                sum_eff += contrib;
                let feat_idx = if has_intercept_in_input { col } else { col - 1 };
                effects.push(FeatureContribution {
                    feature_index: feat_idx,
                    name: feature_names.and_then(|ns| ns.get(feat_idx).cloned()),
                    value: val,
                    weight: w,
                    contribution: contrib,
                });
            }
        }
        effects.sort_by(|a, b| {
            b.contribution
                .abs()
                .total_cmp(&a.contribution.abs())
                .then_with(|| a.feature_index.cmp(&b.feature_index))
        });

        let site_id = site_ids[i];
        let site_seen = model.site_levels.binary_search(&site_id).is_ok();
        let lab_site_offset = model.site_effect(site_id);
        let lab_site_offset_z = if site_seen && model.sigma_site > 1e-9 {
            Some(lab_site_offset / model.sigma_site)
        } else {
            None
        };

        let lineage_id = lineage_ids[i];
        let lineage_seen = model.lineage_levels.binary_search(&lineage_id).is_ok();
        let lineage_offset = model.lineage_effect(lineage_id);

        let mu_pop = mu_population[i];
        let mu_cond = mu_pop + lab_site_offset + lineage_offset;
        let reconstruction_error = ((baseline + sum_eff) - mu_pop).abs();

        let (cal_aff_delta, y_unclamped, plate_clamp_delta, y_final, sigma_eff) =
            if let Some(cal_preds) = calibrated_predictions {
                let cp = &cal_preds[i];
                let y_lin = cp.y_unclamped.unwrap_or(cp.y_cal);
                (
                    Some(y_lin - mu_pop),
                    Some(y_lin),
                    Some(cp.y_cal - y_lin),
                    cp.y_cal,
                    cp.sigma_eff,
                )
            } else {
                (
                    None,
                    None,
                    None,
                    mu_pop,
                    model.marginal_sigma_for_quality(quality_codes[i]),
                )
            };

        let residual_z = censoring_aware_residual_z(lo[i], hi[i], y_final, sigma_eff);
        let top_counterfactual_drops = effects
            .iter()
            .take(5)
            .map(|e| CounterfactualDrop {
                feature_index: e.feature_index,
                name: e.name.clone(),
                delta_mic: -e.contribution,
                mu_without_feature: mu_pop - e.contribution,
            })
            .collect();

        out.push(IsolateTobitBreakdown {
            sample_index: i,
            baseline,
            feature_effects: effects,
            site_id: Some(site_id),
            site_seen_in_train: site_seen,
            lab_site_offset,
            lab_site_offset_z,
            lineage_id: Some(lineage_id),
            lineage_seen_in_train: lineage_seen,
            lineage_offset,
            mu_population: mu_pop,
            mu_conditional: mu_cond,
            calibration_affine_delta: cal_aff_delta,
            y_unclamped,
            plate_clamp_delta,
            y_final,
            sigma_eff,
            residual_z,
            reconstruction_error,
            top_counterfactual_drops,
        });
    }
    out
}

/// Crossed random-effects Tobit model paired with its training-only LOSO
/// [`TobitCalibration`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CalibratedTobitModel {
    pub model: CrossedReTobitModel,
    pub calibration: TobitCalibration,
}

impl CalibratedTobitModel {
    /// Produces calibrated population predictions, 80%/90% conformal intervals,
    /// and optional Platt S/R probabilities and binary calls for `x_fixed`.
    pub fn predict_calibrated(
        &self,
        x_fixed: &[Vec<f64>],
        quality_codes: Option<&[usize]>,
    ) -> Vec<CalibratedPrediction> {
        predict_calibrated(&self.model, &self.calibration, x_fixed, quality_codes)
    }
}

#[inline]
fn sigmoid_stable(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let e = z.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn softplus_stable(z: f64) -> f64 {
    if z > 0.0 {
        z + (-z).exp().ln_1p()
    } else {
        z.exp().ln_1p()
    }
}

/// Finite-sample conformal quantile `ceil((n + 1) * level)` over non-negative
/// interval-conformity scores, falling back to Gaussian z-quantiles when empty.
fn conformal_quantile(scores: &[f64], level: f64) -> f64 {
    let mut sorted: Vec<f64> = scores
        .iter()
        .copied()
        .filter(|s| s.is_finite() && *s >= 0.0)
        .collect();
    if sorted.is_empty() {
        return if level >= 0.85 {
            1.644_853_626_951_472_2
        } else {
            1.281_551_565_544_600_4
        };
    }
    sorted.sort_by(f64::total_cmp);
    let n = sorted.len();
    let rank = (((n + 1) as f64) * level.clamp(0.0, 1.0)).ceil() as usize;
    let idx = rank.saturating_sub(1).min(n - 1);
    sorted[idx]
}

/// Fits damped censor-aware affine point recalibration `(a, b)` with
/// `a in [slope_min, slope_max]` minimizing censored squared error on
/// `(mu_oof, lo, hi)` plus `0.5 * ridge * ((a - 1)^2 + b^2)`.
fn fit_damped_affine_censored(
    mu_oof: &[f64],
    lo: &[f64],
    hi: &[f64],
    slope_min: f64,
    slope_max: f64,
    ridge: f64,
) -> (f64, f64) {
    if mu_oof.is_empty() {
        return (1.0_f64.clamp(slope_min, slope_max), 0.0);
    }
    let r = ridge.max(1e-6);
    let eval = |a: f64, b: f64| -> (f64, f64, f64, f64, f64, f64) {
        let mut loss = 0.5 * r * ((a - 1.0) * (a - 1.0) + b * b);
        let mut g_a = r * (a - 1.0);
        let mut g_b = r * b;
        let mut h_aa = r;
        let mut h_ab = 0.0;
        let mut h_bb = r;
        for ((&m, &l), &u) in mu_oof.iter().zip(lo).zip(hi) {
            if !m.is_finite() {
                continue;
            }
            let y = a * m + b;
            let res_opt = match (l.is_finite(), u.is_finite()) {
                (true, true) => Some(y - 0.5 * (l + u)),
                (false, true) => (y > u).then_some(y - u),
                (true, false) => (y < l).then_some(y - l),
                (false, false) => None,
            };
            if let Some(res) = res_opt {
                loss += 0.5 * res * res;
                g_a += res * m;
                g_b += res;
                h_aa += m * m;
                h_ab += m;
                h_bb += 1.0;
            }
        }
        (loss, g_a, g_b, h_aa, h_ab, h_bb)
    };

    let mut a = 1.0_f64.clamp(slope_min, slope_max);
    let mut b = 0.0_f64;

    for _ in 0..80 {
        let (loss, g_a, g_b, h_aa, h_ab, h_bb) = eval(a, b);
        let a_pinned =
            (a <= slope_min + 1e-12 && g_a > 0.0) || (a >= slope_max - 1e-12 && g_a < 0.0);
        let pg_norm = (if a_pinned { 0.0 } else { g_a.abs() }).max(g_b.abs());
        if pg_norm <= 1e-10 {
            break;
        }

        let (mut da, mut db) = if a_pinned {
            (0.0, -g_b / h_bb)
        } else {
            let det = h_aa * h_bb - h_ab * h_ab;
            if det > 1e-12 {
                (
                    (-h_bb * g_a + h_ab * g_b) / det,
                    (h_ab * g_a - h_aa * g_b) / det,
                )
            } else {
                (-g_a / h_aa, -g_b / h_bb)
            }
        };

        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..30 {
            let a_try = (a + step * da).clamp(slope_min, slope_max);
            let b_try = b + step * db;
            let g_dot = g_a * (a_try - a) + g_b * (b_try - b);
            if g_dot < 0.0 {
                let (loss_try, _, _, _, _, _) = eval(a_try, b_try);
                if loss_try.is_finite() && loss_try <= loss + 1e-4 * g_dot {
                    a = a_try;
                    b = b_try;
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !accepted {
            da = if a_pinned { 0.0 } else { -g_a };
            db = -g_b;
            let mut sd_step = 1.0 / (h_aa.max(h_bb)).max(1.0);
            for _ in 0..30 {
                let a_try = (a + sd_step * da).clamp(slope_min, slope_max);
                let b_try = b + sd_step * db;
                let (loss_try, _, _, _, _, _) = eval(a_try, b_try);
                if loss_try.is_finite() && loss_try < loss {
                    a = a_try;
                    b = b_try;
                    accepted = true;
                    break;
                }
                sd_step *= 0.5;
            }
            if !accepted {
                break;
            }
        }
    }

    (a.clamp(slope_min, slope_max), b)
}

/// Fits shift-invariant monotone Platt logistic regression
/// `p_R = sigmoid(w * y_cal + c)` subject to `w >= 0.0` via exact 2D damped
/// Newton with boundary check at `w = 0.0`.
fn fit_monotone_platt(
    y_cal: &[f64],
    truth: &[bool],
    ridge: f64,
    fallback_bp: f64,
    fallback_sigma: f64,
) -> (f64, f64) {
    let n = y_cal.len();
    if n == 0 {
        let w = (1.0 / fallback_sigma.max(0.5)).clamp(0.25, 4.0);
        return (w, -w * fallback_bp);
    }
    let n_pos = truth.iter().filter(|&&t| t).count();
    let n_neg = n - n_pos;
    if n_pos == 0 || n_neg == 0 {
        let p0 = (n_pos as f64 + 0.5) / (n as f64 + 1.0);
        return (0.0, (p0 / (1.0 - p0)).ln());
    }

    let y_mean = y_cal.iter().sum::<f64>() / n as f64;
    let dy: Vec<f64> = y_cal.iter().map(|&y| y - y_mean).collect();
    let rw = ridge.max(1e-4);
    let rc = (ridge * 1e-2).clamp(1e-6, 1e-2);

    let eval_2d = |w: f64, c0: f64| -> (f64, f64, f64, f64, f64, f64) {
        let mut loss = 0.5 * rw * w * w + 0.5 * rc * c0 * c0;
        let mut g_w = rw * w;
        let mut g_c = rc * c0;
        let mut h_ww = rw;
        let mut h_wc = 0.0;
        let mut h_cc = rc;
        for (&d, &t) in dy.iter().zip(truth) {
            let z = w * d + c0;
            let p = sigmoid_stable(z);
            let y = if t { 1.0 } else { 0.0 };
            loss += softplus_stable(z) - y * z;
            let err = p - y;
            g_w += err * d;
            g_c += err;
            let v = (p * (1.0 - p)).max(1e-12);
            h_ww += v * d * d;
            h_wc += v * d;
            h_cc += v;
        }
        (loss, g_w, g_c, h_ww, h_wc, h_cc)
    };

    let p_base = (n_pos as f64 / n as f64).clamp(1e-4, 1.0 - 1e-4);
    let mut w = (1.0 / fallback_sigma.max(0.5)).clamp(0.1, 2.0);
    let mut c0 = (p_base / (1.0 - p_base)).ln();

    for _ in 0..80 {
        let (loss, g_w, g_c, h_ww, h_wc, h_cc) = eval_2d(w, c0);
        if g_w.abs().max(g_c.abs()) <= 1e-10 {
            break;
        }
        let det = h_ww * h_cc - h_wc * h_wc;
        let (dw, dc) = if det > 1e-12 {
            (
                (-h_cc * g_w + h_wc * g_c) / det,
                (h_wc * g_w - h_ww * g_c) / det,
            )
        } else {
            (-g_w / h_ww, -g_c / h_cc)
        };
        let mut step = 1.0;
        let mut accepted = false;
        for _ in 0..40 {
            let w_try = w + step * dw;
            let c_try = c0 + step * dc;
            let g_dot = g_w * (w_try - w) + g_c * (c_try - c0);
            if g_dot < 0.0 {
                let (loss_try, _, _, _, _, _) = eval_2d(w_try, c_try);
                if loss_try.is_finite() && loss_try <= loss + 1e-4 * g_dot {
                    w = w_try;
                    c0 = c_try;
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    // Enforce monotonicity `w >= 0.0`; by convexity, if the unconstrained
    // optimum sits at `w < 0.0`, the constrained global minimum is at `w = 0.0`.
    if w < 0.0 {
        w = 0.0;
        c0 = (p_base / (1.0 - p_base)).ln();
        for _ in 0..40 {
            let (_, _, g_c, _, _, h_cc) = eval_2d(0.0, c0);
            if g_c.abs() <= 1e-10 {
                break;
            }
            c0 -= g_c / h_cc;
        }
    }

    let c = c0 - w * y_mean;
    (w.max(0.0), c)
}

/// Selects the probability cutoff `thr_p in (0, 1)` maximizing balanced
/// accuracy `0.5 * (TPR + TNR)` strictly on training LOSO `(probs, truth)`.
fn select_optimal_ba_threshold(probs: &[f64], truth: &[bool]) -> (f64, f64) {
    let n = probs.len();
    if n == 0 {
        return (0.5, 0.5);
    }
    let n_pos = truth.iter().filter(|&&t| t).count();
    let n_neg = n - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return (0.5, 0.5);
    }

    let mut pairs: Vec<(f64, bool)> = probs
        .iter()
        .copied()
        .zip(truth.iter().copied())
        .map(|(p, t)| (p.clamp(0.0, 1.0), t))
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let inv_pos = 1.0 / n_pos as f64;
    let inv_neg = 1.0 / n_neg as f64;

    // Evaluate default 0.5 cutoff first as the reference candidate.
    let mut tp_05 = 0usize;
    let mut tn_05 = 0usize;
    for &(p, t) in &pairs {
        if p >= 0.5 {
            if t {
                tp_05 += 1;
            }
        } else if !t {
            tn_05 += 1;
        }
    }
    let mut best_thr = 0.5_f64;
    let mut best_ba = 0.5 * (tp_05 as f64 * inv_pos + tn_05 as f64 * inv_neg);

    let mut tp = n_pos;
    let mut tn = 0usize;
    let mut i = 0usize;
    while i < n {
        let p_cur = pairs[i].0;
        while i < n && (pairs[i].0 - p_cur).abs() <= 1e-15 {
            if pairs[i].1 {
                tp -= 1;
            } else {
                tn += 1;
            }
            i += 1;
        }
        if i < n {
            let thr = (0.5 * (p_cur + pairs[i].0)).clamp(1e-6, 1.0 - 1e-6);
            let ba = 0.5 * (tp as f64 * inv_pos + tn as f64 * inv_neg);
            let better = ba > best_ba + 1e-12
                || ((ba - best_ba).abs() <= 1e-12
                    && ((thr - 0.5).abs() < (best_thr - 0.5).abs() - 1e-12
                        || (((thr - 0.5).abs() - (best_thr - 0.5).abs()).abs() <= 1e-12
                            && thr < best_thr)));
            if better {
                best_ba = ba;
                best_thr = thr;
            }
        }
    }

    (best_thr.clamp(1e-6, 1.0 - 1e-6), best_ba)
}

/// Fits a [`TobitCalibration`] directly from training out-of-site predictions
/// `(mu_oof, sigma_oof)` and training interval bounds `(lo, hi)`.
#[allow(clippy::too_many_arguments)]
pub fn fit_calibration_from_oof(
    mu_oof: &[f64],
    sigma_oof: &[f64],
    lo: &[f64],
    hi: &[f64],
    full_model_sigma: f64,
    n_folds: usize,
    cfg: &CalibrationConfig,
) -> TobitCalibration {
    assert_eq!(mu_oof.len(), sigma_oof.len());
    assert_eq!(mu_oof.len(), lo.len());
    assert_eq!(mu_oof.len(), hi.len());
    assert!(
        cfg.slope_min.is_finite()
            && cfg.slope_max.is_finite()
            && cfg.slope_min > 0.0
            && cfg.slope_min <= cfg.slope_max,
        "slope bounds must be finite, positive, and ordered"
    );
    assert!(
        cfg.min_sigma_eff.is_finite() && cfg.min_sigma_eff > 0.0,
        "min_sigma_eff must be finite and positive"
    );
    assert!(
        cfg.affine_ridge.is_finite() && cfg.affine_ridge >= 0.0,
        "affine_ridge must be finite and non-negative"
    );
    assert!(
        cfg.plate_range_margin.is_finite() && cfg.plate_range_margin >= 0.0,
        "plate_range_margin must be finite and non-negative"
    );
    assert!(
        cfg.platt_ridge.is_finite() && cfg.platt_ridge >= 0.0,
        "platt_ridge must be finite and non-negative"
    );

    let m = mu_oof.len();
    let n_cens = lo
        .iter()
        .zip(hi)
        .filter(|&(&l, &u)| !l.is_finite() || !u.is_finite())
        .count();
    let train_censoring_fraction = if m == 0 {
        0.0
    } else {
        n_cens as f64 / m as f64
    };

    let mut obs_min = f64::INFINITY;
    let mut obs_max = f64::NEG_INFINITY;
    for (&l, &u) in lo.iter().zip(hi) {
        if l.is_finite() {
            obs_min = obs_min.min(l);
            obs_max = obs_max.max(l);
        }
        if u.is_finite() {
            obs_min = obs_min.min(u);
            obs_max = obs_max.max(u);
        }
    }
    let (plate_lo, plate_hi) = if obs_min.is_finite() && obs_max.is_finite() {
        (
            obs_min - cfg.plate_range_margin,
            obs_max + cfg.plate_range_margin,
        )
    } else {
        (-10.0, 10.0)
    };

    let (slope, intercept) = fit_damped_affine_censored(
        mu_oof,
        lo,
        hi,
        cfg.slope_min,
        cfg.slope_max,
        cfg.affine_ridge,
    );

    let y_lin_oof: Vec<f64> = mu_oof.iter().map(|&m_i| slope * m_i + intercept).collect();
    let y_cal_oof: Vec<f64> = y_lin_oof
        .iter()
        .map(|&y| y.clamp(plate_lo, plate_hi))
        .collect();

    let scores: Vec<f64> = (0..m)
        .map(|k| {
            let s_eff = if sigma_oof[k].is_finite() && sigma_oof[k] > 0.0 {
                sigma_oof[k].max(cfg.min_sigma_eff)
            } else {
                full_model_sigma.max(cfg.min_sigma_eff)
            };
            let viol_lo = if lo[k].is_finite() {
                (lo[k] - y_cal_oof[k]).max(0.0)
            } else {
                0.0
            };
            let viol_hi = if hi[k].is_finite() {
                (y_cal_oof[k] - hi[k]).max(0.0)
            } else {
                0.0
            };
            viol_lo.max(viol_hi) / s_eff
        })
        .collect();

    let q80 = conformal_quantile(&scores, 0.80);
    let q90 = conformal_quantile(&scores, 0.90).max(q80);
    let sigma_eff = if full_model_sigma.is_finite() && full_model_sigma > 0.0 {
        full_model_sigma.max(cfg.min_sigma_eff)
    } else {
        cfg.min_sigma_eff
    };

    let platt = cfg.breakpoint_log2.map(|bp| {
        assert!(bp.is_finite(), "breakpoint_log2 must be finite");
        let mut decided_y = Vec::new();
        let mut decided_r = Vec::new();
        for k in 0..m {
            if lo[k] >= bp - 1e-12 {
                decided_y.push(y_lin_oof[k]);
                decided_r.push(true);
            } else if hi[k] <= bp + 1e-12 {
                decided_y.push(y_lin_oof[k]);
                decided_r.push(false);
            }
        }
        let (w, c) = fit_monotone_platt(&decided_y, &decided_r, cfg.platt_ridge, bp, sigma_eff);
        let oof_probs: Vec<f64> = decided_y
            .iter()
            .map(|&y| sigmoid_stable(w * y + c))
            .collect();
        let (threshold_p, oof_ba) = select_optimal_ba_threshold(&oof_probs, &decided_r);
        let oof_brier = brier_score(&decided_r, &oof_probs);
        let oof_ece = expected_calibration_error(&decided_r, &oof_probs, 10);
        PlattCalibration {
            breakpoint_log2: bp,
            slope: w,
            intercept: c,
            threshold_p,
            n_decided: decided_r.len(),
            oof_brier,
            oof_ece,
            oof_balanced_accuracy: oof_ba,
        }
    });

    TobitCalibration {
        slope,
        intercept,
        plate_lo,
        plate_hi,
        min_sigma_eff: cfg.min_sigma_eff,
        sigma_eff,
        q80,
        q90,
        n_oof: m,
        n_folds,
        train_censoring_fraction,
        platt,
    }
}

/// Fits a crossed random-effects Tobit model and its leave-one-site-out (LOSO)
/// post-hoc calibration suite strictly on `fit_mask` (zero test-site leakage:
/// samples outside `fit_mask` are never read).
#[allow(clippy::too_many_arguments)]
pub fn fit_loso_calibration(
    x_fixed: &[Vec<f64>],
    lo: &[f64],
    hi: &[f64],
    site_ids: &[usize],
    lineage_ids: &[usize],
    quality_codes: &[usize],
    fit_mask: &Bits,
    cfg: &CalibrationConfig,
) -> CalibratedTobitModel {
    let n = x_fixed.len();
    assert_eq!(lo.len(), n, "lo length must match sample count");
    assert_eq!(hi.len(), n, "hi length must match sample count");
    assert_eq!(site_ids.len(), n, "site_ids length must match sample count");
    assert_eq!(
        lineage_ids.len(),
        n,
        "lineage_ids length must match sample count"
    );
    assert_eq!(
        quality_codes.len(),
        n,
        "quality_codes length must match sample count"
    );
    assert_eq!(fit_mask.len(), n, "fit_mask length must match sample count");

    let model = fit_tobit_re_crossed_with_config(
        x_fixed,
        lo,
        hi,
        site_ids,
        lineage_ids,
        quality_codes,
        fit_mask,
        &cfg.re_config,
    );

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    let m = fit_indices.len();
    let fit_lo: Vec<f64> = fit_indices.iter().map(|&i| lo[i]).collect();
    let fit_hi: Vec<f64> = fit_indices.iter().map(|&i| hi[i]).collect();

    if m == 0 {
        let calibration =
            fit_calibration_from_oof(&[], &[], &[], &[], model.marginal_sigma(), 0, cfg);
        return CalibratedTobitModel { model, calibration };
    }

    // Build site-disjoint folds strictly over active sites on `fit_mask`.
    let mut active_sites: Vec<usize> = fit_indices.iter().map(|&i| site_ids[i]).collect();
    active_sites.sort_unstable();
    active_sites.dedup();

    let (n_folds, fold_of_local): (usize, Vec<usize>) = if active_sites.len() >= 2 {
        let k_folds = active_sites.len().min(cfg.max_loso_folds.max(2));
        let assign: Vec<usize> = fit_indices
            .iter()
            .map(|&i| {
                let s_rank = active_sites.binary_search(&site_ids[i]).unwrap();
                s_rank % k_folds
            })
            .collect();
        (k_folds, assign)
    } else {
        let k_folds = m.clamp(1, 5);
        let assign: Vec<usize> = (0..m).map(|pos| pos % k_folds).collect();
        (k_folds, assign)
    };

    let mut mu_oof = vec![0.0; m];
    let mut sigma_oof = vec![model.marginal_sigma().max(cfg.min_sigma_eff); m];

    if n_folds <= 1 {
        for (local_k, &gi) in fit_indices.iter().enumerate() {
            mu_oof[local_k] = dot(&x_fixed[gi], &model.beta);
            sigma_oof[local_k] = model
                .marginal_sigma_for_quality(quality_codes[gi])
                .max(cfg.min_sigma_eff);
        }
    } else {
        for fold in 0..n_folds {
            let fold_train_indices: Vec<usize> = fit_indices
                .iter()
                .enumerate()
                .filter_map(|(local_k, &gi)| (fold_of_local[local_k] != fold).then_some(gi))
                .collect();
            let fold_model = if fold_train_indices.is_empty() {
                model.clone()
            } else {
                let fold_mask = Bits::from_indices(n, fold_train_indices);
                fit_tobit_re_crossed_with_config(
                    x_fixed,
                    lo,
                    hi,
                    site_ids,
                    lineage_ids,
                    quality_codes,
                    &fold_mask,
                    &cfg.re_config,
                )
            };
            for (local_k, &gi) in fit_indices.iter().enumerate() {
                if fold_of_local[local_k] == fold {
                    mu_oof[local_k] = dot(&x_fixed[gi], &fold_model.beta);
                    sigma_oof[local_k] = fold_model
                        .marginal_sigma_for_quality(quality_codes[gi])
                        .max(cfg.min_sigma_eff);
                }
            }
        }
    }

    let calibration = fit_calibration_from_oof(
        &mu_oof,
        &sigma_oof,
        &fit_lo,
        &fit_hi,
        model.marginal_sigma(),
        n_folds,
        cfg,
    );

    CalibratedTobitModel { model, calibration }
}

/// Applies a fitted [`TobitCalibration`] to population predictions from
/// `model` on `x_fixed`, returning calibrated point predictions, 80%/90%
/// conformal intervals, and optional monotone Platt S/R probabilities & calls.
pub fn predict_calibrated(
    model: &CrossedReTobitModel,
    calibration: &TobitCalibration,
    x_fixed: &[Vec<f64>],
    quality_codes: Option<&[usize]>,
) -> Vec<CalibratedPrediction> {
    if let Some(qs) = quality_codes {
        assert_eq!(
            x_fixed.len(),
            qs.len(),
            "quality_codes length must match x_fixed row count"
        );
    }
    let mu_pop = model.predict_population_mu(x_fixed);
    mu_pop
        .into_iter()
        .enumerate()
        .map(|(i, mu_raw)| {
            let sigma_raw = match quality_codes {
                Some(qs) => model.marginal_sigma_for_quality(qs[i]),
                None => model.marginal_sigma(),
            };
            calibration.apply(mu_raw, sigma_raw)
        })
        .collect()
}

// ============================================================================
// Standalone `grm tobit` CLI Spec & Runner
// ============================================================================

fn default_tobit_mode() -> String {
    "tobit".to_string()
}

/// JSON specification for `grm tobit --input <SPEC_JSON> --out <REPORT_JSON>`.
#[derive(Clone, Debug, Deserialize)]
pub struct TobitCliSpec {
    /// `"tobit"`, `"tobit-re"`, or `"both"` (default `"tobit"`).
    #[serde(default = "default_tobit_mode")]
    pub mode: String,
    /// Dense feature matrix `X` of shape `(n, p)`.
    pub x: Vec<Vec<f64>>,
    /// Interval lower bounds (length `n`); `null` denotes `-infinity` (left-censored).
    #[serde(default)]
    pub lo: Option<Vec<Option<f64>>>,
    /// Interval upper bounds (length `n`); `null` denotes `+infinity` (right-censored).
    #[serde(default)]
    pub hi: Option<Vec<Option<f64>>>,
    /// Alternative to `lo`/`hi`: log2 MIC values (length `n`).
    #[serde(default)]
    pub mic_log2: Option<Vec<f64>>,
    /// Alternative to `lo`/`hi`: censor labels (`"exact"`, `"="`, `"at_most"`, `"<="`, `"above"`, `">"`).
    #[serde(default)]
    pub censor: Option<Vec<String>>,
    /// With `mic_log2` + `censor`, map `exact` to point-exact `(v, v)` instead of `[v - 0.5, v + 0.5]`.
    #[serde(default)]
    pub point_exact: bool,
    /// Boolean fit mask (length `n`); defaults to all samples when omitted.
    #[serde(default)]
    pub fit_mask: Option<Vec<bool>>,
    /// Optional boolean validation mask (length `n`) for tuning `lambda` / `fixed_ridge`.
    #[serde(default)]
    pub val_mask: Option<Vec<bool>>,
    /// Optional boolean test mask (length `n`) for held-out metrics.
    #[serde(default)]
    pub test_mask: Option<Vec<bool>>,
    /// Optional site/plate/lab IDs (length `n`) for `tobit-re`.
    #[serde(default)]
    pub site_ids: Option<Vec<usize>>,
    /// Optional lineage IDs (length `n`) for `tobit-re`.
    #[serde(default)]
    pub lineage_ids: Option<Vec<usize>>,
    /// Optional assay quality tier codes (length `n`).
    #[serde(default)]
    pub quality_codes: Option<Vec<usize>>,
    /// Fixed L2 penalty `lambda` (used when `val_mask` or `lambdas` is omitted). Default `1e-2`.
    #[serde(default)]
    pub lambda: Option<f64>,
    /// Candidate L2 penalties tuned on `val_mask` by interval-censored NLL.
    #[serde(default)]
    pub lambdas: Option<Vec<f64>>,
    /// Fixed L2 ridge penalty on non-intercept fixed effects for `tobit-re`.
    #[serde(default)]
    pub fixed_ridge: Option<f64>,
    /// Whether `x` already includes a leading intercept column for `tobit-re` (default `false`, auto-prepends `1.0`).
    #[serde(default)]
    pub has_intercept: bool,
    /// Optional max EM iterations for `tobit-re` (default `200`).
    #[serde(default)]
    pub max_iters: Option<usize>,
    /// Optional convergence tolerance for `tobit-re` (default `1e-5`).
    #[serde(default)]
    pub tol: Option<f64>,
    /// Optional continuous log2 MIC breakpoints for zero-retraining probability evaluation.
    #[serde(default)]
    pub breakpoints_log2: Vec<f64>,
    /// Optional integer `r_above` breakpoint to evaluate `-2, -1, 0, +1` dilution shifts (with `mic_log2` + `censor`).
    #[serde(default)]
    pub fold_breakpoint_r_above: Option<i32>,
    /// Optional feature names (length `p`) echoed in the output report.
    #[serde(default)]
    pub feature_names: Option<Vec<String>>,
    /// Enable training-only LOSO post-hoc calibration (censoring-adaptive RE,
    /// damped affine recalibration + plate clamp, conformal 80%/90% intervals,
    /// and optional monotone Platt S/R scaling) in `tobit-re` / `both` modes.
    #[serde(default)]
    pub calibrated: bool,
    /// Optional continuous log2 clinical breakpoint for monotone Platt S/R
    /// calibration when `calibrated` is `true`.
    #[serde(default)]
    pub calibration_breakpoint_log2: Option<f64>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TobitCliL2Report {
    pub lambda: f64,
    pub intercept: f64,
    pub weights: Vec<f64>,
    pub sigma: f64,
    pub log_sigma: f64,
    pub iterations: usize,
    pub converged: bool,
    pub fit_nll: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub val_nll: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_nll: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_ea_1dil: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_censored_rmse: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quality_codes: Option<Vec<usize>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quality_sigmas: Option<Vec<f64>>,
    pub mu_pred: Vec<f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub prob_ge_by_breakpoint: BTreeMap<String, Vec<f64>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub isolate_breakdowns: Vec<IsolateTobitBreakdown>,
}

impl TobitCliL2Report {
    /// Looks up the per-quality residual standard deviation for
    /// `raw_quality_id`, mapping through `quality_codes` when present (or
    /// dense `0..K` indexing for legacy dense reports) and falling back to
    /// `self.sigma` for unseen codes or when quality scales were not fitted.
    pub fn quality_sigma_for(&self, raw_quality_id: usize) -> f64 {
        let Some(ref sigmas) = self.quality_sigmas else {
            return self.sigma;
        };
        if let Some(ref codes) = self.quality_codes {
            codes
                .binary_search(&raw_quality_id)
                .ok()
                .and_then(|idx| sigmas.get(idx).copied())
                .unwrap_or(self.sigma)
        } else {
            sigmas.get(raw_quality_id).copied().unwrap_or(self.sigma)
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TobitCliReReport {
    pub fixed_ridge: f64,
    pub beta: Vec<f64>,
    pub site_levels: Vec<usize>,
    pub u_site: Vec<f64>,
    pub lineage_levels: Vec<usize>,
    pub v_lin: Vec<f64>,
    pub quality_levels: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_counts: Vec<usize>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub quality_pooled: Vec<bool>,
    pub sigma_site: f64,
    pub sigma_lineage: f64,
    /// Whether `sigma_site` sits at the numerical variance floor (`SD <= floor * 1.05`).
    #[serde(default)]
    pub site_at_boundary: bool,
    /// Whether `sigma_lineage` sits at the numerical variance floor (`SD <= floor * 1.05`).
    #[serde(default)]
    pub lineage_at_boundary: bool,
    pub sigma_resid: Vec<f64>,
    pub sigma_resid_pooled: f64,
    pub marginal_sigma: f64,
    pub site_icc: f64,
    pub lineage_icc: f64,
    pub iters: usize,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aliasing_warning: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub collinear_fixed_warning: Option<String>,
    pub fit_nll: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub val_nll: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_nll: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_ea_1dil: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_censored_rmse: Option<f64>,
    pub mu_population: Vec<f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub prob_ge_by_breakpoint: BTreeMap<String, Vec<f64>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibration: Option<TobitCalibration>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibrated_predictions: Option<Vec<CalibratedPrediction>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_interval_mae: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_cov80: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub test_cov90: Option<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub isolate_breakdowns: Vec<IsolateTobitBreakdown>,
}

impl TobitCliReReport {
    /// Looks up the fitted residual standard deviation for `raw_quality_id`,
    /// mapping through `quality_levels` and falling back to
    /// `self.sigma_resid_pooled` for unseen codes.
    pub fn quality_sigma_for(&self, raw_quality_id: usize) -> f64 {
        self.quality_levels
            .binary_search(&raw_quality_id)
            .ok()
            .and_then(|idx| self.sigma_resid.get(idx).copied())
            .unwrap_or(self.sigma_resid_pooled)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TobitCliReport {
    pub format: String,
    pub mode: String,
    pub n_samples: usize,
    pub n_features: usize,
    pub n_fit: usize,
    pub n_val: usize,
    pub n_test: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_names: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit: Option<TobitCliL2Report>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tobit_re: Option<TobitCliReReport>,
    pub seconds: f64,
}

fn parse_censor_str(s: &str) -> Result<Censor> {
    match s.trim().to_ascii_lowercase().as_str() {
        "exact" | "=" | "==" => Ok(Censor::Exact),
        "at_most" | "at-most" | "atmost" | "<=" | "left" => Ok(Censor::AtMost),
        "above" | ">" | ">=" | "right" => Ok(Censor::Above),
        other => {
            bail!("unrecognized censor value {other:?} (expected exact, at_most/<=, or above/>)")
        }
    }
}

fn bools_to_bits(mask: &[bool]) -> Bits {
    Bits::from_indices(
        mask.len(),
        mask.iter().enumerate().filter_map(|(i, &b)| b.then_some(i)),
    )
}

/// Executes a standalone `TobitCliSpec` and returns a structured `TobitCliReport`.
pub fn run_cli_spec(spec: &TobitCliSpec) -> Result<TobitCliReport> {
    let started = Instant::now();
    let mode = spec.mode.trim().to_ascii_lowercase();
    let (run_l2, run_re) = match mode.as_str() {
        "tobit" => (true, false),
        "tobit-re" | "tobit_re" => (false, true),
        "both" => (true, true),
        other => {
            bail!("unsupported mode {other:?} (expected \"tobit\", \"tobit-re\", or \"both\")")
        }
    };

    let n = spec.x.len();
    ensure!(n > 0, "design matrix x must be non-empty");
    let p = spec.x[0].len();
    for (i, row) in spec.x.iter().enumerate() {
        ensure!(
            row.len() == p,
            "x row {i} has length {}, expected {p}",
            row.len()
        );
        ensure!(
            row.iter().all(|v| v.is_finite()),
            "x row {i} contains non-finite value"
        );
    }
    if let Some(ref names) = spec.feature_names {
        ensure!(
            names.len() == p,
            "feature_names length {} does not match x width {p}",
            names.len()
        );
    }
    if let Some(tol) = spec.tol {
        ensure!(
            tol.is_finite() && tol >= 0.0,
            "tol {tol} must be finite and >= 0"
        );
    }
    if let Some(r) = spec.fixed_ridge {
        ensure!(
            r.is_finite() && r >= 0.0,
            "fixed_ridge {r} must be finite and >= 0"
        );
    }
    for (i, &bp) in spec.breakpoints_log2.iter().enumerate() {
        ensure!(
            bp.is_finite(),
            "breakpoints_log2[{i}] ({bp}) must be finite"
        );
    }
    if let Some(bp) = spec.calibration_breakpoint_log2 {
        ensure!(
            bp.is_finite(),
            "calibration_breakpoint_log2 ({bp}) must be finite"
        );
    }

    let parsed_censor: Option<Vec<Censor>> = match (&spec.mic_log2, &spec.censor) {
        (Some(vals), Some(cens)) => {
            ensure!(vals.len() == n, "mic_log2 length {} != {n}", vals.len());
            ensure!(cens.len() == n, "censor length {} != {n}", cens.len());
            ensure!(
                vals.iter().all(|v| v.is_finite()),
                "mic_log2 contains non-finite values"
            );
            let parsed = cens
                .iter()
                .enumerate()
                .map(|(i, s)| parse_censor_str(s).with_context(|| format!("censor[{i}]")))
                .collect::<Result<Vec<_>>>()?;
            Some(parsed)
        }
        (None, None) => None,
        _ => bail!("mic_log2 and censor must either both be provided or both be omitted"),
    };

    let (lo, hi) = match (&spec.lo, &spec.hi) {
        (Some(lo_opt), Some(hi_opt)) => {
            ensure!(lo_opt.len() == n, "lo length {} != {n}", lo_opt.len());
            ensure!(hi_opt.len() == n, "hi length {} != {n}", hi_opt.len());
            let mut lo_v = Vec::with_capacity(n);
            let mut hi_v = Vec::with_capacity(n);
            for i in 0..n {
                let l = lo_opt[i].unwrap_or(f64::NEG_INFINITY);
                let h = hi_opt[i].unwrap_or(f64::INFINITY);
                ensure!(!l.is_nan() && !h.is_nan(), "bounds at index {i} are NaN");
                ensure!(l <= h, "lo[{i}] ({l}) > hi[{i}] ({h})");
                ensure!(
                    !(l.is_infinite() && l == h),
                    "degenerate infinite interval at index {i}: ({l}, {h})"
                );
                lo_v.push(l);
                hi_v.push(h);
            }
            (lo_v, hi_v)
        }
        (None, None) => {
            let Some(vals) = spec.mic_log2.as_deref() else {
                bail!("supply either (lo, hi) or (mic_log2, censor)");
            };
            let cens = parsed_censor.as_deref().unwrap();
            mics_to_intervals(vals, cens, spec.point_exact)
        }
        _ => bail!("lo and hi must either both be provided or both be omitted"),
    };

    let fit_mask = match &spec.fit_mask {
        Some(m) => {
            ensure!(m.len() == n, "fit_mask length {} != {n}", m.len());
            bools_to_bits(m)
        }
        None => Bits::ones(n),
    };
    let val_mask = match &spec.val_mask {
        Some(m) => {
            ensure!(m.len() == n, "val_mask length {} != {n}", m.len());
            Some(bools_to_bits(m))
        }
        None => None,
    };
    let test_mask = match &spec.test_mask {
        Some(m) => {
            ensure!(m.len() == n, "test_mask length {} != {n}", m.len());
            Some(bools_to_bits(m))
        }
        None => None,
    };
    let quality_codes: Vec<usize> = match &spec.quality_codes {
        Some(q) => {
            ensure!(q.len() == n, "quality_codes length {} != {n}", q.len());
            let mut seen_q = BTreeSet::new();
            for i in fit_mask.iter_ones() {
                seen_q.insert(q[i]);
                ensure!(
                    seen_q.len() <= MAX_DISTINCT_QUALITY_CODES,
                    "distinct in-mask quality_codes exceeds maximum of {MAX_DISTINCT_QUALITY_CODES}"
                );
            }
            q.clone()
        }
        None => vec![0; n],
    };

    let lambdas: Vec<f64> = if let Some(ref grid) = spec.lambdas {
        ensure!(!grid.is_empty(), "lambdas must be non-empty when provided");
        for &l in grid {
            ensure!(
                l.is_finite() && l >= 0.0,
                "lambda {l} must be finite and >= 0"
            );
        }
        grid.clone()
    } else if let Some(l) = spec.lambda {
        ensure!(
            l.is_finite() && l >= 0.0,
            "lambda {l} must be finite and >= 0"
        );
        vec![l]
    } else if val_mask.as_ref().is_some_and(|v| v.count() > 0) {
        TOBIT_LAMBDAS.to_vec()
    } else {
        vec![1e-2]
    };

    let tobit_report = if run_l2 {
        let mut best: Option<(TobitL2Model, Vec<f64>, Option<f64>)> = None;
        for &lam in &lambdas {
            let model = fit_tobit_l2_dense(&spec.x, &lo, &hi, &fit_mask, lam);
            let mu = model.predict_mu_dense(&spec.x);
            let vnll = val_mask
                .as_ref()
                .filter(|v| v.count() > 0)
                .map(|v| mean_censored_nll(&lo, &hi, &mu, model.sigma, v));
            let better = match (&best, vnll) {
                (None, _) => true,
                (Some((prev_m, _, prev_v)), cur_v) => {
                    if model.converged != prev_m.converged {
                        model.converged
                    } else {
                        match (*prev_v, cur_v) {
                            (Some(p), Some(c)) => c.is_finite() && (!p.is_finite() || c < p),
                            (None, Some(c)) => c.is_finite(),
                            _ => false,
                        }
                    }
                }
            };
            if better {
                best = Some((model, mu, vnll));
            }
        }
        let (model, mu, val_nll) = best.unwrap();
        let fit_nll = mean_censored_nll(&lo, &hi, &mu, model.sigma, &fit_mask);
        let test_nll = test_mask
            .as_ref()
            .filter(|t| t.count() > 0)
            .map(|t| mean_censored_nll(&lo, &hi, &mu, model.sigma, t));
        let test_ea_1dil = match (
            test_mask.as_ref().filter(|t| t.count() > 0),
            spec.mic_log2.as_deref(),
            parsed_censor.as_deref(),
        ) {
            (Some(t), Some(vals), Some(cens)) => essential_agreement_1dil(&mu, vals, cens, t),
            _ => None,
        };
        let test_censored_rmse = test_mask.as_ref().filter(|t| t.count() > 0).map(|t| {
            match (spec.mic_log2.as_deref(), parsed_censor.as_deref()) {
                (Some(vals), Some(cens)) => censored_rmse_mic(&mu, vals, cens, t),
                _ => censored_rmse_bounds(&mu, &lo, &hi, t),
            }
        });
        let (quality_codes_out, quality_sigmas) = match spec.quality_codes.as_deref() {
            Some(qc) => {
                let qs = fit_tobit_quality_scales_mapped(&lo, &hi, &mu, qc, &fit_mask)?;
                (Some(qs.quality_codes), Some(qs.sigmas))
            }
            None => (None, None),
        };

        let mut prob_ge_by_breakpoint = BTreeMap::new();
        for &bp in &spec.breakpoints_log2 {
            let probs: Vec<f64> = mu.iter().map(|&m| prob_ge(m, model.sigma, bp)).collect();
            prob_ge_by_breakpoint.insert(format!("{bp}"), probs);
        }
        let breakpoint_portability = match (
            spec.fold_breakpoint_r_above,
            test_mask.as_ref().filter(|t| t.count() > 0),
            spec.mic_log2.as_deref(),
            parsed_censor.as_deref(),
        ) {
            (Some(base_r), Some(t), Some(vals), Some(cens)) => evaluate_breakpoint_portability(
                &mu,
                model.sigma,
                vals,
                cens,
                t,
                base_r,
                &BREAKPOINT_SHIFTS,
            ),
            _ => Vec::new(),
        };

        let isolate_breakdowns = explain_l2_predictions(
            &model,
            &spec.x,
            &mu,
            &lo,
            &hi,
            spec.feature_names.as_deref(),
            spec.quality_codes.as_deref(),
            quality_codes_out.as_deref(),
            quality_sigmas.as_deref(),
        );

        Some(TobitCliL2Report {
            lambda: model.lambda,
            intercept: model.raw_intercept(),
            weights: model.raw_beta(p),
            sigma: model.sigma,
            log_sigma: model.log_sigma,
            iterations: model.iterations,
            converged: model.converged,
            fit_nll,
            val_nll,
            test_nll,
            test_ea_1dil,
            test_censored_rmse,
            quality_codes: quality_codes_out,
            quality_sigmas,
            mu_pred: mu,
            prob_ge_by_breakpoint,
            breakpoint_portability,
            isolate_breakdowns,
        })
    } else {
        None
    };

    let tobit_re_report = if run_re {
        let site_ids: Vec<usize> = match &spec.site_ids {
            Some(s) => {
                ensure!(s.len() == n, "site_ids length {} != {n}", s.len());
                s.clone()
            }
            None => vec![0; n],
        };
        let lineage_ids: Vec<usize> = match &spec.lineage_ids {
            Some(l) => {
                ensure!(l.len() == n, "lineage_ids length {} != {n}", l.len());
                l.clone()
            }
            None => vec![0; n],
        };
        let x_fixed: Vec<Vec<f64>> = if spec.has_intercept {
            spec.x.clone()
        } else {
            spec.x
                .iter()
                .map(|row| {
                    let mut r = Vec::with_capacity(row.len() + 1);
                    r.push(1.0);
                    r.extend_from_slice(row);
                    r
                })
                .collect()
        };

        let m_fit = fit_mask.count().max(1) as f64;
        let ridges: Vec<f64> = if let Some(r) = spec.fixed_ridge {
            vec![r]
        } else if val_mask.as_ref().is_some_and(|v| v.count() > 0) {
            lambdas.iter().map(|&l| l * m_fit).collect()
        } else if spec.calibrated {
            vec![CrossedReConfig::calibrated().fixed_ridge]
        } else {
            vec![0.0]
        };

        let max_iters = spec.max_iters.unwrap_or(200);
        let tol = spec.tol.unwrap_or(1e-5);
        let base_re_cfg = if spec.calibrated {
            CrossedReConfig::calibrated()
        } else {
            CrossedReConfig::default()
        };

        let mut best: Option<(CrossedReTobitModel, f64, Vec<f64>, Option<f64>)> = None;
        for &ridge in &ridges {
            let re_cfg = CrossedReConfig {
                fixed_ridge: ridge,
                unpenalized_intercept: true,
                max_iters,
                tol,
                ..base_re_cfg
            };
            let model = fit_tobit_re_crossed_with_config(
                &x_fixed,
                &lo,
                &hi,
                &site_ids,
                &lineage_ids,
                &quality_codes,
                &fit_mask,
                &re_cfg,
            );
            let mu_pop = model.predict_population_mu(&x_fixed);
            let sigma_marg = model.marginal_sigma();
            let vnll = val_mask
                .as_ref()
                .filter(|v| v.count() > 0)
                .map(|v| mean_censored_nll(&lo, &hi, &mu_pop, sigma_marg, v));
            let better = match (&best, vnll) {
                (None, _) => true,
                (Some((prev_m, _, _, prev_v)), cur_v) => {
                    if model.converged != prev_m.converged {
                        model.converged
                    } else {
                        match (*prev_v, cur_v) {
                            (Some(p), Some(c)) => c.is_finite() && (!p.is_finite() || c < p),
                            (None, Some(c)) => c.is_finite(),
                            _ => false,
                        }
                    }
                }
            };
            if better {
                best = Some((model, ridge, mu_pop, vnll));
            }
        }
        let (model, fixed_ridge, mu_pop, val_nll) = best.unwrap();
        let (calibration, calibrated_predictions, test_interval_mae, test_cov80, test_cov90) =
            if spec.calibrated {
                let cal_cfg = CalibrationConfig {
                    re_config: CrossedReConfig {
                        fixed_ridge,
                        unpenalized_intercept: true,
                        max_iters,
                        tol,
                        ..base_re_cfg
                    },
                    breakpoint_log2: spec.calibration_breakpoint_log2,
                    ..CalibrationConfig::default()
                };
                let cal_model = fit_loso_calibration(
                    &x_fixed,
                    &lo,
                    &hi,
                    &site_ids,
                    &lineage_ids,
                    &quality_codes,
                    &fit_mask,
                    &cal_cfg,
                );
                let preds = cal_model.predict_calibrated(&x_fixed, Some(&quality_codes));
                let y_cal: Vec<f64> = preds.iter().map(|p| p.y_cal).collect();
                let lo80: Vec<f64> = preds.iter().map(|p| p.lo80).collect();
                let hi80: Vec<f64> = preds.iter().map(|p| p.hi80).collect();
                let lo90: Vec<f64> = preds.iter().map(|p| p.lo90).collect();
                let hi90: Vec<f64> = preds.iter().map(|p| p.hi90).collect();
                let t_mae = test_mask
                    .as_ref()
                    .filter(|t| t.count() > 0)
                    .map(|t| interval_mae_bounds(&y_cal, &lo, &hi, t));
                let t_c80 = test_mask
                    .as_ref()
                    .filter(|t| t.count() > 0)
                    .map(|t| interval_coverage_bounds(&lo80, &hi80, &lo, &hi, t));
                let t_c90 = test_mask
                    .as_ref()
                    .filter(|t| t.count() > 0)
                    .map(|t| interval_coverage_bounds(&lo90, &hi90, &lo, &hi, t));
                (
                    Some(cal_model.calibration),
                    Some(preds),
                    t_mae,
                    t_c80,
                    t_c90,
                )
            } else {
                (None, None, None, None, None)
            };
        let sigma_marg = model.marginal_sigma();
        let fit_nll = mean_censored_nll(&lo, &hi, &mu_pop, sigma_marg, &fit_mask);
        let test_nll = test_mask
            .as_ref()
            .filter(|t| t.count() > 0)
            .map(|t| mean_censored_nll(&lo, &hi, &mu_pop, sigma_marg, t));
        let test_ea_1dil = match (
            test_mask.as_ref().filter(|t| t.count() > 0),
            spec.mic_log2.as_deref(),
            parsed_censor.as_deref(),
        ) {
            (Some(t), Some(vals), Some(cens)) => essential_agreement_1dil(&mu_pop, vals, cens, t),
            _ => None,
        };
        let test_censored_rmse = test_mask.as_ref().filter(|t| t.count() > 0).map(|t| {
            match (spec.mic_log2.as_deref(), parsed_censor.as_deref()) {
                (Some(vals), Some(cens)) => censored_rmse_mic(&mu_pop, vals, cens, t),
                _ => censored_rmse_bounds(&mu_pop, &lo, &hi, t),
            }
        });

        let mut prob_ge_by_breakpoint = BTreeMap::new();
        for &bp in &spec.breakpoints_log2 {
            let probs = model.predict_population_prob_ge(&x_fixed, bp);
            prob_ge_by_breakpoint.insert(format!("{bp}"), probs);
        }
        let breakpoint_portability = match (
            spec.fold_breakpoint_r_above,
            test_mask.as_ref().filter(|t| t.count() > 0),
            spec.mic_log2.as_deref(),
            parsed_censor.as_deref(),
        ) {
            (Some(base_r), Some(t), Some(vals), Some(cens)) => evaluate_breakpoint_portability(
                &mu_pop,
                sigma_marg,
                vals,
                cens,
                t,
                base_r,
                &BREAKPOINT_SHIFTS,
            ),
            _ => Vec::new(),
        };

        let isolate_breakdowns = explain_re_predictions(
            &model,
            &x_fixed,
            spec.has_intercept,
            &mu_pop,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &lo,
            &hi,
            spec.feature_names.as_deref(),
            calibrated_predictions.as_deref(),
        );

        Some(TobitCliReReport {
            fixed_ridge,
            beta: model.beta,
            site_levels: model.site_levels,
            u_site: model.u_site,
            lineage_levels: model.lineage_levels,
            v_lin: model.v_lin,
            quality_levels: model.quality_levels,
            quality_counts: model.quality_counts,
            quality_pooled: model.quality_pooled,
            sigma_site: model.sigma_site,
            sigma_lineage: model.sigma_lineage,
            site_at_boundary: model.site_at_boundary,
            lineage_at_boundary: model.lineage_at_boundary,
            sigma_resid: model.sigma_resid,
            sigma_resid_pooled: model.sigma_resid_pooled,
            marginal_sigma: sigma_marg,
            site_icc: model.site_icc,
            lineage_icc: model.lineage_icc,
            iters: model.iters,
            converged: model.converged,
            aliasing_warning: model.aliasing_warning,
            collinear_fixed_warning: model.collinear_fixed_warning,
            fit_nll,
            val_nll,
            test_nll,
            test_ea_1dil,
            test_censored_rmse,
            mu_population: mu_pop,
            prob_ge_by_breakpoint,
            breakpoint_portability,
            calibration,
            calibrated_predictions,
            test_interval_mae,
            test_cov80,
            test_cov90,
            isolate_breakdowns,
        })
    } else {
        None
    };

    Ok(TobitCliReport {
        format: TOBIT_REPORT_FORMAT.to_string(),
        mode,
        n_samples: n,
        n_features: p,
        n_fit: fit_mask.count() as usize,
        n_val: val_mask.as_ref().map_or(0, |v| v.count() as usize),
        n_test: test_mask.as_ref().map_or(0, |t| t.count() as usize),
        feature_names: spec.feature_names.clone(),
        tobit: tobit_report,
        tobit_re: tobit_re_report,
        seconds: started.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    /// Box-Muller standard normal draw using ChaCha8Rng (zero extra crates).
    fn rand_normal(rng: &mut ChaCha8Rng) -> f64 {
        let u1: f64 = rng.random_range(1e-12_f64..1.0_f64);
        let u2: f64 = rng.random_range(0.0_f64..1.0_f64);
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }

    fn matrix(rows: &[Vec<usize>], cols: usize) -> BitMatrix {
        let mut x = BitMatrix::with_cols(cols);
        for r in rows {
            x.push_row(Bits::from_indices(cols, r.iter().copied()).words());
        }
        x
    }

    #[test]
    fn cody_erfc_erfcx_and_gaussian_tails_are_accurate_and_underflow_free() {
        // Exact symmetries and known anchor values.
        assert!((erfc(0.0) - 1.0).abs() < 1e-15);
        assert!((erfcx(0.0) - 1.0).abs() < 1e-15);
        assert!((norm_cdf(0.0) - 0.5).abs() < 1e-15);
        assert!((norm_logcdf(0.0) + LN_2).abs() < 1e-15);
        assert!((norm_logsf(0.0) + LN_2).abs() < 1e-15);

        // Reference values for erfc(x) (verified to >15 digits):
        let refs = [
            (0.25, 0.723_673_609_831_763_1_f64),
            (0.5, 0.479_500_122_186_953_5_f64),
            (1.0, 0.157_299_207_050_285_13_f64),
            (2.0, 4.677_734_981_047_266e-3_f64),
            (4.0, 1.541_725_790_028_002e-8_f64),
            (6.0, 2.151_973_671_249_891_3e-17_f64),
        ];
        for (x, truth) in refs {
            let got = erfc(x);
            let rel = (got - truth).abs() / truth;
            assert!(rel < 1e-14, "erfc({x}): got={got} truth={truth} rel={rel}");
            // Symmetry erfc(-x) = 2 - erfc(x)
            assert!((erfc(-x) - (2.0 - got)).abs() < 1e-15);
            // erfcx(x) = exp(x^2) * erfc(x)
            let ex = erfcx(x);
            let ex_ref = (x * x).exp() * truth;
            assert!(
                (ex - ex_ref).abs() / ex_ref < 1e-14,
                "erfcx({x}): got={ex} ref={ex_ref}"
            );
        }

        // Deep tail stability: z = -30, -20, -10, +10, +20, +30.
        for z in [-30.0, -20.0, -10.0, -1.0, 0.0, 1.0, 10.0, 20.0, 30.0] {
            let lc = norm_logcdf(z);
            let ls = norm_logsf(z);
            assert!(lc.is_finite() && lc <= 0.0, "z={z} lc={lc}");
            assert!(ls.is_finite() && ls <= 0.0, "z={z} ls={ls}");
            assert!((ls - norm_logcdf(-z)).abs() < 1e-15);
        }
        // Check deep tail z = -30 against asymptotic expansion:
        // log Phi(-30) = -454.3212439563432...
        assert!(
            (norm_logcdf(-30.0) - (-454.321_243_956_343_2)).abs() < 1e-11,
            "norm_logcdf(-30) = {}",
            norm_logcdf(-30.0)
        );
        // Deep right tail z = +30: logsf(30) == logcdf(-30), logcdf(30) ~ -4.9067e-198
        assert!(
            (norm_logsf(30.0) - (-454.321_243_956_343_2)).abs() < 1e-11,
            "norm_logsf(30) = {}",
            norm_logsf(30.0)
        );
        assert!(norm_logcdf(30.0) < 0.0 && norm_logcdf(30.0) > -1e-190);
    }

    #[test]
    fn interval_logprob_and_grad_matches_central_finite_differences() {
        let cases: &[(&str, f64, f64, f64, f64)] = &[
            ("left_center", f64::NEG_INFINITY, 0.5, 0.2, 1.1),
            ("left_deep_tail", f64::NEG_INFINITY, -10.0, 0.0, 1.0),
            ("left_pos_tail", f64::NEG_INFINITY, 4.0, 0.0, 1.2),
            ("right_center", 0.5, f64::INFINITY, 0.8, 0.9),
            ("right_deep_tail", 10.0, f64::INFINITY, 0.0, 1.0),
            ("right_neg_tail", -4.0, f64::INFINITY, 0.0, 1.3),
            ("interval_straddle_zero", -0.5, 0.5, 0.1, 1.0),
            ("interval_left_side", -2.5, -1.5, 0.3, 0.8),
            ("interval_right_side", 1.5, 2.5, -0.4, 1.4),
            ("interval_deep_left_z10", -11.0, -10.0, 0.0, 1.0),
            ("interval_deep_right_z10", 10.0, 11.0, 0.0, 1.0),
            ("interval_narrow", 0.999, 1.001, 0.2, 0.7),
            ("point_exact", 1.25, 1.25, -0.3, 0.85),
            ("point_exact_deep", 10.0, 10.0, 0.0, 1.0),
        ];

        let eps = 1e-6;
        for &(name, lo, hi, mu, sigma) in cases {
            let (lp, d_mu, d_ls) = interval_logprob_and_grad(lo, hi, mu, sigma);
            assert!(
                lp.is_finite() && d_mu.is_finite() && d_ls.is_finite(),
                "{name}: non-finite ({lp}, {d_mu}, {d_ls})"
            );
            let lp_mu_p = interval_logprob_and_grad(lo, hi, mu + eps, sigma).0;
            let lp_mu_m = interval_logprob_and_grad(lo, hi, mu - eps, sigma).0;
            let fd_mu = (lp_mu_p - lp_mu_m) / (2.0 * eps);

            let ls = sigma.ln();
            let lp_ls_p = interval_logprob_and_grad(lo, hi, mu, (ls + eps).exp()).0;
            let lp_ls_m = interval_logprob_and_grad(lo, hi, mu, (ls - eps).exp()).0;
            let fd_ls = (lp_ls_p - lp_ls_m) / (2.0 * eps);

            let tol_mu = 1e-5 * (1.0 + fd_mu.abs());
            let tol_ls = 1e-5 * (1.0 + fd_ls.abs());
            assert!(
                (d_mu - fd_mu).abs() < tol_mu,
                "{name}: d_mu={d_mu} fd_mu={fd_mu}"
            );
            assert!(
                (d_ls - fd_ls).abs() < tol_ls,
                "{name}: d_ls={d_ls} fd_ls={fd_ls}"
            );
        }
    }

    #[test]
    fn truncated_normal_moments_match_analytic_identities() {
        // Half-normal Z | Z > 0: E[Z] = sqrt(2/pi), Var[Z] = 1 - 2/pi
        let (e_pos, v_pos) = truncated_normal_moments(0.0, f64::INFINITY, 0.0, 1.0);
        let inv_sqrt_half_pi = (2.0 / std::f64::consts::PI).sqrt();
        assert!((e_pos - inv_sqrt_half_pi).abs() < 1e-12, "e_pos={e_pos}");
        assert!(
            (v_pos - (1.0 - 2.0 / std::f64::consts::PI)).abs() < 1e-12,
            "v_pos={v_pos}"
        );

        // Symmetric negative half-normal Z | Z <= 0: E[Z] = -sqrt(2/pi), same variance.
        let (e_neg, v_neg) = truncated_normal_moments(f64::NEG_INFINITY, 0.0, 0.0, 1.0);
        assert!((e_neg + inv_sqrt_half_pi).abs() < 1e-12);
        assert!((v_neg - v_pos).abs() < 1e-12);

        // Symmetric interval [-c, c] around mu: E[Y*] == mu, Var[Y*] = sigma^2 * (1 - 2*c*phi(c)/(2*Phi(c)-1)).
        let mu = 2.5;
        let sigma = 1.7;
        let c = 1.2;
        let (e_sym, v_sym) = truncated_normal_moments(mu - c * sigma, mu + c * sigma, mu, sigma);
        let expected_vz = 1.0 - 2.0 * c * norm_pdf(c) / (2.0 * norm_cdf(c) - 1.0);
        assert!((e_sym - mu).abs() < 1e-12, "e_sym={e_sym}");
        assert!(
            (v_sym - sigma * sigma * expected_vz).abs() < 1e-12,
            "v_sym={v_sym} expected={}",
            sigma * sigma * expected_vz
        );

        // Point-exact observation returns (lo, 0.0); unconstrained returns (mu, sigma^2).
        assert_eq!(truncated_normal_moments(3.0, 3.0, mu, sigma), (3.0, 0.0));
        let (eu, vu) = truncated_normal_moments(f64::NEG_INFINITY, f64::INFINITY, mu, sigma);
        assert_eq!((eu, vu), (mu, sigma * sigma));

        // Deep-tail stability: |z| = 10 and |z| = 30 remain strictly finite and in bounds.
        for &(lo, hi) in &[
            (10.0, f64::INFINITY),
            (30.0, f64::INFINITY),
            (f64::NEG_INFINITY, -10.0),
            (f64::NEG_INFINITY, -30.0),
            (10.0, 11.0),
            (-11.0, -10.0),
            (30.0, 31.0),
        ] {
            let (e, v) = truncated_normal_moments(lo, hi, 0.0, 1.0);
            assert!(e.is_finite() && v.is_finite(), "({lo},{hi}): e={e} v={v}");
            assert!(e >= lo && e <= hi, "({lo},{hi}): e={e} out of bounds");
            assert!((1e-8..=1.0).contains(&v), "({lo},{hi}): v={v}");
        }
    }

    #[test]
    fn tobit_l2_recovers_beta_and_sigma_under_heavy_censoring_and_shifts_breakpoints() {
        let mut rng = ChaCha8Rng::seed_from_u64(2026);
        let n_train = 1200;
        let n_test = 600;
        let n = n_train + n_test;
        let true_b0 = -0.5;
        let true_b = [2.2, -1.6, 1.4];
        let true_sigma = 0.85;

        let mut x_dense = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut y_star = Vec::with_capacity(n);
        let mut n_cens = 0usize;

        // Censoring thresholds tuned so ~40% of observations are left or right censored.
        let left_cut = -1.6;
        let right_cut = 1.6;

        for i in 0..n {
            let row = vec![
                rand_normal(&mut rng),
                rand_normal(&mut rng),
                rand_normal(&mut rng),
            ];
            let mu = true_b0 + true_b[0] * row[0] + true_b[1] * row[1] + true_b[2] * row[2];
            let y = mu + true_sigma * rand_normal(&mut rng);
            y_star.push(y);
            if y <= left_cut {
                lo.push(f64::NEG_INFINITY);
                hi.push(left_cut);
                if i < n_train {
                    n_cens += 1;
                }
            } else if y > right_cut {
                lo.push(right_cut);
                hi.push(f64::INFINITY);
                if i < n_train {
                    n_cens += 1;
                }
            } else {
                // Rounded 1-dilution bin of width 1.0 around rounded integer log2 MIC
                let bin = y.round();
                lo.push(bin - 0.5);
                hi.push(bin + 0.5);
            }
            x_dense.push(row);
        }

        let cens_frac = n_cens as f64 / n_train as f64;
        assert!(
            cens_frac > 0.35 && cens_frac < 0.65,
            "expected ~40-50% censoring, got {cens_frac:.3}"
        );

        let fit_mask = Bits::from_indices(n, 0..n_train);
        let model = fit_tobit_l2_dense(&x_dense, &lo, &hi, &fit_mask, 1e-5);
        assert!(model.converged, "Tobit MLE failed to converge");
        let raw_b0 = model.raw_intercept();
        let raw_b = model.raw_beta(3);
        assert!(
            (raw_b0 - true_b0).abs() < 0.12,
            "intercept: got {raw_b0}, true {true_b0}"
        );
        for j in 0..3 {
            assert!(
                (raw_b[j] - true_b[j]).abs() < 0.15,
                "beta[{j}]: got {}, true {}",
                raw_b[j],
                true_b[j]
            );
        }
        assert!(
            (model.sigma - true_sigma).abs() < 0.10,
            "sigma: got {}, true {true_sigma}",
            model.sigma
        );

        // Zero-retraining breakpoint portability: train a frozen binary logistic
        // classifier at breakpoint t0 = 0.5 (using simple L2-regularized Newton/GD),
        // then evaluate both Tobit (without retraining!) and the frozen binary
        // logistic model at shifted breakpoints t0 + {-2, -1, +1} dilutions!
        let base_bp = 0.5;
        let y_bin_train: Vec<f64> = (0..n_train)
            .map(|i| if y_star[i] >= base_bp { 1.0 } else { 0.0 })
            .collect();
        // Fit logistic regression on (1, x_0, x_1, x_2) at base_bp via IRLS
        let mut w_log = [0.0_f64; 4];
        for _ in 0..25 {
            let mut g = [0.0_f64; 4];
            let mut h = [0.0_f64; 16];
            for i in 0..n_train {
                let f = [1.0, x_dense[i][0], x_dense[i][1], x_dense[i][2]];
                let z = w_log[0] + w_log[1] * f[1] + w_log[2] * f[2] + w_log[3] * f[3];
                let p = 1.0 / (1.0 + (-z).exp());
                let r = p - y_bin_train[i];
                let wt = (p * (1.0 - p)).max(1e-6);
                for a in 0..4 {
                    g[a] += r * f[a];
                    for b in 0..4 {
                        h[a * 4 + b] += wt * f[a] * f[b];
                    }
                }
            }
            for a in 0..4 {
                h[a * 4 + a] += 1e-4;
            }
            let l = cholesky_with_jitter(&h, 4);
            let step = cholesky_solve(&l, &g, 4);
            for (w, s) in w_log.iter_mut().zip(&step) {
                *w -= *s;
            }
        }

        let mu_test = model.predict_mu_dense(&x_dense[n_train..]);
        let brier_and_acc = |probs: &[f64], truth: &[bool]| -> (f64, f64) {
            let mut brier = 0.0;
            let mut acc = 0usize;
            for (&p, &t) in probs.iter().zip(truth) {
                let y = if t { 1.0 } else { 0.0 };
                brier += (p - y).powi(2);
                if (p >= 0.5) == t {
                    acc += 1;
                }
            }
            (brier / truth.len() as f64, acc as f64 / truth.len() as f64)
        };

        let frozen_log_probs: Vec<f64> = (n_train..n)
            .map(|i| {
                let z = w_log[0]
                    + w_log[1] * x_dense[i][0]
                    + w_log[2] * x_dense[i][1]
                    + w_log[3] * x_dense[i][2];
                1.0 / (1.0 + (-z).exp())
            })
            .collect();

        for delta in [-2.0, -1.0, 1.0] {
            let bp = base_bp + delta;
            let truth: Vec<bool> = (n_train..n).map(|i| y_star[i] >= bp).collect();
            let tobit_probs: Vec<f64> = mu_test
                .iter()
                .map(|&m| prob_ge(m, model.sigma, bp))
                .collect();
            let (brier_tobit, acc_tobit) = brier_and_acc(&tobit_probs, &truth);
            let (brier_log, acc_log) = brier_and_acc(&frozen_log_probs, &truth);

            // Tobit holds sharp calibration and beats the frozen binary classifier!
            assert!(
                brier_tobit < 0.08,
                "shift {delta}: Tobit Brier={brier_tobit:.4} not well calibrated"
            );
            assert!(
                brier_tobit < brier_log - 0.02,
                "shift {delta}: Tobit Brier={brier_tobit:.4} did not beat frozen logistic {brier_log:.4}"
            );
            assert!(
                acc_tobit > acc_log + 0.02,
                "shift {delta}: Tobit acc={acc_tobit:.4} did not beat frozen logistic {acc_log:.4}"
            );
        }
    }

    #[test]
    fn tobit_re_crossed_recovers_fixed_and_variance_components_under_censoring() {
        let mut rng = ChaCha8Rng::seed_from_u64(777);
        let n_sites = 18;
        let n_lins = 28;
        let n = 1200;

        let true_beta = [-0.4, 1.8, -1.2];
        let true_sigma_site = 0.75;
        let true_sigma_lin = 0.90;
        let true_sigma_res = [0.55, 1.15];

        let true_u: Vec<f64> = (0..n_sites)
            .map(|_| true_sigma_site * rand_normal(&mut rng))
            .collect();
        let true_v: Vec<f64> = (0..n_lins)
            .map(|_| true_sigma_lin * rand_normal(&mut rng))
            .collect();

        let mut x_fixed = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        let mut quality_codes = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);

        for i in 0..n {
            let s = rng.random_range(0..n_sites);
            let l = rng.random_range(0..n_lins);
            let q = i % 2;
            let x1 = rand_normal(&mut rng);
            let x2 = rand_normal(&mut rng);
            let y_star = true_beta[0]
                + true_beta[1] * x1
                + true_beta[2] * x2
                + true_u[s]
                + true_v[l]
                + true_sigma_res[q] * rand_normal(&mut rng);

            if y_star <= -2.5 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-2.5);
            } else if y_star > 2.5 {
                lo.push(2.5);
                hi.push(f64::INFINITY);
            } else {
                // Interval bin width 0.5 so censoring is genuine interval censoring
                let bin = (y_star * 2.0).round() * 0.5;
                lo.push(bin - 0.25);
                hi.push(bin + 0.25);
            }
            x_fixed.push(vec![1.0, x1, x2]);
            site_ids.push(s);
            lineage_ids.push(l);
            quality_codes.push(q);
        }

        let fit_mask = Bits::ones(n);
        let model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );

        assert!(
            model.converged,
            "Laplace-EM did not converge in {} iters",
            model.iters
        );
        assert_eq!(model.site_levels.len(), n_sites);
        assert_eq!(model.lineage_levels.len(), n_lins);
        assert_eq!(model.sigma_resid.len(), 2);

        // Fixed effects recovered accurately despite large site & lineage random effects.
        assert!(
            (model.beta[1] - true_beta[1]).abs() < 0.12,
            "beta[1]: got {}, true {}",
            model.beta[1],
            true_beta[1]
        );
        assert!(
            (model.beta[2] - true_beta[2]).abs() < 0.12,
            "beta[2]: got {}, true {}",
            model.beta[2],
            true_beta[2]
        );
        let realized_u_rms = (true_u.iter().map(|v| v * v).sum::<f64>() / n_sites as f64).sqrt();
        let realized_v_rms = (true_v.iter().map(|v| v * v).sum::<f64>() / n_lins as f64).sqrt();
        // Variance components match realized cluster RMS and true population parameters.
        assert!(
            (model.sigma_site - realized_u_rms).abs() < 0.12,
            "sigma_site: got {}, realized_rms {realized_u_rms} (true {true_sigma_site})",
            model.sigma_site
        );
        assert!(
            (model.sigma_lineage - realized_v_rms).abs() < 0.12,
            "sigma_lineage: got {}, realized_rms {realized_v_rms} (true {true_sigma_lin})",
            model.sigma_lineage
        );
        assert!(
            (model.sigma_resid[0] - true_sigma_res[0]).abs() < 0.15,
            "sigma_resid[0]: got {}, true {}",
            model.sigma_resid[0],
            true_sigma_res[0]
        );
        assert!(
            (model.sigma_resid[1] - true_sigma_res[1]).abs() < 0.18,
            "sigma_resid[1]: got {}, true {}",
            model.sigma_resid[1],
            true_sigma_res[1]
        );
        assert!(model.sigma_resid[1] > model.sigma_resid[0] + 0.35);
        assert!(model.site_icc > 0.1 && model.site_icc < 0.6);
        assert!(model.lineage_icc > 0.15 && model.lineage_icc < 0.65);

        // Population predictions strip site/lineage bias and are strictly linear in X_fixed.
        let pop_mu = model.predict_population_mu(&x_fixed);
        let pop_p = model.predict_population_prob_ge(&x_fixed, 0.5);
        assert_eq!(pop_mu.len(), n);
        assert!(pop_p.iter().all(|&p| (0.0..=1.0).contains(&p)));
    }

    #[test]
    fn tobit_bitmatrix_and_re_ignore_samples_outside_fit_mask_bit_for_bit() {
        let n = 80;
        let f0: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let f1: Vec<usize> = (0..n).filter(|i| i % 3 == 0).collect();
        let f_const_fit: Vec<usize> = (50..80).collect();
        let x_a = matrix(&[f0.clone(), f1.clone(), f_const_fit], n);

        let f0_b: Vec<usize> = f0.into_iter().filter(|&i| i < 50).collect();
        let f1_b: Vec<usize> = f1.into_iter().filter(|&i| i < 50).chain(50..80).collect();
        let x_b = matrix(&[f0_b, f1_b, vec![]], n);

        let mut lo_a = vec![0.0; n];
        let mut hi_a = vec![0.0; n];
        for i in 0..n {
            let v = if i % 2 == 0 { 2.0 } else { -1.0 } + if i % 3 == 0 { 1.0 } else { 0.0 };
            let c = match i % 5 {
                0 => Censor::AtMost,
                4 => Censor::Above,
                _ => Censor::Exact,
            };
            let (l, h) = mic_to_interval(v, c, false);
            lo_a[i] = l;
            hi_a[i] = h;
        }
        let mut lo_b = lo_a.clone();
        let mut hi_b = hi_a.clone();
        for i in 50..n {
            lo_b[i] = 99.0;
            hi_b[i] = f64::INFINITY;
        }

        let fit_mask = Bits::from_indices(n, 0..50);
        let ma = fit_tobit_l2(&x_a, &lo_a, &hi_a, &fit_mask, &[0, 1, 2], 0.1);
        let mb = fit_tobit_l2(&x_b, &lo_b, &hi_b, &fit_mask, &[0, 1, 2], 0.1);
        assert_eq!(ma.features, vec![0, 1]);
        assert_eq!(ma.features, mb.features);
        assert_eq!(ma.intercept.to_bits(), mb.intercept.to_bits());
        assert_eq!(ma.log_sigma.to_bits(), mb.log_sigma.to_bits());
        assert_eq!(ma.iterations, mb.iterations);
        for (&wa, &wb) in ma.weights.iter().zip(&mb.weights) {
            assert_eq!(wa.to_bits(), wb.to_bits());
        }

        // Crossed RE must also be bit-for-bit identical when test rows (50..80)
        // have mutated targets, unseen sites, unseen lineages, and unseen qualities!
        let mut xf_a = Vec::with_capacity(n);
        let mut xf_b = Vec::with_capacity(n);
        let mut s_a = Vec::with_capacity(n);
        let mut s_b = Vec::with_capacity(n);
        let mut l_a = Vec::with_capacity(n);
        let mut l_b = Vec::with_capacity(n);
        let mut q_a = Vec::with_capacity(n);
        let mut q_b = Vec::with_capacity(n);
        for i in 0..n {
            let row = vec![1.0, (i % 2 == 0) as u8 as f64, (i % 3 == 0) as u8 as f64];
            xf_a.push(row.clone());
            xf_b.push(if i < 50 { row } else { vec![1.0, 42.0, -17.0] });
            s_a.push(i % 4);
            s_b.push(if i < 50 { i % 4 } else { 999 });
            l_a.push(i % 5);
            l_b.push(if i < 50 { i % 5 } else { 888 });
            q_a.push(i % 2);
            q_b.push(if i < 50 { i % 2 } else { 77 });
        }
        let ra = fit_tobit_re_crossed(&xf_a, &lo_a, &hi_a, &s_a, &l_a, &q_a, &fit_mask);
        let rb = fit_tobit_re_crossed(&xf_b, &lo_b, &hi_b, &s_b, &l_b, &q_b, &fit_mask);
        assert_eq!(ra.beta.len(), rb.beta.len());
        for (&ba, &bb) in ra.beta.iter().zip(&rb.beta) {
            assert_eq!(ba.to_bits(), bb.to_bits());
        }
        assert_eq!(ra.site_levels, rb.site_levels);
        assert_eq!(ra.lineage_levels, rb.lineage_levels);
        assert_eq!(ra.quality_levels, rb.quality_levels);
        assert_eq!(ra.sigma_site.to_bits(), rb.sigma_site.to_bits());
        assert_eq!(ra.sigma_lineage.to_bits(), rb.sigma_lineage.to_bits());
        assert_eq!(ra.sigma_resid.len(), rb.sigma_resid.len());
        for (&sa, &sb) in ra.sigma_resid.iter().zip(&rb.sigma_resid) {
            assert_eq!(sa.to_bits(), sb.to_bits());
        }
        assert_eq!(ra.iters, rb.iters);
    }

    #[test]
    fn quality_scales_recover_heteroskedastic_noise_levels() {
        let mut rng = ChaCha8Rng::seed_from_u64(99);
        let n = 600;
        let true_sigmas = [0.4, 1.6];
        let mu = vec![0.0; n];
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut q = Vec::with_capacity(n);
        for i in 0..n {
            let qi = i % 2;
            let y = true_sigmas[qi] * rand_normal(&mut rng);
            let b = (y * 2.0).round() * 0.5;
            lo.push(b - 0.25);
            hi.push(b + 0.25);
            q.push(qi);
        }
        let sigmas = fit_tobit_quality_scales(&lo, &hi, &mu, &q, &Bits::ones(n));
        assert_eq!(sigmas.len(), 2);
        assert!((sigmas[0] - 0.4).abs() < 0.08, "sigmas[0]={}", sigmas[0]);
        assert!((sigmas[1] - 1.6).abs() < 0.18, "sigmas[1]={}", sigmas[1]);
    }

    #[test]
    fn tobit_handles_empty_constant_one_sided_and_lambda_shrinkage() {
        let n = 60;
        let x = matrix(
            &[
                (0..n).filter(|i| i % 2 == 0).collect(),
                (0..n).filter(|i| i % 3 == 0).collect(),
                vec![],           // all 0
                (0..n).collect(), // all 1
            ],
            n,
        );
        let fit_mask = Bits::from_indices(n, 0..45);
        let vals: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 2.0 } else { -1.0 } + if i % 3 == 0 { 1.0 } else { 0.0 })
            .collect();
        let cens = vec![Censor::Exact; n];
        let (lo, hi) = mics_to_intervals(&vals, &cens, false);

        // Empty mask
        let empty = Bits::zeros(n);
        let me = fit_tobit_l2(&x, &lo, &hi, &empty, &[0, 1], 0.1);
        assert!(me.features.is_empty() && me.iterations == 0 && me.sigma == 1.0 && !me.converged);

        // Constant features only -> optimizes null (intercept, log_sigma) cleanly
        let mc = fit_tobit_l2(&x, &lo, &hi, &fit_mask, &[2, 3], 0.1);
        assert!(
            mc.features.is_empty()
                && mc.converged
                && mc.intercept.is_finite()
                && mc.sigma.is_finite()
        );

        // One-sided all-AtMost and all-Above folds stay finite without diverging
        // and report non-converged.
        for c in [Censor::AtMost, Censor::Above] {
            let (lo1, hi1) = mics_to_intervals(&vec![1.0; n], &vec![c; n], false);
            let m1 = fit_tobit_l2(&x, &lo1, &hi1, &fit_mask, &[0, 1], 0.1);
            assert!(
                m1.features.is_empty()
                    && m1.iterations == 0
                    && !m1.converged
                    && m1.intercept.is_finite()
            );
        }

        // L2 weight norm shrinks monotonically as lambda rises across TOBIT_LAMBDAS
        let mut prev_norm = f64::INFINITY;
        for &lam in &TOBIT_LAMBDAS {
            let m = fit_tobit_l2(&x, &lo, &hi, &fit_mask, &[0, 1], lam);
            let norm: f64 = m.weights.iter().map(|w| w * w).sum::<f64>().sqrt();
            assert!(
                norm < prev_norm,
                "lambda={lam}: norm={norm} did not shrink below {prev_norm}"
            );
            prev_norm = norm;
        }
    }

    #[test]
    fn cli_spec_runner_supports_both_modes_and_breakpoint_shifts() {
        let mut rng = ChaCha8Rng::seed_from_u64(314);
        let n = 240;
        let mut x = Vec::with_capacity(n);
        let mut mic_log2 = Vec::with_capacity(n);
        let mut censor = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        let mut quality_codes = Vec::with_capacity(n);
        for i in 0..n {
            let f0 = if rng.random_bool(0.5) { 1.0 } else { 0.0 };
            let f1 = if rng.random_bool(0.4) { 1.0 } else { 0.0 };
            let s = rng.random_range(0..6);
            let l = rng.random_range(0..10);
            let q = i % 2;
            let y = -1.5
                + 2.5 * f0
                + 1.5 * f1
                + (s as f64 - 2.5) * 0.25
                + (l as f64 - 4.5) * 0.15
                + 0.6 * rand_normal(&mut rng);
            let v = y.round();
            if v <= -2.0 {
                mic_log2.push(-2.0);
                censor.push("<=".to_string());
            } else if v >= 4.0 {
                mic_log2.push(3.0);
                censor.push(">".to_string());
            } else {
                mic_log2.push(v);
                censor.push("exact".to_string());
            }
            x.push(vec![f0, f1]);
            site_ids.push(s);
            lineage_ids.push(l);
            quality_codes.push(q);
        }
        let fit_mask: Vec<bool> = (0..n).map(|i| i < 150).collect();
        let val_mask: Vec<bool> = (0..n).map(|i| (150..190).contains(&i)).collect();
        let test_mask: Vec<bool> = (0..n).map(|i| i >= 190).collect();
        let spec = TobitCliSpec {
            mode: "both".to_string(),
            x,
            lo: None,
            hi: None,
            mic_log2: Some(mic_log2),
            censor: Some(censor),
            point_exact: false,
            fit_mask: Some(fit_mask),
            val_mask: Some(val_mask),
            test_mask: Some(test_mask),
            site_ids: Some(site_ids),
            lineage_ids: Some(lineage_ids),
            quality_codes: Some(quality_codes),
            lambda: None,
            lambdas: Some(vec![1e-3, 1e-1, 1.0]),
            fixed_ridge: None,
            has_intercept: false,
            max_iters: Some(150),
            tol: Some(1e-5),
            breakpoints_log2: vec![-0.5, 0.5, 1.5],
            fold_breakpoint_r_above: Some(1),
            feature_names: Some(vec!["gene_a".to_string(), "gene_b".to_string()]),
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        let rep = run_cli_spec(&spec).unwrap();
        assert_eq!(rep.format, TOBIT_REPORT_FORMAT);
        assert_eq!((rep.n_fit, rep.n_val, rep.n_test), (150, 40, 50));
        let l2 = rep.tobit.as_ref().unwrap();
        let re = rep.tobit_re.as_ref().unwrap();
        assert!(l2.converged && l2.sigma > 0.0 && l2.test_nll.unwrap().is_finite());
        assert_eq!(l2.quality_sigmas.as_ref().unwrap().len(), 2);
        assert_eq!(l2.prob_ge_by_breakpoint.len(), 3);
        assert_eq!(l2.breakpoint_portability.len(), 4);
        assert!(re.converged && re.marginal_sigma > 0.0 && re.test_nll.unwrap().is_finite());
        assert_eq!(re.site_levels.len(), 6);
        assert_eq!(re.lineage_levels.len(), 10);
        assert_eq!(re.sigma_resid.len(), 2);
        assert_eq!(re.quality_counts.len(), 2);
        assert_eq!(re.quality_pooled.len(), 2);
        assert_eq!(re.breakpoint_portability.len(), 4);
    }

    #[test]
    fn tobit_re_and_quality_scales_pool_singleton_and_tiny_quality_strata() {
        let mut rng = ChaCha8Rng::seed_from_u64(404);
        let n_main = 200;
        let n = n_main + 3;
        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        let mut quality_codes = Vec::with_capacity(n);

        for i in 0..n_main {
            let f1 = if i % 2 == 0 { 1.0 } else { 0.0 };
            let s = i % 6;
            let l = i % 10;
            let y = -1.0
                + 2.2 * f1
                + 0.35 * (s as f64 - 2.5)
                + 0.25 * (l as f64 - 4.5)
                + 0.65 * rand_normal(&mut rng);
            let bin = y.round();
            if bin <= -2.0 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-1.5);
            } else if bin >= 3.0 {
                lo.push(2.5);
                hi.push(f64::INFINITY);
            } else {
                lo.push(bin - 0.5);
                hi.push(bin + 0.5);
            }
            x_fixed.push(vec![1.0, f1]);
            site_ids.push(s);
            lineage_ids.push(l);
            quality_codes.push(0);
        }

        // Singleton (n=1) right-censored extreme outlier quality stratum (agar-like).
        x_fixed.push(vec![1.0, 0.0]);
        lo.push(6.5);
        hi.push(f64::INFINITY);
        site_ids.push(0);
        lineage_ids.push(0);
        quality_codes.push(1);

        // Tiny (n=2) quality stratum whose wide intervals both contain mu.
        for k in 0..2 {
            x_fixed.push(vec![1.0, 0.0]);
            lo.push(-2.0);
            hi.push(2.0);
            site_ids.push(k + 1);
            lineage_ids.push(k + 1);
            quality_codes.push(2);
        }

        let fit_mask = Bits::ones(n);
        let model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(
            model.converged,
            "RE fit with singleton stratum did not converge in {} iters",
            model.iters
        );
        assert_eq!(model.quality_levels, vec![0, 1, 2]);
        assert_eq!(model.quality_counts, vec![n_main, 1, 2]);
        assert_eq!(model.quality_pooled, vec![false, true, true]);
        assert!(
            (0.2..=2.0).contains(&model.sigma_resid_pooled),
            "pooled sigma out of range: {}",
            model.sigma_resid_pooled
        );
        for (idx, &s) in model.sigma_resid.iter().enumerate() {
            assert!(
                s.is_finite() && (0.2..=2.0).contains(&s),
                "quality tier {idx} sigma={s} blew up or collapsed"
            );
            if model.quality_pooled[idx] {
                assert!(
                    (s - model.sigma_resid_pooled).abs() < 0.05,
                    "pooled tier {idx} sigma={s} drifted from pooled={}",
                    model.sigma_resid_pooled
                );
            }
        }

        // Also check fit_tobit_quality_scales on singleton, tiny, and all-containing-mu strata.
        let mut q_lo = Vec::with_capacity(233);
        let mut q_hi = Vec::with_capacity(233);
        let mut q_mu = Vec::with_capacity(233);
        let mut q_codes = Vec::with_capacity(233);
        for _ in 0..200 {
            let b = (0.8 * rand_normal(&mut rng)).round();
            q_lo.push(b - 0.5);
            q_hi.push(b + 0.5);
            q_mu.push(0.0);
            q_codes.push(0);
        }
        // Singleton censored outlier
        q_lo.push(10.0);
        q_hi.push(f64::INFINITY);
        q_mu.push(0.0);
        q_codes.push(1);
        // Tiny (n=2) all-containing-mu
        for _ in 0..2 {
            q_lo.push(-0.5);
            q_hi.push(0.5);
            q_mu.push(0.0);
            q_codes.push(2);
        }
        // Medium (n=30) all-containing-mu (would collapse to e^-4 = 0.018 without guard)
        for _ in 0..30 {
            q_lo.push(-0.5);
            q_hi.push(0.5);
            q_mu.push(0.0);
            q_codes.push(3);
        }
        let q_sigmas = fit_tobit_quality_scales(&q_lo, &q_hi, &q_mu, &q_codes, &Bits::ones(233));
        assert_eq!(q_sigmas.len(), 4);
        for (idx, &s) in q_sigmas.iter().enumerate() {
            assert!(
                s.is_finite() && (0.2..=2.0).contains(&s),
                "fit_tobit_quality_scales tier {idx}: sigma={s}"
            );
        }
        assert!((q_sigmas[1] - q_sigmas[2]).abs() < 1e-12);
        assert!((q_sigmas[3] - q_sigmas[1]).abs() < 1e-12);
    }

    #[test]
    fn tobit_re_detects_aliased_and_nested_site_lineage_designs() {
        let mut rng = ChaCha8Rng::seed_from_u64(505);
        let n = 120;
        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        for _ in 0..n {
            let x1 = rand_normal(&mut rng);
            let y = 0.5 + 1.5 * x1 + 0.6 * rand_normal(&mut rng);
            let b = y.round();
            x_fixed.push(vec![1.0, x1]);
            lo.push(b - 0.5);
            hi.push(b + 0.5);
        }
        let quals = vec![0usize; n];
        let mask = Bits::ones(n);

        // 1-to-1 aliased site == lineage.
        let alias_ids: Vec<usize> = (0..n).map(|i| i % 6).collect();
        let m_alias =
            fit_tobit_re_crossed(&x_fixed, &lo, &hi, &alias_ids, &alias_ids, &quals, &mask);
        assert!(
            m_alias.aliasing_warning.is_some(),
            "expected aliasing_warning for 1-to-1 site==lineage"
        );

        // Nested: every lineage appears in exactly one site.
        let lineage_nested_ids: Vec<usize> = (0..n).map(|i| i % 6).collect();
        let site_nested_ids: Vec<usize> = (0..n).map(|i| (i % 6) / 2).collect();
        let m_nested = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_nested_ids,
            &lineage_nested_ids,
            &quals,
            &mask,
        );
        assert!(
            m_nested.aliasing_warning.is_some(),
            "expected aliasing_warning for lineages nested inside sites"
        );

        // Properly crossed site and lineage design.
        let site_crossed_ids: Vec<usize> = (0..n).map(|i| i % 4).collect();
        let lineage_crossed_ids: Vec<usize> = (0..n).map(|i| i % 5).collect();
        let m_crossed = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_crossed_ids,
            &lineage_crossed_ids,
            &quals,
            &mask,
        );
        assert!(
            m_crossed.aliasing_warning.is_none(),
            "unexpected aliasing_warning for crossed design: {:?}",
            m_crossed.aliasing_warning
        );
    }

    #[test]
    fn tobit_re_collinear_fixed_vs_lineage_avoids_population_bias_and_supports_group_prediction() {
        let mut rng = ChaCha8Rng::seed_from_u64(606);
        let n = 800;
        let true_u = [0.3, -0.2, 0.1, -0.2];
        let true_v = [0.1, 0.2, -0.1, -0.2];

        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        let mut true_pop = Vec::with_capacity(n);

        for i in 0..n {
            // Lineage 3 = L4 (50%), Lineages 0..3 = non-L4 (50%).
            let lin = if i < n / 2 { 3 } else { i % 3 };
            let site = i % 4;
            // Neutral lineage-defining marker (mimicking katG@R463L): 99% non-L4 vs 1% L4.
            let discordant = i % 100 == 0;
            let r463l = if (lin == 3) == discordant { 1.0 } else { 0.0 };
            // True causal mutation (mimicking katG@S315T): +3.5 dilutions across all lineages.
            let s315t = if rng.random_bool(0.30) { 1.0 } else { 0.0 };

            let pop_mu = -2.0 + 3.5 * s315t;
            let mut y = pop_mu + true_u[site] + true_v[lin] + 0.6 * rand_normal(&mut rng);
            if discordant {
                // Confounded discordant isolates that previously caused beta[2] and v_lin[L4]
                // to split into canceling +2 / -2 opposites.
                y += if r463l > 0.5 { 2.0 } else { -2.0 };
            }
            let bin = y.round();
            if bin <= -3.0 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-2.5);
            } else if bin >= 3.0 {
                lo.push(2.5);
                hi.push(f64::INFINITY);
            } else {
                lo.push(bin - 0.5);
                hi.push(bin + 0.5);
            }
            x_fixed.push(vec![1.0, s315t, r463l]);
            site_ids.push(site);
            lineage_ids.push(lin);
            true_pop.push(pop_mu);
        }

        let quals = vec![0usize; n];
        let mask = Bits::ones(n);
        // Run with the exact default `collinear_ridge: false` used by `micplan`
        // and the benchmark runner: opposite-sign RE cancellation must be caught
        // and regularized automatically without needing `collinear_ridge: true`.
        let cfg = CrossedReConfig {
            fixed_ridge: 1.0,
            ..CrossedReConfig::default()
        };
        assert!(!cfg.collinear_ridge);
        let model = fit_tobit_re_crossed_with_config(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quals,
            &mask,
            &cfg,
        );
        assert!(model.converged, "collinear RE fit failed to converge");
        assert!(
            model
                .collinear_fixed_warning
                .as_deref()
                .is_some_and(|w| w.contains("opposite-sign RE cancellation")),
            "expected opposite-sign RE cancellation warning for 99%/1% lineage-collinear column, got {:?}",
            model.collinear_fixed_warning
        );
        assert!(
            (model.beta[1] - 3.5).abs() < 0.25,
            "beta[1]={}",
            model.beta[1]
        );
        assert!(model.beta[2].abs() < 0.25, "beta[2]={}", model.beta[2]);

        // Unweighted group-level means of u_site and v_lin must be centered at 0.
        let u_mean: f64 = model.u_site.iter().sum::<f64>() / model.u_site.len() as f64;
        let v_mean: f64 = model.v_lin.iter().sum::<f64>() / model.v_lin.len() as f64;
        assert!(u_mean.abs() < 1e-10, "u_site group mean={u_mean}");
        assert!(v_mean.abs() < 1e-10, "v_lin group mean={v_mean}");

        // Population predictions must NOT suffer a 2-dilution L4 vs non-L4 bias.
        let pop_pred = model.predict_population_mu(&x_fixed);
        let mae = pop_pred
            .iter()
            .zip(&true_pop)
            .map(|(p, t)| (p - t).abs())
            .sum::<f64>()
            / n as f64;
        let half = n / 2;
        let l4_bias = pop_pred[..half]
            .iter()
            .zip(&true_pop[..half])
            .map(|(p, t)| p - t)
            .sum::<f64>()
            / half as f64;
        let non_l4_bias = pop_pred[half..]
            .iter()
            .zip(&true_pop[half..])
            .map(|(p, t)| p - t)
            .sum::<f64>()
            / half as f64;
        assert!(mae < 0.35, "population MAE too large: {mae}");
        assert!(l4_bias.abs() < 0.35, "L4 population bias={l4_bias}");
        assert!(
            non_l4_bias.abs() < 0.35,
            "non-L4 population bias={non_l4_bias}"
        );

        // Group-aware prediction helper matches population, conditional, and within-lineage modes.
        let none_pred = model.predict_mu_with_groups(&x_fixed, None, None);
        let cond_pred = model.predict_conditional_mu(&x_fixed, &site_ids, &lineage_ids);
        let both_pred = model.predict_mu_with_groups(&x_fixed, Some(&site_ids), Some(&lineage_ids));
        let lin_only = model.predict_mu_with_groups(&x_fixed, None, Some(&lineage_ids));
        for i in 0..n {
            assert_eq!(none_pred[i].to_bits(), pop_pred[i].to_bits());
            assert_eq!(both_pred[i].to_bits(), cond_pred[i].to_bits());
            let expected_lin = pop_pred[i] + model.lineage_effect(lineage_ids[i]);
            assert!((lin_only[i] - expected_lin).abs() < 1e-12);
        }

        // Explicit collinear_ridge toggle: default is false (including serde);
        // unconditional ridge adds extra_ridge immediately on Pass 1, while the
        // default starts with base fixed_ridge and activates only on opposite-sign
        // RE cancellation.
        assert!(!CrossedReConfig::default().collinear_ridge);
        let parsed_cfg: CrossedReConfig = serde_json::from_str("{}").unwrap();
        assert!(!parsed_cfg.collinear_ridge);

        let fit_x_refs: Vec<&[f64]> = x_fixed.iter().map(Vec::as_slice).collect();
        let site_counts = [n / 4; 4];
        let mut lin_counts = [0usize; 4];
        for &l in &lineage_ids {
            lin_counts[l] += 1;
        }
        let cfg_uncond = CrossedReConfig {
            fixed_ridge: 1.0,
            collinear_ridge: true,
            ..CrossedReConfig::default()
        };
        let (ridges_on, infos_on, warn_on) = build_fixed_ridges_and_collinearity_warning(
            &fit_x_refs,
            &site_ids,
            &lineage_ids,
            &site_counts,
            &lin_counts,
            true,
            &cfg_uncond,
        );
        let (ridges_off, infos_off, warn_off) = build_fixed_ridges_and_collinearity_warning(
            &fit_x_refs,
            &site_ids,
            &lineage_ids,
            &site_counts,
            &lin_counts,
            true,
            &cfg,
        );
        assert!(warn_on.is_some() && warn_off.is_some());
        assert_eq!(infos_on.len(), 1);
        assert_eq!(infos_off.len(), 1);
        assert_eq!(ridges_off, [0.0, 1.0, 1.0]);
        assert!(ridges_on[2] > ridges_off[2]);
    }

    #[test]
    fn tobit_re_converges_on_heavily_censored_unbalanced_multisite_data() {
        for (case_idx, true_site_sd) in [(0u64, 0.35_f64), (1u64, 0.0_f64)] {
            let mut rng = ChaCha8Rng::seed_from_u64(808 + case_idx);
            let n = 360;
            let p_feat = 10;
            let n_sites = 20;
            let n_lins = 20;

            let true_lin_sd = 0.45_f64;
            let true_u: Vec<f64> = (0..n_sites)
                .map(|_| true_site_sd * rand_normal(&mut rng))
                .collect();
            let true_v: Vec<f64> = (0..n_lins)
                .map(|_| true_lin_sd * rand_normal(&mut rng))
                .collect();
            let true_b = [2.5, -1.8, 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];

            let mut x_fixed = Vec::with_capacity(n);
            let mut lo = Vec::with_capacity(n);
            let mut hi = Vec::with_capacity(n);
            let mut site_ids = Vec::with_capacity(n);
            let mut lineage_ids = Vec::with_capacity(n);
            let mut quality_codes = Vec::with_capacity(n);

            for i in 0..n {
                let mut row = Vec::with_capacity(1 + p_feat);
                row.push(1.0);
                let mut lin_pred = -2.5;
                for &bj in &true_b {
                    let xij = if rng.random_bool(0.22) { 1.0 } else { 0.0 };
                    row.push(xij);
                    lin_pred += bj * xij;
                }
                let u_draw: f64 = rng.random_range(0.0_f64..1.0_f64);
                let v_draw: f64 = rng.random_range(0.0_f64..1.0_f64);
                let s = ((u_draw.powf(2.2) * n_sites as f64) as usize).min(n_sites - 1);
                let l = ((v_draw.powf(2.0) * n_lins as f64) as usize).min(n_lins - 1);
                let q = usize::from(i >= n - 4);
                let y = lin_pred + true_u[s] + true_v[l] + 0.65 * rand_normal(&mut rng);
                if y <= -1.5 {
                    lo.push(f64::NEG_INFINITY);
                    hi.push(-1.5);
                } else if y >= 1.5 {
                    lo.push(1.5);
                    hi.push(f64::INFINITY);
                } else {
                    let bin = y.round();
                    lo.push(bin - 0.5);
                    hi.push(bin + 0.5);
                }
                x_fixed.push(row);
                site_ids.push(s);
                lineage_ids.push(l);
                quality_codes.push(q);
            }

            let cfg = CrossedReConfig {
                fixed_ridge: 1.0,
                max_iters: 100,
                tol: 1e-4,
                ..CrossedReConfig::default()
            };
            let model = fit_tobit_re_crossed_with_config(
                &x_fixed,
                &lo,
                &hi,
                &site_ids,
                &lineage_ids,
                &quality_codes,
                &Bits::ones(n),
                &cfg,
            );
            assert!(
                model.converged && (2..=100).contains(&model.iters),
                "case {case_idx} failed to converge: iters={}",
                model.iters
            );
            assert_eq!(model.quality_pooled, vec![false, true]);
            assert!(model.beta.iter().all(|v| v.is_finite()));
            for &s in &model.sigma_resid {
                assert!(s.is_finite() && (0.1..=3.0).contains(&s), "sigma={s}");
            }
            if true_site_sd == 0.0 {
                assert!(
                    model.sigma_site < 0.15,
                    "zero-variance site SD stayed too high: {}",
                    model.sigma_site
                );
            }
        }
    }

    #[test]
    fn interval_logprob_rejects_degenerate_infinite_intervals() {
        for &(lo, hi) in &[
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
            (f64::INFINITY, f64::INFINITY),
        ] {
            for point_exact in [false, true] {
                assert!(
                    std::panic::catch_unwind(|| {
                        interval_logprob_and_grad_with_mode(lo, hi, 0.0, 1.0, point_exact)
                    })
                    .is_err(),
                    "expected panic for degenerate ({lo}, {hi}) with point_exact={point_exact}"
                );
            }
            assert!(
                std::panic::catch_unwind(|| truncated_normal_moments(lo, hi, 0.0, 1.0)).is_err(),
                "expected panic in truncated_normal_moments for degenerate ({lo}, {hi})"
            );

            // Fitting entry points must also reject degenerate infinite intervals on fit_mask.
            assert!(
                std::panic::catch_unwind(|| {
                    let x_bm = matrix(&[vec![0]], 2);
                    let mask = Bits::ones(2);
                    fit_tobit_l2(&x_bm, &[lo, 0.0], &[hi, 1.0], &mask, &[0], 0.1)
                })
                .is_err(),
                "expected panic in fit_tobit_l2 for degenerate ({lo}, {hi})"
            );
            assert!(
                std::panic::catch_unwind(|| {
                    let x_dense = [vec![0.0], vec![1.0]];
                    let mask = Bits::ones(2);
                    fit_tobit_l2_dense(&x_dense, &[lo, 0.0], &[hi, 1.0], &mask, 0.1)
                })
                .is_err(),
                "expected panic in fit_tobit_l2_dense for degenerate ({lo}, {hi})"
            );
            assert!(
                std::panic::catch_unwind(|| {
                    let x_fixed = [vec![1.0, 0.0], vec![1.0, 1.0]];
                    let mask = Bits::ones(2);
                    fit_tobit_re_crossed_with_config(
                        &x_fixed,
                        &[lo, 0.0],
                        &[hi, 1.0],
                        &[0, 1],
                        &[0, 1],
                        &[0, 0],
                        &mask,
                        &CrossedReConfig::default(),
                    )
                })
                .is_err(),
                "expected panic in fit_tobit_re_crossed_with_config for degenerate ({lo}, {hi})"
            );

            // CLI spec runner must return Err rather than panicking.
            let spec = TobitCliSpec {
                mode: "both".to_string(),
                x: vec![vec![0.0], vec![1.0]],
                lo: Some(vec![Some(lo), Some(0.0)]),
                hi: Some(vec![Some(hi), Some(1.0)]),
                mic_log2: None,
                censor: None,
                point_exact: false,
                fit_mask: None,
                val_mask: None,
                test_mask: None,
                site_ids: None,
                lineage_ids: None,
                quality_codes: None,
                lambda: None,
                lambdas: None,
                fixed_ridge: None,
                has_intercept: false,
                max_iters: Some(10),
                tol: Some(1e-5),
                breakpoints_log2: Vec::new(),
                fold_breakpoint_r_above: None,
                feature_names: None,
                calibrated: false,
                calibration_breakpoint_log2: None,
            };
            assert!(
                run_cli_spec(&spec).is_err(),
                "expected Err in run_cli_spec for degenerate ({lo}, {hi})"
            );
        }

        // Unconstrained (-inf, +inf) remains valid.
        let unc_lp =
            interval_logprob_and_grad_with_mode(f64::NEG_INFINITY, f64::INFINITY, 1.5, 2.0, false);
        assert_eq!(unc_lp, (0.0, 0.0, 0.0));
        let unc_mom = truncated_normal_moments(f64::NEG_INFINITY, f64::INFINITY, 1.5, 2.0);
        assert_eq!(unc_mom, (1.5, 4.0));
    }

    #[test]
    fn extreme_finite_tails_produce_zero_nans_and_finite_gradients() {
        let zs = [30.0, 100.0, 1e6, 1e155, 1e160];
        let sigmas = [1.0, 0.25, 2.5];

        for &z in &zs {
            assert!(inv_mills_left(-z).is_finite() && inv_mills_left(-z) > 0.0);
            assert!(inv_mills_right(z).is_finite() && inv_mills_right(z) > 0.0);
            assert!(!norm_logpdf(z).is_nan() && !norm_logpdf(-z).is_nan());
            assert!(!norm_logcdf(-z).is_nan() && !norm_logsf(z).is_nan());

            for &sigma in &sigmas {
                let cases = [
                    // Left-censored in deep negative and positive tails
                    (f64::NEG_INFINITY, -z * sigma, 0.0),
                    (f64::NEG_INFINITY, z * sigma, 0.0),
                    // Right-censored in deep positive and negative tails
                    (z * sigma, f64::INFINITY, 0.0),
                    (-z * sigma, f64::INFINITY, 0.0),
                    // Wide finite intervals in deep right and deep left tails
                    (z * sigma, 1.1 * z * sigma, 0.0),
                    (-1.1 * z * sigma, -z * sigma, 0.0),
                    // Unit-width finite intervals shifted into deep tails via mu
                    (0.0, sigma, -z * sigma),
                    (-sigma, 0.0, z * sigma),
                    // Straddling extreme finite intervals
                    (-z * sigma, z * sigma, 0.0),
                    (-z * sigma, 0.0, 0.0),
                    (0.0, z * sigma, 0.0),
                ];

                for &(lo, hi, mu) in &cases {
                    let (lp, d_mu, d_ls) =
                        interval_logprob_and_grad_with_mode(lo, hi, mu, sigma, false);
                    assert!(
                        !lp.is_nan() && lp <= 0.0,
                        "bad lp={lp} for ({lo}, {hi}, mu={mu}, sigma={sigma})"
                    );
                    assert!(
                        d_mu.is_finite() && d_ls.is_finite(),
                        "non-finite grad ({d_mu}, {d_ls}) for ({lo}, {hi}, mu={mu}, s={sigma})"
                    );
                    if z <= 1e6 {
                        assert!(
                            lp.is_finite(),
                            "expected finite lp={lp} for z={z} ({lo}, {hi}, mu={mu})"
                        );
                    }

                    let (mean, var) = truncated_normal_moments(lo, hi, mu, sigma);
                    assert!(
                        mean.is_finite() && var.is_finite(),
                        "non-finite moments ({mean}, {var}) for ({lo}, {hi}, mu={mu}, s={sigma})"
                    );
                    assert!(
                        (lo..=hi).contains(&mean),
                        "mean={mean} outside [{lo}, {hi}] for mu={mu}, sigma={sigma}"
                    );
                    let s2 = sigma * sigma;
                    assert!(
                        (0.0..=s2 * (1.0 + 1e-12)).contains(&var),
                        "var={var} out of range for ({lo}, {hi}, mu={mu}, sigma={sigma})"
                    );
                }

                // Check non-zero gradient directions in deep left/right censored tails.
                let (_, d_mu_l, d_ls_l) = interval_logprob_and_grad_with_mode(
                    f64::NEG_INFINITY,
                    -z * sigma,
                    0.0,
                    sigma,
                    false,
                );
                assert!(d_mu_l < 0.0 && d_ls_l > 0.0);
                let (_, d_mu_r, d_ls_r) = interval_logprob_and_grad_with_mode(
                    z * sigma,
                    f64::INFINITY,
                    0.0,
                    sigma,
                    false,
                );
                assert!(d_mu_r > 0.0 && d_ls_r > 0.0);

                // Point-exact observations in deep positive and negative tails.
                for &pt in &[z * sigma, -z * sigma] {
                    let (lp, d_mu, d_ls) =
                        interval_logprob_and_grad_with_mode(pt, pt, 0.0, sigma, true);
                    assert!(!lp.is_nan(), "NaN point-exact lp for z={z}");
                    assert!(
                        d_mu.is_finite() && d_ls.is_finite(),
                        "non-finite point-exact grad ({d_mu}, {d_ls}) for pt={pt}"
                    );
                    let (mean, var) = truncated_normal_moments(pt, pt, 0.0, sigma);
                    assert_eq!((mean, var), (pt, 0.0));
                }
            }
        }
    }

    #[test]
    fn fit_tobit_quality_scales_ignores_out_of_mask_quality_codes() {
        let mut rng = ChaCha8Rng::seed_from_u64(909);
        let n_fit = 120;
        let n = n_fit + 10;
        let mu = vec![0.0; n];
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut q_clean = Vec::with_capacity(n);
        let mut q_poisoned = Vec::with_capacity(n);

        for i in 0..n {
            let qi = i % 2;
            let sd = if qi == 0 { 0.45 } else { 1.35 };
            let y = sd * rand_normal(&mut rng);
            let b = (y * 2.0).round() * 0.5;
            lo.push(b - 0.25);
            hi.push(b + 0.25);
            q_clean.push(qi);
            q_poisoned.push(if i < n_fit { qi } else { 999_999 });
        }

        let mask = Bits::from_indices(n, 0..n_fit);
        let sigmas_clean = fit_tobit_quality_scales(&lo, &hi, &mu, &q_clean, &mask);
        let sigmas_poisoned = fit_tobit_quality_scales(&lo, &hi, &mu, &q_poisoned, &mask);

        assert_eq!(sigmas_clean.len(), 2);
        assert_eq!(sigmas_poisoned.len(), 2);
        for (&a, &b) in sigmas_clean.iter().zip(&sigmas_poisoned) {
            assert_eq!(a.to_bits(), b.to_bits());
        }

        // Empty mask must also ignore out-of-mask quality codes completely.
        let empty = Bits::zeros(n);
        let empty_sigmas = fit_tobit_quality_scales(&lo, &hi, &mu, &q_poisoned, &empty);
        assert!(empty_sigmas.is_empty());
    }

    #[test]
    fn run_cli_spec_rejects_negative_tol_and_degenerate_intervals() {
        let base_spec = TobitCliSpec {
            mode: "both".to_string(),
            x: vec![vec![0.0], vec![1.0], vec![0.0], vec![1.0]],
            lo: Some(vec![Some(-1.0), Some(0.0), Some(-0.5), Some(0.5)]),
            hi: Some(vec![Some(0.0), Some(1.0), Some(0.5), Some(1.5)]),
            mic_log2: None,
            censor: None,
            point_exact: false,
            fit_mask: None,
            val_mask: None,
            test_mask: None,
            site_ids: None,
            lineage_ids: None,
            quality_codes: None,
            lambda: Some(0.1),
            lambdas: None,
            fixed_ridge: None,
            has_intercept: false,
            max_iters: Some(50),
            tol: Some(1e-5),
            breakpoints_log2: Vec::new(),
            fold_breakpoint_r_above: None,
            feature_names: None,
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        assert!(run_cli_spec(&base_spec).is_ok());

        for bad_tol in [-1e-6, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut spec = base_spec.clone();
            spec.tol = Some(bad_tol);
            assert!(
                run_cli_spec(&spec).is_err(),
                "expected Err for bad tol={bad_tol}"
            );
        }

        let neg_inf = f64::NEG_INFINITY;
        let pos_inf = f64::INFINITY;
        let bad_intervals: &[(&str, Option<f64>, Option<f64>)] = &[
            ("neg_inf_pair", Some(neg_inf), Some(neg_inf)),
            ("none_neg_inf", None, Some(neg_inf)),
            ("pos_inf_pair", Some(pos_inf), Some(pos_inf)),
            ("pos_inf_none", Some(pos_inf), None),
            ("inverted", Some(2.0), Some(1.0)),
            ("nan_lo", Some(f64::NAN), Some(1.0)),
            ("nan_hi", Some(0.0), Some(f64::NAN)),
        ];
        for &(label, bad_lo, bad_hi) in bad_intervals {
            let mut spec = base_spec.clone();
            spec.lo.as_mut().unwrap()[1] = bad_lo;
            spec.hi.as_mut().unwrap()[1] = bad_hi;
            assert!(
                run_cli_spec(&spec).is_err(),
                "expected Err for bad interval {label}: ({bad_lo:?}, {bad_hi:?})"
            );
        }
    }

    #[test]
    fn tobit_re_default_preserves_single_lineage_causal_effect_and_warns() {
        let mut rng = ChaCha8Rng::seed_from_u64(1101);
        let n_lins = 5usize;
        let per_lin = 100usize;
        let n = n_lins * per_lin;
        let u_true = [-0.30, -0.15, 0.0, 0.15, 0.30];
        let v_true = [0.20, -0.30, 0.10, 0.25, -0.25];

        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);

        for i in 0..n {
            let lin = i / per_lin;
            let site = i % 5;
            // Causal +4.0 log2 resistance gene present in 97% of lineage 0, absent elsewhere.
            let gene = if lin == 0 && (i % per_lin) < 97 {
                1.0
            } else {
                0.0
            };
            let y = -1.0 + 4.0 * gene + u_true[site] + v_true[lin] + 0.5 * rand_normal(&mut rng);
            let bin = y.round();
            if bin <= -3.0 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-2.5);
            } else if bin >= 5.0 {
                lo.push(4.5);
                hi.push(f64::INFINITY);
            } else {
                lo.push(bin - 0.5);
                hi.push(bin + 0.5);
            }
            x_fixed.push(vec![1.0, gene]);
            site_ids.push(site);
            lineage_ids.push(lin);
        }

        let quality_codes = vec![0usize; n];
        let fit_mask = Bits::ones(n);
        let model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(model.converged, "default crossed-RE fit must converge");
        assert!(
            model.collinear_fixed_warning.is_some(),
            "expected collinear_fixed_warning when R^2 > 0.90"
        );
        assert!(
            (model.beta[1] - 4.0).abs() < 1.5 && model.beta[1] > 2.5,
            "single-lineage +4.0 causal gene must not be crushed; got beta={:?}",
            model.beta
        );

        // Held-out carrier in an unseen lineage and unseen site is predicted near true +3.0
        // (well above baseline -1.0), not crushed near 0.01.
        let held_out_x = [vec![1.0, 1.0], vec![1.0, 0.0]];
        let pop = model.predict_population_mu(&held_out_x);
        let cond = model.predict_conditional_mu(&held_out_x, &[999, 999], &[999, 999]);
        assert_eq!(cond[0].to_bits(), pop[0].to_bits());
        assert_eq!(cond[1].to_bits(), pop[1].to_bits());
        assert!(
            (cond[0] - 3.0).abs() < 1.5,
            "held-out unseen-lineage carrier predicted {} vs true 3.0",
            cond[0]
        );
        let lift = cond[0] - cond[1];
        assert!(lift > 2.5, "carrier vs non-carrier lift {lift} too small");

        // Also verify with `fixed_ridge: 1.0` (the benchmark/micplan default):
        // the real single-lineage causal gene must still survive intact.
        let cfg_bench_default = CrossedReConfig {
            fixed_ridge: 1.0,
            ..CrossedReConfig::default()
        };
        let model_bench = fit_tobit_re_crossed_with_config(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
            &cfg_bench_default,
        );
        assert!(model_bench.converged);
        assert!(
            model_bench.beta[1] > 2.5 && (model_bench.beta[1] - 4.0).abs() < 1.5,
            "benchmark-default single-lineage causal gene crushed: beta={:?}",
            model_bench.beta
        );

        // Opt-in collinear_ridge: true remains functional when requested explicitly.
        let cfg_ridge = CrossedReConfig {
            collinear_ridge: true,
            ..CrossedReConfig::default()
        };
        let model_ridge = fit_tobit_re_crossed_with_config(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
            &cfg_ridge,
        );
        assert!(model_ridge.collinear_fixed_warning.is_some());
        assert!(
            model_ridge.beta[1] < 0.5,
            "opt-in collinear_ridge=true should strongly shrink beta[1], got {}",
            model_ridge.beta[1]
        );
    }

    #[test]
    fn tobit_re_unseen_lineage_gets_exact_zero_offset_under_imbalanced_sizes() {
        let mut rng = ChaCha8Rng::seed_from_u64(1202);
        // One huge lineage of 200 (v_0 = +2.0) and five small lineages of 10 (mean -0.4),
        // so unweighted group prior mean is 0.0 while count-weighted mean is +1.52.
        let mut lineage_ids = Vec::with_capacity(250);
        lineage_ids.extend(std::iter::repeat_n(0usize, 200));
        for lin in 1..=5 {
            lineage_ids.extend(std::iter::repeat_n(lin, 10));
        }
        let n = lineage_ids.len();
        let u_true = [-0.3, -0.1, 0.1, 0.3];
        let v_true = [2.0, -0.8, -0.6, -0.4, -0.2, 0.0];

        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);

        for (i, &lin) in lineage_ids.iter().enumerate() {
            let site = i % 4;
            let x1 = if (i / 4) % 2 == 0 { 1.0 } else { 0.0 };
            let y = 1.5 * x1 + u_true[site] + v_true[lin] + 0.4 * rand_normal(&mut rng);
            let bin = y.round();
            lo.push(bin - 0.5);
            hi.push(bin + 0.5);
            x_fixed.push(vec![1.0, x1]);
            site_ids.push(site);
        }

        let quality_codes = vec![0usize; n];
        let fit_mask = Bits::ones(n);
        let model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(model.converged, "imbalanced lineage RE fit must converge");

        let u_mean = model.u_site.iter().sum::<f64>() / model.u_site.len() as f64;
        let v_mean = model.v_lin.iter().sum::<f64>() / model.v_lin.len() as f64;
        assert!(u_mean.abs() < 1e-12, "u_site unweighted mean={u_mean}");
        assert!(v_mean.abs() < 1e-12, "v_lin unweighted mean={v_mean}");

        // Unseen held-out lineage and site receive exact 0.0 random offset.
        assert_eq!(model.lineage_effect(999).to_bits(), 0.0_f64.to_bits());
        assert_eq!(model.site_effect(999).to_bits(), 0.0_f64.to_bits());
        let unseen_x = [vec![1.0, 0.0], vec![1.0, 1.0]];
        let pop = model.predict_population_mu(&unseen_x);
        let cond_unseen = model.predict_conditional_mu(&unseen_x, &[999, 999], &[999, 999]);
        assert_eq!(cond_unseen[0].to_bits(), pop[0].to_bits());
        assert_eq!(cond_unseen[1].to_bits(), pop[1].to_bits());
        let cond_seen_site = model.predict_conditional_mu(&unseen_x, &[0, 0], &[999, 999]);
        assert!((cond_seen_site[0] - (pop[0] + model.site_effect(0))).abs() < 1e-12);

        // Grand intercept stays near 0.0 rather than absorbing the +1.52 count-weighted offset.
        assert!(
            model.beta[0].abs() < 0.5,
            "beta[0]={} drifted toward the large lineage's offset",
            model.beta[0]
        );
        assert!(
            model.lineage_effect(0) > 1.2,
            "large lineage random effect v_lin[0]={} should retain its +2.0 shift",
            model.lineage_effect(0)
        );
    }

    #[test]
    fn tobit_re_reports_variance_floor_boundary_fits() {
        let n = 288usize;
        let v_true = [-1.2, -0.8, -0.4, -0.2, 0.2, 0.4, 0.8, 1.2];
        let eps_tbl = [-0.6, 0.0, 0.6];

        let mut x_fixed = Vec::with_capacity(n);
        let mut x_cli = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);

        for i in 0..n {
            let site = i % 6;
            let lin = (i / 6) % 8;
            let rep = i / 48;
            let x1: f64 = if rep % 2 == 0 { 1.0 } else { 0.0 };
            let y: f64 = -0.5 + 2.0 * x1 + v_true[lin] + eps_tbl[rep / 2];
            let bin = y.round();
            lo.push(bin - 0.5);
            hi.push(bin + 0.5);
            x_fixed.push(vec![1.0, x1]);
            x_cli.push(vec![x1]);
            site_ids.push(site);
            lineage_ids.push(lin);
        }

        let quality_codes = vec![0usize; n];
        let fit_mask = Bits::ones(n);
        let floor_hi = RE_VAR_MIN.sqrt() * RE_SD_BOUNDARY_MULT;

        // Zero site variance, strong lineage variance -> site_at_boundary only.
        let model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(model.converged);
        assert!(
            model.site_at_boundary && model.sigma_site <= floor_hi,
            "expected site_at_boundary=true, got flag={} sigma_site={}",
            model.site_at_boundary,
            model.sigma_site
        );
        assert!(
            !model.lineage_at_boundary && model.sigma_lineage > 0.4,
            "expected lineage off boundary, got flag={} sigma_lineage={}",
            model.lineage_at_boundary,
            model.sigma_lineage
        );

        // Swapped roles -> lineage_at_boundary only.
        let swapped = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &lineage_ids,
            &site_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(swapped.converged);
        assert!(!swapped.site_at_boundary && swapped.sigma_site > 0.4);
        assert!(swapped.lineage_at_boundary && swapped.sigma_lineage <= floor_hi);

        // Single uniform site (no site RE fitted) must not flag site_at_boundary.
        let one_site = vec![0usize; n];
        let no_site = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &one_site,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(no_site.converged);
        assert!(!no_site.site_at_boundary && !no_site.lineage_at_boundary);

        // CLI report propagates boundary flags.
        let spec = TobitCliSpec {
            mode: "tobit-re".to_string(),
            x: x_cli,
            lo: Some(lo.iter().copied().map(Some).collect()),
            hi: Some(hi.iter().copied().map(Some).collect()),
            mic_log2: None,
            censor: None,
            point_exact: false,
            fit_mask: None,
            val_mask: None,
            test_mask: None,
            site_ids: Some(site_ids),
            lineage_ids: Some(lineage_ids),
            quality_codes: None,
            lambda: None,
            lambdas: None,
            fixed_ridge: Some(0.0),
            has_intercept: false,
            max_iters: Some(200),
            tol: Some(1e-5),
            breakpoints_log2: Vec::new(),
            fold_breakpoint_r_above: None,
            feature_names: None,
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        let rep = run_cli_spec(&spec).unwrap();
        let re = rep.tobit_re.unwrap();
        assert!(re.site_at_boundary && !re.lineage_at_boundary);

        // Serde backward compatibility: legacy JSON missing boundary fields defaults to false.
        let mut val = serde_json::to_value(&model).unwrap();
        let obj = val.as_object_mut().unwrap();
        obj.remove("site_at_boundary");
        obj.remove("lineage_at_boundary");
        let parsed: CrossedReTobitModel = serde_json::from_value(val).unwrap();
        assert!(!parsed.site_at_boundary && !parsed.lineage_at_boundary);
    }

    #[test]
    fn tobit_handles_huge_sparse_quality_codes_without_oom_and_caps_distinct_codes() {
        const HUGE_Q: usize = 1_000_000_000;
        let mut rng = ChaCha8Rng::seed_from_u64(1505);
        let n = 200usize;

        let mut x_fixed = Vec::with_capacity(n);
        let mut x_cli = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        let mut quality_codes = Vec::with_capacity(n);

        for i in 0..n {
            let x1 = if (i / 2) % 2 == 0 { 1.0 } else { 0.0 };
            let q = if i % 2 == 0 { 0 } else { HUGE_Q };
            let sd = if q == 0 { 0.45 } else { 1.35 };
            let y = -0.5 + 2.0 * x1 + sd * rand_normal(&mut rng);
            let b = (y * 2.0).round() * 0.5;
            lo.push(b - 0.25);
            hi.push(b + 0.25);
            x_fixed.push(vec![1.0, x1]);
            x_cli.push(vec![x1]);
            site_ids.push(i % 5);
            lineage_ids.push((i / 5) % 8);
            quality_codes.push(q);
        }

        let mask = Bits::ones(n);
        let re_model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &mask,
        );
        assert!(re_model.converged);
        assert_eq!(re_model.quality_levels, vec![0, HUGE_Q]);
        assert_eq!(re_model.sigma_resid.len(), 2);
        let q_sig_bits = re_model.sigma_resid[1].to_bits();
        assert_eq!(re_model.resid_sigma(HUGE_Q).to_bits(), q_sig_bits);
        assert_eq!(re_model.quality_sigma_for(HUGE_Q).to_bits(), q_sig_bits);
        assert!(re_model.sigma_resid[1] > re_model.sigma_resid[0] + 0.4);

        let mu_true: Vec<f64> = x_fixed.iter().map(|r| -0.5 + 2.0 * r[1]).collect();
        let dense_sigmas = fit_tobit_quality_scales(&lo, &hi, &mu_true, &quality_codes, &mask);
        assert_eq!(dense_sigmas.len(), 2);
        let mapped =
            fit_tobit_quality_scales_mapped(&lo, &hi, &mu_true, &quality_codes, &mask).unwrap();
        assert_eq!(mapped.quality_codes, vec![0, HUGE_Q]);
        assert_eq!(mapped.sigmas.len(), 2);
        let map_hi = mapped.sigmas[1].to_bits();
        let map_glob = mapped.global_sigma.to_bits();
        assert_eq!(mapped.quality_sigma_for(HUGE_Q).to_bits(), map_hi);
        assert_eq!(mapped.quality_sigma_for(42).to_bits(), map_glob);

        let spec = TobitCliSpec {
            mode: "both".to_string(),
            x: x_cli,
            lo: Some(lo.iter().copied().map(Some).collect()),
            hi: Some(hi.iter().copied().map(Some).collect()),
            mic_log2: None,
            censor: None,
            point_exact: false,
            fit_mask: None,
            val_mask: None,
            test_mask: None,
            site_ids: Some(site_ids),
            lineage_ids: Some(lineage_ids),
            quality_codes: Some(quality_codes),
            lambda: Some(1e-2),
            lambdas: None,
            fixed_ridge: Some(0.0),
            has_intercept: false,
            max_iters: Some(150),
            tol: Some(1e-5),
            breakpoints_log2: Vec::new(),
            fold_breakpoint_r_above: None,
            feature_names: None,
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        let rep = run_cli_spec(&spec).unwrap();
        let l2 = rep.tobit.as_ref().unwrap();
        let re = rep.tobit_re.as_ref().unwrap();
        assert_eq!(l2.quality_codes.as_deref(), Some(&[0, HUGE_Q][..]));
        let l2_sigmas = l2.quality_sigmas.as_ref().unwrap();
        assert_eq!(l2_sigmas.len(), 2);
        let l2_hi = l2_sigmas[1].to_bits();
        assert_eq!(l2.quality_sigma_for(HUGE_Q).to_bits(), l2_hi);
        assert_eq!(re.quality_levels, vec![0, HUGE_Q]);
        assert_eq!(re.sigma_resid.len(), 2);
        let re_hi = re.sigma_resid[1].to_bits();
        assert_eq!(re.quality_sigma_for(HUGE_Q).to_bits(), re_hi);

        // Exceeding MAX_DISTINCT_QUALITY_CODES in-mask returns Err cleanly.
        let n_over = MAX_DISTINCT_QUALITY_CODES + 1;
        let lo_cap = vec![-0.5; n_over];
        let hi_cap = vec![0.5; n_over];
        let mu_cap = vec![0.0; n_over];
        let q_over: Vec<usize> = (0..n_over).collect();
        let cap_mask = Bits::ones(n_over);
        let cap_res =
            fit_tobit_quality_scales_mapped(&lo_cap, &hi_cap, &mu_cap, &q_over, &cap_mask);
        assert!(cap_res.is_err());
        let over_spec = TobitCliSpec {
            mode: "tobit".to_string(),
            x: (0..n_over).map(|i| vec![(i % 2) as f64]).collect(),
            lo: Some(vec![Some(-0.5); n_over]),
            hi: Some(vec![Some(0.5); n_over]),
            mic_log2: None,
            censor: None,
            point_exact: false,
            fit_mask: None,
            val_mask: None,
            test_mask: None,
            site_ids: None,
            lineage_ids: None,
            quality_codes: Some(q_over.clone()),
            lambda: Some(0.1),
            lambdas: None,
            fixed_ridge: None,
            has_intercept: false,
            max_iters: Some(10),
            tol: Some(1e-5),
            breakpoints_log2: Vec::new(),
            fold_breakpoint_r_above: None,
            feature_names: None,
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        assert!(run_cli_spec(&over_spec).is_err());
        let mut over_re = over_spec.clone();
        over_re.mode = "tobit-re".to_string();
        assert!(run_cli_spec(&over_re).is_err());

        // Distinct codes strictly outside fit_mask do not trip the in-mask cap.
        let small_fit_mask = Bits::from_indices(n_over, 0..4);
        let ok_mapped =
            fit_tobit_quality_scales_mapped(&lo_cap, &hi_cap, &mu_cap, &q_over, &small_fit_mask)
                .unwrap();
        assert_eq!(ok_mapped.quality_codes, vec![0, 1, 2, 3]);
    }

    #[test]
    fn tobit_re_reports_not_converged_when_max_iters_is_one() {
        let mut rng = ChaCha8Rng::seed_from_u64(1606);
        let n = 240usize;
        let u_true = [-0.5, -0.3, -0.1, 0.1, 0.3, 0.5];
        let v_true = [-0.8, -0.6, -0.4, -0.2, -0.1, 0.1, 0.2, 0.4, 0.6, 0.8];

        let mut x_fixed = Vec::with_capacity(n);
        let mut x_cli = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);

        for i in 0..n {
            let site = i % 6;
            let lin = (i / 6) % 10;
            let x1 = if rng.random_bool(0.45) { 1.0 } else { 0.0 };
            let y = -0.5 + 2.2 * x1 + u_true[site] + v_true[lin] + 0.6 * rand_normal(&mut rng);
            let bin = y.round();
            if bin <= -2.0 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-1.5);
            } else if bin >= 3.0 {
                lo.push(2.5);
                hi.push(f64::INFINITY);
            } else {
                lo.push(bin - 0.5);
                hi.push(bin + 0.5);
            }
            x_fixed.push(vec![1.0, x1]);
            x_cli.push(vec![x1]);
            site_ids.push(site);
            lineage_ids.push(lin);
        }

        let quality_codes = vec![0usize; n];
        let fit_mask = Bits::ones(n);
        let cfg_one = CrossedReConfig {
            max_iters: 1,
            ..CrossedReConfig::default()
        };
        let model_one = fit_tobit_re_crossed_with_config(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
            &cfg_one,
        );
        assert!(
            !model_one.converged,
            "max_iters=1 on non-trivial crossed-RE cohort must report converged=false"
        );
        assert_eq!(model_one.iters, 1);
        assert!(model_one.beta.iter().all(|v| v.is_finite()));

        let model_full = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &fit_mask,
        );
        assert!(model_full.converged && model_full.iters >= 2);

        let opt_bounds = |xs: &[f64]| -> Vec<Option<f64>> {
            xs.iter().map(|&v| v.is_finite().then_some(v)).collect()
        };
        let cli_spec = TobitCliSpec {
            mode: "tobit-re".to_string(),
            x: x_cli,
            lo: Some(opt_bounds(&lo)),
            hi: Some(opt_bounds(&hi)),
            mic_log2: None,
            censor: None,
            point_exact: false,
            fit_mask: None,
            val_mask: None,
            test_mask: None,
            site_ids: Some(site_ids),
            lineage_ids: Some(lineage_ids),
            quality_codes: None,
            lambda: None,
            lambdas: None,
            fixed_ridge: Some(0.0),
            has_intercept: false,
            max_iters: Some(1),
            tol: Some(1e-5),
            breakpoints_log2: Vec::new(),
            fold_breakpoint_r_above: None,
            feature_names: None,
            calibrated: false,
            calibration_breakpoint_log2: None,
        };
        let cli_rep = run_cli_spec(&cli_spec).unwrap();
        assert!(!cli_rep.tobit_re.unwrap().converged);
    }

    #[test]
    fn censoring_adaptive_reg_and_sigma_floor_prevent_open_tail_drift() {
        let mut rng = ChaCha8Rng::seed_from_u64(2101);
        let n_sites = 10usize;
        let per_site = 50usize;
        let n = n_sites * per_site;
        let u_site = [
            -0.45, -0.35, -0.25, -0.15, -0.05, 0.05, 0.15, 0.25, 0.35, 0.45,
        ];
        let v_lin = [-0.25, -0.15, -0.05, 0.05, 0.15, 0.25];

        let mut x_fixed = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);

        for i in 0..n {
            let site = i / per_site;
            let lin = i % v_lin.len();
            let gene_r = if rng.random_bool(0.14) { 1.0 } else { 0.0 };
            let y_star =
                -2.0 + 3.8 * gene_r + u_site[site] + v_lin[lin] + 0.55 * rand_normal(&mut rng);
            // Training sites (0..6): high plate floor at -0.5 -> ~85% left-censored.
            // Unseen test sites (6..10): deeper reference plate floor at -4.5.
            if site < 6 {
                if y_star <= -0.5 {
                    lo.push(f64::NEG_INFINITY);
                    hi.push(-0.5);
                } else if y_star > 4.5 {
                    lo.push(4.5);
                    hi.push(f64::INFINITY);
                } else {
                    let b = y_star.round();
                    lo.push(b - 0.5);
                    hi.push(b + 0.5);
                }
            } else if y_star <= -4.5 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-4.5);
            } else if y_star > 4.5 {
                lo.push(4.5);
                hi.push(f64::INFINITY);
            } else {
                let b = y_star.round();
                lo.push(b - 0.5);
                hi.push(b + 0.5);
            }
            x_fixed.push(vec![1.0, gene_r]);
            site_ids.push(site);
            lineage_ids.push(lin);
        }

        let quality_codes = vec![0usize; n];
        let train_mask = Bits::from_indices(n, 0..(6 * per_site));
        let test_mask = Bits::from_indices(n, (6 * per_site)..n);

        let raw_model = fit_tobit_re_crossed(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &train_mask,
        );
        let cal_cfg = CalibrationConfig::default();
        let cal_model = fit_loso_calibration(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &train_mask,
            &cal_cfg,
        );

        assert!(cal_model.calibration.train_censoring_fraction >= 0.75);
        assert!(
            cal_model.model.sigma_resid_pooled >= CALIBRATED_MIN_SIGMA_RESID - 1e-12,
            "calibrated sigma floor violated: {}",
            cal_model.model.sigma_resid_pooled
        );
        assert!(
            (cal_cfg.slope_min..=cal_cfg.slope_max).contains(&cal_model.calibration.slope),
            "affine slope out of bounds: {}",
            cal_model.calibration.slope
        );

        let raw_pred = raw_model.predict_population_mu(&x_fixed);
        let cal_preds = cal_model.predict_calibrated(&x_fixed, None);
        let cal_y: Vec<f64> = cal_preds.iter().map(|p| p.y_cal).collect();

        let raw_mae = interval_mae_bounds(&raw_pred, &lo, &hi, &test_mask);
        let cal_mae = interval_mae_bounds(&cal_y, &lo, &hi, &test_mask);
        assert!(
            cal_mae < raw_mae,
            "calibrated Tobit should lower unseen-site interval MAE under heavy left censoring: raw={raw_mae:.4} cal={cal_mae:.4}, raw_beta={:?}, cal_beta={:?}",
            raw_model.beta,
            cal_model.model.beta
        );
    }

    #[test]
    fn platt_calibration_brier_and_ece_helpers_are_monotone_and_accurate() {
        // Exact ECE/Brier sanity checks.
        let truth = vec![false, false, true, true];
        let perfect = vec![0.0, 0.0, 1.0, 1.0];
        assert!(brier_score(&truth, &perfect).abs() < 1e-12);
        assert!(expected_calibration_error(&truth, &perfect, 10).abs() < 1e-12);

        let inverted = vec![0.9, 0.9, 0.1, 0.1];
        assert!((brier_score(&truth, &inverted) - 0.81).abs() < 1e-12);
        assert!((expected_calibration_error(&truth, &inverted, 10) - 0.9).abs() < 1e-12);

        // Monotonicity guard: even when y_cal is negatively correlated with truth,
        // `fit_monotone_platt` enforces `slope >= 0.0`.
        let neg_y = vec![3.0, 2.5, 2.0, -2.0, -2.5, -3.0];
        let neg_t = vec![false, false, false, true, true, true];
        let (w_neg, _) = fit_monotone_platt(&neg_y, &neg_t, 1e-2, 0.0, 1.0);
        assert!(w_neg >= 0.0, "monotone Platt violated w >= 0: {w_neg}");
    }

    #[test]
    fn norm_inv_cdf_accuracy_and_tail_safety() {
        assert_eq!(norm_inv_cdf(0.5), 0.0);
        assert_eq!(norm_inv_cdf(0.0), f64::NEG_INFINITY);
        assert_eq!(norm_inv_cdf(1.0), f64::INFINITY);
        assert!(norm_inv_cdf(f64::NAN).is_nan());
        assert!(norm_inv_cdf(-1e-6).is_nan());
        assert!(norm_inv_cdf(1.0 + 1e-6).is_nan());

        // Dense grid across [1e-12, 1 - 1e-12] verifying < 1e-9 accuracy (in fact < 1e-12).
        let probs = [
            1e-12,
            1e-11,
            1e-10,
            1e-9,
            1e-8,
            1e-6,
            1e-4,
            1e-3,
            0.01,
            0.02424,
            0.02425,
            0.02426,
            0.05,
            0.1,
            0.25,
            0.4,
            0.5,
            0.6,
            0.75,
            0.9,
            0.95,
            0.97575,
            0.99,
            1.0 - 1e-4,
            1.0 - 1e-6,
            1.0 - 1e-8,
            1.0 - 1e-10,
            1.0 - 1e-12,
        ];
        let mut prev_z = f64::NEG_INFINITY;
        for &p in &probs {
            let z = norm_inv_cdf(p);
            assert!(z.is_finite(), "norm_inv_cdf({p:e}) was not finite: {z}");
            assert!(z > prev_z, "norm_inv_cdf not strictly monotone at {p:e}");
            prev_z = z;
            // Exact mathematical accuracy check without `1.0 - small` cancellation in the oracle.
            let prob_err = if p <= 0.5 {
                (norm_cdf(z) - p).abs()
            } else {
                (0.5 * erfc(z * FRAC_1_SQRT_2) - (1.0 - p)).abs()
            };
            let z_err = prob_err / norm_pdf(z);
            assert!(
                z_err < 1e-12,
                "norm_inv_cdf({p:e}) z-equivalent error {z_err:e} >= 1e-12 (z={z})"
            );
            // Exact bit-for-bit antisymmetry for representable complementary pairs `p_exact + q == 1.0`.
            if p < 0.5 {
                let q = 1.0 - p;
                let p_exact = 1.0 - q;
                let sym = norm_inv_cdf(q);
                assert_eq!(
                    norm_inv_cdf(p_exact),
                    -sym,
                    "antisymmetry broken at complementary pair ({p_exact:e}, {q:e})"
                );
            }
        }

        // Round-trip accuracy across z in [-6.5, 6.5]:
        // Left tail (z <= 0) has full 53-bit mantissa; right tail above z ~ 5.5 is bounded by
        // IEEE-754 f64 quantization of `norm_cdf(z)` near 1.0 (`eps / phi(z)`).
        for k in -65..=65 {
            let z = k as f64 * 0.1;
            let p = norm_cdf(z);
            let z_rt = norm_inv_cdf(p);
            let tol = if z <= 5.5 {
                1e-9
            } else {
                1e-9 + f64::EPSILON / norm_pdf(z)
            };
            assert!(
                (z_rt - z).abs() < tol,
                "round-trip error at z={z}: got {z_rt} (tol={tol:e})"
            );
            if z <= 0.0 {
                assert!(
                    (z_rt - z).abs() < 1e-12,
                    "left-tail round-trip error at z={z}: got {z_rt}"
                );
            }
        }

        // Deep tails beyond 1e-12 (no NaN / inf) and log-space inverse CDF at |z| >= 30.
        for &p in &[1e-15, 1e-50, 1e-150, 1e-300, 1.0 - 1e-15] {
            let z = norm_inv_cdf(p);
            assert!(z.is_finite(), "deep tail p={p:e} gave non-finite {z}");
            let lp_rt = if p < 0.5 {
                norm_logcdf(z)
            } else {
                norm_logsf(z)
            };
            let lp_ref = if p < 0.5 { p.ln() } else { (1.0 - p).ln() };
            assert!(
                (lp_rt - lp_ref).abs() < 1e-9 * lp_ref.abs().max(1.0),
                "deep tail log-prob mismatch at p={p:e}: {lp_rt} vs {lp_ref}"
            );
        }
        for &z_true in &[-100.0, -50.0, -30.0, -15.0, -5.0, -1.0, 0.0, 2.0, 6.0] {
            let lp = norm_logcdf(z_true);
            let z_est = norm_inv_logcdf(lp);
            assert!(
                (z_est - z_true).abs() < 1e-10 * z_true.abs().max(1.0),
                "norm_inv_logcdf round-trip failed at z={z_true}: got {z_est}"
            );
        }
    }

    #[test]
    fn truncated_normal_median_interiority_symmetry_and_fallbacks() {
        let lo = -2.0;
        let hi = 4.0;
        let mid = 0.5 * (lo + hi);

        // Exact midpoint symmetry.
        for &sigma in &[0.1, 0.5, 1.0, 2.5, 10.0] {
            let med = truncated_normal_median(lo, hi, mid, sigma);
            assert_eq!(med, mid, "midpoint symmetry failed for sigma={sigma}");
        }

        // Strict interiority, CDF-halving identity, reflection symmetry, and monotonicity.
        let mus = [-8.0, -4.0, -2.0, -1.5, 0.0, 1.0, 2.5, 4.0, 6.0, 10.0];
        for &sigma in &[0.5, 1.5, 3.0] {
            let mut prev = f64::NEG_INFINITY;
            for &mu in &mus {
                let med = truncated_normal_median(lo, hi, mu, sigma);
                assert!(med.is_finite());
                assert!(
                    med > lo && med < hi,
                    "median must be strictly interior ({lo}, {hi}) for mu={mu}, sigma={sigma}, got {med}"
                );
                assert!(
                    med > prev,
                    "median must be strictly increasing in mu: prev={prev}, cur={med} at mu={mu}"
                );
                prev = med;

                // Verify exact CDF-halving identity in moderate regime.
                if ((lo - mu) / sigma).abs() < 6.0 && ((hi - mu) / sigma).abs() < 6.0 {
                    let target_cdf =
                        0.5 * (norm_cdf((lo - mu) / sigma) + norm_cdf((hi - mu) / sigma));
                    let actual_cdf = norm_cdf((med - mu) / sigma);
                    assert!(
                        (actual_cdf - target_cdf).abs() < 1e-12,
                        "CDF halving violated at mu={mu}, sigma={sigma}: {actual_cdf} vs {target_cdf}"
                    );
                }

                // Reflection symmetry around midpoint.
                let d = mu - mid;
                let med_sym = truncated_normal_median(lo, hi, mid - d, sigma);
                assert!(
                    ((med + med_sym) - 2.0 * mid).abs() < 1e-11,
                    "reflection symmetry failed at mu={mu}, sigma={sigma}: {med} + {med_sym}"
                );
            }
        }

        // Avoids boundary pinning when mu sits directly on L or U with sigma > 0.
        assert!(truncated_normal_median(lo, hi, lo, 1.0) > lo + 0.5);
        assert!(truncated_normal_median(lo, hi, hi, 1.0) < hi - 0.5);

        // Clean fallbacks when sigma <= 0, sigma infinite, or L >= U.
        assert_eq!(truncated_normal_median(lo, hi, -5.0, 0.0), lo);
        assert_eq!(truncated_normal_median(lo, hi, 1.5, 0.0), 1.5);
        assert_eq!(truncated_normal_median(lo, hi, 9.0, -1.0), hi);
        assert_eq!(truncated_normal_median(lo, hi, 9.0, f64::INFINITY), hi);
        assert_eq!(truncated_normal_median(2.0, 2.0, 0.0, 1.0), 2.0);
        assert_eq!(truncated_normal_median(4.0, -2.0, 10.0, 1.0), 4.0);
        assert_eq!(truncated_normal_median(4.0, -2.0, -10.0, 1.0), -2.0);
        assert_eq!(
            truncated_normal_median(f64::NEG_INFINITY, f64::INFINITY, 1.25, 1.0),
            1.25
        );

        // One-sided truncation halving checks.
        let med_left = truncated_normal_median(f64::NEG_INFINITY, 0.0, 0.0, 1.0);
        assert!((med_left - norm_inv_cdf(0.25)).abs() < 1e-12);
        let med_right = truncated_normal_median(0.0, f64::INFINITY, 0.0, 1.0);
        assert!((med_right - norm_inv_cdf(0.75)).abs() < 1e-12);
    }

    #[test]
    fn truncated_normal_median_extreme_tail_stability() {
        let lo = -2.0;
        let hi = 4.0;
        let sigma = 1.0;

        // Both z_L, z_U deep in right tail (mu << lo, z ~ +30, +50, +100)
        // and deep in left tail (mu >> hi, z ~ -30, -50, -100).
        for &z_shift in &[30.0, 35.0, 50.0, 100.0, 500.0] {
            let mu_low = lo - z_shift * sigma; // a = +z_shift, b = +z_shift + 6
            let med_r = truncated_normal_median(lo, hi, mu_low, sigma);
            assert!(med_r.is_finite(), "right deep tail z={z_shift} non-finite");
            assert!(
                med_r > lo && med_r < hi,
                "right deep tail z={z_shift} not strictly interior: {med_r}"
            );
            // Asymptotic truncated-exponential check: med - lo ~ sigma * ln(2) / z_shift.
            let approx_offset = sigma * LN_2 / z_shift;
            assert!(
                ((med_r - lo) - approx_offset).abs() < 0.05 * approx_offset,
                "right deep tail z={z_shift} offset {} far from {approx_offset}",
                med_r - lo
            );

            let mu_high = hi + z_shift * sigma; // b = -z_shift, a = -z_shift - 6
            let med_l = truncated_normal_median(lo, hi, mu_high, sigma);
            assert!(med_l.is_finite(), "left deep tail z=-{z_shift} non-finite");
            assert!(
                med_l > lo && med_l < hi,
                "left deep tail z=-{z_shift} not strictly interior: {med_l}"
            );
            assert!(
                ((med_r - lo) - (hi - med_l)).abs() < 1e-12,
                "deep-tail mirror symmetry mismatch at z=±{z_shift}"
            );
        }

        // Narrow intervals in central, moderate, and deep tails.
        for &(mu, w) in &[(0.0, 1e-7), (10.0, 1e-7), (-40.0, 1e-6), (40.0, 1e-6)] {
            let med = truncated_normal_median(0.0, w, mu, 1.0);
            assert!(med.is_finite() && (0.0..=w).contains(&med));
        }

        // One-sided extreme tails (z = ±35).
        let med_l_inf = truncated_normal_median(f64::NEG_INFINITY, 0.0, 35.0, 1.0);
        assert!(med_l_inf.is_finite() && med_l_inf < 0.0);
        assert!(((-med_l_inf) - LN_2 / 35.0).abs() < 1e-3);
        let med_r_inf = truncated_normal_median(0.0, f64::INFINITY, -35.0, 1.0);
        assert!(med_r_inf.is_finite() && med_r_inf > 0.0);
        assert!((med_r_inf + med_l_inf).abs() < 1e-12);
    }

    #[test]
    fn truncated_normal_median_beats_hard_clamping_in_l1_mae() {
        let mut rng = ChaCha8Rng::seed_from_u64(17101);
        let lo = -2.0;
        let hi = 4.0;
        let sigma = 1.6;

        // Draw exact on-scale MIC observations Y | lo <= Y <= hi across a heavily
        // two-sided censored population where latent mu frequently falls near or
        // outside [lo, hi] (mirroring TMP-SMX plates).
        let mut mae_clamp = 0.0;
        let mut mae_trunc_med = 0.0;
        let mut n_exact = 0usize;
        let mut clamp_pinned = 0usize;
        let mut med_pinned = 0usize;

        for _ in 0..40_000 {
            let mu = -4.5 + 11.0 * rng.random::<f64>(); // spans [-4.5, +6.5] around [-2, 4]
            let y_star = mu + sigma * rand_normal(&mut rng);
            if !(lo..=hi).contains(&y_star) {
                continue;
            }
            n_exact += 1;
            let pred_clamp = mu.clamp(lo, hi);
            let pred_tmed = truncated_normal_median(lo, hi, mu, sigma);
            if pred_clamp == lo || pred_clamp == hi {
                clamp_pinned += 1;
            }
            if pred_tmed == lo || pred_tmed == hi {
                med_pinned += 1;
            }
            mae_clamp += (pred_clamp - y_star).abs();
            mae_trunc_med += (pred_tmed - y_star).abs();
        }
        assert!(n_exact > 10_000);
        mae_clamp /= n_exact as f64;
        mae_trunc_med /= n_exact as f64;
        assert!(
            mae_trunc_med < mae_clamp - 0.05,
            "truncated conditional median must strictly beat hard clamping in L1 MAE: tmed={mae_trunc_med:.4} vs clamp={mae_clamp:.4}"
        );
        assert!(
            clamp_pinned > 1_000,
            "expected substantial boundary pinning under hard clamp"
        );
        assert_eq!(
            med_pinned, 0,
            "truncated conditional median must avoid boundary pinning"
        );
    }

    #[test]
    fn asymmetric_bayes_vme_rule_math_and_monotonicity() {
        let bp = 1.5;

        // Symmetric default (vme_weight = 1.0): threshold = 0.5, effective_threshold == bp.
        for &sigma in &[0.25, 1.0, 2.5] {
            let dec_eq = asymmetric_bayes_vme_decision(bp, sigma, bp, DEFAULT_VME_WEIGHT);
            assert!((dec_eq.p_resistant - 0.5).abs() < 1e-12);
            assert!((dec_eq.prob_threshold - 0.5).abs() < 1e-12);
            assert!((dec_eq.effective_threshold_log2 - bp).abs() < 1e-12);
            assert!(dec_eq.is_resistant);
        }

        // Exact Bayes math for vme_weight = 3.0 -> prob_threshold = 0.25.
        let dec = asymmetric_bayes_vme_decision(1.0, 1.2, bp, 3.0);
        let expected_p = 1.0 - norm_cdf((bp - 1.0) / 1.2);
        let expected_eff = bp + 1.2 * norm_inv_cdf(0.25);
        assert!((dec.p_resistant - expected_p).abs() < 1e-12);
        assert!((dec.prob_threshold - 0.25).abs() < 1e-12);
        assert!((dec.effective_threshold_log2 - expected_eff).abs() < 1e-12);
        assert_eq!(dec.is_resistant, expected_p >= 0.25);
        assert!(dec.is_resistant); // mu=1.0 > expected_eff ≈ 0.6906

        // Monotonicity in sigma when vme_weight > 1.0 (larger uncertainty lowers effective threshold).
        let sigmas = [0.3, 0.8, 1.5, 2.5];
        let eff_vme_heavy: Vec<f64> = sigmas
            .iter()
            .map(|&s| asymmetric_bayes_vme_decision(1.0, s, bp, 4.0).effective_threshold_log2)
            .collect();
        for w in eff_vme_heavy.windows(2) {
            assert!(
                w[1] < w[0],
                "effective_threshold must decrease with sigma when vme_weight > 1: {eff_vme_heavy:?}"
            );
        }

        // Opposite monotonicity in sigma when vme_weight < 1.0 (ME-averse raises effective threshold).
        let eff_me_heavy: Vec<f64> = sigmas
            .iter()
            .map(|&s| asymmetric_bayes_vme_decision(1.0, s, bp, 0.25).effective_threshold_log2)
            .collect();
        for w in eff_me_heavy.windows(2) {
            assert!(
                w[1] > w[0],
                "effective_threshold must increase with sigma when vme_weight < 1: {eff_me_heavy:?}"
            );
        }

        // Monotonicity in vme_weight (higher VME weight lowers threshold and never flips R -> S).
        let weights = [0.25, 0.5, 1.0, 2.0, 4.0, 9.0];
        let mut prev_eff = f64::INFINITY;
        let mut seen_r = false;
        for &wt in &weights {
            let d = asymmetric_bayes_vme_decision(0.8, 1.0, bp, wt);
            assert!(d.effective_threshold_log2 < prev_eff);
            prev_eff = d.effective_threshold_log2;
            if seen_r {
                assert!(
                    d.is_resistant,
                    "resistant call must stay monotone in vme_weight"
                );
            }
            seen_r |= d.is_resistant;
        }
        assert!(seen_r);

        // Batch helper parity with scalar call.
        let batch = asymmetric_bayes_vme_decisions(&[0.5, 1.5, 2.5], &[1.0, 1.5, 0.8], bp, 3.0);
        assert_eq!(batch.len(), 3);
        assert_eq!(batch[1], asymmetric_bayes_vme_decision(1.5, 1.5, bp, 3.0));
    }

    #[test]
    fn v17_1_opt_in_helpers_preserve_default_tobit_predictions() {
        let mut rng = ChaCha8Rng::seed_from_u64(17102);
        let n = 160usize;
        let mut x_fixed = Vec::with_capacity(n);
        let mut x_dense = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut hi = Vec::with_capacity(n);
        let mut site_ids = Vec::with_capacity(n);
        let mut lineage_ids = Vec::with_capacity(n);
        for i in 0..n {
            let g = if rng.random_bool(0.35) { 1.0 } else { 0.0 };
            let y_star = -1.8 + 4.2 * g + 0.9 * rand_normal(&mut rng);
            if y_star <= -1.5 {
                lo.push(f64::NEG_INFINITY);
                hi.push(-1.5);
            } else if y_star > 3.5 {
                lo.push(3.5);
                hi.push(f64::INFINITY);
            } else {
                let b = y_star.round();
                lo.push(b - 0.5);
                hi.push(b + 0.5);
            }
            x_fixed.push(vec![1.0, g]);
            x_dense.push(vec![g]);
            site_ids.push(i % 4);
            lineage_ids.push((i / 4) % 8);
        }
        let quality_codes = vec![0usize; n];
        let mask = Bits::ones(n);

        let l2 = fit_tobit_l2_dense(&x_dense, &lo, &hi, &mask, 1e-2);
        let mu_l2_before = l2.predict_mu_dense(&x_dense);
        let prob_l2_before = l2.predict_prob_ge_dense(&x_dense, 1.5);
        let tmed_l2 = l2.predict_truncated_median_dense(&x_dense, -1.5, 3.5);
        let bayes_l2 = l2.predict_asymmetric_bayes_decisions_dense(&x_dense, 1.5, 1.0);
        // Default predictions are unchanged; symmetric Bayes matches prob_ge >= 0.5.
        assert_eq!(l2.predict_mu_dense(&x_dense), mu_l2_before);
        for i in 0..n {
            assert!(tmed_l2[i] > -1.5 && tmed_l2[i] < 3.5);
            assert!((bayes_l2[i].p_resistant - prob_l2_before[i]).abs() < 1e-12);
            assert_eq!(bayes_l2[i].is_resistant, prob_l2_before[i] >= 0.5);
        }

        let cal_cfg = CalibrationConfig {
            breakpoint_log2: Some(1.5),
            ..CalibrationConfig::default()
        };
        let cal_model = fit_loso_calibration(
            &x_fixed,
            &lo,
            &hi,
            &site_ids,
            &lineage_ids,
            &quality_codes,
            &mask,
            &cal_cfg,
        );
        let default_preds = cal_model.predict_calibrated(&x_fixed, None);
        for (i, row) in x_fixed.iter().enumerate() {
            let mu_raw = dot(row, &cal_model.model.beta);
            let sigma_raw = cal_model.model.marginal_sigma();
            let def = cal_model.calibration.apply(mu_raw, sigma_raw);
            let opt = cal_model
                .calibration
                .apply_truncated_median(mu_raw, sigma_raw);
            assert_eq!(def, default_preds[i]);
            // Opt-in truncated median preserves unclamped score, sigma, and Platt probabilities.
            assert_eq!(opt.y_unclamped, def.y_unclamped);
            assert_eq!(opt.sigma_eff, def.sigma_eff);
            assert_eq!(opt.prob_r, def.prob_r);
            assert_eq!(opt.call_r, def.call_r);
            assert!(opt.y_cal > cal_model.calibration.plate_lo);
            assert!(opt.y_cal < cal_model.calibration.plate_hi);
            assert_eq!(
                opt.y_cal,
                cal_model
                    .calibration
                    .recalibrate_point_truncated_median(mu_raw, sigma_raw)
            );
        }
    }

    #[test]
    fn tobit_exact_interval_prob_matches_analytic_and_handles_tails_and_bounds() {
        // Symmetric central 1-sigma interval: P(-1 < Z < 1) = erf(1/sqrt(2)) ~ 0.682689492137
        let p_1sig = tobit_exact_interval_prob(-1.0, 1.0, 0.0, 1.0);
        assert!(
            (p_1sig - 0.6826894921370859).abs() < 1e-12,
            "p_1sig={p_1sig}"
        );
        // Symmetry under sign flip / right-tail reflection (no 1 - 1 cancellation)
        let p_left = tobit_exact_interval_prob(-8.0, -6.0, 0.0, 1.0);
        let p_right = tobit_exact_interval_prob(6.0, 8.0, 0.0, 1.0);
        assert!(p_left > 0.0 && p_right > 0.0);
        assert!(
            (p_left - p_right).abs() < 1e-15,
            "left/right tail mismatch: {p_left} vs {p_right}"
        );
        // Infinite bounds
        assert_eq!(
            tobit_exact_interval_prob(f64::NEG_INFINITY, f64::INFINITY, 2.0, 1.5),
            1.0
        );
        assert!((tobit_exact_interval_prob(f64::NEG_INFINITY, 2.0, 2.0, 1.5) - 0.5).abs() < 1e-12);
        assert!((tobit_exact_interval_prob(2.0, f64::INFINITY, 2.0, 1.5) - 0.5).abs() < 1e-12);
        // Degenerate / inverted / zero-sigma / NaN edge cases
        assert_eq!(tobit_exact_interval_prob(2.0, 2.0, 2.0, 1.0), 0.0);
        assert_eq!(tobit_exact_interval_prob(3.0, 1.0, 2.0, 1.0), 0.0);
        assert_eq!(tobit_exact_interval_prob(-1.0, 2.0, 0.5, 0.0), 1.0);
        assert_eq!(tobit_exact_interval_prob(-1.0, 2.0, 2.5, 0.0), 0.0);
        assert!(tobit_exact_interval_prob(f64::NAN, 2.0, 0.0, 1.0).is_nan());
    }

    #[test]
    fn censored_hinge_l1_error_handles_exact_interval_and_sided_bounds() {
        // Exact reading
        assert!((censored_hinge_l1_error(1.5, 2.0, 2.0) - 0.5).abs() < 1e-12);
        // Interval reading: 0 inside, nearest edge outside
        assert_eq!(censored_hinge_l1_error(1.2, 1.0, 2.0), 0.0);
        assert!((censored_hinge_l1_error(0.3, 1.0, 2.0) - 0.7).abs() < 1e-12);
        assert!((censored_hinge_l1_error(2.8, 1.0, 2.0) - 0.8).abs() < 1e-12);
        // Left-censored (<= -1.0): 0 at or below -1.0, positive above
        assert_eq!(censored_hinge_l1_error(-2.5, f64::NEG_INFINITY, -1.0), 0.0);
        assert_eq!(censored_hinge_l1_error(-1.0, f64::NEG_INFINITY, -1.0), 0.0);
        assert!((censored_hinge_l1_error(0.5, f64::NEG_INFINITY, -1.0) - 1.5).abs() < 1e-12);
        // Right-censored (> 4.0): 0 at or above 4.0, positive below
        assert_eq!(censored_hinge_l1_error(5.5, 4.0, f64::INFINITY), 0.0);
        assert!((censored_hinge_l1_error(2.5, 4.0, f64::INFINITY) - 1.5).abs() < 1e-12);
        // Unconstrained & NaN
        assert_eq!(
            censored_hinge_l1_error(99.0, f64::NEG_INFINITY, f64::INFINITY),
            0.0
        );
        assert!(censored_hinge_l1_error(f64::NAN, 1.0, 2.0).is_nan());
    }

    #[test]
    fn tobit_prob_gated_point_prediction_respects_tau_endpoints_and_monotonicity() {
        let (lo, hi, mu, sigma) = (-1.0, 2.0, -1.5, 1.4);
        let d_off = tobit_prob_gated_point_prediction(lo, hi, mu, sigma, 1.0);
        assert!(!d_off.used_truncated_median);
        assert_eq!(d_off.y_pred, d_off.y_hard_clamp);
        assert_eq!(d_off.y_hard_clamp, -1.0);

        // Even if p_exact == 1.0 (e.g., sigma=0 strictly inside), tau=1.0 stays pure hard clamp.
        let d_off_full = tobit_prob_gated_point_prediction(-1.0, 2.0, 0.5, 0.0, 1.0);
        assert!(!d_off_full.used_truncated_median);
        assert_eq!(d_off_full.y_pred, 0.5);

        let d_all = tobit_prob_gated_point_prediction(lo, hi, mu, sigma, 0.0);
        assert!(d_all.used_truncated_median);
        assert_eq!(d_all.y_pred, d_all.y_truncated_median);
        assert!(d_all.y_pred > lo && d_all.y_pred < hi);

        // Routing indicator is monotone non-increasing in tau.
        let mut saw_false = false;
        for &tau in &[0.0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0] {
            let d = tobit_prob_gated_point_prediction(lo, hi, mu, sigma, tau);
            if saw_false {
                assert!(
                    !d.used_truncated_median,
                    "gate switched back on at larger tau={tau}"
                );
            }
            if !d.used_truncated_median {
                saw_false = true;
            }
        }
        assert!(saw_false);
    }

    #[test]
    fn fit_tobit_prob_gate_auto_disables_on_calibrated_tobit_and_activates_on_overshoot() {
        // 1. Empty slice safely returns tau = 1.0 without NaN.
        let empty = fit_tobit_prob_gate_default(&[], &[], &[], &[], &[], &[]);
        assert_eq!(empty.selected_tau, 1.0);
        assert!(!empty.is_active());
        assert_eq!(empty.n_oof, 0);

        // 2. Well-calibrated Gaussian Tobit (two-sided censored on [-1, 2]):
        // hard_plate_clamp is Bayes-optimal for censored-hinge L1 loss, so gate MUST auto-disable.
        let mut rng = ChaCha8Rng::seed_from_u64(17201);
        let n = 2500usize;
        let mut mu = Vec::with_capacity(n);
        let mut sig = Vec::with_capacity(n);
        let mut plo = Vec::with_capacity(n);
        let mut phi = Vec::with_capacity(n);
        let mut olo = Vec::with_capacity(n);
        let mut ohi = Vec::with_capacity(n);
        for _ in 0..n {
            let g = if rng.random_bool(0.3) { 1.0 } else { 0.0 };
            let m = -1.6 + 2.8 * g + 0.6 * rand_normal(&mut rng);
            let s = 1.5;
            let y_star = m + s * rand_normal(&mut rng);
            mu.push(m);
            sig.push(s);
            plo.push(-1.0);
            phi.push(2.0);
            if y_star <= -1.0 {
                olo.push(f64::NEG_INFINITY);
                ohi.push(-1.0);
            } else if y_star > 2.0 {
                olo.push(2.0);
                ohi.push(f64::INFINITY);
            } else {
                olo.push(y_star);
                ohi.push(y_star);
            }
        }
        let cal_ok = fit_tobit_prob_gate_default(&mu, &sig, &plo, &phi, &olo, &ohi);
        assert_eq!(
            cal_ok.selected_tau, 1.0,
            "calibrated Tobit should auto-disable gate: {cal_ok:?}"
        );
        assert!(!cal_ok.is_active());
        assert_eq!(cal_ok.oof_routed_fraction, 0.0);
        assert!(cal_ok.oof_trunc_median_mae > cal_ok.oof_hard_clamp_mae);

        // 3. Misspecified overshoot regime (extreme pinned predictions on exact interior readings
        // mixed with confident far-out-of-plate limits): gate activates (tau < 1.0) and strictly
        // beats BOTH hard_plate_clamp AND unconditional truncated_normal_median!
        let mut m_mu = Vec::new();
        let mut m_sig = Vec::new();
        let mut m_plo = Vec::new();
        let mut m_phi = Vec::new();
        let mut m_olo = Vec::new();
        let mut m_ohi = Vec::new();
        // Confident true left-censored limits (mu = -8.0, sigma = 1.2 -> p_exact ~ 0)
        for _ in 0..300 {
            m_mu.push(-8.0);
            m_sig.push(1.2);
            m_plo.push(-2.0);
            m_phi.push(3.0);
            m_olo.push(f64::NEG_INFINITY);
            m_ohi.push(-2.0);
        }
        // Uncertain misspecified exact interior readings pinned at lower boundary
        // (mu = -2.2, sigma = 2.5 -> p_exact ~ 0.45, true exact y = 0.0)
        for _ in 0..300 {
            m_mu.push(-2.2);
            m_sig.push(2.5);
            m_plo.push(-2.0);
            m_phi.push(3.0);
            m_olo.push(0.0);
            m_ohi.push(0.0);
        }
        let cal_mis = fit_tobit_prob_gate_default(&m_mu, &m_sig, &m_plo, &m_phi, &m_olo, &m_ohi);
        assert!(
            cal_mis.is_active() && cal_mis.selected_tau < 1.0,
            "misspecified overshoot should activate gate: {cal_mis:?}"
        );
        assert!(
            cal_mis.oof_selected_mae + 0.25 < cal_mis.oof_hard_clamp_mae,
            "gated MAE must beat hard clamp substantially: {cal_mis:?}"
        );
        assert!(
            cal_mis.oof_selected_mae + 0.10 < cal_mis.oof_trunc_median_mae,
            "gated MAE must also beat unconditional truncated median: {cal_mis:?}"
        );
        let d_lim = cal_mis.apply(-2.0, 3.0, -8.0, 1.2);
        let d_ex = cal_mis.apply(-2.0, 3.0, -2.2, 2.5);
        assert!(!d_lim.used_truncated_median);
        assert!(d_ex.used_truncated_median);
    }

    #[test]
    fn v17_2_prob_gated_calibration_preserves_default_and_matches_endpoints() {
        let cal = LosoCalibration {
            slope: 1.0,
            intercept: 0.0,
            sigma_eff: 1.4,
            min_sigma_eff: 0.5,
            q80: 1.28,
            q90: 1.645,
            plate_lo: -2.0,
            plate_hi: 3.0,
            n_oof: 100,
            oof_mae_raw: 0.6,
            oof_mae_cal: 0.5,
            oof_cov80: 0.8,
            oof_cov90: 0.9,
            platt: None,
        };
        for &mu in &[-4.0, -2.0, -0.5, 0.5, 2.5, 5.0] {
            let def = cal.apply(mu, 1.4);
            let tm = cal.apply_truncated_median(mu, 1.4);
            let g_off = cal.apply_prob_gated(mu, 1.4, 1.0);
            let g_all = cal.apply_prob_gated(mu, 1.4, 0.0);
            let g_mid = cal.apply_prob_gated(mu, 1.4, 0.5);
            assert_eq!(g_off, def, "tau=1.0 must match default apply bit-for-bit");
            assert_eq!(
                g_all, tm,
                "tau=0.0 must match apply_truncated_median bit-for-bit"
            );
            assert_eq!(g_mid.y_unclamped, def.y_unclamped);
            assert_eq!(g_mid.sigma_eff, def.sigma_eff);
            assert_eq!(g_mid.lo90, def.lo90);
            assert_eq!(g_mid.hi90, def.hi90);
            assert_eq!(g_mid.y_cal, cal.recalibrate_point_prob_gated(mu, 1.4, 0.5));
        }
    }
}
