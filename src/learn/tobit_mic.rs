//! Interval-censored Tobit MIC regression and Laplace-EM crossed random-effects
//! Tobit (site/plate + lineage random effects, optional heteroskedastic assay
//! quality scales).
//!
//! Pure Rust `f64` implementation with zero external numerical crates:
//! - High-accuracy Gaussian primitives (`erfc`, `erfcx`, `norm_pdf`,
//!   `norm_logpdf`, `norm_cdf`, `norm_logcdf`, `norm_logsf`) using Cody's (1969)
//!   rational Chebyshev approximation, accurate to `< 1e-15` relative error
//!   across the full `f64` range and deep tails (`|z| >= 30`) without underflow
//!   or NaN.
//! - Exact interval-censored Gaussian log-probability and analytic gradients
//!   `(logp, d_mu, d_log_sigma)` supporting left-censored, right-censored,
//!   interval-censored, and point-exact observations.
//! - Exact conditional moments `(E[Y* | lo < Y* <= hi], Var[Y* | lo < Y* <= hi])`
//!   for truncated normals with tail-stable clamping.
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
use std::collections::{BTreeMap, VecDeque};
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

const LOG_SIGMA_MIN: f64 = -4.0;
const LOG_SIGMA_MAX: f64 = 4.0;

const LN_2PI: f64 = 1.837_877_066_409_345_6;
const INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;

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
    -0.5 * LN_2PI - 0.5 * z * z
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
        let x = -z * FRAC_1_SQRT_2;
        (0.5 * erfcx_nonneg(x)).ln() - 0.5 * z * z
    } else {
        (-0.5 * erfc(z * FRAC_1_SQRT_2)).ln_1p()
    }
}

/// Standard normal log survival function `ln(1 - Phi(z)) = ln Phi(-z)`.
#[inline]
pub fn norm_logsf(z: f64) -> f64 {
    norm_logcdf(-z)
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

    let lo_inf = lo.is_infinite() && lo.is_sign_negative();
    let hi_inf = hi.is_infinite() && hi.is_sign_positive();

    if lo_inf && hi_inf {
        return (0.0, 0.0, 0.0);
    }
    if lo_inf {
        let b = (hi - mu) / sigma;
        let lp = norm_logcdf(b);
        let r = (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp();
        return (lp, -r / sigma, -r * b);
    }
    if hi_inf {
        let a = (lo - mu) / sigma;
        let lp = norm_logsf(a);
        let r = (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp();
        return (lp, r / sigma, r * a);
    }
    if lo == hi {
        assert!(
            point_exact,
            "zero-width interval lo == hi == {lo} requires point_exact = true"
        );
        let z = (lo - mu) / sigma;
        let lp = norm_logpdf(z) - sigma.ln();
        return (lp, z / sigma, z * z - 1.0);
    }

    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let lp = if a <= 0.0 {
        let lc_a = norm_logcdf(a);
        let lc_b = norm_logcdf(b);
        let u = lc_b - lc_a;
        if u > 1e-12 {
            lc_b + log1mexp(u)
        } else {
            let m = 0.5 * (a + b);
            return (norm_logpdf(m) + (b - a).ln(), m / sigma, m * m - 1.0);
        }
    } else {
        let ls_a = norm_logsf(a);
        let ls_b = norm_logsf(b);
        let u = ls_a - ls_b;
        if u > 1e-12 {
            ls_a + log1mexp(u)
        } else {
            let m = 0.5 * (a + b);
            return (norm_logpdf(m) + (b - a).ln(), m / sigma, m * m - 1.0);
        }
    };
    let ra = (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp();
    let rb = (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp();
    let d_mu = (ra - rb) / sigma;
    let d_ls = ra * a - rb * b;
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
        let lp = norm_logcdf(b);
        let rb = (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp();
        let e_z = (-rb).min(b);
        let var_z = if b < -25.0 {
            let inv_b2 = 1.0 / (b * b);
            inv_b2 * (1.0 - 4.0 * inv_b2)
        } else {
            1.0 - rb * (rb + b)
        }
        .clamp(1e-8, 1.0);
        return (mu + sigma * e_z, s2 * var_z);
    }
    if hi_inf {
        let a = (lo - mu) / sigma;
        let lp = norm_logsf(a);
        let ra = (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp();
        let e_z = ra.max(a);
        let var_z = if a > 25.0 {
            let inv_a2 = 1.0 / (a * a);
            inv_a2 * (1.0 - 4.0 * inv_a2)
        } else {
            1.0 - ra * (ra - a)
        }
        .clamp(1e-8, 1.0);
        return (mu + sigma * e_z, s2 * var_z);
    }

    let a = (lo - mu) / sigma;
    let b = (hi - mu) / sigma;
    let w = b - a;
    if w < 1e-5 {
        let m = 0.5 * (a + b);
        let e_z = (m - m * w * w / 12.0).clamp(a, b);
        let var_z = (w * w / 12.0).clamp(1e-8, 1.0);
        return (mu + sigma * e_z, s2 * var_z);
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
        let m = 0.5 * (a + b);
        let e_z = (m - m * w * w / 12.0).clamp(a, b);
        let var_z = (w * w / 12.0).clamp(1e-8, 1.0);
        return (mu + sigma * e_z, s2 * var_z);
    }

    let ra = (norm_logpdf(a) - lp).clamp(-700.0, 50.0).exp();
    let rb = (norm_logpdf(b) - lp).clamp(-700.0, 50.0).exp();
    let e_z = (ra - rb).clamp(a, b);
    // Algebraically identical to `1 + a*ra - b*rb - (ra - rb)^2`, rearranged
    // to preserve digits when `ra ~ a` (deep right tail) or `rb ~ -b` (deep left tail).
    let var_z = if a > 30.0 {
        truncated_exp_var(a, w)
    } else if b < -30.0 {
        truncated_exp_var(-b, w)
    } else {
        1.0 - ra * (ra - a) - rb * (rb + b) + 2.0 * ra * rb
    }
    .clamp(1e-8, 1.0);

    (mu + sigma * e_z, s2 * var_z)
}

/// Variance of `Exp(rate)` truncated to `[0, w]`, used for deep-tail finite
/// intervals where `Z - a | a < Z <= a + w` approaches `TruncExp(a, w)`.
fn truncated_exp_var(rate: f64, w: f64) -> f64 {
    let rw = rate * w;
    if rw > 50.0 {
        1.0 / (rate * rate)
    } else {
        let e = (-rw).exp();
        let denom = (-(-rw).exp_m1()).max(1e-15);
        1.0 / (rate * rate) - (w * w * e) / (denom * denom)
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
            converged: true,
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
            converged: true,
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

/// Optimizes a scalar `log_sigma in [LOG_SIGMA_MIN, LOG_SIGMA_MAX]` minimizing
/// mean interval-censored NLL for fixed `mu` over the provided sample indices.
fn fit_scalar_sigma(lo: &[f64], hi: &[f64], mu: &[f64], indices: &[usize]) -> f64 {
    if indices.is_empty() {
        return 1.0;
    }
    let inv_m = 1.0 / indices.len() as f64;
    let eval = |ls: f64| -> (f64, f64) {
        let s = ls.clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX).exp();
        let mut nll = 0.0;
        let mut grad = 0.0;
        for &i in indices {
            let (lp, _, d_ls) = interval_logprob_and_grad(lo[i], hi[i], mu[i], s);
            nll -= lp;
            grad -= d_ls;
        }
        (nll * inv_m, grad * inv_m)
    };

    // Coarse scan over [-3, 3] to pick a strong basin before 1D polishing.
    let mut best_ls = 0.0;
    let mut best_f = f64::INFINITY;
    for step in -12..=12 {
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
    theta[0].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX).exp()
}

/// Fits per-quality-tier residual scales `sigma_q` strictly on `mask` for fixed
/// mean predictions `mu`.
///
/// Returns a vector of length `max_code + 1` (empty when `quality_codes` is empty).
/// Any quality tier absent from `mask` (or with fewer than 2 observations on `mask`)
/// inherits the global scale fitted across all samples in `mask`.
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
    if quality_codes.is_empty() {
        return Vec::new();
    }
    let n_qual = quality_codes.iter().copied().max().unwrap() + 1;
    let fit_all: Vec<usize> = mask.iter_ones().collect();
    if fit_all.is_empty() {
        return vec![1.0; n_qual];
    }
    let global_sigma = fit_scalar_sigma(lo, hi, mu, &fit_all);
    let mut by_q: Vec<Vec<usize>> = vec![Vec::new(); n_qual];
    for &i in &fit_all {
        by_q[quality_codes[i]].push(i);
    }
    by_q.iter()
        .map(|idxs| {
            if idxs.len() < 2 {
                global_sigma
            } else {
                fit_scalar_sigma(lo, hi, mu, idxs)
            }
        })
        .collect()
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
#[derive(Clone, Copy, Debug)]
pub struct CrossedReConfig {
    /// Optional L2 ridge penalty on fixed effects (added to `H_comp` and `H_obs`
    /// diagonals). Default `0.0` (exact unpenalized fixed effects).
    pub fixed_ridge: f64,
    /// If `true` and `fixed_ridge > 0`, column 0 of `x_fixed` (intercept) is
    /// left unpenalized. Default `true`.
    pub unpenalized_intercept: bool,
    /// Maximum Laplace-EM iterations. Default `200`.
    pub max_iters: usize,
    /// Stopping tolerance on max change in fixed effects and variance-component
    /// standard deviations. Default `1e-5`.
    pub tol: f64,
}

impl Default for CrossedReConfig {
    fn default() -> Self {
        Self {
            fixed_ridge: 0.0,
            unpenalized_intercept: true,
            max_iters: 200,
            tol: 1e-5,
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
    pub sigma_site: f64,
    pub sigma_lineage: f64,
    pub sigma_resid: Vec<f64>,
    /// Pooled fit-weighted residual standard deviation used as fallback for unseen quality tiers.
    pub sigma_resid_pooled: f64,
    pub site_icc: f64,
    pub lineage_icc: f64,
    pub iters: usize,
    pub converged: bool,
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
        assert_eq!(x_fixed.len(), site_ids.len());
        assert_eq!(x_fixed.len(), lineage_ids.len());
        x_fixed
            .iter()
            .enumerate()
            .map(|(i, row)| {
                assert_eq!(row.len(), self.beta.len());
                dot(row, &self.beta)
                    + self.site_effect(site_ids[i])
                    + self.lineage_effect(lineage_ids[i])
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
/// sparse one-hot `Z_site` and `Z_lin`.
#[allow(clippy::too_many_arguments)]
fn accumulate_precision(
    fit_x: &[&[f64]],
    fit_site: &[usize],
    fit_lin: &[usize],
    weights: &[f64],
    p_fix: usize,
    n_sites: usize,
    n_lins: usize,
    s2_site: f64,
    s2_lin: f64,
    fixed_ridge: f64,
    unpenalized_intercept: bool,
) -> Vec<f64> {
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
    if fixed_ridge > 0.0 {
        let start = usize::from(unpenalized_intercept && p_fix > 0);
        for j in start..p_fix {
            h[j * d + j] += fixed_ridge;
        }
    }
    if n_sites > 0 {
        let inv_s2_site = 1.0 / s2_site;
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

/// Fits a Laplace-EM crossed site/plate + lineage random-effects interval-censored
/// Tobit model strictly on `fit_mask`.
///
/// Uses default `CrossedReConfig` (unpenalized fixed effects, 200 max iterations,
/// `tol = 1e-5`). Call `fit_tobit_re_crossed_with_config` for custom fixed-effect
/// ridge regularization or iteration budgets.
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
            sigma_site: 0.0,
            sigma_lineage: 0.0,
            sigma_resid: vec![1.0],
            sigma_resid_pooled: 1.0,
            site_icc: 0.0,
            lineage_icc: 0.0,
            iters: 0,
            converged: true,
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

    let mut qual_counts = vec![0usize; n_quals];
    for &q in &fit_qual {
        qual_counts[q] += 1;
    }

    let off_u = p_fix;
    let off_v = p_fix + n_sites;
    let d = off_v + n_lins;

    // Initial state
    let init_var = (ls0.exp()).powi(2).max(0.25);
    let mut theta = vec![0.0; d];
    if p_fix > 0 {
        theta[0] = mu0;
    }
    let mut s2_site = if n_sites > 0 {
        (0.25 * init_var).max(0.05)
    } else {
        0.0
    };
    let mut s2_lin = if n_lins > 0 {
        (0.25 * init_var).max(0.05)
    } else {
        0.0
    };
    let mut s2_res = vec![(0.5 * init_var).max(0.1); n_quals];

    let mut m_vec = vec![0.0; m_len];
    let mut v_vec = vec![0.0; m_len];
    let mut w_comp = vec![0.0; m_len];
    let mut w_obs = vec![0.0; m_len];

    let mut iters = 0usize;
    let mut converged = false;

    for iter in 1..=cfg.max_iters {
        iters = iter;

        // 1. E-step: truncated normal conditional moments strictly on fit_mask.
        for k in 0..m_len {
            let mut eta_k = dot(fit_x[k], &theta[..p_fix]);
            if n_sites > 0 {
                eta_k += theta[off_u + fit_site[k]];
            }
            if n_lins > 0 {
                eta_k += theta[off_v + fit_lin[k]];
            }
            let q = fit_qual[k];
            let s2q = s2_res[q];
            let (mk, vk) = truncated_normal_moments(fit_lo[k], fit_hi[k], eta_k, s2q.sqrt());
            m_vec[k] = mk;
            v_vec[k] = vk;
            w_comp[k] = 1.0 / s2q;
            w_obs[k] = ((1.0 - vk / s2q).max(1e-4)) / s2q;
        }

        // 2. M-step linear solve: H_comp * theta_new = A^T W_comp m
        let h_comp = accumulate_precision(
            &fit_x,
            &fit_site,
            &fit_lin,
            &w_comp,
            p_fix,
            n_sites,
            n_lins,
            s2_site,
            s2_lin,
            cfg.fixed_ridge,
            cfg.unpenalized_intercept,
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
        let l_comp = cholesky_with_jitter(&h_comp, d);
        let theta_new = cholesky_solve(&l_comp, &rhs, d);

        // 3. Louis observed information inverse: Sigma_obs = H_obs^{-1}
        let h_obs = accumulate_precision(
            &fit_x,
            &fit_site,
            &fit_lin,
            &w_obs,
            p_fix,
            n_sites,
            n_lins,
            s2_site,
            s2_lin,
            cfg.fixed_ridge,
            cfg.unpenalized_intercept,
        );
        let l_obs = cholesky_with_jitter(&h_obs, d);
        let sigma_obs = cholesky_inverse(&l_obs, d);

        // 4. Variance component updates
        let s2_site_new = if n_sites > 0 {
            let mut u_sq = 0.0;
            let mut tr_uu = 0.0;
            for s in 0..n_sites {
                let idx = off_u + s;
                let us = theta_new[idx];
                u_sq += us * us;
                tr_uu += sigma_obs[idx * d + idx];
            }
            ((u_sq + tr_uu) / n_sites as f64).max(1e-6)
        } else {
            0.0
        };

        let s2_lin_new = if n_lins > 0 {
            let mut v_sq = 0.0;
            let mut tr_vv = 0.0;
            for l in 0..n_lins {
                let idx = off_v + l;
                let vl = theta_new[idx];
                v_sq += vl * vl;
                tr_vv += sigma_obs[idx * d + idx];
            }
            ((v_sq + tr_vv) / n_lins as f64).max(1e-6)
        } else {
            0.0
        };

        let mut res_acc = vec![0.0; n_quals];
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

            let mut ek = dot(xk, &theta_new[..p_fix]);
            if let Some(su) = s_idx {
                ek += theta_new[su];
            }
            if let Some(lv) = l_idx {
                ek += theta_new[lv];
            }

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
            let diff = m_vec[k] - ek;
            res_acc[fit_qual[k]] += diff * diff + v_vec[k] + quad.max(0.0);
        }

        let mut s2_res_new = vec![0.0; n_quals];
        for q in 0..n_quals {
            s2_res_new[q] = (res_acc[q] / qual_counts[q] as f64).max(1e-4);
        }

        // 5. Convergence check
        let mut max_diff = 0.0_f64;
        for (&a, &b) in theta_new[..p_fix].iter().zip(&theta[..p_fix]) {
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

        theta = theta_new;
        s2_site = s2_site_new;
        s2_lin = s2_lin_new;
        s2_res = s2_res_new;

        if max_diff < cfg.tol {
            converged = true;
            break;
        }
    }

    let sigma_site = s2_site.sqrt();
    let sigma_lineage = s2_lin.sqrt();
    let sigma_resid: Vec<f64> = s2_res.iter().map(|v| v.sqrt()).collect();
    let s2_res_pooled: f64 = qual_counts
        .iter()
        .zip(&s2_res)
        .map(|(&c, &v)| c as f64 * v)
        .sum::<f64>()
        / m_len as f64;
    let sigma_resid_pooled = s2_res_pooled.sqrt();
    let total_var = s2_site + s2_lin + s2_res_pooled;
    let (site_icc, lineage_icc) = if total_var > 0.0 {
        (s2_site / total_var, s2_lin / total_var)
    } else {
        (0.0, 0.0)
    };

    CrossedReTobitModel {
        beta: theta[..p_fix].to_vec(),
        site_levels,
        u_site: theta[off_u..off_v].to_vec(),
        lineage_levels,
        v_lin: theta[off_v..d].to_vec(),
        quality_levels,
        sigma_site,
        sigma_lineage,
        sigma_resid,
        sigma_resid_pooled,
        site_icc,
        lineage_icc,
        iters,
        converged,
    }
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
    pub quality_sigmas: Option<Vec<f64>>,
    pub mu_pred: Vec<f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub prob_ge_by_breakpoint: BTreeMap<String, Vec<f64>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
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
    pub sigma_site: f64,
    pub sigma_lineage: f64,
    pub sigma_resid: Vec<f64>,
    pub sigma_resid_pooled: f64,
    pub marginal_sigma: f64,
    pub site_icc: f64,
    pub lineage_icc: f64,
    pub iters: usize,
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
    pub mu_population: Vec<f64>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub prob_ge_by_breakpoint: BTreeMap<String, Vec<f64>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakpoint_portability: Vec<BreakpointShiftMetrics>,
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
                (Some((_, _, Some(prev))), Some(cur)) => cur.is_finite() && cur < *prev,
                _ => false,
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
        let quality_sigmas = spec
            .quality_codes
            .as_deref()
            .map(|qc| fit_tobit_quality_scales(&lo, &hi, &mu, qc, &fit_mask));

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
            quality_sigmas,
            mu_pred: mu,
            prob_ge_by_breakpoint,
            breakpoint_portability,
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
            ensure!(
                r.is_finite() && r >= 0.0,
                "fixed_ridge must be finite and >= 0"
            );
            vec![r]
        } else if val_mask.as_ref().is_some_and(|v| v.count() > 0) {
            lambdas.iter().map(|&l| l * m_fit).collect()
        } else {
            vec![0.0]
        };

        let max_iters = spec.max_iters.unwrap_or(200);
        let tol = spec.tol.unwrap_or(1e-5);

        let mut best: Option<(CrossedReTobitModel, f64, Vec<f64>, Option<f64>)> = None;
        for &ridge in &ridges {
            let re_cfg = CrossedReConfig {
                fixed_ridge: ridge,
                unpenalized_intercept: true,
                max_iters,
                tol,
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
                (Some((_, _, _, Some(prev))), Some(cur)) => cur.is_finite() && cur < *prev,
                _ => false,
            };
            if better {
                best = Some((model, ridge, mu_pop, vnll));
            }
        }
        let (model, fixed_ridge, mu_pop, val_nll) = best.unwrap();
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

        Some(TobitCliReReport {
            fixed_ridge,
            beta: model.beta,
            site_levels: model.site_levels,
            u_site: model.u_site,
            lineage_levels: model.lineage_levels,
            v_lin: model.v_lin,
            quality_levels: model.quality_levels,
            sigma_site: model.sigma_site,
            sigma_lineage: model.sigma_lineage,
            sigma_resid: model.sigma_resid,
            sigma_resid_pooled: model.sigma_resid_pooled,
            marginal_sigma: sigma_marg,
            site_icc: model.site_icc,
            lineage_icc: model.lineage_icc,
            iters: model.iters,
            converged: model.converged,
            fit_nll,
            val_nll,
            test_nll,
            test_ea_1dil,
            test_censored_rmse,
            mu_population: mu_pop,
            prob_ge_by_breakpoint,
            breakpoint_portability,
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
        assert!(me.features.is_empty() && me.iterations == 0 && me.sigma == 1.0);

        // Constant features only -> optimizes null (intercept, log_sigma) cleanly
        let mc = fit_tobit_l2(&x, &lo, &hi, &fit_mask, &[2, 3], 0.1);
        assert!(mc.features.is_empty() && mc.intercept.is_finite() && mc.sigma.is_finite());

        // One-sided all-AtMost and all-Above folds stay finite without diverging
        for c in [Censor::AtMost, Censor::Above] {
            let (lo1, hi1) = mics_to_intervals(&vec![1.0; n], &vec![c; n], false);
            let m1 = fit_tobit_l2(&x, &lo1, &hi1, &fit_mask, &[0, 1], 0.1);
            assert!(m1.features.is_empty() && m1.iterations == 0 && m1.intercept.is_finite());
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
        assert_eq!(re.breakpoint_portability.len(), 4);
    }
}
