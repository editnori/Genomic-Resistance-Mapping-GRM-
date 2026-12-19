//! Gradient-boosted trees on presence/absence features.
//!
//! Second-order boosting (XGBoost-style leaf weights and split gain) with three
//! objectives:
//! - `Logistic`: resistant vs susceptible, class-balanced;
//! - `Censored`: log2 MIC regression where "<= v" and "> v" values only
//!   cost something when the prediction crosses their bound (squared hinge),
//!   so off-scale MICs inform the fit without being treated as exact;
//! - `AftInterval`: interval-censored Logistic-AFT negative log-likelihood on
//!   rounded integer log2 dilution bins (`Y* = f(x) + sigma * eps`,
//!   `eps ~ Logistic(0, 1)`), opt-in via `--exp-mic aft`.
//!
//! Splits only consider features pre-screened on the fitting samples. Gradient
//! sums over a split's present side iterate the set bits of node & feature.
//!
//! A node splits only on gain above 1e-9, never on zero gain. Every logistic
//! fit starts at margin 0 with class-balanced weights, so for an exact
//! interaction such as resistance = f0 XOR f1, each combination on equally
//! many samples, the gradients on each side of either feature sum to zero:
//! no tree lowers validation loss, early stopping keeps none, and the model
//! is the 0.5 prior. Evaluation counts a model with no tree as a null fit.
//!
//! A model with no tree is a no-call, by design, and stays one: it makes no
//! call for any sample rather than reporting the constant 0.5 prior as a
//! prediction. Abstaining is the honest output of a fit that found nothing,
//! and it matches selective calling. XGBoost always keeps at least one tree,
//! so on such data it calls where GRM abstains; that difference is kept, not
//! a defect (confirmed 5 Nov 2026, DECISIONS X1). The eval.rs tests
//! `a_boosted_model_that_keeps_no_tree_is_a_null_fit_without_a_call` and
//! `null_fits_make_no_call_while_fitted_half_scores_are_calls` pin it.
//!
//! Among candidates of equal 64-bit gain a node splits on the lowest-numbered
//! feature. `TieRule::Exact`, an experiment that is off by default, moves a
//! split only to a lower feature with the same two groups: the
//! lowest-numbered candidate that divides the node's samples as the pick
//! does. Candidates with equal gains and different groups still follow
//! rounding (`tie`).

use super::sample_indices;
use super::tie::{self, TieRule};
use crate::bits::{BitMatrix, Bits};
use crate::curate::Censor;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// Absolute floor on the working Hessian for `Objective::AftInterval`.
///
/// `aft_working_hessian_floor(sigma) = (0.25 / sigma).max(AFT_H_MIN)` bounds
/// the working Hessian below in the linear tails of the Logistic-AFT NLL:
/// exact logistic curvature (peak `0.25 / sigma^2` for one-sided censored rows)
/// decays exponentially for large `|z|`, which would otherwise push genuine
/// high-MIC resistance splits below `min_child_weight = 1.0` and cause large
/// undamped Newton steps. For `sigma < 1`, exact curvature exceeds `0.25 / sigma`
/// near bin centers and drives exact Newton updates; in the tails (and for
/// `sigma >= 1`) `0.25 / sigma` acts as a strictly positive convex majorizer
/// bounding per-round tail steps to `<= 4 * learning_rate`. `AFT_H_MIN = 1e-6`
/// only activates for extreme scales `sigma > 250_000`.
pub const AFT_H_MIN: f64 = 1e-6;

/// Strictly positive working Hessian floor used in GBT updates for
/// `Objective::AftInterval` at scale `sigma`.
pub(crate) fn aft_working_hessian_floor(sigma: f64) -> f64 {
    (0.25 / sigma).max(AFT_H_MIN)
}

/// Default exact-row anchoring weight (`w_exact = 1.0`) for Wave 9A
/// `Objective::AugLagCensored`.
pub const AUGLAG_W_EXACT: f64 = 1.0;

/// Inner-validation grid for the controllable bound-deficit multiplier
/// `lambda_cens` in Wave 9A `censoradmet_auglag`, in deterministic ascending order.
pub const AUGLAG_LAMBDAS: [f64; 5] = [0.25, 0.5, 1.0, 2.0, 4.0];

/// Default transition scale `delta = 1.0` (1 two-fold dilution) for Wave 12B
/// `Objective::PseudoHuberCensored`.
pub const PSEUDO_HUBER_DELTA: f64 = 1.0;

/// Strictly positive working Hessian floor for `Objective::PseudoHuberCensored`
/// so second-order boosting steps remain bounded in heavy tails.
pub const PSEUDO_HUBER_H_MIN: f64 = 0.05;

/// Default smoothing radius `eps = 0.15` for Wave 12B `Objective::L1Censored`
/// (tight-delta Huber-L1).
pub const L1_CENSORED_EPS: f64 = 0.15;

/// Strictly positive working Hessian floor for `Objective::L1Censored`.
pub const L1_CENSORED_H_MIN: f64 = 0.25;

/// Lower bound on the predictive Logistic residual scale `sigma` calibrated by
/// grouped inner-OOF exact-row interval NLL (`oof-auglag-b1`).
pub const OOF_SIGMA_MIN: f64 = 0.25;

/// Upper bound on the predictive Logistic residual scale `sigma` calibrated by
/// grouped inner-OOF exact-row interval NLL (`oof-auglag-b1`).
pub const OOF_SIGMA_MAX: f64 = 4.0;

/// Fallback predictive Logistic residual scale `sigma` when no finite exact
/// inner-OOF rows are available.
pub const OOF_SIGMA_DEFAULT: f64 = 1.0;

pub enum Objective<'a> {
    Logistic {
        y: &'a Bits,
    },
    Censored {
        value: &'a [f64],
        censor: &'a [Censor],
    },
    /// Interval-censored Logistic-AFT objective on rounded integer log2
    /// dilution bins (`Y* = f(x) + sigma * eps`, `eps ~ Logistic(0, 1)`).
    ///
    /// Each `value[i]` is the rounded integer log2 dilution bin `v`
    /// (`0 = 1 mg/L`):
    /// - `Censor::Exact`: latent `Y*` in `[v - 0.5, v + 0.5]`;
    /// - `Censor::AtMost`: latent `Y*` in `(-inf, v + 0.5]`;
    /// - `Censor::Above`: latent `Y*` in `(v + 0.5, +inf)`.
    ///
    /// A single global `sigma` scales the residual distribution for every
    /// isolate equally; interval probabilities under a single `sigma` do not
    /// rank per-isolate uncertainty for abstention.
    AftInterval {
        value: &'a [f64],
        censor: &'a [Censor],
        sigma: f64,
    },
    /// Opt-in Wave 9A exact-anchored augmented-Lagrangian censored MIC objective
    /// (`w_exact = 1.0` exact anchor + controllable bound-deficit multiplier `lambda_cens`).
    AugLagCensored {
        value: &'a [f64],
        censor: &'a [Censor],
        w_exact: f64,
        lambda_cens: f64,
    },
    /// Opt-in Wave 12B heavy-tail-robust smooth Pseudo-Huber censored MIC
    /// objective (`delta^2 * (sqrt(1 + (r/delta)^2) - 1)` on exact rows and
    /// `lambda_cens`-scaled Pseudo-Huber hinge on violated censored bounds)
    /// with strictly positive working Hessian floor `PSEUDO_HUBER_H_MIN`.
    PseudoHuberCensored {
        value: &'a [f64],
        censor: &'a [Censor],
        delta: f64,
        lambda_cens: f64,
    },
    /// Opt-in Wave 12B tight-delta smooth L1 (Huber-L1, `eps = 0.15`) censored
    /// MIC objective on exact rows + `lambda_cens`-weighted one-sided smooth L1
    /// bound deficit on `AtMost` / `Above` rows, with IRLS working Hessian
    /// floored at `L1_CENSORED_H_MIN`.
    L1Censored {
        value: &'a [f64],
        censor: &'a [Censor],
        eps: f64,
        lambda_cens: f64,
    },
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct GbtParams {
    pub rounds: usize,
    pub learning_rate: f64,
    pub max_depth: u32,
    pub lambda: f64,
    pub min_child_weight: f64,
    pub colsample: f64,
    pub patience: usize,
    /// Evaluation replaces this per fit with a seed from `EvalConfig::seed`
    /// and the outer fold, so a recorded config leaves it out.
    #[serde(skip)]
    pub seed: u64,
    /// Evaluation sets this per fit from `EvalConfig::tie_rule`, so a
    /// recorded config leaves it out.
    #[serde(skip)]
    pub tie: TieRule,
}

impl Default for GbtParams {
    fn default() -> Self {
        GbtParams {
            rounds: 400,
            learning_rate: 0.1,
            max_depth: 4,
            lambda: 1.0,
            min_child_weight: 1.0,
            colsample: 0.5,
            patience: 25,
            seed: 23,
            tie: TieRule::Float,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GNode {
    /// None for a leaf.
    pub feature: Option<u32>,
    pub absent: u32,
    pub present: u32,
    pub value: f64,
    pub gain: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GTree {
    pub nodes: Vec<GNode>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Gbt {
    pub base: f64,
    pub trees: Vec<GTree>,
    pub logistic: bool,
}

impl GTree {
    /// FNV-1a digest of every node's split, children, value and gain.
    pub fn digest(&self) -> String {
        tie::digest(self.nodes.iter().flat_map(|n| {
            [
                n.feature.map_or(u64::MAX, u64::from),
                u64::from(n.absent),
                u64::from(n.present),
                n.value.to_bits(),
                n.gain.to_bits(),
            ]
        }))
    }

    fn add_to(&self, x: &BitMatrix, out: &mut [f64]) {
        let mut stack = vec![(0usize, Bits::ones(x.cols))];
        while let Some((id, mask)) = stack.pop() {
            let node = &self.nodes[id];
            match node.feature {
                Some(f) => {
                    let row = x.row(f as usize);
                    stack.push((node.absent as usize, mask.and_not_slice(row)));
                    stack.push((node.present as usize, mask.and_slice(row)));
                }
                None => {
                    for i in mask.iter_ones() {
                        out[i] += node.value;
                    }
                }
            }
        }
    }
}

impl Gbt {
    /// Raw margins (logistic) or predicted log2 MIC (censored).
    pub fn margin(&self, x: &BitMatrix) -> Vec<f64> {
        let mut out = vec![self.base; x.cols];
        for t in &self.trees {
            t.add_to(x, &mut out);
        }
        out
    }

    /// Raw margins starting from a fixed initial margin vector `init_margin`
    /// without adding `self.base`. When `self.trees.is_empty()`, every output
    /// value equals `init_margin[i]` bit-for-bit.
    pub fn margin_from(&self, x: &BitMatrix, init_margin: &[f64]) -> Vec<f64> {
        assert_eq!(
            init_margin.len(),
            x.cols,
            "init_margin length must match sample count"
        );
        let mut out = init_margin.to_vec();
        for t in &self.trees {
            t.add_to(x, &mut out);
        }
        out
    }

    /// Resistant probability (logistic objective).
    pub fn predict_proba(&self, x: &BitMatrix) -> Vec<f64> {
        self.margin(x).into_iter().map(sigmoid).collect()
    }

    pub fn importance(&self) -> std::collections::HashMap<u32, f64> {
        let mut imp = std::collections::HashMap::new();
        for t in &self.trees {
            for n in &t.nodes {
                if let Some(f) = n.feature {
                    *imp.entry(f).or_default() += n.gain;
                }
            }
        }
        imp
    }
}

pub fn sigmoid(z: f64) -> f64 {
    1.0 / (1.0 + (-z).exp())
}

/// Overflow-free logistic CDF, softplus, and symmetric logistic PDF.
fn stable_sigmoid(z: f64) -> f64 {
    if z >= 0.0 {
        1.0 / (1.0 + (-z).exp())
    } else {
        let e = z.exp();
        e / (1.0 + e)
    }
}

fn softplus(u: f64) -> f64 {
    if u > 0.0 {
        u + (-u).exp().ln_1p()
    } else {
        u.exp().ln_1p()
    }
}

fn sigmoid_deriv(z: f64) -> f64 {
    let s = stable_sigmoid(-z.abs());
    s * (1.0 - s)
}

/// Interval-censored Logistic-AFT negative log-likelihood `-ln P(Y* in I)` on
/// rounded integer log2 dilution bin `value` (`[v - 0.5, v + 0.5]` for `Exact`,
/// `(-inf, v + 0.5]` for `AtMost`, `(v + 0.5, +inf)` for `Above`).
///
/// For `Exact`, uses `F(b) - F(a) = (1 - F(a)) * F(b) * (1 - exp(-(b - a)))`
/// with `b - a = 1 / sigma`, so extreme tails stay finite without underflow.
pub fn aft_interval_nll(f: f64, value: f64, censor: Censor, sigma: f64) -> f64 {
    let inv = 1.0 / sigma;
    assert!(
        sigma.is_finite() && sigma > 0.0 && inv.is_finite(),
        "sigma must be finite and positive with finite reciprocal"
    );
    match censor {
        Censor::AtMost => softplus(-((value + 0.5 - f) * inv)),
        Censor::Above => softplus((value + 0.5 - f) * inv),
        Censor::Exact => {
            let (a, b) = ((value - 0.5 - f) * inv, (value + 0.5 - f) * inv);
            let nll = softplus(a) + softplus(-b) - (-(-inv).exp_m1()).ln();
            if nll < 0.0 { 0.0 } else { nll }
        }
    }
}

/// Exact analytic `(d nll / df, d^2 nll / df^2)` of `aft_interval_nll`
/// (unclipped Hessian; `gbt` floors the working Hessian via
/// `aft_working_hessian_floor`).
pub fn aft_interval_grad_hess(f: f64, value: f64, censor: Censor, sigma: f64) -> (f64, f64) {
    let inv = 1.0 / sigma;
    let inv2 = inv * inv;
    assert!(
        sigma.is_finite() && sigma > 0.0 && inv.is_finite() && inv2.is_finite(),
        "sigma must be finite and positive with finite inverse square"
    );
    match censor {
        Censor::AtMost => {
            let b = (value + 0.5 - f) * inv;
            (stable_sigmoid(-b) * inv, sigmoid_deriv(b) * inv2)
        }
        Censor::Above => {
            let a = (value + 0.5 - f) * inv;
            (-stable_sigmoid(a) * inv, sigmoid_deriv(a) * inv2)
        }
        Censor::Exact => {
            let (a, b) = ((value - 0.5 - f) * inv, (value + 0.5 - f) * inv);
            (
                (stable_sigmoid(-b) - stable_sigmoid(a)) * inv,
                (sigmoid_deriv(a) + sigmoid_deriv(b)) * inv2,
            )
        }
    }
}

/// Finite intercept initialization for `Objective::AftInterval` on `fit_mask`:
/// unique intercept-only MLE via bracketed bisection when both lower-bounded
/// (`Exact`/`Above`) and upper-bounded (`Exact`/`AtMost`) rows exist; finite
/// median of observed step bounds (`v` for `AtMost`, `v + 1` for `Above`) on
/// all-one-sided folds.
pub(crate) fn aft_interval_base(
    value: &[f64],
    censor: &[Censor],
    sigma: f64,
    fit_mask: &Bits,
) -> f64 {
    let items: Vec<(f64, Censor)> = fit_mask
        .iter_ones()
        .map(|i| (value[i], censor[i]))
        .collect();
    if items.is_empty() {
        return 0.0;
    }
    let has_lower = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::AtMost));
    if !has_lower || !has_upper {
        let mut bounds: Vec<f64> = items
            .iter()
            .map(|&(v, c)| if c == Censor::Above { v + 1.0 } else { v })
            .collect();
        bounds.sort_by(f64::total_cmp);
        return bounds[bounds.len() / 2];
    }
    let (mut lo, mut hi) = items
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &(v, _)| {
            (a.min(v), b.max(v))
        });
    let scale = sigma.max(1.0);
    lo -= scale;
    hi += scale;
    let grad_sum = |c: f64| -> f64 {
        items
            .iter()
            .map(|&(v, ce)| aft_interval_grad_hess(c, v, ce, sigma).0)
            .sum()
    };
    for (dir, bound) in [(-1.0, &mut lo), (1.0, &mut hi)] {
        let mut step = scale;
        for _ in 0..12 {
            if dir * grad_sum(*bound) >= 0.0 {
                break;
            }
            *bound += dir * step;
            step *= 2.0;
        }
    }
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if grad_sum(mid) < 0.0 {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

/// Exact-anchored augmented-Lagrangian censored MIC loss (`Wave 9A`).
///
/// Anchors `Censor::Exact` rows with weight `w_exact` (`0.5 * w_exact * (f - v)^2`)
/// and penalizes bound violations on `Censor::AtMost` (`f > v`) and
/// `Censor::Above` (`f < v + 1`) with multiplier `lambda_cens`.
pub fn auglag_censored_loss(
    f: f64,
    value: f64,
    censor: Censor,
    w_exact: f64,
    lambda_cens: f64,
) -> f64 {
    assert!(
        w_exact.is_finite() && w_exact > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "auglag weights must be finite with w_exact > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => {
            let d = f - value;
            0.5 * w_exact * d * d
        }
        Censor::AtMost => {
            let d = (f - value).max(0.0);
            0.5 * lambda_cens * d * d
        }
        Censor::Above => {
            let d = ((value + 1.0) - f).max(0.0);
            0.5 * lambda_cens * d * d
        }
    }
}

/// Exact analytic `(d loss / df, d^2 loss / df^2)` of `auglag_censored_loss`.
pub fn auglag_censored_grad_hess(
    f: f64,
    value: f64,
    censor: Censor,
    w_exact: f64,
    lambda_cens: f64,
) -> (f64, f64) {
    assert!(
        w_exact.is_finite() && w_exact > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "auglag weights must be finite with w_exact > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => (w_exact * (f - value), w_exact),
        Censor::AtMost if f > value => (lambda_cens * (f - value), lambda_cens),
        Censor::Above if f < value + 1.0 => (lambda_cens * (f - (value + 1.0)), lambda_cens),
        _ => (0.0, 0.0),
    }
}

/// Finite convex intercept initialization for `Objective::AugLagCensored` on `fit_mask`.
pub(crate) fn auglag_censored_base(
    value: &[f64],
    censor: &[Censor],
    w_exact: f64,
    lambda_cens: f64,
    fit_mask: &Bits,
) -> f64 {
    let items: Vec<(f64, Censor)> = fit_mask
        .iter_ones()
        .map(|i| (value[i], censor[i]))
        .collect();
    if items.is_empty() {
        return 0.0;
    }
    let has_exact = items.iter().any(|&(_, c)| c == Censor::Exact);
    let has_lower = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::AtMost));
    if !has_exact && (!has_lower || !has_upper) {
        let mut bounds: Vec<f64> = items
            .iter()
            .map(|&(v, c)| if c == Censor::Above { v + 1.0 } else { v })
            .collect();
        bounds.sort_by(f64::total_cmp);
        return bounds[bounds.len() / 2];
    }
    let (mut lo, mut hi) =
        items
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &(v, c)| {
                let hi_v = if c == Censor::Above { v + 1.0 } else { v };
                (a.min(v), b.max(hi_v))
            });
    lo -= 1.0;
    hi += 1.0;
    let grad_sum = |c: f64| -> f64 {
        items
            .iter()
            .map(|&(v, ce)| auglag_censored_grad_hess(c, v, ce, w_exact, lambda_cens).0)
            .sum()
    };
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if grad_sum(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn pseudo_huber_scalar_loss(r: f64, delta: f64) -> f64 {
    let u = r / delta;
    let s = 1.0_f64.hypot(u);
    if u.abs() <= 1.0 {
        delta * delta * (u * u) / (s + 1.0)
    } else {
        delta * delta * (s - 1.0)
    }
}

fn pseudo_huber_scalar_grad_hess(r: f64, delta: f64) -> (f64, f64) {
    let u = r / delta;
    let s = 1.0_f64.hypot(u);
    let g = delta * (u / s);
    let h_exact = 1.0 / (s * s * s);
    let h = if h_exact.is_nan() {
        f64::NAN
    } else {
        h_exact.max(PSEUDO_HUBER_H_MIN)
    };
    (g, h)
}

/// Wave 12B heavy-tail-robust smooth Pseudo-Huber censored MIC loss.
///
/// - `Censor::Exact`: `delta^2 * (sqrt(1 + (r/delta)^2) - 1)` for `r = f - value`.
/// - `Censor::AtMost`: `lambda_cens * delta^2 * (sqrt(1 + (v/delta)^2) - 1)` for
///   bound violation `v = (f - value).max(0.0)`.
/// - `Censor::Above`: `lambda_cens * delta^2 * (sqrt(1 + (v/delta)^2) - 1)` for
///   bound violation `v = ((value + 1.0) - f).max(0.0)`.
pub fn pseudo_huber_censored_loss(
    f: f64,
    value: f64,
    censor: Censor,
    delta: f64,
    lambda_cens: f64,
) -> f64 {
    assert!(
        delta.is_finite() && delta > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "pseudo-huber parameters must be finite with delta > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => pseudo_huber_scalar_loss(f - value, delta),
        Censor::AtMost => {
            let v = f - value;
            if v.is_nan() {
                f64::NAN
            } else if v > 0.0 {
                lambda_cens * pseudo_huber_scalar_loss(v, delta)
            } else {
                0.0
            }
        }
        Censor::Above => {
            let v = (value + 1.0) - f;
            if v.is_nan() {
                f64::NAN
            } else if v > 0.0 {
                lambda_cens * pseudo_huber_scalar_loss(v, delta)
            } else {
                0.0
            }
        }
    }
}

/// Exact analytic gradient and strictly positive floored working Hessian
/// `(d loss / df, h_work)` of `pseudo_huber_censored_loss`.
///
/// For `Exact` and violated censored bounds, `h_work` floors the exact second
/// derivative `(1 + (r/delta)^2)^(-3/2)` at `PSEUDO_HUBER_H_MIN` (scaled by
/// `lambda_cens` on violated censored bounds). Satisfied censored bounds have
/// identically `(0.0, 0.0)`.
pub fn pseudo_huber_censored_grad_hess(
    f: f64,
    value: f64,
    censor: Censor,
    delta: f64,
    lambda_cens: f64,
) -> (f64, f64) {
    assert!(
        delta.is_finite() && delta > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "pseudo-huber parameters must be finite with delta > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => pseudo_huber_scalar_grad_hess(f - value, delta),
        Censor::AtMost => {
            let v = f - value;
            if v.is_nan() {
                (f64::NAN, f64::NAN)
            } else if v > 0.0 {
                let (g, h) = pseudo_huber_scalar_grad_hess(v, delta);
                (lambda_cens * g, lambda_cens * h)
            } else {
                (0.0, 0.0)
            }
        }
        Censor::Above => {
            let v = (value + 1.0) - f;
            if v.is_nan() {
                (f64::NAN, f64::NAN)
            } else if v > 0.0 {
                let (g, h) = pseudo_huber_scalar_grad_hess(v, delta);
                (-lambda_cens * g, lambda_cens * h)
            } else {
                (0.0, 0.0)
            }
        }
    }
}

/// Finite convex intercept initialization for `Objective::PseudoHuberCensored` on `fit_mask`.
pub(crate) fn pseudo_huber_censored_base(
    value: &[f64],
    censor: &[Censor],
    delta: f64,
    lambda_cens: f64,
    fit_mask: &Bits,
) -> f64 {
    let items: Vec<(f64, Censor)> = fit_mask
        .iter_ones()
        .map(|i| (value[i], censor[i]))
        .collect();
    if items.is_empty() {
        return 0.0;
    }
    let has_exact = items.iter().any(|&(_, c)| c == Censor::Exact);
    let has_lower = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::AtMost));
    if !has_exact && (lambda_cens == 0.0 || !has_lower || !has_upper) {
        let mut bounds: Vec<f64> = items
            .iter()
            .map(|&(v, c)| if c == Censor::Above { v + 1.0 } else { v })
            .collect();
        bounds.sort_by(f64::total_cmp);
        return bounds[bounds.len() / 2];
    }
    let (mut lo, mut hi) =
        items
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &(v, c)| {
                let hi_v = if c == Censor::Above { v + 1.0 } else { v };
                (a.min(v), b.max(hi_v))
            });
    let pad = delta.max(1.0);
    lo -= pad;
    hi += pad;
    let grad_sum = |c: f64| -> f64 {
        items
            .iter()
            .map(|&(v, ce)| pseudo_huber_censored_grad_hess(c, v, ce, delta, lambda_cens).0)
            .sum()
    };
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if grad_sum(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn huber_l1_scalar_loss(r: f64, eps: f64) -> f64 {
    let a = r.abs();
    if a.is_nan() {
        f64::NAN
    } else if a <= eps {
        0.5 * r * r / eps
    } else {
        a - 0.5 * eps
    }
}

fn huber_l1_scalar_grad_hess(r: f64, eps: f64) -> (f64, f64) {
    let a = r.abs();
    if a.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    let g = if a <= eps {
        r / eps
    } else if r > 0.0 {
        1.0
    } else {
        -1.0
    };
    // Smooth IRLS convex quadratic majorizer curvature `1 / max(|r|, eps)` floored
    // at `L1_CENSORED_H_MIN`: exact `1 / eps` inside `|r| <= eps`, continuous at
    // `|r| == eps`, and strictly positive in heavy tails.
    let h = (1.0 / a.max(eps)).max(L1_CENSORED_H_MIN);
    (g, h)
}

/// Wave 12B tight-delta smooth L1 (Huber-L1) censored MIC loss.
///
/// Uses `0.5 * r^2 / eps` for `|r| <= eps` and `|r| - 0.5 * eps` for `|r| > eps`
/// on `Censor::Exact` rows, plus `lambda_cens`-weighted one-sided Huber-L1 bound
/// deficit on `Censor::AtMost` (`f > value`) and `Censor::Above` (`f < value + 1`).
pub fn l1_censored_loss(f: f64, value: f64, censor: Censor, eps: f64, lambda_cens: f64) -> f64 {
    assert!(
        eps.is_finite() && eps > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "l1-censored parameters must be finite with eps > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => huber_l1_scalar_loss(f - value, eps),
        Censor::AtMost => {
            let v = f - value;
            if v.is_nan() {
                f64::NAN
            } else if v > 0.0 {
                lambda_cens * huber_l1_scalar_loss(v, eps)
            } else {
                0.0
            }
        }
        Censor::Above => {
            let v = (value + 1.0) - f;
            if v.is_nan() {
                f64::NAN
            } else if v > 0.0 {
                lambda_cens * huber_l1_scalar_loss(v, eps)
            } else {
                0.0
            }
        }
    }
}

/// Exact analytic gradient and strictly positive IRLS working Hessian
/// `(d loss / df, h_work)` of `l1_censored_loss`.
///
/// Satisfied censored bounds have identically `(0.0, 0.0)`.
pub fn l1_censored_grad_hess(
    f: f64,
    value: f64,
    censor: Censor,
    eps: f64,
    lambda_cens: f64,
) -> (f64, f64) {
    assert!(
        eps.is_finite() && eps > 0.0 && lambda_cens.is_finite() && lambda_cens >= 0.0,
        "l1-censored parameters must be finite with eps > 0 and lambda_cens >= 0"
    );
    match censor {
        Censor::Exact => huber_l1_scalar_grad_hess(f - value, eps),
        Censor::AtMost => {
            let v = f - value;
            if v.is_nan() {
                (f64::NAN, f64::NAN)
            } else if v > 0.0 {
                let (g, h) = huber_l1_scalar_grad_hess(v, eps);
                (lambda_cens * g, lambda_cens * h)
            } else {
                (0.0, 0.0)
            }
        }
        Censor::Above => {
            let v = (value + 1.0) - f;
            if v.is_nan() {
                (f64::NAN, f64::NAN)
            } else if v > 0.0 {
                let (g, h) = huber_l1_scalar_grad_hess(v, eps);
                (-lambda_cens * g, lambda_cens * h)
            } else {
                (0.0, 0.0)
            }
        }
    }
}

/// Finite convex intercept initialization for `Objective::L1Censored` on `fit_mask`.
pub(crate) fn l1_censored_base(
    value: &[f64],
    censor: &[Censor],
    eps: f64,
    lambda_cens: f64,
    fit_mask: &Bits,
) -> f64 {
    let items: Vec<(f64, Censor)> = fit_mask
        .iter_ones()
        .map(|i| (value[i], censor[i]))
        .collect();
    if items.is_empty() {
        return 0.0;
    }
    let has_exact = items.iter().any(|&(_, c)| c == Censor::Exact);
    let has_lower = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = items
        .iter()
        .any(|&(_, c)| matches!(c, Censor::Exact | Censor::AtMost));
    if !has_exact && (lambda_cens == 0.0 || !has_lower || !has_upper) {
        let mut bounds: Vec<f64> = items
            .iter()
            .map(|&(v, c)| if c == Censor::Above { v + 1.0 } else { v })
            .collect();
        bounds.sort_by(f64::total_cmp);
        return bounds[bounds.len() / 2];
    }
    let (mut lo, mut hi) =
        items
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &(v, c)| {
                let hi_v = if c == Censor::Above { v + 1.0 } else { v };
                (a.min(v), b.max(hi_v))
            });
    let pad = eps.max(1.0);
    lo -= pad;
    hi += pad;
    let grad_sum = |c: f64| -> f64 {
        items
            .iter()
            .map(|&(v, ce)| l1_censored_grad_hess(c, v, ce, eps, lambda_cens).0)
            .sum()
    };
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if grad_sum(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Strictly training-derived, clinical-breakpoint-guarded assay plate bounds
/// `[l_plate, u_plate]` for Wave 9A dual-head `plate_clamped_sigma15_clip`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct PlateBounds {
    pub l_plate: f64,
    pub u_plate: f64,
}

/// Dual-head Wave 9A MIC prediction separating the unclamped latent survival
/// head `(mu_latent, sigma)` (used for interval NLL and clinical breakpoint
/// calls with zero disagreement vs `aft-amr`) from the breakpoint-guarded
/// assay-bounded point dilution estimate `mu_point_clamped`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct DualHeadMicPrediction {
    pub mu_latent: f64,
    pub sigma: f64,
    pub mu_point_clamped: f64,
}

impl DualHeadMicPrediction {
    /// Clinical resistant call (`true` iff latent MIC lies strictly above `r_above + 0.5`).
    pub fn clinical_resistant(&self, r_above: i32) -> bool {
        self.mu_latent > r_above as f64 + 0.5
    }

    /// Clinical resistant call computed from the clamped point head; guaranteed
    /// mathematically identical to `clinical_resistant(r_above)` whenever
    /// `PlateBounds` was constructed with `breakpoint_r_above = Some(r_above)`.
    pub fn clamped_clinical_resistant(&self, r_above: i32) -> bool {
        self.mu_point_clamped > r_above as f64 + 0.5
    }

    /// Monotone median-invariance conversion `2^mu_latent` in mg/L (zero Jensen bias).
    pub fn median_mg_per_l(&self) -> f64 {
        2.0_f64.powf(self.mu_latent)
    }

    /// Monotone median-invariance conversion `2^mu_point_clamped` in mg/L (zero Jensen bias).
    pub fn clamped_median_mg_per_l(&self) -> f64 {
        2.0_f64.powf(self.mu_point_clamped)
    }
}

/// Calibrates the Logistic predictive residual scale `sigma` strictly on exact
/// rows (`censor[i] == Censor::Exact`) inside `mask` by minimizing mean exact
/// interval NLL `aft_interval_nll(pred[i], value[i], Censor::Exact, sigma)` over
/// `[OOF_SIGMA_MIN, OOF_SIGMA_MAX]` via deterministic log-grid bracket +
/// golden-section search.
///
/// Reads ONLY indices inside `mask` (outer-label poisoning invariant). Returns
/// `(sigma, n_exact_used, exact_mean_nll)`. If `mask` contains no finite exact
/// rows, returns `(OOF_SIGMA_DEFAULT, 0, f64::NAN)`.
pub fn calibrate_exact_row_sigma(
    pred: &[f64],
    value: &[f64],
    censor: &[Censor],
    mask: &Bits,
) -> (f64, usize, f64) {
    assert_eq!(pred.len(), value.len());
    assert_eq!(pred.len(), censor.len());
    let mut pairs: Vec<(f64, f64)> = Vec::new();
    for i in mask.iter_ones() {
        if censor[i] == Censor::Exact && pred[i].is_finite() && value[i].is_finite() {
            pairs.push((pred[i], value[i]));
        }
    }
    if pairs.is_empty() {
        return (OOF_SIGMA_DEFAULT, 0, f64::NAN);
    }
    let obj = |ln_s: f64| -> f64 {
        let s = ln_s.exp();
        let sum: f64 = pairs
            .iter()
            .map(|&(f, v)| aft_interval_nll(f, v, Censor::Exact, s))
            .sum();
        sum / pairs.len() as f64
    };
    const N_GRID: usize = 32;
    let lo_ln = OOF_SIGMA_MIN.ln();
    let hi_ln = OOF_SIGMA_MAX.ln();
    let step = (hi_ln - lo_ln) / N_GRID as f64;
    let mut best_k = 0usize;
    let mut best_val = f64::INFINITY;
    for k in 0..=N_GRID {
        let x = lo_ln + step * k as f64;
        let v = obj(x);
        if v < best_val {
            best_val = v;
            best_k = k;
        }
    }
    let mut a = lo_ln + step * best_k.saturating_sub(1) as f64;
    let mut b = lo_ln + step * (best_k + 1).min(N_GRID) as f64;
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let mut fc = obj(c);
    let mut fd = obj(d);
    for _ in 0..48 {
        if fc <= fd {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = obj(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = obj(d);
        }
    }
    let mid = 0.5 * (a + b);
    let fmid = obj(mid);
    let (best_ln, best_nll) = if fc < fmid && fc <= fd {
        (c, fc)
    } else if fd < fmid {
        (d, fd)
    } else {
        (mid, fmid)
    };
    let sigma = best_ln.exp().clamp(OOF_SIGMA_MIN, OOF_SIGMA_MAX);
    (sigma, pairs.len(), best_nll)
}

impl PlateBounds {
    /// Clamp a latent log2 MIC prediction to `[l_plate, u_plate]`.
    pub fn clamp(&self, mu_latent: f64) -> f64 {
        mu_latent.clamp(self.l_plate, self.u_plate)
    }

    /// Emit both unclamped latent head `(mu_latent, sigma)` and clamped point head.
    pub fn dual_head_predict(&self, mu_latent: f64, sigma: f64) -> DualHeadMicPrediction {
        DualHeadMicPrediction {
            mu_latent,
            sigma,
            mu_point_clamped: self.clamp(mu_latent),
        }
    }
}

/// Computes strictly training-derived assay plate bounds `[l_plate, u_plate]`
/// over `train_mask` ONLY, guarded around the training clinical breakpoint
/// `r_above` so `l_plate <= r_above < r_above + 1 <= u_plate` always holds.
pub fn compute_guarded_plate_bounds(
    value: &[f64],
    censor: &[Censor],
    train_mask: &Bits,
    breakpoint_r_above: Option<i32>,
) -> PlateBounds {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in train_mask.iter_ones() {
        let v = value[i];
        let v_hi = if censor[i] == Censor::Above {
            v + 1.0
        } else {
            v
        };
        if v < lo {
            lo = v;
        }
        if v_hi > hi {
            hi = v_hi;
        }
    }
    if !lo.is_finite() || !hi.is_finite() {
        lo = 0.0;
        hi = 0.0;
    }
    if let Some(r_above) = breakpoint_r_above {
        let bp_lo = r_above as f64;
        let bp_hi = (r_above + 1) as f64;
        lo = lo.min(bp_lo);
        hi = hi.max(bp_hi);
    }
    if lo > hi {
        std::mem::swap(&mut lo, &mut hi);
    }
    PlateBounds {
        l_plate: lo,
        u_plate: hi,
    }
}

struct Grad {
    g: Vec<f64>,
    h: Vec<f64>,
}

fn gradients(obj: &Objective, f: &[f64], weight: &[f64]) -> Grad {
    let n = f.len();
    let mut g = vec![0.0; n];
    let mut h = vec![0.0; n];
    for i in 0..n {
        let (gi, hi) = match obj {
            Objective::Logistic { y } => {
                let p = sigmoid(f[i]);
                (p - y.contains(i) as u8 as f64, (p * (1.0 - p)).max(1e-6))
            }
            Objective::Censored { value, censor } => {
                let v = value[i];
                match censor[i] {
                    Censor::Exact => (f[i] - v, 1.0),
                    Censor::AtMost if f[i] > v => (f[i] - v, 1.0),
                    // A "> v" MIC is at least one dilution above v.
                    Censor::Above if f[i] < v + 1.0 => (f[i] - (v + 1.0), 1.0),
                    _ => (0.0, 0.0),
                }
            }
            Objective::AftInterval {
                value,
                censor,
                sigma,
            } => {
                let (gi, hi) = aft_interval_grad_hess(f[i], value[i], censor[i], *sigma);
                (gi, hi.max(aft_working_hessian_floor(*sigma)))
            }
            Objective::AugLagCensored {
                value,
                censor,
                w_exact,
                lambda_cens,
            } => auglag_censored_grad_hess(f[i], value[i], censor[i], *w_exact, *lambda_cens),
            Objective::PseudoHuberCensored {
                value,
                censor,
                delta,
                lambda_cens,
            } => pseudo_huber_censored_grad_hess(f[i], value[i], censor[i], *delta, *lambda_cens),
            Objective::L1Censored {
                value,
                censor,
                eps,
                lambda_cens,
            } => l1_censored_grad_hess(f[i], value[i], censor[i], *eps, *lambda_cens),
        };
        g[i] = gi * weight[i];
        h[i] = hi * weight[i];
    }
    Grad { g, h }
}

fn loss(obj: &Objective, f: &[f64], mask: &Bits, weight: &[f64]) -> f64 {
    let mut total = 0.0;
    let mut wsum = 0.0;
    for i in mask.iter_ones() {
        let l = match obj {
            Objective::Logistic { y } => {
                let p = sigmoid(f[i]).clamp(1e-12, 1.0 - 1e-12);
                if y.contains(i) {
                    -p.ln()
                } else {
                    -(1.0 - p).ln()
                }
            }
            Objective::Censored { value, censor } => {
                let v = value[i];
                let d = match censor[i] {
                    Censor::Exact => f[i] - v,
                    Censor::AtMost => (f[i] - v).max(0.0),
                    Censor::Above => ((v + 1.0) - f[i]).max(0.0),
                };
                d * d / 2.0
            }
            Objective::AftInterval {
                value,
                censor,
                sigma,
            } => aft_interval_nll(f[i], value[i], censor[i], *sigma),
            Objective::AugLagCensored {
                value,
                censor,
                w_exact,
                lambda_cens,
            } => auglag_censored_loss(f[i], value[i], censor[i], *w_exact, *lambda_cens),
            Objective::PseudoHuberCensored {
                value,
                censor,
                delta,
                lambda_cens,
            } => pseudo_huber_censored_loss(f[i], value[i], censor[i], *delta, *lambda_cens),
            Objective::L1Censored {
                value,
                censor,
                eps,
                lambda_cens,
            } => l1_censored_loss(f[i], value[i], censor[i], *eps, *lambda_cens),
        };
        total += l * weight[i];
        wsum += weight[i];
    }
    total / wsum.max(1e-12)
}

/// Sum of g and h over samples in `mask & row`.
fn masked_sums(mask: &[u64], row: &[u64], grad: &Grad) -> (f64, f64) {
    let (mut gs, mut hs) = (0.0, 0.0);
    for (wi, (&m, &r)) in mask.iter().zip(row).enumerate() {
        let mut w = m & r;
        while w != 0 {
            let i = wi * 64 + w.trailing_zeros() as usize;
            gs += grad.g[i];
            hs += grad.h[i];
            w &= w - 1;
        }
    }
    (gs, hs)
}

/// Keep partition ties separate from the exact-gain field in the legacy
/// trace. A candidate above the pick can be tied without moving it.
#[derive(Default)]
struct Tally {
    searched: u64,
    differ_partition: u64,
    splits: u64,
    tied_splits: u64,
}

impl Tally {
    fn node(&mut self, x: &BitMatrix, mask: &Bits, candidates: &[u32], pick: u32, lowest: u32) {
        self.splits += 1;
        self.differ_partition += u64::from(lowest != pick);
        let tied = lowest != pick || {
            let present = mask.and_slice(x.row(pick as usize));
            candidates.iter().any(|&g| {
                g > pick && tie::same_partition(mask.words(), x.row(g as usize), present.words())
            })
        };
        self.tied_splits += u64::from(tied);
    }
}

/// One tree. When `traced`, every searched node also finds the exact rule's
/// pick and counts it in `tally`; the split follows `p.tie`.
fn grow(
    x: &BitMatrix,
    fit: &Bits,
    grad: &Grad,
    candidates: &[u32],
    p: &GbtParams,
    traced: bool,
    tally: &mut Tally,
) -> GTree {
    let mut nodes = Vec::new();
    let mut stack = vec![(0usize, fit.clone(), 0u32)];
    nodes.push(GNode {
        feature: None,
        absent: 0,
        present: 0,
        value: 0.0,
        gain: 0.0,
    });
    while let Some((id, mask, depth)) = stack.pop() {
        let (gt, ht) = mask
            .iter_ones()
            .fold((0.0, 0.0), |(a, b), i| (a + grad.g[i], b + grad.h[i]));
        nodes[id].value = -gt / (ht + p.lambda) * p.learning_rate;
        if depth >= p.max_depth || ht < 2.0 * p.min_child_weight {
            continue;
        }
        let parent_score = gt * gt / (ht + p.lambda);
        let best = candidates
            .par_iter()
            .filter_map(|&f| {
                let (gl, hl) = masked_sums(mask.words(), x.row(f as usize), grad);
                let (gr, hr) = (gt - gl, ht - hl);
                if hl < p.min_child_weight || hr < p.min_child_weight {
                    return None;
                }
                let gain =
                    0.5 * (gl * gl / (hl + p.lambda) + gr * gr / (hr + p.lambda) - parent_score);
                (gain > 1e-9).then_some((gain, f))
            })
            .reduce_with(|a, b| {
                if a.0 > b.0 || (a.0 == b.0 && a.1 < b.1) {
                    a
                } else {
                    b
                }
            });
        let best = if p.tie.is_float() && !traced {
            best
        } else {
            let lowest = best.map(|(_, f)| {
                tie::lowest_same_partition(&mask, |g| x.row(g as usize), candidates, f)
            });
            if traced {
                tally.searched += 1;
                if let (Some((_, pick)), Some(lowest)) = (best, lowest) {
                    tally.node(x, &mask, candidates, pick, lowest);
                }
            }
            // The move is decided on the two groups alone. A lower feature
            // with the same groups has the same child sums in exact
            // arithmetic, so it meets the floors above exactly when the pick
            // does, and it is taken even where its rounded sums fell short.
            // A node with no pick stays whole under both rules.
            match (p.tie, best, lowest) {
                (TieRule::Exact, Some((_, f)), Some(g)) if g != f => {
                    let (gl, hl) = masked_sums(mask.words(), x.row(g as usize), grad);
                    let (gr, hr) = (gt - gl, ht - hl);
                    let gain = 0.5
                        * (gl * gl / (hl + p.lambda) + gr * gr / (hr + p.lambda) - parent_score);
                    Some((gain, g))
                }
                _ => best,
            }
        };
        let Some((gain, f)) = best else { continue };
        let row = x.row(f as usize);
        let absent = nodes.len();
        nodes.push(GNode {
            feature: None,
            absent: 0,
            present: 0,
            value: 0.0,
            gain: 0.0,
        });
        let present = nodes.len();
        nodes.push(GNode {
            feature: None,
            absent: 0,
            present: 0,
            value: 0.0,
            gain: 0.0,
        });
        nodes[id].feature = Some(f);
        nodes[id].absent = absent as u32;
        nodes[id].present = present as u32;
        nodes[id].gain = gain;
        stack.push((absent, mask.and_not_slice(row), depth + 1));
        stack.push((present, mask.and_slice(row), depth + 1));
    }
    GTree { nodes }
}

/// Class-balancing weights for the logistic objective; 1 otherwise.
pub fn sample_weights(obj: &Objective, fit: &Bits) -> Vec<f64> {
    let n = fit.len();
    match obj {
        Objective::Logistic { y } => {
            let pos = fit.and(y).count() as f64;
            let neg = fit.count() as f64 - pos;
            let total = pos + neg;
            (0..n)
                .map(|i| {
                    if y.contains(i) {
                        total / (2.0 * pos.max(1.0))
                    } else {
                        total / (2.0 * neg.max(1.0))
                    }
                })
                .collect()
        }
        Objective::Censored { .. }
        | Objective::AftInterval { .. }
        | Objective::AugLagCensored { .. }
        | Objective::PseudoHuberCensored { .. }
        | Objective::L1Censored { .. } => vec![1.0; n],
    }
}

/// Boosts on `fit`, early-stopping on `valid`. `features` are the screened
/// candidate features.
pub fn fit(
    x: &BitMatrix,
    obj: &Objective,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    params: &GbtParams,
) -> Gbt {
    fit_traced(x, obj, fit_mask, valid, features, params, true).0
}

/// Additive residual boosting starting from a frozen `init_margin` vector
/// (sets `base = 0.0` and evaluates validation loss at 0 trees before growing
/// any tree). Early-stopping truncates to `best_len`, so when no residual tree
/// lowers validation loss by more than `1e-9`, `trees.is_empty()` is true and
/// `margin_from(x, init_margin)` reproduces `init_margin` bit-for-bit.
pub fn fit_with_init_margin(
    x: &BitMatrix,
    obj: &Objective,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    params: &GbtParams,
    init_margin: &[f64],
) -> Gbt {
    fit_inner(
        x,
        obj,
        fit_mask,
        valid,
        features,
        params,
        true,
        Some(init_margin),
    )
    .0
}

/// `fit`, with the validation loss of the unboosted prior and after each
/// round. With `early_stop` false, the null-fold experiment's setting
/// (`learn::null_refit`, off by default), it grows every one of
/// `params.rounds` trees and keeps them all; `fit` always stops early.
pub(crate) fn fit_traced(
    x: &BitMatrix,
    obj: &Objective,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    params: &GbtParams,
    early_stop: bool,
) -> (Gbt, Vec<f64>) {
    fit_inner(x, obj, fit_mask, valid, features, params, early_stop, None)
}

#[cfg(test)]
thread_local! {
    /// Boosted fits on this thread, so a test sees a fit repeated.
    pub(crate) static GBT_FITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[allow(clippy::too_many_arguments)]
fn fit_inner(
    x: &BitMatrix,
    obj: &Objective,
    fit_mask: &Bits,
    valid: &Bits,
    features: &[u32],
    params: &GbtParams,
    early_stop: bool,
    init: Option<&[f64]>,
) -> (Gbt, Vec<f64>) {
    #[cfg(test)]
    GBT_FITS.with(|n| n.set(n.get() + 1));
    match obj {
        Objective::AftInterval { sigma, .. } => {
            assert!(
                sigma.is_finite() && *sigma > 0.0,
                "sigma must be finite and positive"
            );
        }
        Objective::PseudoHuberCensored {
            delta, lambda_cens, ..
        } => {
            assert!(
                delta.is_finite() && *delta > 0.0 && lambda_cens.is_finite() && *lambda_cens >= 0.0,
                "pseudo-huber parameters must be finite with delta > 0 and lambda_cens >= 0"
            );
        }
        Objective::L1Censored {
            eps, lambda_cens, ..
        } => {
            assert!(
                eps.is_finite() && *eps > 0.0 && lambda_cens.is_finite() && *lambda_cens >= 0.0,
                "l1-censored parameters must be finite with eps > 0 and lambda_cens >= 0"
            );
        }
        _ => {}
    }
    let weight = sample_weights(obj, fit_mask);
    let (base, mut f) = match init {
        Some(m) => {
            assert_eq!(
                m.len(),
                x.cols,
                "init_margin length must match sample count"
            );
            assert!(
                fit_mask.or(valid).iter_ones().all(|i| m[i].is_finite()),
                "init_margin must be finite on fitting and validation samples"
            );
            (0.0, m.to_vec())
        }
        None => {
            let base = match obj {
                Objective::Logistic { .. } => 0.0, // balanced weights put the prior at 1:1
                Objective::Censored { value, censor } => {
                    let mut v: Vec<f64> = fit_mask
                        .iter_ones()
                        .filter(|&i| censor[i] == Censor::Exact)
                        .map(|i| value[i])
                        .collect();
                    v.sort_by(f64::total_cmp);
                    v.get(v.len() / 2).copied().unwrap_or(0.0)
                }
                Objective::AftInterval {
                    value,
                    censor,
                    sigma,
                } => aft_interval_base(value, censor, *sigma, fit_mask),
                Objective::AugLagCensored {
                    value,
                    censor,
                    w_exact,
                    lambda_cens,
                } => auglag_censored_base(value, censor, *w_exact, *lambda_cens, fit_mask),
                Objective::PseudoHuberCensored {
                    value,
                    censor,
                    delta,
                    lambda_cens,
                } => pseudo_huber_censored_base(value, censor, *delta, *lambda_cens, fit_mask),
                Objective::L1Censored {
                    value,
                    censor,
                    eps,
                    lambda_cens,
                } => l1_censored_base(value, censor, *eps, *lambda_cens, fit_mask),
            };
            (base, vec![base; x.cols])
        }
    };
    let mut trees = Vec::new();
    let (mut best_loss, mut best_len, mut since_best) = (loss(obj, &f, valid, &weight), 0, 0);
    let mut trace = vec![best_loss];
    let traced = tie::tracing();
    let mut tally = Tally::default();
    let mut grown = 0;

    if !(features.is_empty() && init.is_some()) {
        let mut rng = ChaCha8Rng::seed_from_u64(params.seed);
        let per_tree = ((features.len() as f64 * params.colsample).ceil() as usize).max(1);
        for _ in 0..params.rounds {
            let grad = gradients(obj, &f, &weight);
            let candidates: Vec<u32> = if features.is_empty() {
                Vec::new()
            } else {
                sample_indices(features.len(), per_tree, &mut rng)
                    .into_iter()
                    .map(|i| features[i as usize])
                    .collect()
            };
            let tree = grow(x, fit_mask, &grad, &candidates, params, traced, &mut tally);
            if init.is_some() && tree.nodes[0].feature.is_none() {
                since_best += 1;
                if early_stop && since_best >= params.patience {
                    break;
                }
                continue;
            }
            grown += 1;
            tree.add_to(x, &mut f);
            trees.push(tree);
            let l = loss(obj, &f, valid, &weight);
            trace.push(l);
            if l < best_loss - 1e-9 {
                best_loss = l;
                best_len = trees.len();
                since_best = 0;
            } else {
                since_best += 1;
                if early_stop && since_best >= params.patience {
                    break;
                }
            }
        }
        if early_stop {
            trees.truncate(best_len);
        }
    }
    if traced {
        tie::record(&tie::FitRecord {
            learner: "gbt",
            objective: Some(match obj {
                Objective::Logistic { .. } => "logistic",
                Objective::Censored { .. } => "censored",
                Objective::AftInterval { .. } => "aft-interval",
                Objective::AugLagCensored { .. } => "auglag-censored",
                Objective::PseudoHuberCensored { .. } => "pseudo-huber-censored",
                Objective::L1Censored { .. } => "l1-censored",
            }),
            rule: params.tie,
            seed: params.seed,
            fit_samples: fit_mask.count() as usize,
            max_depth: params.max_depth,
            rounds: Some(grown),
            trees: trees.iter().map(GTree::digest).collect(),
            tally: tie::Tally {
                searched: tally.searched,
                differ_partition: tally.differ_partition,
                ..Default::default()
            },
            split_ties: tie::SplitTies {
                basis: tie::TieBasis::SamePartition,
                splits: tally.splits,
                tied_splits: tally.tied_splits,
            },
        });
    }
    (
        Gbt {
            base,
            trees,
            logistic: matches!(obj, Objective::Logistic { .. }),
        },
        trace,
    )
}

/// Screens features strictly on `fit_mask` by exact second-order Logistic-AFT
/// root split gain against residuals from `base_margin` at scale `sigma`.
///
/// Never reads `value`, `censor`, or `base_margin` outside `fit_mask`. Uses
/// `aft_working_hessian_floor(sigma)` for working Hessians (no invented
/// midpoints). A candidate needs at least 1 fit genome in each child, a
/// Hessian of at least `min_child_weight` in each child and a Hessian plus
/// `lambda` above 0 in each; any other candidate scores negative infinity.
/// Candidates rank by the gain as computed in floats, then by lowest feature
/// index. The right child's sums are the parent's minus the left child's, so
/// 2 gains that are equal in exact arithmetic can differ by rounding: an
/// exact tie follows the float sums, not the index.
#[allow(clippy::too_many_arguments)]
pub fn screen_aft_residuals(
    x: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    base_margin: &[f64],
    sigma: f64,
    fit_mask: &Bits,
    lambda: f64,
    min_child_weight: f64,
    limit: usize,
) -> Vec<u32> {
    assert_eq!(x.cols, fit_mask.len());
    assert_eq!(value.len(), x.cols);
    assert_eq!(censor.len(), x.cols);
    assert_eq!(base_margin.len(), x.cols);
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    assert!(
        lambda.is_finite() && lambda >= 0.0,
        "lambda must be finite and non-negative"
    );
    assert!(
        min_child_weight.is_finite() && min_child_weight >= 0.0,
        "min_child_weight must be finite and non-negative"
    );
    if limit == 0 || x.rows == 0 {
        return Vec::new();
    }
    let h_floor = aft_working_hessian_floor(sigma);
    let mut g = vec![0.0; x.cols];
    let mut h = vec![0.0; x.cols];
    let (mut gt, mut ht) = (0.0, 0.0);
    for i in fit_mask.iter_ones() {
        assert!(
            value[i].is_finite(),
            "target MIC value must be finite on fit_mask"
        );
        assert!(
            base_margin[i].is_finite(),
            "base_margin must be finite on fit_mask"
        );
        let (gi, hi) = aft_interval_grad_hess(base_margin[i], value[i], censor[i], sigma);
        let hi = hi.max(h_floor);
        g[i] = gi;
        h[i] = hi;
        gt += gi;
        ht += hi;
    }
    let grad = Grad { g, h };
    let n_fit = fit_mask.count();
    let parent_score = if ht + lambda > 0.0 {
        gt * gt / (ht + lambda)
    } else {
        0.0
    };
    let mut scored: Vec<(f64, u32)> = (0..x.rows)
        .into_par_iter()
        .map(|f| {
            let (gl, hl) = masked_sums(fit_mask.words(), x.row(f), &grad);
            let (gr, hr) = (gt - gl, ht - hl);
            let left = crate::bits::and_count(x.row(f), fit_mask.words());
            let score = if left > 0
                && left < n_fit
                && hl >= min_child_weight
                && hr >= min_child_weight
                && hl + lambda > 0.0
                && hr + lambda > 0.0
            {
                let gain = 0.5 * (gl * gl / (hl + lambda) + gr * gr / (hr + lambda) - parent_score);
                if gain.is_finite() {
                    gain
                } else {
                    f64::NEG_INFINITY
                }
            } else {
                f64::NEG_INFINITY
            };
            (score, f as u32)
        })
        .collect();
    let k = limit.min(scored.len());
    if k < scored.len() {
        scored.select_nth_unstable_by(k, |a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        scored.truncate(k);
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    scored.into_iter().map(|(_, f)| f).collect()
}

/// The number of leading trees early stopping with no patience limit keeps,
/// from a `fit_traced` loss trace: the last round that lowered the
/// validation loss by more than 1e-9 below every earlier one, as `fit` does,
/// or 0 when none did.
pub(crate) fn best_round(trace: &[f64]) -> usize {
    let (mut best_loss, mut best_len) = (trace[0], 0);
    for (round, &l) in trace.iter().enumerate().skip(1) {
        if l < best_loss - 1e-9 {
            best_loss = l;
            best_len = round;
        }
    }
    best_len
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn early_stopping_can_keep_the_unboosted_baseline() {
        let n = 80;
        let x = matrix(&[(0..n).filter(|i| i % 2 == 0).collect()], n);
        // The only feature has the opposite association in validation.
        let y = Bits::from_indices(n, (0..n).filter(|i| (i % 2 == 0) == (*i < 40)));
        let fit_mask = Bits::from_indices(n, 0..40);
        let valid = fit_mask.not();
        let model = fit(
            &x,
            &Objective::Logistic { y: &y },
            &fit_mask,
            &valid,
            &[0],
            &GbtParams {
                rounds: 5,
                patience: 2,
                ..Default::default()
            },
        );
        assert!(model.trees.is_empty());
        assert!(model.predict_proba(&x).iter().all(|&p| p == 0.5));
    }

    #[test]
    fn pure_xor_keeps_no_tree() {
        // Resistant iff exactly one of f0, f1 is present, each combination
        // on 20 of 80 samples. At margin 0 the class-balanced gradients on
        // each side of either feature sum to zero, so no split has gain and
        // no tree lowers validation loss.
        let f0: Vec<usize> = (40..80).collect();
        let f1: Vec<usize> = (0..80).filter(|i| i / 20 % 2 == 1).collect();
        let x = matrix(&[f0, f1], 80);
        let y = Bits::from_indices(80, (0..80).filter(|i| (*i >= 40) != (i / 20 % 2 == 1)));
        let all = Bits::ones(80);
        let model = fit(
            &x,
            &Objective::Logistic { y: &y },
            &all,
            &all,
            &[0, 1],
            &GbtParams {
                colsample: 1.0,
                ..Default::default()
            },
        );
        assert!(model.trees.is_empty());
        assert!(model.predict_proba(&x).iter().all(|&p| p == 0.5));
    }

    fn matrix(rows: &[Vec<usize>], cols: usize) -> BitMatrix {
        let mut x = BitMatrix::with_cols(cols);
        for r in rows {
            x.push_row(Bits::from_indices(cols, r.iter().copied()).words());
        }
        x
    }

    #[test]
    fn logistic_boosting_learns_an_interaction() {
        // Resistant iff f0 and f1 both present; f2 is noise.
        let n = 200;
        let f0: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let f1: Vec<usize> = (0..n).filter(|i| i % 3 == 0).collect();
        let f2: Vec<usize> = (0..n).filter(|i| i % 7 == 0).collect();
        let x = matrix(&[f0, f1, f2], n);
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 6 == 0));
        let all = Bits::ones(n);
        let (fit_m, val) = super::super::holdout(&all, &y, 0.2, 3);
        let model = fit(
            &x,
            &Objective::Logistic { y: &y },
            &fit_m,
            &val,
            &[0, 1, 2],
            &GbtParams::default(),
        );
        let p = model.predict_proba(&x);
        for (i, &p) in p[..n].iter().enumerate() {
            assert_eq!(p >= 0.5, y.contains(i), "sample {i} p={}", p);
        }
    }

    #[test]
    fn censored_regression_respects_bounds() {
        // Carriers of f0 have MIC 8 (log2 3); others report "<= 0.25".
        let n = 100;
        let carriers: Vec<usize> = (0..n).filter(|i| i % 4 == 0).collect();
        let x = matrix(std::slice::from_ref(&carriers), n);
        let mut value = vec![-2.0; n];
        let mut censor = vec![Censor::AtMost; n];
        for &i in &carriers {
            value[i] = 3.0;
            censor[i] = Censor::Exact;
        }
        let all = Bits::ones(n);
        let obj = Objective::Censored {
            value: &value,
            censor: &censor,
        };
        let model = fit(
            &x,
            &obj,
            &all,
            &all,
            &[0],
            &GbtParams {
                patience: 400,
                ..Default::default()
            },
        );
        let pred = model.margin(&x);
        assert!(
            (pred[0] - 3.0).abs() < 0.2,
            "carrier prediction {}",
            pred[0]
        );
        assert!(
            pred[1] <= -2.0 + 0.2,
            "non-carrier prediction {} should sit at or under its bound",
            pred[1]
        );
    }

    /// Synthetic gradients (0.1, 0.1, 0.1, -0.1) and unit hessians on four
    /// fitting samples. Feature 0 is on samples 0 and 1, feature 1 on samples
    /// 2 and 3: the same two groups. Their 64-bit gains are
    /// 0.002666666666666666 and 0.002666666666666667 (`scripts/find_gbt_ties.py`
    /// of lane tierule). Feature 2, on sample 0 alone, divides them otherwise
    /// and has no gain. Sample 4 carries features 0 and 1 and is not fitted.
    fn mirrored_gradients() -> (BitMatrix, Grad) {
        let x = matrix(&[vec![0, 1, 4], vec![2, 3, 4], vec![0]], 5);
        let grad = Grad {
            g: vec![0.1, 0.1, 0.1, -0.1, 0.0],
            h: vec![1.0, 1.0, 1.0, 1.0, 0.0],
        };
        (x, grad)
    }

    fn stump(candidates: &[u32], tie: TieRule, traced: bool) -> (GTree, Tally) {
        let (x, grad) = mirrored_gradients();
        let params = GbtParams {
            max_depth: 1,
            tie,
            ..Default::default()
        };
        let mut tally = Tally::default();
        let fit = Bits::from_indices(5, 0..4);
        let tree = grow(&x, &fit, &grad, candidates, &params, traced, &mut tally);
        (tree, tally)
    }

    #[test]
    fn rounding_puts_the_mirrored_feature_first_unless_the_rule_is_exact() {
        let (float, _) = stump(&[1, 0], TieRule::Float, false);
        let (exact, _) = stump(&[1, 0], TieRule::Exact, false);
        let root = |t: &GTree| (t.nodes[0].feature, t.nodes[0].gain);
        assert_eq!(root(&float), (Some(1), 0.002666666666666667));
        assert_eq!(root(&exact), (Some(0), 0.002666666666666666));
        // The fitted samples get the same leaves either way; sample 4, which
        // carries both features, falls on the other side.
        let (x, _) = mirrored_gradients();
        let (mut a, mut b) = (vec![0.0; 5], vec![0.0; 5]);
        float.add_to(&x, &mut a);
        exact.add_to(&x, &mut b);
        assert_eq!(a[..4], b[..4]);
        assert_ne!(a[4], b[4]);
    }

    #[test]
    fn the_exact_rule_moves_a_split_only_to_the_same_two_groups() {
        // Without feature 0 among the tree's candidates the pick stays
        // feature 1: feature 2 divides the samples otherwise.
        let (exact, _) = stump(&[2, 1], TieRule::Exact, false);
        assert_eq!(exact.nodes[0].feature, Some(1));
        // With feature 0 drawn as well, the split moves to it.
        let (exact, _) = stump(&[2, 1, 0], TieRule::Exact, false);
        assert_eq!(exact.nodes[0].feature, Some(0));
    }

    /// The exact rule's move is decided on the two groups alone. Synthetic,
    /// from the review of pull request 128: 12 fit samples, 3 of them
    /// resistant, in the first round of a logistic fit. Feature 0 is present
    /// on 6 susceptible samples and feature 1 on the other 6, so both make
    /// the same two groups. Added one by one, the 6 susceptible Hessians come
    /// to 0.9999999999999999, under the floor of 1 (`min_child_weight`), and
    /// production turns feature 0 away; feature 1's sides are 2.0 and
    /// 3.0 - 2.0, and it splits. In exact arithmetic the two meet the floor
    /// together, so the exact rule takes the lower. It moves a split
    /// production makes and adds none: with feature 0 alone the node stays
    /// whole under both rules.
    #[test]
    fn the_exact_rule_takes_the_same_groups_where_rounding_turns_them_away() {
        let n = 12;
        let y = Bits::from_indices(n, [5, 10, 11]);
        let fit = Bits::ones(n);
        let obj = Objective::Logistic { y: &y };
        let w = sample_weights(&obj, &fit);
        let grad = gradients(&obj, &vec![0.0; n], &w);
        let low = vec![0, 1, 2, 4, 7, 8];
        let high: Vec<usize> = (0..n).filter(|i| !low.contains(i)).collect();
        let x = matrix(&[low, high], n);
        let present = |f: usize| masked_sums(fit.words(), x.row(f), &grad).1;
        assert_eq!((present(0), present(1)), (0.9999999999999999, 2.0));
        let tree = |candidates: &[u32], tie| {
            let params = GbtParams {
                max_depth: 1,
                tie,
                ..Default::default()
            };
            grow(
                &x,
                &fit,
                &grad,
                candidates,
                &params,
                false,
                &mut Tally::default(),
            )
        };
        let (float, exact) = (tree(&[0, 1], TieRule::Float), tree(&[0, 1], TieRule::Exact));
        assert_eq!(float.nodes[0].feature, Some(1));
        assert_eq!(exact.nodes[0].feature, Some(0));
        // The same samples reach each leaf, so every sample scores the same.
        let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
        float.add_to(&x, &mut a);
        exact.add_to(&x, &mut b);
        assert_eq!(a, b);
        for tie in [TieRule::Float, TieRule::Exact] {
            assert_eq!(tree(&[0], tie).nodes[0].feature, None);
        }
    }

    /// The exact rule moves a boosted split only to a lower feature with the
    /// same two groups; two features with equal counts but other samples are
    /// left to the 64-bit gains, under both rules. Synthetic, from the review
    /// of lane revtie: in the first round of a logistic fit the gradients
    /// are equal within a class, so two features present on 3 of 7 resistant
    /// and 5 of 13 susceptible fit samples have equal gains in exact
    /// arithmetic. Summed over other samples their 64-bit gains differ in the
    /// last digits, and both rules split on the larger, feature 1.
    #[test]
    fn equal_counts_on_other_samples_follow_the_rounded_gain_under_both_rules() {
        use rand::Rng;
        let (np, nn) = (7usize, 13usize);
        let n = np + nn;
        // Resistant samples interleaved with susceptible ones, so subsets
        // with equal counts sum their gradients in different orders.
        let res_ix: Vec<usize> = (0..np).map(|i| 3 * i + 1).collect();
        let sus_ix: Vec<usize> = (0..n).filter(|i| !res_ix.contains(i)).collect();
        let y = Bits::from_indices(n, res_ix.iter().copied());
        let fit = Bits::ones(n);
        let obj = Objective::Logistic { y: &y };
        let w = sample_weights(&obj, &fit);
        let grad = gradients(&obj, &vec![0.0; n], &w);
        let p = GbtParams {
            max_depth: 1,
            ..Default::default()
        };
        let (gt, ht) = (0..n).fold((0.0, 0.0), |(a, b), i| (a + grad.g[i], b + grad.h[i]));
        let parent = gt * gt / (ht + p.lambda);
        let gain = |rows: &[usize]| {
            let b = Bits::from_indices(n, rows.iter().copied());
            let (gl, hl) = masked_sums(fit.words(), b.words(), &grad);
            let (gr, hr) = (gt - gl, ht - hl);
            0.5 * (gl * gl / (hl + p.lambda) + gr * gr / (hr + p.lambda) - parent)
        };
        let mut rng = ChaCha8Rng::seed_from_u64(5);
        let pick = |rng: &mut ChaCha8Rng| -> Vec<usize> {
            let (mut res, mut sus) = (res_ix.clone(), sus_ix.clone());
            let mut r: Vec<usize> = (0..3)
                .map(|_| res.swap_remove(rng.random_range(0..res.len())))
                .collect();
            r.extend((0..5).map(|_| sus.swap_remove(rng.random_range(0..sus.len()))));
            r.sort();
            r
        };
        let (low, high) = (0..10_000)
            .find_map(|_| {
                let (a, b) = (pick(&mut rng), pick(&mut rng));
                let (ga, gb) = (gain(&a), gain(&b));
                (ga != gb && ga > 1e-9 && gb > 1e-9).then_some(if ga < gb {
                    (a, b)
                } else {
                    (b, a)
                })
            })
            .expect("a pair with unequal 64-bit gains");
        assert_eq!(low, [3, 4, 8, 11, 12, 14, 16, 19]);
        assert_eq!(high, [0, 4, 5, 7, 9, 12, 15, 16]);
        assert_eq!(
            (gain(&low), gain(&high)),
            (0.014051146172066311, 0.014051146172066318)
        );
        let x = matrix(&[low, high], n);
        for tie in [TieRule::Float, TieRule::Exact] {
            let params = GbtParams {
                max_depth: 1,
                tie,
                ..Default::default()
            };
            let t = grow(
                &x,
                &fit,
                &grad,
                &[0, 1],
                &params,
                false,
                &mut Tally::default(),
            );
            assert_eq!(
                (t.nodes[0].feature, t.nodes[0].gain),
                (Some(1), 0.014051146172066318),
                "{tie:?}"
            );
        }
    }

    /// The trace's tree digest moves with each field of a node, the gain
    /// among them, so a traced fit whose gains differ is seen to differ.
    #[test]
    fn a_boosted_tree_digest_changes_with_any_node_field() {
        let (tree, _) = stump(&[1, 0, 2], TieRule::Float, false);
        let base = tree.digest();
        let edits: [fn(&mut GTree); 5] = [
            |t| t.nodes[0].feature = Some(2),
            |t| t.nodes[0].absent += 1,
            |t| t.nodes[0].present += 1,
            |t| t.nodes[1].value += 0.25,
            |t| t.nodes[0].gain *= 2.0,
        ];
        for (i, edit) in edits.iter().enumerate() {
            let mut u = tree.clone();
            edit(&mut u);
            assert_ne!(u.digest(), base, "edit {i}");
        }
    }

    #[test]
    fn a_traced_tree_is_the_untraced_tree_and_counts_the_moved_split() {
        for tie in [TieRule::Float, TieRule::Exact] {
            let (plain, _) = stump(&[1, 0, 2], tie, false);
            let (traced, tally) = stump(&[1, 0, 2], tie, true);
            assert_eq!(plain.digest(), traced.digest(), "{tie:?}");
            assert_eq!((tally.searched, tally.differ_partition), (1, 1), "{tie:?}");
        }
    }

    #[test]
    fn traced_partition_ties_include_an_unchanged_pick_but_exclude_empty_searches() {
        let (mut x, grad) = mirrored_gradients();
        let duplicate = x.row(0).to_vec();
        x.push_row(&duplicate);
        let fit = Bits::from_indices(5, 0..4);
        for rule in [TieRule::Float, TieRule::Exact] {
            let params = GbtParams {
                max_depth: 1,
                tie: rule,
                ..Default::default()
            };
            let mut tally = Tally::default();
            let plain = grow(
                &x,
                &fit,
                &grad,
                &[3, 0],
                &params,
                false,
                &mut Tally::default(),
            );
            let traced = grow(&x, &fit, &grad, &[3, 0], &params, true, &mut tally);
            assert_eq!(plain.digest(), traced.digest());
            assert_eq!(traced.nodes[0].feature, Some(0));
            assert_eq!(
                (tally.splits, tally.tied_splits, tally.differ_partition),
                (1, 1, 0)
            );
            grow(&x, &fit, &grad, &[], &params, true, &mut tally);
            assert_eq!((tally.searched, tally.splits, tally.tied_splits), (2, 1, 1));
            grow(&x, &fit, &grad, &[0, 1, 2], &params, true, &mut tally);
            assert_eq!(
                (tally.splits, tally.tied_splits, tally.differ_partition),
                (2, 2, 1)
            );
        }
    }

    #[test]
    fn aft_interval_gradient_and_hessian_match_finite_differences() {
        let eps_g = 1e-6;
        let eps_h = 1e-4;
        for sigma in [0.5, 1.0, 1.5] {
            for censor in [Censor::Exact, Censor::AtMost, Censor::Above] {
                for &v in &[-4.0, 0.0, 3.0, 1.35] {
                    for &delta in &[-50.0, -6.0, -1.5, -0.5, 0.0, 0.5, 1.5, 6.0, 50.0] {
                        let f = v + delta;
                        let nll = aft_interval_nll(f, v, censor, sigma);
                        let (g, h) = aft_interval_grad_hess(f, v, censor, sigma);
                        assert!(nll.is_finite() && nll >= 0.0, "{sigma} {censor:?} {v} {f}");
                        assert!(g.is_finite() && h.is_finite() && h >= 0.0);

                        let nll_p = aft_interval_nll(f + eps_g, v, censor, sigma);
                        let nll_m = aft_interval_nll(f - eps_g, v, censor, sigma);
                        let g_fd = (nll_p - nll_m) / (2.0 * eps_g);
                        assert!(
                            (g - g_fd).abs() < 1e-5,
                            "grad mismatch sigma={sigma} {censor:?} v={v} f={f}: analytic={g} fd={g_fd}"
                        );

                        let (gp, _) = aft_interval_grad_hess(f + eps_h, v, censor, sigma);
                        let (gm, _) = aft_interval_grad_hess(f - eps_h, v, censor, sigma);
                        let h_fd = (gp - gm) / (2.0 * eps_h);
                        assert!(
                            (h - h_fd).abs() < 1e-4,
                            "hess mismatch sigma={sigma} {censor:?} v={v} f={f}: analytic={h} fd={h_fd}"
                        );
                    }
                }
            }
        }
        // Extreme tails (|z| > 30 and +-500) stay finite and floor the working
        // Hessian at aft_working_hessian_floor(sigma).
        let value = [-2.0, 0.0, 3.0];
        let censor = [Censor::AtMost, Censor::Exact, Censor::Above];
        let f_extreme = [500.0, -500.0, -500.0];
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 0.5,
        };
        let w = vec![1.0; 3];
        let grad = gradients(&obj, &f_extreme, &w);
        let l = loss(&obj, &f_extreme, &Bits::ones(3), &w);
        assert!(l.is_finite() && l >= 0.0);
        let floor = aft_working_hessian_floor(0.5);
        for i in 0..3 {
            assert!(grad.g[i].is_finite());
            assert!(grad.h[i].is_finite() && grad.h[i] >= floor);
        }
        // NaN inputs must propagate as NaN rather than being masked to 0.0.
        for c in [Censor::Exact, Censor::AtMost, Censor::Above] {
            assert!(aft_interval_nll(f64::NAN, 0.0, c, 1.0).is_nan());
            assert!(aft_interval_nll(0.0, f64::NAN, c, 1.0).is_nan());
        }
    }

    #[test]
    fn aft_interval_fits_mixed_censored_and_off_grid_targets() {
        let n = 120;
        let carriers: Vec<usize> = (0..n).filter(|i| i % 3 == 0).collect();
        let x = matrix(std::slice::from_ref(&carriers), n);
        let mut value = vec![-2.0; n];
        let mut censor = vec![Censor::AtMost; n];
        for (idx, &i) in carriers.iter().enumerate() {
            if idx % 3 == 0 {
                value[i] = 3.0;
                censor[i] = Censor::Above;
            } else if idx % 3 == 1 {
                value[i] = 3.25; // off-grid value
                censor[i] = Censor::Exact;
            } else {
                value[i] = 3.0;
                censor[i] = Censor::Exact;
            }
        }
        for i in (0..n).filter(|i| i % 3 != 0 && i % 2 == 0) {
            value[i] = -2.0;
            censor[i] = Censor::Exact;
        }
        let fit_m = Bits::from_indices(n, 0..90);
        let val = Bits::from_indices(n, 90..n);
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.0,
        };
        let model = fit(
            &x,
            &obj,
            &fit_m,
            &val,
            &[0],
            &GbtParams {
                rounds: 80,
                max_depth: 2,
                patience: 25,
                ..Default::default()
            },
        );
        assert!(!model.trees.is_empty());
        let pred = model.margin(&x);
        assert!(pred.iter().all(|p| p.is_finite()));
        assert!(
            pred[0] > 2.0,
            "carrier prediction {} should sit near 3+",
            pred[0]
        );
        assert!(
            pred[1] < -1.0,
            "non-carrier prediction {} should sit near -2",
            pred[1]
        );

        // Rare high-MIC jump (10 carriers at Above(6) vs 110 non-carriers at
        // AtMost(-2)): tail Hessian flooring must still allow splitting across
        // all candidate sigmas without collapsing to a null fit.
        let rare: Vec<usize> = (0..n).filter(|i| i % 12 == 0).collect();
        let x_rare = matrix(std::slice::from_ref(&rare), n);
        let val_rare: Vec<f64> = (0..n)
            .map(|i| if i % 12 == 0 { 6.0 } else { -2.0 })
            .collect();
        let cen_rare: Vec<Censor> = (0..n)
            .map(|i| {
                if i % 12 == 0 {
                    Censor::Above
                } else {
                    Censor::AtMost
                }
            })
            .collect();
        for sigma in [0.5, 1.0, 1.5] {
            let m = fit(
                &x_rare,
                &Objective::AftInterval {
                    value: &val_rare,
                    censor: &cen_rare,
                    sigma,
                },
                &fit_m,
                &val,
                &[0],
                &GbtParams {
                    rounds: 80,
                    max_depth: 2,
                    patience: 25,
                    ..Default::default()
                },
            );
            assert!(
                !m.trees.is_empty(),
                "rare high-MIC jump collapsed to null fit at sigma={sigma}"
            );
            let p = m.margin(&x_rare);
            assert!(
                p[0] > p[1] + 4.0,
                "sigma={sigma}: carrier {} vs non-carrier {}",
                p[0],
                p[1]
            );
        }
    }

    #[test]
    fn aft_interval_stays_finite_and_bounded_on_all_one_sided_and_open_folds() {
        let n = 60;
        let carriers: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let x = matrix(std::slice::from_ref(&carriers), n);
        let fit_m = Bits::from_indices(n, 0..45);
        let val = Bits::from_indices(n, 45..n);
        let cases: Vec<(Vec<f64>, Vec<Censor>)> = vec![
            // All AtMost (no finite MLE lower bound).
            (vec![-2.0; n], vec![Censor::AtMost; n]),
            // All Above (no finite MLE upper bound).
            (vec![4.0; n], vec![Censor::Above; n]),
            // All AtMost with extreme negative values.
            (vec![-40.0; n], vec![Censor::AtMost; n]),
            // Open endpoints only: AtMost and Above with zero Exact values.
            (
                (0..n)
                    .map(|i| if i % 2 == 0 { 3.0 } else { -2.0 })
                    .collect(),
                (0..n)
                    .map(|i| {
                        if i % 2 == 0 {
                            Censor::Above
                        } else {
                            Censor::AtMost
                        }
                    })
                    .collect(),
            ),
        ];
        for (ci, (value, censor)) in cases.iter().enumerate() {
            for sigma in [0.5, 1.0, 1.5] {
                let obj = Objective::AftInterval {
                    value,
                    censor,
                    sigma,
                };
                let model = fit(
                    &x,
                    &obj,
                    &fit_m,
                    &val,
                    &[0],
                    &GbtParams {
                        rounds: 40,
                        max_depth: 2,
                        patience: 10,
                        ..Default::default()
                    },
                );
                assert!(model.base.is_finite(), "case {ci} sigma {sigma}");
                let pred = model.margin(&x);
                assert!(
                    pred.iter().all(|p| p.is_finite() && p.abs() < 1e4),
                    "case {ci} sigma {sigma}: {pred:?}"
                );
            }
        }
    }

    #[test]
    fn fit_with_init_margin_with_no_improving_tree_preserves_init_margin_bit_for_bit() {
        let n = 80;
        let x = matrix(&[(0..n).filter(|i| i % 2 == 0).collect()], n);
        let fit_mask = Bits::from_indices(n, 0..50);
        let valid = Bits::from_indices(n, 50..n);
        // Feature 0 shifts targets opposite in fit vs valid; init_margin is
        // already exact on valid, so no residual tree can lower valid loss.
        let value: Vec<f64> = (0..n)
            .map(|i| {
                if i < 50 {
                    if i % 2 == 0 { 3.0 } else { -2.0 }
                } else if i % 2 == 0 {
                    -2.0
                } else {
                    3.0
                }
            })
            .collect();
        let censor = vec![Censor::Exact; n];
        let init_margin: Vec<f64> = (0..n)
            .map(|i| {
                if i < 50 {
                    0.5
                } else if i % 2 == 0 {
                    -2.0
                } else {
                    3.0
                }
            })
            .collect();
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.0,
        };
        let model = fit_with_init_margin(
            &x,
            &obj,
            &fit_mask,
            &valid,
            &[0],
            &GbtParams {
                rounds: 30,
                patience: 10,
                max_depth: 2,
                ..Default::default()
            },
            &init_margin,
        );
        assert!(model.trees.is_empty());
        assert_eq!(model.base, 0.0);
        let pred = model.margin_from(&x, &init_margin);
        for i in 0..n {
            assert_eq!(pred[i].to_bits(), init_margin[i].to_bits(), "sample {i}");
        }
    }

    #[test]
    fn fit_with_init_margin_recovers_orthogonal_residual_shift_and_lowers_val_nll() {
        let n = 160;
        let f0: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let f1: Vec<usize> = (0..n).filter(|i| (i / 2) % 2 == 0).collect();
        let f2: Vec<usize> = (0..n).filter(|i| i % 7 == 0).collect();
        let x = matrix(&[f0, f1, f2], n);
        // Frozen init_margin captures f0 (+2); f1 adds an orthogonal +3 shift.
        let init_margin: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 0.0 } else { -2.0 })
            .collect();
        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        for i in 0..n {
            let resid = if (i / 2) % 2 == 0 { 3.0 } else { 0.0 };
            let target = init_margin[i] + resid;
            if target <= -2.0 && i % 5 == 0 {
                value[i] = -2.0;
                censor[i] = Censor::AtMost;
            } else if target >= 3.0 && i % 5 == 1 {
                value[i] = 2.0;
                censor[i] = Censor::Above;
            } else {
                value[i] = target;
                censor[i] = Censor::Exact;
            }
        }
        let fit_mask = Bits::from_indices(n, 0..100);
        let valid = Bits::from_indices(n, 100..130);
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.0,
        };
        let w = sample_weights(&obj, &fit_mask);
        let base_val_loss = loss(&obj, &init_margin, &valid, &w);
        let model = fit_with_init_margin(
            &x,
            &obj,
            &fit_mask,
            &valid,
            &[0, 1, 2],
            &GbtParams {
                rounds: 80,
                patience: 20,
                max_depth: 2,
                colsample: 1.0,
                ..Default::default()
            },
            &init_margin,
        );
        assert!(!model.trees.is_empty());
        let pred = model.margin_from(&x, &init_margin);
        let new_val_loss = loss(&obj, &pred, &valid, &w);
        assert!(
            new_val_loss < base_val_loss - 0.5,
            "new_val_loss={new_val_loss} base_val_loss={base_val_loss}"
        );
        // Check held-out test samples (130..n) recover the +3 residual shift on f1.
        for i in 130..n {
            let expected = init_margin[i] + if (i / 2) % 2 == 0 { 3.0 } else { 0.0 };
            assert!(
                (pred[i] - expected).abs() < 0.75,
                "sample {i}: pred={} expected={expected}",
                pred[i]
            );
        }
    }

    #[test]
    fn fit_and_fit_with_init_margin_handle_empty_features_cleanly() {
        let n = 40;
        let x = BitMatrix::with_cols(n);
        let y = Bits::from_indices(n, (0..n).filter(|i| i % 2 == 0));
        // Asymmetric targets so Censored median != mean and one-sided AFT has
        // nonzero root gradient, exercising bit-for-bit parity with fit_traced.
        let value: Vec<f64> = (0..n)
            .map(|i| if i % 4 == 0 { 4.0 } else { -1.0 })
            .collect();
        let censor = vec![Censor::Exact; n];
        let one_sided_val = vec![-2.0; n];
        let one_sided_cen = vec![Censor::AtMost; n];
        let fit_mask = Bits::from_indices(n, 0..30);
        let valid = Bits::from_indices(n, 30..n);
        let params = GbtParams {
            rounds: 20,
            patience: 20,
            ..Default::default()
        };

        let check_parity = |obj: &Objective| {
            let m_fit = fit(&x, obj, &fit_mask, &valid, &[], &params);
            let (mut m_full, trace) = fit_traced(&x, obj, &fit_mask, &valid, &[], &params, false);
            assert_eq!(trace.len(), params.rounds + 1);
            m_full.trees.truncate(best_round(&trace));
            assert_eq!(m_fit.base.to_bits(), m_full.base.to_bits());
            assert_eq!(m_fit.trees.len(), m_full.trees.len());
            let p_fit = m_fit.margin(&x);
            let p_full = m_full.margin(&x);
            for i in 0..n {
                assert_eq!(p_fit[i].to_bits(), p_full[i].to_bits(), "sample {i}");
            }
            m_fit
        };

        let m_log = check_parity(&Objective::Logistic { y: &y });
        assert!(m_log.trees.is_empty());
        assert!(m_log.predict_proba(&x).iter().all(|&p| p == 0.5));

        let m_cen = check_parity(&Objective::Censored {
            value: &value,
            censor: &censor,
        });
        assert!(m_cen.margin(&x).iter().all(|v| v.is_finite()));

        let aft_obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.0,
        };
        let m_aft = check_parity(&aft_obj);
        assert!(m_aft.margin(&x).iter().all(|v| v.is_finite()));

        let one_sided_obj = Objective::AftInterval {
            value: &one_sided_val,
            censor: &one_sided_cen,
            sigma: 1.0,
        };
        let m_one = check_parity(&one_sided_obj);
        assert!(m_one.margin(&x).iter().all(|v| v.is_finite()));

        let init: Vec<f64> = (0..n).map(|i| i as f64 * 0.125 - 2.0).collect();
        let m_res = fit_with_init_margin(&x, &aft_obj, &fit_mask, &valid, &[], &params, &init);
        assert!(m_res.trees.is_empty());
        let pred = m_res.margin_from(&x, &init);
        for i in 0..n {
            assert_eq!(pred[i].to_bits(), init[i].to_bits());
        }
    }

    #[test]
    fn fit_with_init_margin_skips_zero_split_constant_trees_and_preserves_init_margin() {
        let n = 60;
        // Feature 0 is present on only 1 fit sample, so hl < min_child_weight = 1.0
        // at sigma = 1.5 and no feature split is possible. Targets sit +3 above
        // init_margin on both fit and valid, so a 0-split constant leaf tree would
        // lower valid loss if allowed.
        let x = matrix(&[vec![0]], n);
        let fit_mask = Bits::from_indices(n, 0..40);
        let valid = Bits::from_indices(n, 40..n);
        let init_margin = vec![-1.0; n];
        let value = vec![2.0; n];
        let censor = vec![Censor::Exact; n];
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.5,
        };
        let model = fit_with_init_margin(
            &x,
            &obj,
            &fit_mask,
            &valid,
            &[0],
            &GbtParams {
                rounds: 30,
                patience: 5,
                max_depth: 2,
                min_child_weight: 1.0,
                ..Default::default()
            },
            &init_margin,
        );
        assert!(model.trees.is_empty());
        assert_eq!(model.base, 0.0);
        let pred = model.margin_from(&x, &init_margin);
        for i in 0..n {
            assert_eq!(pred[i].to_bits(), init_margin[i].to_bits(), "sample {i}");
        }
    }

    #[test]
    fn screen_aft_residuals_ranks_splittable_negative_gain_above_unsplittable_features() {
        // n = 100, sigma = 1.5, lambda = 1.0, min_child_weight = 1.0:
        // h_floor = 0.25 / 1.5 = 0.1667, and uniform residual shift yields gt != 0.
        // Feature 0 has 3 carriers (hl < 1.0 -> unsplittable); feature 1 has 50
        // carriers (hl, hr >= 1.0 -> valid split, with negative exact gain due to
        // lambda > 0 and equal child mean gradients). limit = 1 must pick [1], not [0].
        let n = 100;
        let fit_mask = Bits::ones(n);
        let f0: Vec<usize> = vec![0, 1, 2];
        let f1: Vec<usize> = (0..50).collect();
        let x = matrix(&[f0, f1], n);
        let base_margin = vec![0.0; n];
        let value = vec![3.0; n];
        let censor = vec![Censor::Exact; n];
        assert_eq!(
            screen_aft_residuals(
                &x,
                &value,
                &censor,
                &base_margin,
                1.5,
                &fit_mask,
                1.0,
                1.0,
                1,
            ),
            vec![1]
        );
        assert_eq!(
            screen_aft_residuals(
                &x,
                &value,
                &censor,
                &base_margin,
                1.5,
                &fit_mask,
                1.0,
                1.0,
                2,
            ),
            vec![1, 0]
        );
        // When all features are unsplittable, tie-breaking stays lowest index first.
        let x_bad = matrix(&[vec![0], vec![1], vec![2]], n);
        assert_eq!(
            screen_aft_residuals(
                &x_bad,
                &value,
                &censor,
                &base_margin,
                1.5,
                &fit_mask,
                1.0,
                1.0,
                3,
            ),
            vec![0, 1, 2]
        );
    }

    /// On a fold with one side of bounds alone the intercept is the median
    /// step bound: v + 1 for Above, v for AtMost. Made-up values 1, 2, 3.
    #[test]
    fn aft_interval_base_on_a_one_sided_fold_is_the_median_step_bound() {
        let value = [1.0, 2.0, 3.0];
        let fit = Bits::ones(3);
        assert_eq!(
            aft_interval_base(&value, &[Censor::Above; 3], 1.0, &fit),
            3.0
        );
        assert_eq!(
            aft_interval_base(&value, &[Censor::AtMost; 3], 1.0, &fit),
            2.0
        );
    }

    /// At min_child_weight 0 and lambda above 0, a column constant on the
    /// fit genomes has an empty child, which passes the Hessian checks with
    /// gain 0. It must still score negative infinity, so a valid split with
    /// negative gain ranks first. Made-up values: 100 genomes, 80 of them fit.
    #[test]
    fn screen_aft_residuals_needs_a_fit_genome_in_each_child() {
        let n = 100;
        let fit_mask = Bits::from_indices(n, 0..80);
        let x = matrix(
            &[
                vec![],            // no carrier
                (0..40).collect(), // valid split, negative gain
                (0..n).collect(),  // all carriers
                (80..n).collect(), // carriers outside fit alone
                (0..80).collect(), // every fit genome, no other
            ],
            n,
        );
        let base_margin = vec![0.0; n];
        let value = vec![3.0; n];
        let censor = vec![Censor::Exact; n];
        let ranked = |limit| {
            screen_aft_residuals(
                &x,
                &value,
                &censor,
                &base_margin,
                1.5,
                &fit_mask,
                1.0,
                0.0,
                limit,
            )
        };
        assert_eq!(ranked(1), vec![1]);
        assert_eq!(ranked(5), vec![1, 0, 2, 3, 4]);
    }

    /// A round whose tree has no split adds no tree and, with an init
    /// margin, still counts toward patience. Made-up values: feature 0 has
    /// no carrier, feature 1 carries the even genomes, whose MIC sits 4
    /// above the margin. At colsample 0.5 each round draws 1 of the 2; the
    /// seed is the first whose first 4 rounds draw feature 0, so patience 3
    /// stops the fit before feature 1 is drawn.
    #[test]
    fn rounds_with_no_split_count_toward_patience() {
        let n = 40;
        let even: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let x = matrix(&[vec![], even], n);
        let fit_mask = Bits::from_indices(n, 0..30);
        let valid = Bits::from_indices(n, 30..n);
        let value: Vec<f64> = (0..n).map(|i| if i % 2 == 0 { 4.0 } else { 0.0 }).collect();
        let censor = vec![Censor::Exact; n];
        let obj = Objective::AftInterval {
            value: &value,
            censor: &censor,
            sigma: 1.0,
        };
        let first_round_drawing_feature_1 = |seed| {
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            (1..)
                .find(|_| sample_indices(2, 1, &mut rng) == [1])
                .unwrap()
        };
        let seed = (0..)
            .find(|&s| first_round_drawing_feature_1(s) > 4)
            .unwrap();
        let trees = |patience| {
            let params = GbtParams {
                rounds: 30,
                max_depth: 1,
                colsample: 0.5,
                patience,
                seed,
                ..Default::default()
            };
            fit_with_init_margin(&x, &obj, &fit_mask, &valid, &[0, 1], &params, &vec![0.0; n])
                .trees
                .len()
        };
        assert_eq!(trees(3), 0);
        assert!(trees(30) > 0);
    }

    /// The init margin must be finite on validation genomes too, since
    /// early stopping reads it there. Made-up values.
    #[test]
    #[should_panic(expected = "init_margin must be finite on fitting and validation samples")]
    fn a_nan_init_margin_on_a_validation_genome_stops_the_fit() {
        let n = 10;
        let x = matrix(&[(0..5).collect()], n);
        let value = vec![1.0; n];
        let censor = vec![Censor::Exact; n];
        let mut init_margin = vec![0.0; n];
        init_margin[8] = f64::NAN;
        fit_with_init_margin(
            &x,
            &Objective::AftInterval {
                value: &value,
                censor: &censor,
                sigma: 1.0,
            },
            &Bits::from_indices(n, 0..6),
            &Bits::from_indices(n, 6..n),
            &[0],
            &GbtParams::default(),
            &init_margin,
        );
    }

    /// The residual screen floors each working Hessian at 0.25 / sigma.
    /// Made-up values: 4 genomes with exact MIC 0 at sigma 0.25 (floor 1.0),
    /// margins 0, -0.6, -0.6 and -20. Only the last genome's Hessian is below
    /// the floor; floored, feature 0 ranks first, unfloored it ranks second.
    #[test]
    fn the_residual_screen_floors_each_working_hessian() {
        let x = matrix(&[vec![1, 2, 3], vec![0, 1]], 4);
        assert_eq!(
            screen_aft_residuals(
                &x,
                &[0.0; 4],
                &[Censor::Exact; 4],
                &[0.0, -0.6, -0.6, -20.0],
                0.25,
                &Bits::ones(4),
                1.0,
                0.0,
                2,
            ),
            vec![0, 1]
        );
    }

    /// A child whose Hessian equals min_child_weight is kept. Made-up
    /// values: every margin sits 20 above an exact MIC 0 at sigma 0.25, so
    /// each working Hessian is the floor, 1.0. Feature 0 has 1 carrier, a
    /// left Hessian of 1.0 at min_child_weight 1.0, and the higher gain.
    #[test]
    fn the_residual_screen_keeps_a_child_hessian_equal_to_min_child_weight() {
        let n = 10;
        let x = matrix(&[vec![0], (0..5).collect()], n);
        assert_eq!(
            screen_aft_residuals(
                &x,
                &vec![0.0; n],
                &vec![Censor::Exact; n],
                &vec![20.0; n],
                0.25,
                &Bits::ones(n),
                1.0,
                1.0,
                1,
            ),
            vec![0]
        );
    }

    /// A limit of 0 returns no feature before it reads any margin, so a NaN
    /// margin on a fit genome does not stop it. Made-up values.
    #[test]
    fn the_residual_screen_at_limit_0_reads_no_margin() {
        let n = 6;
        let x = matrix(&[(0..3).collect()], n);
        let mut base_margin = vec![0.0; n];
        base_margin[1] = f64::NAN;
        let ranked = screen_aft_residuals(
            &x,
            &vec![1.0; n],
            &vec![Censor::Exact; n],
            &base_margin,
            1.0,
            &Bits::ones(n),
            1.0,
            1.0,
            0,
        );
        assert!(ranked.is_empty());
    }

    #[test]
    fn screen_aft_residuals_ranks_residual_signal_strictly_from_fit_mask() {
        let n = 120;
        let fit_mask = Bits::from_indices(n, 0..80);
        // f0: captured perfectly by base_margin -> zero residual signal on fit_mask.
        // f1: strong residual signal (+3) on fit_mask.
        // f2: moderate residual signal (+1 on half of fit_mask).
        // f3: strictly balanced/orthogonal to residual on fit_mask, strong on val/test.
        let f0: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let f1: Vec<usize> = (0..n).filter(|i| (i / 2) % 2 == 0).collect();
        let f2: Vec<usize> = (0..n).filter(|i| (i / 4) % 2 == 0).collect();
        let f3: Vec<usize> = (0..n).filter(|i| (i / 8) % 2 == 0).collect();
        let x = matrix(&[f0, f1, f2, f3], n);
        let base_margin: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 1.0 } else { -1.0 })
            .collect();
        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        for i in 0..80 {
            let r1 = if (i / 2) % 2 == 0 { 3.0 } else { 0.0 };
            let r2 = if (i / 4) % 2 == 0 { 1.0 } else { 0.0 };
            value[i] = base_margin[i] + r1 + r2;
            censor[i] = if i % 16 == 0 {
                Censor::Above
            } else if i % 16 == 15 {
                Censor::AtMost
            } else {
                Censor::Exact
            };
        }
        let ranked = screen_aft_residuals(
            &x,
            &value,
            &censor,
            &base_margin,
            1.0,
            &fit_mask,
            1.0,
            1.0,
            4,
        );
        assert_eq!(
            ranked[0], 1,
            "expected strong residual feature 1 first: {ranked:?}"
        );
        assert_eq!(
            ranked[1], 2,
            "expected moderate residual feature 2 second: {ranked:?}"
        );
        assert_eq!(
            screen_aft_residuals(
                &x,
                &value,
                &censor,
                &base_margin,
                1.0,
                &fit_mask,
                1.0,
                1.0,
                2
            ),
            vec![1, 2]
        );

        // Mutating val/test features, targets, censors, and base_margin (even NaN)
        // must not change the ranking at all.
        let mut value_mut = value.clone();
        let mut censor_mut = censor.clone();
        let mut base_mut = base_margin.clone();
        for i in 80..n {
            value_mut[i] = f64::NAN;
            censor_mut[i] = Censor::Above;
            base_mut[i] = f64::NAN;
        }
        let mut x_mut = BitMatrix::with_cols(n);
        for f in 0..x.rows {
            let mut b = Bits::from_indices(n, (0..n).filter(|&i| crate::bits::get(x.row(f), i)));
            for i in 80..n {
                if f == 3 {
                    b.insert(i);
                } else {
                    b.remove(i);
                }
            }
            x_mut.push_row(b.words());
        }
        let ranked_mut = screen_aft_residuals(
            &x_mut,
            &value_mut,
            &censor_mut,
            &base_mut,
            1.0,
            &fit_mask,
            1.0,
            1.0,
            4,
        );
        assert_eq!(ranked, ranked_mut);
    }

    #[test]
    fn auglag_censored_grad_hess_matches_central_finite_differences_and_reduces_to_censored() {
        let eps = 1e-6;
        for &w_exact in &[0.5, 1.0, 2.0] {
            for &lambda_cens in &AUGLAG_LAMBDAS {
                for &(censor, v, fs) in &[
                    (Censor::Exact, 2.0, [-1.5, 0.0, 2.0, 4.25]),
                    (Censor::AtMost, 1.0, [-1.0, 0.5, 1.5, 3.25]),
                    (Censor::Above, 3.0, [0.5, 2.5, 4.5, 6.0]),
                ] {
                    for &f in &fs {
                        let (g, h) = auglag_censored_grad_hess(f, v, censor, w_exact, lambda_cens);
                        let lp = auglag_censored_loss(f + eps, v, censor, w_exact, lambda_cens);
                        let lm = auglag_censored_loss(f - eps, v, censor, w_exact, lambda_cens);
                        let gp =
                            auglag_censored_grad_hess(f + eps, v, censor, w_exact, lambda_cens).0;
                        let gm =
                            auglag_censored_grad_hess(f - eps, v, censor, w_exact, lambda_cens).0;
                        let fd_g = (lp - lm) / (2.0 * eps);
                        let fd_h = (gp - gm) / (2.0 * eps);
                        assert!(
                            (g - fd_g).abs() < 1e-6,
                            "grad mismatch for {censor:?} f={f} w={w_exact} lam={lambda_cens}: analytic={g}, fd={fd_g}"
                        );
                        assert!(
                            (h - fd_h).abs() < 1e-6,
                            "hess mismatch for {censor:?} f={f} w={w_exact} lam={lambda_cens}: analytic={h}, fd={fd_h}"
                        );
                    }
                }
            }
        }

        // Exact parity with Objective::Censored when w_exact == 1.0 && lambda_cens == 1.0.
        let value = vec![-2.0, 0.0, 1.0, 3.0, 4.0];
        let censor = vec![
            Censor::AtMost,
            Censor::Exact,
            Censor::Exact,
            Censor::Above,
            Censor::Above,
        ];
        let f = vec![-1.0, 0.5, 0.25, 2.0, 6.0];
        let w = vec![1.0; 5];
        let mask = Bits::ones(5);
        let obj_c = Objective::Censored {
            value: &value,
            censor: &censor,
        };
        let obj_a = Objective::AugLagCensored {
            value: &value,
            censor: &censor,
            w_exact: 1.0,
            lambda_cens: 1.0,
        };
        let gc = gradients(&obj_c, &f, &w);
        let ga = gradients(&obj_a, &f, &w);
        assert_eq!(gc.g, ga.g);
        assert_eq!(gc.h, ga.h);
        assert!((loss(&obj_c, &f, &mask, &w) - loss(&obj_a, &f, &mask, &w)).abs() < 1e-12);
    }

    #[test]
    fn dual_head_guarded_plate_bounds_guarantee_zero_clinical_disagreement_and_zero_leakage() {
        let value = vec![-2.0, -1.0, 0.0, 1.0, 2.0, 999.0, -999.0];
        let censor = vec![
            Censor::AtMost,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Above,
            Censor::Exact,
            Censor::Exact,
        ];
        let train_mask = Bits::from_indices(7, 0..5);
        // Even if breakpoint r_above lies outside training MIC range (e.g. r_above = 4),
        // the guard guarantees l_plate <= r_above < r_above + 1 <= u_plate.
        for r_above in [-3, 0, 2, 4] {
            let bounds = compute_guarded_plate_bounds(&value, &censor, &train_mask, Some(r_above));
            assert!(bounds.l_plate <= r_above as f64);
            assert!(bounds.u_plate >= (r_above + 1) as f64);
            for k in -200..=200 {
                let mu = k as f64 * 0.1;
                let pred = bounds.dual_head_predict(mu, 1.0);
                assert_eq!(
                    pred.clinical_resistant(r_above),
                    pred.clamped_clinical_resistant(r_above),
                    "zero clinical disagreement violated at mu={mu}, r_above={r_above}, bounds={bounds:?}"
                );
                assert!(pred.mu_point_clamped >= bounds.l_plate);
                assert!(pred.mu_point_clamped <= bounds.u_plate);
            }
        }
        // Gate 4 outer poisoning proof: mutating test indices 5,6 does not move bounds at all.
        let value_clean = vec![-2.0, -1.0, 0.0, 1.0, 2.0, 0.0, 0.0];
        let b_clean = compute_guarded_plate_bounds(&value_clean, &censor, &train_mask, Some(1));
        let b_poison = compute_guarded_plate_bounds(&value, &censor, &train_mask, Some(1));
        assert_eq!(b_clean, b_poison);
    }

    #[test]
    fn auglag_feasible_region_gradient_and_hessian_are_identically_zero_while_aft_drifts() {
        for &lambda_cens in &AUGLAG_LAMBDAS {
            for &v in &[-3.0, 0.0, 2.0, 5.0] {
                // AtMost(v): feasible region is f <= v (including exact boundary f == v).
                for &f in &[v - 5.0, v - 0.5, v] {
                    let loss =
                        auglag_censored_loss(f, v, Censor::AtMost, AUGLAG_W_EXACT, lambda_cens);
                    let (g, h) = auglag_censored_grad_hess(
                        f,
                        v,
                        Censor::AtMost,
                        AUGLAG_W_EXACT,
                        lambda_cens,
                    );
                    assert_eq!(loss, 0.0, "AtMost feasible loss must be 0 at f={f}, v={v}");
                    assert_eq!(
                        (g, h),
                        (0.0, 0.0),
                        "AtMost feasible (g, h) must be (0, 0) at f={f}, v={v}"
                    );
                    // Contrast with Logistic-AFT: strictly positive gradient even deep inside feasible region.
                    let (aft_g, _) = aft_interval_grad_hess(f, v, Censor::AtMost, 1.0);
                    assert!(
                        aft_g > 0.0,
                        "Logistic-AFT AtMost must exhibit strictly positive tail gradient at f={f}, v={v}"
                    );
                }
                // Violated AtMost(v): f > v has strictly positive gradient lambda_cens * (f - v).
                let (g_viol, h_viol) = auglag_censored_grad_hess(
                    v + 0.75,
                    v,
                    Censor::AtMost,
                    AUGLAG_W_EXACT,
                    lambda_cens,
                );
                assert!((g_viol - lambda_cens * 0.75).abs() < 1e-12);
                assert_eq!(h_viol, lambda_cens);

                // Above(v): true step >= v + 1, so feasible region is f >= v + 1 (including f == v + 1).
                for &f in &[v + 1.0, v + 1.5, v + 6.0] {
                    let loss =
                        auglag_censored_loss(f, v, Censor::Above, AUGLAG_W_EXACT, lambda_cens);
                    let (g, h) =
                        auglag_censored_grad_hess(f, v, Censor::Above, AUGLAG_W_EXACT, lambda_cens);
                    assert_eq!(loss, 0.0, "Above feasible loss must be 0 at f={f}, v={v}");
                    assert_eq!(
                        (g, h),
                        (0.0, 0.0),
                        "Above feasible (g, h) must be (0, 0) at f={f}, v={v}"
                    );
                    // Contrast with Logistic-AFT: strictly negative gradient even deep inside feasible region.
                    let (aft_g, _) = aft_interval_grad_hess(f, v, Censor::Above, 1.0);
                    assert!(
                        aft_g < 0.0,
                        "Logistic-AFT Above must exhibit strictly negative tail gradient at f={f}, v={v}"
                    );
                }
                // Violated Above(v): f < v + 1 has strictly negative gradient lambda_cens * (f - (v + 1)).
                let (g_viol, h_viol) = auglag_censored_grad_hess(
                    v + 0.25,
                    v,
                    Censor::Above,
                    AUGLAG_W_EXACT,
                    lambda_cens,
                );
                assert!((g_viol - (-lambda_cens * 0.75)).abs() < 1e-12);
                assert_eq!(h_viol, lambda_cens);
            }
        }
    }

    #[test]
    fn exact_row_sigma_calibration_minimizes_exact_nll_and_is_outer_poison_invariant() {
        // 8 exact rows with moderate residuals (~1.5 dilutions), 2 censored rows, and 2 outer test rows.
        let value = vec![
            0.0, 1.0, 2.0, -1.0, 0.0, 1.0, 2.0, -1.0, -3.0, 5.0, 0.0, 1.0,
        ];
        let censor = vec![
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::Exact,
            Censor::AtMost,
            Censor::Above,
            Censor::Exact,
            Censor::Exact,
        ];
        let pred_large = vec![
            1.6, -0.5, 3.7, -2.5, -1.4, 2.6, 0.4, 0.5, 999.0, -999.0, 0.0, 1.0,
        ];
        let pred_small = vec![
            0.2, 0.9, 2.1, -0.8, -0.1, 1.2, 1.9, -1.1, 999.0, -999.0, 0.0, 1.0,
        ];
        let mask = Bits::from_indices(12, 0..10);

        let (s_large, n_ex_l, nll_l) =
            calibrate_exact_row_sigma(&pred_large, &value, &censor, &mask);
        let (s_small, n_ex_s, nll_s) =
            calibrate_exact_row_sigma(&pred_small, &value, &censor, &mask);
        assert_eq!(n_ex_l, 8);
        assert_eq!(n_ex_s, 8);
        assert!(
            s_large > s_small,
            "larger exact residuals must yield larger sigma: {s_large} vs {s_small}"
        );
        assert!((OOF_SIGMA_MIN..=OOF_SIGMA_MAX).contains(&s_large));
        assert!((OOF_SIGMA_MIN..=OOF_SIGMA_MAX).contains(&s_small));
        assert!(nll_l.is_finite() && nll_s.is_finite());

        // Check calibrated sigma achieves minimum exact-row NLL against perturbations.
        for &alt in &[OOF_SIGMA_MIN, s_large * 0.5, s_large * 1.5, OOF_SIGMA_MAX] {
            let alt_nll: f64 = (0..8)
                .map(|i| aft_interval_nll(pred_large[i], value[i], Censor::Exact, alt))
                .sum::<f64>()
                / 8.0;
            assert!(
                nll_l <= alt_nll + 1e-9,
                "calibrated sigma {s_large} (nll={nll_l}) beaten by {alt} (nll={alt_nll})"
            );
        }

        // Outer-label poisoning invariance: poisoning outside-mask indices (10, 11) and censored rows (8, 9)
        // must produce bit-for-bit identical sigma and NLL.
        let mut value_poison = value.clone();
        let mut pred_poison = pred_large.clone();
        value_poison[8] = f64::NAN;
        value_poison[9] = f64::NAN;
        value_poison[10] = 999.0;
        value_poison[11] = -999.0;
        pred_poison[8] = f64::NAN;
        pred_poison[9] = f64::NAN;
        pred_poison[10] = f64::NAN;
        pred_poison[11] = f64::NAN;
        let (s_p, n_p, nll_p) =
            calibrate_exact_row_sigma(&pred_poison, &value_poison, &censor, &mask);
        assert_eq!(s_large.to_bits(), s_p.to_bits());
        assert_eq!(n_ex_l, n_p);
        assert_eq!(nll_l.to_bits(), nll_p.to_bits());

        // No exact rows in mask -> clean fallback to OOF_SIGMA_DEFAULT.
        let cens_only = Bits::from_indices(12, 8..10);
        let (s_def, n_def, nll_def) =
            calibrate_exact_row_sigma(&pred_large, &value, &censor, &cens_only);
        assert_eq!(s_def, OOF_SIGMA_DEFAULT);
        assert_eq!(n_def, 0);
        assert!(nll_def.is_nan());

        // Monotone median-invariance helper checks.
        let bounds = PlateBounds {
            l_plate: -2.0,
            u_plate: 4.0,
        };
        let dh = bounds.dual_head_predict(3.0, s_large);
        assert!((dh.median_mg_per_l() - 8.0).abs() < 1e-12);
        assert!((dh.clamped_median_mg_per_l() - 8.0).abs() < 1e-12);
        let dh_hi = bounds.dual_head_predict(6.0, s_large);
        assert!((dh_hi.median_mg_per_l() - 64.0).abs() < 1e-12);
        assert!((dh_hi.clamped_median_mg_per_l() - 16.0).abs() < 1e-12);
    }

    #[test]
    fn pseudo_huber_censored_grad_hess_finite_diff_bounds_and_tail_floor() {
        let eps = 1e-6;
        for &delta in &[0.5, PSEUDO_HUBER_DELTA, 2.0] {
            for &lambda_cens in &[0.0, 0.25, 1.0, 4.0] {
                for &(censor, v, fs) in &[
                    (Censor::Exact, 2.0, &[-10.0, 0.5, 2.0, 3.25, 12.0][..]),
                    (Censor::AtMost, 1.0, &[-5.0, 0.5, 1.5, 6.0][..]),
                    (Censor::Above, 3.0, &[-2.0, 2.5, 4.5, 10.0][..]),
                ] {
                    for &f in fs {
                        let l = pseudo_huber_censored_loss(f, v, censor, delta, lambda_cens);
                        let (g, h) =
                            pseudo_huber_censored_grad_hess(f, v, censor, delta, lambda_cens);
                        assert!(l.is_finite() && l >= 0.0);
                        assert!(g.is_finite() && h.is_finite() && h >= 0.0);

                        // Central finite-difference check on gradient at C^2 interior points.
                        let lp = pseudo_huber_censored_loss(f + eps, v, censor, delta, lambda_cens);
                        let lm = pseudo_huber_censored_loss(f - eps, v, censor, delta, lambda_cens);
                        let fd_g = (lp - lm) / (2.0 * eps);
                        assert!(
                            (g - fd_g).abs() < 1e-6,
                            "pseudo-huber grad mismatch {censor:?} f={f} v={v} d={delta} lam={lambda_cens}: analytic={g} fd={fd_g}"
                        );

                        // Exact second derivative matches inside the unfloored core |r|/delta <= 2.0.
                        if censor == Censor::Exact && (f - v).abs() <= 2.0 * delta {
                            let gp = pseudo_huber_censored_grad_hess(
                                f + eps,
                                v,
                                censor,
                                delta,
                                lambda_cens,
                            )
                            .0;
                            let gm = pseudo_huber_censored_grad_hess(
                                f - eps,
                                v,
                                censor,
                                delta,
                                lambda_cens,
                            )
                            .0;
                            let fd_h = (gp - gm) / (2.0 * eps);
                            assert!(
                                (h - fd_h).abs() < 1e-5,
                                "pseudo-huber core hess mismatch f={f} v={v} d={delta}: analytic={h} fd={fd_h}"
                            );
                        }
                    }
                }
            }
        }

        // Exact zero gradient/Hessian on satisfied censored bounds & directional sign on violations.
        for &lambda_cens in &[0.5, 2.0] {
            for &f_ok in &[-5.0, 0.0, 1.0] {
                assert_eq!(
                    pseudo_huber_censored_loss(f_ok, 1.0, Censor::AtMost, 1.0, lambda_cens),
                    0.0
                );
                assert_eq!(
                    pseudo_huber_censored_grad_hess(f_ok, 1.0, Censor::AtMost, 1.0, lambda_cens),
                    (0.0, 0.0)
                );
            }
            let (g_atmost_v, h_atmost_v) =
                pseudo_huber_censored_grad_hess(3.5, 1.0, Censor::AtMost, 1.0, lambda_cens);
            assert!(g_atmost_v > 0.0 && h_atmost_v >= lambda_cens * PSEUDO_HUBER_H_MIN);

            for &f_ok in &[4.0, 4.5, 10.0] {
                assert_eq!(
                    pseudo_huber_censored_loss(f_ok, 3.0, Censor::Above, 1.0, lambda_cens),
                    0.0
                );
                assert_eq!(
                    pseudo_huber_censored_grad_hess(f_ok, 3.0, Censor::Above, 1.0, lambda_cens),
                    (0.0, 0.0)
                );
            }
            let (g_above_v, h_above_v) =
                pseudo_huber_censored_grad_hess(1.5, 3.0, Censor::Above, 1.0, lambda_cens);
            assert!(g_above_v < 0.0 && h_above_v >= lambda_cens * PSEUDO_HUBER_H_MIN);
        }

        // Extreme heavy tails stay finite and floor working Hessian at PSEUDO_HUBER_H_MIN.
        for &f_ext in &[-1e6, -500.0, 500.0, 1e6] {
            let l = pseudo_huber_censored_loss(f_ext, 0.0, Censor::Exact, PSEUDO_HUBER_DELTA, 1.0);
            let (g, h) =
                pseudo_huber_censored_grad_hess(f_ext, 0.0, Censor::Exact, PSEUDO_HUBER_DELTA, 1.0);
            assert!(l.is_finite() && l > 0.0);
            assert!(g.is_finite() && g.abs() <= PSEUDO_HUBER_DELTA + 1e-12);
            assert_eq!(h, PSEUDO_HUBER_H_MIN);
        }
        // NaN propagation.
        for c in [Censor::Exact, Censor::AtMost, Censor::Above] {
            assert!(pseudo_huber_censored_loss(f64::NAN, 0.0, c, 1.0, 1.0).is_nan());
            let (g, h) = pseudo_huber_censored_grad_hess(f64::NAN, 0.0, c, 1.0, 1.0);
            assert!(g.is_nan() && h.is_nan());
        }
    }

    #[test]
    fn l1_censored_grad_hess_finite_diff_bounds_and_tail_floor() {
        let step = 1e-6;
        for &eps in &[0.05, L1_CENSORED_EPS, 0.5] {
            for &lambda_cens in &[0.0, 0.25, 1.0, 4.0] {
                for &(censor, v, fs) in &[
                    (
                        Censor::Exact,
                        2.0,
                        &[-10.0, 1.5, 1.97, 2.0, 2.03, 2.5, 12.0][..],
                    ),
                    (Censor::AtMost, 1.0, &[-5.0, 0.5, 1.03, 1.5, 6.0][..]),
                    (Censor::Above, 3.0, &[-2.0, 2.5, 3.97, 4.5, 10.0][..]),
                ] {
                    for &f in fs {
                        let l = l1_censored_loss(f, v, censor, eps, lambda_cens);
                        let (g, h) = l1_censored_grad_hess(f, v, censor, eps, lambda_cens);
                        assert!(l.is_finite() && l >= 0.0);
                        assert!(g.is_finite() && h.is_finite() && h >= 0.0);

                        let lp = l1_censored_loss(f + step, v, censor, eps, lambda_cens);
                        let lm = l1_censored_loss(f - step, v, censor, eps, lambda_cens);
                        let fd_g = (lp - lm) / (2.0 * step);
                        assert!(
                            (g - fd_g).abs() < 1e-5,
                            "l1-censored grad mismatch {censor:?} f={f} v={v} eps={eps} lam={lambda_cens}: analytic={g} fd={fd_g}"
                        );
                    }
                }
            }
        }

        // Exact zero on satisfied censored bounds & directional sign on violated bounds.
        for &lambda_cens in &[0.5, 2.0] {
            for &f_ok in &[-5.0, 0.0, 1.0] {
                assert_eq!(
                    l1_censored_loss(f_ok, 1.0, Censor::AtMost, L1_CENSORED_EPS, lambda_cens),
                    0.0
                );
                assert_eq!(
                    l1_censored_grad_hess(f_ok, 1.0, Censor::AtMost, L1_CENSORED_EPS, lambda_cens),
                    (0.0, 0.0)
                );
            }
            let (g_am, h_am) =
                l1_censored_grad_hess(3.5, 1.0, Censor::AtMost, L1_CENSORED_EPS, lambda_cens);
            assert!((g_am - lambda_cens).abs() < 1e-12);
            assert!(h_am >= lambda_cens * L1_CENSORED_H_MIN);

            for &f_ok in &[4.0, 4.5, 10.0] {
                assert_eq!(
                    l1_censored_loss(f_ok, 3.0, Censor::Above, L1_CENSORED_EPS, lambda_cens),
                    0.0
                );
                assert_eq!(
                    l1_censored_grad_hess(f_ok, 3.0, Censor::Above, L1_CENSORED_EPS, lambda_cens),
                    (0.0, 0.0)
                );
            }
            let (g_ab, h_ab) =
                l1_censored_grad_hess(1.5, 3.0, Censor::Above, L1_CENSORED_EPS, lambda_cens);
            assert!((g_ab + lambda_cens).abs() < 1e-12);
            assert!(h_ab >= lambda_cens * L1_CENSORED_H_MIN);
        }

        // Extreme heavy tails stay finite and floor working Hessian at L1_CENSORED_H_MIN.
        for &f_ext in &[-1e6, -500.0, 500.0, 1e6] {
            let l = l1_censored_loss(f_ext, 0.0, Censor::Exact, L1_CENSORED_EPS, 1.0);
            let (g, h) = l1_censored_grad_hess(f_ext, 0.0, Censor::Exact, L1_CENSORED_EPS, 1.0);
            assert!(l.is_finite() && l > 0.0);
            assert_eq!(g, f_ext.signum());
            assert_eq!(h, L1_CENSORED_H_MIN);
        }
        // NaN propagation.
        for c in [Censor::Exact, Censor::AtMost, Censor::Above] {
            assert!(l1_censored_loss(f64::NAN, 0.0, c, L1_CENSORED_EPS, 1.0).is_nan());
            let (g, h) = l1_censored_grad_hess(f64::NAN, 0.0, c, L1_CENSORED_EPS, 1.0);
            assert!(g.is_nan() && h.is_nan());
        }
    }

    #[test]
    fn pseudo_huber_and_l1_censored_converge_deterministically_on_heavy_tailed_censored_regression()
    {
        // Synthetic heavy-tailed censored dataset:
        // Carriers of f0 have true log2 MIC = +3.0, non-carriers have true log2 MIC = -2.0.
        // 10% of exact fitting samples suffer extreme +25 / -25 log2 outliers;
        // 25% are AtMost(-2) or Above(2) censored.
        let n = 200usize;
        let carriers: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let noise_f: Vec<usize> = (0..n).filter(|i| i % 7 == 0).collect();
        let x = matrix(&[carriers, noise_f], n);

        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        for i in 0..n {
            let carrier = i % 2 == 0;
            let truth = if carrier { 3.0 } else { -2.0 };
            if i < 160 && i % 20 == 1 {
                // Heavy-tailed extreme exact outlier on training split only.
                value[i] = truth + if carrier { -25.0 } else { 25.0 };
                censor[i] = Censor::Exact;
            } else if i % 8 == 0 && carrier {
                value[i] = 2.0; // Above(2) => true step >= 3
                censor[i] = Censor::Above;
            } else if i % 8 == 3 && !carrier {
                value[i] = -2.0; // AtMost(-2) => true step <= -2
                censor[i] = Censor::AtMost;
            } else {
                value[i] = truth;
                censor[i] = Censor::Exact;
            }
        }
        let fit_m = Bits::from_indices(n, 0..120);
        let val = Bits::from_indices(n, 120..160);
        let params = GbtParams {
            rounds: 80,
            max_depth: 2,
            colsample: 1.0,
            patience: 25,
            seed: 77,
            ..Default::default()
        };

        let obj_al = Objective::AugLagCensored {
            value: &value,
            censor: &censor,
            w_exact: AUGLAG_W_EXACT,
            lambda_cens: 1.0,
        };
        let obj_ph = Objective::PseudoHuberCensored {
            value: &value,
            censor: &censor,
            delta: PSEUDO_HUBER_DELTA,
            lambda_cens: 1.0,
        };
        let obj_l1 = Objective::L1Censored {
            value: &value,
            censor: &censor,
            eps: L1_CENSORED_EPS,
            lambda_cens: 1.0,
        };

        let m_al = fit(&x, &obj_al, &fit_m, &val, &[0, 1], &params);
        let m_ph_1 = fit(&x, &obj_ph, &fit_m, &val, &[0, 1], &params);
        let m_ph_2 = fit(&x, &obj_ph, &fit_m, &val, &[0, 1], &params);
        let m_l1_1 = fit(&x, &obj_l1, &fit_m, &val, &[0, 1], &params);
        let m_l1_2 = fit(&x, &obj_l1, &fit_m, &val, &[0, 1], &params);

        assert!(!m_ph_1.trees.is_empty());
        assert!(!m_l1_1.trees.is_empty());

        let pred_al = m_al.margin(&x);
        let pred_ph_1 = m_ph_1.margin(&x);
        let pred_ph_2 = m_ph_2.margin(&x);
        let pred_l1_1 = m_l1_1.margin(&x);
        let pred_l1_2 = m_l1_2.margin(&x);

        // Bit-for-bit determinism.
        for i in 0..n {
            assert!(pred_ph_1[i].is_finite() && pred_l1_1[i].is_finite());
            assert_eq!(pred_ph_1[i].to_bits(), pred_ph_2[i].to_bits());
            assert_eq!(pred_l1_1[i].to_bits(), pred_l1_2[i].to_bits());
        }

        // Clean held-out test MAE (samples 160..200): both heavy-tail objectives recover
        // truth accurately (< 0.35 dilutions) and strictly beat squared AugLag under outliers.
        let clean_mae = |pred: &[f64]| -> f64 {
            let (mut s, mut c) = (0.0, 0usize);
            for (i, &p) in pred.iter().enumerate().take(n).skip(160) {
                let truth = if i % 2 == 0 { 3.0 } else { -2.0 };
                s += (p - truth).abs();
                c += 1;
            }
            s / c as f64
        };
        let mae_al = clean_mae(&pred_al);
        let mae_ph = clean_mae(&pred_ph_1);
        let mae_l1 = clean_mae(&pred_l1_1);
        assert!(
            mae_ph < 0.35 && mae_l1 < 0.35,
            "heavy-tail heads failed to converge accurately: ph={mae_ph}, l1={mae_l1}"
        );
        assert!(
            mae_ph < mae_al && mae_l1 < mae_al,
            "heavy-tail heads must resist extreme outliers better than squared loss: ph={mae_ph}, l1={mae_l1}, al={mae_al}"
        );
    }
}
