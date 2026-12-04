//! Standalone additive L2-regularized Logistic-AFT linear model on binary
//! presence/absence features (opt-in via `grm learn --exp-mic linear-aft-amr`).
//!
//! Fits a linear predictor over rounded integer log2 MIC dilution bins under
//! the interval-censored Logistic-AFT negative log-likelihood (`gbt::aft_interval_nll`)
//! with an unpenalized intercept and L2 regularization on standardized binary
//! features (mean and standard deviation computed strictly on `fit_mask`).
//!
//! The objective is the mean NLL over the `m` fit genomes plus `lambda / 2`
//! times the squared weights: `(1/m) * sum_k NLL_k + (lambda / 2) * sum_j w_j^2`,
//! where `w_j` is the weight of standardized feature `j` and the intercept
//! carries no penalty. `AFT_LINEAR_LAMBDAS` is on this scale: the loss is a
//! mean, not a sum, so a given `lambda` weighs the same against it at any `m`.
//!
//! Predictive linear AFT coefficients do not by themselves establish biological
//! additivity.
//!
//! This module is strictly isolated from `src/learn/lasso.rs` and
//! `src/learn/inner_pick.rs`.

use super::gbt;
use crate::bits::{self, BitMatrix, Bits};
use crate::curate::Censor;
use std::collections::VecDeque;

/// Candidate L2 penalty values tuned on the grouped validation holdout for
/// `linear-aft-amr`, in ascending deterministic tie-break order.
pub const AFT_LINEAR_LAMBDAS: [f64; 6] = [1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0];

const LBFGS_HISTORY: usize = 10;
const LBFGS_MAX_ITERS: usize = 200;
const LBFGS_GRAD_INF_TOL: f64 = 1e-8;
const ARMIJO_C1: f64 = 1e-4;
const ARMIJO_BETA: f64 = 0.5;
const ARMIJO_MAX_STEPS: usize = 60;

/// Fitted additive L2 Logistic-AFT linear model.
///
/// Predicts `intercept + sum_j weights[j] * (x_{features[j], i} - means[j]) * inv_stds[j]`.
/// Predictive linear AFT coefficients do not by themselves establish biological
/// additivity.
#[derive(Clone, Debug, PartialEq)]
pub struct LinearAftModel {
    pub intercept: f64,
    pub features: Vec<u32>,
    pub means: Vec<f64>,
    pub inv_stds: Vec<f64>,
    pub weights: Vec<f64>,
    pub sigma: f64,
    pub lambda: f64,
    pub iterations: usize,
}

impl LinearAftModel {
    /// Predicts log2 MIC location for every column in `x`.
    pub fn predict(&self, x: &BitMatrix) -> Vec<f64> {
        assert!(
            self.features.len() == self.weights.len()
                && self.features.len() == self.means.len()
                && self.features.len() == self.inv_stds.len(),
            "linear AFT parameter lengths must match"
        );
        let mut offset = self.intercept;
        for ((&w, &mean), &inv_std) in self.weights.iter().zip(&self.means).zip(&self.inv_stds) {
            offset -= w * mean * inv_std;
        }
        let mut out = vec![offset; x.cols];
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
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

/// Fits an additive L2-regularized Logistic-AFT linear model strictly on
/// `fit_mask` using deterministic L-BFGS with safeguarded Armijo backtracking.
///
/// Standardization statistics (`mean`, `inv_std`) are computed strictly on
/// `fit_mask`, dropping features constant on `fit_mask`. On empty or one-sided
/// folds (no lower-bounded or no upper-bounded targets on `fit_mask`), returns
/// the finite constant intercept model `aft_interval_base` with `iterations = 0`
/// so the unpenalized intercept cannot diverge.
pub fn fit_linear_aft(
    x: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    fit_mask: &Bits,
    features: &[u32],
    sigma: f64,
    lambda: f64,
) -> LinearAftModel {
    assert!(
        sigma.is_finite() && sigma > 0.0,
        "sigma must be finite and positive"
    );
    assert!(
        lambda.is_finite() && lambda > 0.0,
        "lambda must be finite and positive"
    );
    assert_eq!(value.len(), x.cols, "value length must match sample count");
    assert_eq!(
        censor.len(),
        x.cols,
        "censor length must match sample count"
    );
    assert_eq!(
        fit_mask.len(),
        x.cols,
        "fit_mask length must match sample count"
    );

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    // Extract and validate fit_mask targets before aft_interval_base or early returns;
    // samples outside fit_mask are never read.
    let fit_value: Vec<f64> = fit_indices.iter().map(|&i| value[i]).collect();
    let fit_censor: Vec<Censor> = fit_indices.iter().map(|&i| censor[i]).collect();
    assert!(
        fit_value.iter().all(|v| v.is_finite()),
        "target MIC values on fit_mask must be finite"
    );

    let base = gbt::aft_interval_base(value, censor, sigma, fit_mask);
    let has_lower = fit_censor
        .iter()
        .any(|&c| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = fit_censor
        .iter()
        .any(|&c| matches!(c, Censor::Exact | Censor::AtMost));
    if fit_indices.is_empty() || !has_lower || !has_upper {
        return LinearAftModel {
            intercept: base,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights: Vec::new(),
            sigma,
            lambda,
            iterations: 0,
        };
    }

    let m_len = fit_indices.len();
    let m = m_len as f64;
    let inv_m = 1.0 / m;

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

    if kept_features.is_empty() {
        return LinearAftModel {
            intercept: base,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights: Vec::new(),
            sigma,
            lambda,
            iterations: 0,
        };
    }

    let p = kept_features.len();
    let d_len = 1 + p;
    let mut theta = vec![0.0; d_len];
    theta[0] = base;

    let eval_obj_grad = |params: &[f64]| -> (f64, Vec<f64>) {
        let b0 = params[0];
        let w = &params[1..];
        let mut offset = b0;
        let mut reg = 0.0;
        for j in 0..p {
            offset -= w[j] * means[j] * inv_stds[j];
            reg += w[j] * w[j];
        }
        let mut eta = vec![offset; m_len];
        for j in 0..p {
            let step = w[j] * inv_stds[j];
            for &k in &carriers_local[j] {
                eta[k] += step;
            }
        }
        let mut nll_sum = 0.0;
        let mut r = vec![0.0; m_len];
        let mut grad_b0 = 0.0;
        for k in 0..m_len {
            nll_sum += gbt::aft_interval_nll(eta[k], fit_value[k], fit_censor[k], sigma);
            let gi = gbt::aft_interval_grad_hess(eta[k], fit_value[k], fit_censor[k], sigma).0;
            let rk = gi * inv_m;
            r[k] = rk;
            grad_b0 += rk;
        }
        let obj = nll_sum * inv_m + 0.5 * lambda * reg;
        let mut grad = vec![0.0; d_len];
        grad[0] = grad_b0;
        for j in 0..p {
            let mut sum_pos = 0.0;
            for &k in &carriers_local[j] {
                sum_pos += r[k];
            }
            grad[1 + j] = (sum_pos - means[j] * grad_b0) * inv_stds[j] + lambda * w[j];
        }
        (obj, grad)
    };

    let (mut f_val, mut g) = eval_obj_grad(&theta);
    let mut hist: VecDeque<(Vec<f64>, Vec<f64>, f64)> = VecDeque::with_capacity(LBFGS_HISTORY);
    let mut iterations = 0usize;

    let line_search =
        |theta: &[f64], f_val: f64, d: &[f64], dg: f64| -> Option<(Vec<f64>, f64, Vec<f64>)> {
            let mut step = 1.0;
            let mut theta_try = vec![0.0; d_len];
            for _ in 0..ARMIJO_MAX_STEPS {
                for i in 0..d_len {
                    theta_try[i] = theta[i] + step * d[i];
                }
                let (f_try, g_try) = eval_obj_grad(&theta_try);
                if f_try.is_finite()
                    && g_try.iter().all(|v| v.is_finite())
                    && f_try <= f_val + ARMIJO_C1 * step * dg
                {
                    return Some((theta_try, f_try, g_try));
                }
                step *= ARMIJO_BETA;
            }
            None
        };

    for iter in 0..LBFGS_MAX_ITERS {
        let g_inf = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if g_inf <= LBFGS_GRAD_INF_TOL {
            break;
        }

        let mut used_lbfgs = !hist.is_empty();
        let mut d: Vec<f64> = if hist.is_empty() {
            g.iter().map(|&gi| -gi).collect()
        } else {
            let mut q = g.clone();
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
            r.into_iter().map(|ri| -ri).collect()
        };

        let mut dg = dot(&d, &g);
        if !dg.is_finite() || dg >= 0.0 {
            for i in 0..d_len {
                d[i] = -g[i];
            }
            hist.clear();
            used_lbfgs = false;
            dg = dot(&d, &g);
        }
        if !dg.is_finite() || dg >= 0.0 {
            break;
        }

        let accepted = match line_search(&theta, f_val, &d, dg) {
            Some(next) => Some(next),
            None if used_lbfgs => {
                hist.clear();
                for i in 0..d_len {
                    d[i] = -g[i];
                }
                let dg_sd = dot(&d, &g);
                if dg_sd.is_finite() && dg_sd < 0.0 {
                    line_search(&theta, f_val, &d, dg_sd)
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

    assert!(
        theta.iter().all(|v| v.is_finite()),
        "linear AFT optimization produced non-finite parameter"
    );

    LinearAftModel {
        intercept: theta[0],
        features: kept_features,
        means,
        inv_stds,
        weights: theta[1..].to_vec(),
        sigma,
        lambda,
        iterations,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn matrix(rows: &[Vec<usize>], cols: usize) -> BitMatrix {
        let mut x = BitMatrix::with_cols(cols);
        for r in rows {
            x.push_row(Bits::from_indices(cols, r.iter().copied()).words());
        }
        x
    }

    #[test]
    fn linear_aft_gradient_matches_finite_differences_across_censors() {
        let n = 24;
        let x = matrix(
            &[
                (0..n).filter(|i| i % 2 == 0).collect(),
                (0..n).filter(|i| i % 3 == 0).collect(),
                (0..n).filter(|i| i % 5 == 0).collect(),
            ],
            n,
        );
        let value: Vec<f64> = (0..n).map(|i| (i % 7) as f64 - 2.0).collect();
        let censor: Vec<Censor> = (0..n)
            .map(|i| match i % 3 {
                0 => Censor::Exact,
                1 => Censor::AtMost,
                _ => Censor::Above,
            })
            .collect();
        let fit_mask = Bits::from_indices(n, 0..18);
        let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
        let m = fit_indices.len() as f64;
        let means: Vec<f64> = (0..3)
            .map(|f| bits::and_count(x.row(f), fit_mask.words()) as f64 / m)
            .collect();
        let inv_stds: Vec<f64> = means
            .iter()
            .map(|&mu| 1.0 / (mu * (1.0 - mu)).sqrt())
            .collect();

        let direct_obj = |theta: &[f64], sigma: f64, lambda: f64| -> f64 {
            let mut nll = 0.0;
            for &i in &fit_indices {
                let mut eta = theta[0];
                for j in 0..3 {
                    let xji = if bits::get(x.row(j), i) { 1.0 } else { 0.0 };
                    eta += theta[1 + j] * (xji - means[j]) * inv_stds[j];
                }
                nll += gbt::aft_interval_nll(eta, value[i], censor[i], sigma);
            }
            let pen: f64 = theta[1..].iter().map(|w| w * w).sum();
            nll / m + 0.5 * lambda * pen
        };

        let analytic_grad = |theta: &[f64], sigma: f64, lambda: f64| -> Vec<f64> {
            let mut grad = vec![0.0; 4];
            for &i in &fit_indices {
                let mut eta = theta[0];
                for j in 0..3 {
                    let xji = if bits::get(x.row(j), i) { 1.0 } else { 0.0 };
                    eta += theta[1 + j] * (xji - means[j]) * inv_stds[j];
                }
                let gi = gbt::aft_interval_grad_hess(eta, value[i], censor[i], sigma).0 / m;
                grad[0] += gi;
                for j in 0..3 {
                    let xji = if bits::get(x.row(j), i) { 1.0 } else { 0.0 };
                    grad[1 + j] += gi * (xji - means[j]) * inv_stds[j];
                }
            }
            for j in 0..3 {
                grad[1 + j] += lambda * theta[1 + j];
            }
            grad
        };

        let eps = 1e-6;
        for sigma in [0.5, 1.0, 1.5] {
            for lambda in [1e-3, 1.0, 10.0] {
                let theta = [0.35, -0.8, 1.25, 0.4];
                let grad = analytic_grad(&theta, sigma, lambda);
                for k in 0..4 {
                    let mut p = theta;
                    let mut q = theta;
                    p[k] += eps;
                    q[k] -= eps;
                    let fd = (direct_obj(&p, sigma, lambda) - direct_obj(&q, sigma, lambda))
                        / (2.0 * eps);
                    assert!(
                        (grad[k] - fd).abs() < 1e-6,
                        "sigma={sigma} lambda={lambda} k={k}: analytic={} fd={fd}",
                        grad[k]
                    );
                }

                // Fitted optimum must satisfy first-order stationarity.
                let model =
                    fit_linear_aft(&x, &value, &censor, &fit_mask, &[0, 1, 2], sigma, lambda);
                let mut opt_theta = vec![model.intercept];
                opt_theta.extend_from_slice(&model.weights);
                let g_opt = analytic_grad(&opt_theta, sigma, lambda);
                let g_inf = g_opt.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                assert!(
                    g_inf < 1e-7,
                    "sigma={sigma} lambda={lambda}: stationarity g_inf={g_inf}"
                );
            }
        }
    }

    #[test]
    fn linear_aft_recovers_additive_mic_and_shrinks_monotonically_with_lambda() {
        let n = 160;
        let mut rng = ChaCha8Rng::seed_from_u64(19);
        let f0: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.45)).collect();
        let f1: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.35)).collect();
        let f2: Vec<usize> = (0..n).filter(|_| rng.random_bool(0.5)).collect();
        let x = matrix(&[f0, f1, f2], n);
        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        for i in 0..n {
            let a = bits::get(x.row(0), i) as i32;
            let b = bits::get(x.row(1), i) as i32;
            let v = -2 + 2 * a + 3 * b;
            if v <= -2 {
                value[i] = -2.0;
                censor[i] = Censor::AtMost;
            } else if v >= 3 {
                value[i] = 2.0;
                censor[i] = Censor::Above;
            } else {
                value[i] = v as f64;
                censor[i] = Censor::Exact;
            }
        }
        let fit_mask = Bits::from_indices(n, 0..120);
        let low = fit_linear_aft(&x, &value, &censor, &fit_mask, &[0, 1, 2], 0.5, 1e-3);
        assert!(low.iterations > 0);
        // Feature 0 (+2) and feature 1 (+3) dominate noise feature 2 (~0).
        let eff0 = low.weights[0] * low.inv_stds[0];
        let eff1 = low.weights[1] * low.inv_stds[1];
        let eff2 = low.weights[2] * low.inv_stds[2];
        assert!(eff0 > 1.2, "eff0={eff0}");
        assert!(eff1 > 2.0, "eff1={eff1}");
        assert!(eff2.abs() < 0.5, "eff2={eff2}");

        let pred = low.predict(&x);
        assert!(pred.iter().all(|v| v.is_finite()));
        for i in 120..n {
            if censor[i] == Censor::Exact {
                assert!(
                    (pred[i] - value[i]).abs() < 1.0,
                    "sample {i}: pred={} true={}",
                    pred[i],
                    value[i]
                );
            }
        }

        // L2 norm of standardized weights shrinks monotonically with lambda.
        let mut prev_norm = f64::INFINITY;
        for &lambda in &AFT_LINEAR_LAMBDAS {
            let m = fit_linear_aft(&x, &value, &censor, &fit_mask, &[0, 1, 2], 1.0, lambda);
            let norm: f64 = m.weights.iter().map(|w| w * w).sum::<f64>().sqrt();
            assert!(
                norm < prev_norm,
                "lambda={lambda}: norm={norm} did not shrink below {prev_norm}"
            );
            prev_norm = norm;
        }
    }

    #[test]
    fn linear_aft_standardization_and_fit_ignore_val_and_test_columns() {
        let n = 80;
        let f0: Vec<usize> = (0..n).filter(|i| i % 2 == 0).collect();
        let f1: Vec<usize> = (0..n).filter(|i| i % 3 == 0).collect();
        // Constant 0 on fit_mask (0..50), active on val/test (50..80): must be dropped.
        let f_const_fit: Vec<usize> = (50..80).collect();
        let x_a = matrix(&[f0.clone(), f1.clone(), f_const_fit], n);

        // Mutate features and targets on val/test (50..80).
        let f0_b: Vec<usize> = f0.into_iter().filter(|&i| i < 50).collect();
        let f1_b: Vec<usize> = f1.into_iter().filter(|&i| i < 50).chain(50..80).collect();
        let x_b = matrix(&[f0_b, f1_b, vec![]], n);

        let value_a: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 2.0 } else { -1.0 })
            .collect();
        let censor_a = vec![Censor::Exact; n];
        let mut value_b = value_a.clone();
        let mut censor_b = censor_a.clone();
        for i in 50..n {
            value_b[i] = 99.0;
            censor_b[i] = Censor::Above;
        }

        let fit_mask = Bits::from_indices(n, 0..50);
        let ma = fit_linear_aft(&x_a, &value_a, &censor_a, &fit_mask, &[0, 1, 2], 1.0, 0.1);
        let mb = fit_linear_aft(&x_b, &value_b, &censor_b, &fit_mask, &[0, 1, 2], 1.0, 0.1);
        assert_eq!(ma.features, vec![0, 1]);
        assert_eq!(ma.features, mb.features);
        assert_eq!(ma.intercept.to_bits(), mb.intercept.to_bits());
        assert_eq!(ma.iterations, mb.iterations);
        for j in 0..2 {
            assert_eq!(ma.means[j].to_bits(), mb.means[j].to_bits());
            assert_eq!(ma.inv_stds[j].to_bits(), mb.inv_stds[j].to_bits());
            assert_eq!(ma.weights[j].to_bits(), mb.weights[j].to_bits());
        }
    }

    #[test]
    fn linear_aft_handles_empty_constant_and_one_sided_folds_finitely() {
        let n = 40;
        let x = matrix(
            &[
                (0..n).filter(|i| i % 2 == 0).collect(),
                vec![],           // all 0
                (0..n).collect(), // all 1
            ],
            n,
        );
        let fit_mask = Bits::from_indices(n, 0..30);
        let exact_val: Vec<f64> = (0..n)
            .map(|i| if i % 2 == 0 { 2.0 } else { -1.0 })
            .collect();
        let exact_cen = vec![Censor::Exact; n];

        // 0 features.
        let m0 = fit_linear_aft(&x, &exact_val, &exact_cen, &fit_mask, &[], 1.0, 0.1);
        assert!(m0.features.is_empty() && m0.iterations == 0 && m0.intercept.is_finite());
        assert!(
            m0.predict(&x)
                .iter()
                .all(|v| v.to_bits() == m0.intercept.to_bits())
        );

        // Only constant features on fit_mask.
        let mc = fit_linear_aft(&x, &exact_val, &exact_cen, &fit_mask, &[1, 2], 1.0, 0.1);
        assert!(mc.features.is_empty() && mc.iterations == 0 && mc.intercept.is_finite());

        // Empty fit_mask.
        let empty = Bits::zeros(n);
        let me = fit_linear_aft(&x, &exact_val, &exact_cen, &empty, &[0], 1.0, 0.1);
        assert!(me.features.is_empty() && me.iterations == 0 && me.intercept.is_finite());

        // All-AtMost and all-Above one-sided folds must return finite constant models.
        for (vals, cens, expected) in [
            (vec![-2.0; n], vec![Censor::AtMost; n], -2.0),
            (vec![4.0; n], vec![Censor::Above; n], 5.0),
        ] {
            let m = fit_linear_aft(&x, &vals, &cens, &fit_mask, &[0, 1, 2], 1.0, 1e-3);
            assert!(m.features.is_empty());
            assert_eq!(m.iterations, 0);
            assert_eq!(m.intercept, expected);
            assert!(
                m.predict(&x)
                    .iter()
                    .all(|v| v.is_finite() && *v == expected)
            );
        }

        // Non-finite value on fit_mask panics even on a one-sided fold.
        let mut bad_vals = vec![-2.0; n];
        bad_vals[0] = f64::NAN;
        let bad_cens = vec![Censor::AtMost; n];
        assert!(
            std::panic::catch_unwind(|| {
                fit_linear_aft(&x, &bad_vals, &bad_cens, &fit_mask, &[0], 1.0, 0.1)
            })
            .is_err()
        );

        // Mismatched parameter lengths panic in predict.
        let bad_model = LinearAftModel {
            intercept: 0.0,
            features: vec![0, 1],
            means: vec![0.5],
            inv_stds: vec![2.0, 2.0],
            weights: vec![0.1, 0.2],
            sigma: 1.0,
            lambda: 0.1,
            iterations: 1,
        };
        assert!(std::panic::catch_unwind(|| bad_model.predict(&x)).is_err());
    }

    /// A feature every fit genome carries is dropped, also when the mean
    /// count * (1/m) rounds below 1, as it does at m = 49; kept, its inverse
    /// standard deviation would be near 1e8. Made-up values: 60 genomes,
    /// the first 49 fit.
    #[test]
    fn linear_aft_drops_a_feature_every_fit_genome_carries() {
        let n = 60;
        let x = matrix(
            &[(0..49).collect(), (0..n).filter(|i| i % 2 == 0).collect()],
            n,
        );
        let value: Vec<f64> = (0..n).map(|i| (i % 4) as f64).collect();
        let censor = vec![Censor::Exact; n];
        let fit_mask = Bits::from_indices(n, 0..49);
        let model = fit_linear_aft(&x, &value, &censor, &fit_mask, &[0, 1], 1.0, 1.0);
        assert_eq!(model.features, vec![1]);
    }

    /// The iteration count of one fit holds, so a change to the step rule
    /// shows: dropping the Armijo decrease term, accepting any finite step
    /// or backtracking by another factor each changes it. Made-up values:
    /// 20 genomes, the first 19 fit; MIC 0, but at most -3 on genomes 0, 8
    /// and 18, above 4 on 10, 14 and 16, and 1 on genome 3. Each of the 5
    /// features marks some of those 7 genomes.
    #[test]
    fn linear_aft_iteration_count_holds_on_a_made_up_set() {
        let n = 20;
        let x = matrix(&[vec![3], vec![14], vec![0], vec![10, 16], vec![8, 18]], n);
        let mut value = vec![0.0; n];
        let mut censor = vec![Censor::Exact; n];
        for i in [0, 8, 18] {
            value[i] = -3.0;
            censor[i] = Censor::AtMost;
        }
        for i in [10, 14, 16] {
            value[i] = 4.0;
            censor[i] = Censor::Above;
        }
        value[3] = 1.0;
        let fit_mask = Bits::from_indices(n, 0..19);
        let model = fit_linear_aft(&x, &value, &censor, &fit_mask, &[0, 1, 2, 3, 4], 1.0, 0.1);
        assert_eq!(model.iterations, 11);
    }
}
