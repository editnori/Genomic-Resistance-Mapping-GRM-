//! Heteroscedastic interval-censored Logistic-AFT linear model on binary
//! presence/absence features:
//!   Y* = mu(x) + exp(log_sigma(x)) * eps,  eps ~ Logistic(0, 1)
//!
//! Directly addresses the single-global-`sigma` limitation noted in
//! `src/learn/gbt.rs`: by modeling per-isolate log-scale `log_sigma(x)`
//! alongside location `mu(x)` with separate L2 penalties `(lambda_mu, lambda_sigma)`
//! tuned strictly on inner group-separated folds, interval probabilities rank
//! per-isolate breakpoint uncertainty for selective abstention.
//!
//! Strictly isolated from Revision 14 defaults (`EVALUATION_REVISION = 14`).

use super::gbt;
use crate::bits::{self, BitMatrix, Bits};
use crate::curate::Censor;
use std::collections::VecDeque;

/// Candidate L2 penalties for `mu(x)` and `log_sigma(x)` tuned strictly on inner
/// group-separated validation folds.
pub const HETERO_MU_LAMBDAS: [f64; 4] = [1e-2, 1e-1, 1.0, 10.0];
pub const HETERO_SIGMA_LAMBDAS: [f64; 5] = [2e-2, 1e-1, 5e-1, 2.0, 10.0];

const LOG_SIGMA_MIN: f64 = -1.6;
const LOG_SIGMA_MAX: f64 = 1.6;
const LBFGS_HISTORY: usize = 10;
const LBFGS_MAX_ITERS: usize = 250;
const LBFGS_GRAD_INF_TOL: f64 = 1e-7;
const ARMIJO_C1: f64 = 1e-4;
const ARMIJO_BETA: f64 = 0.5;
const ARMIJO_MAX_STEPS: usize = 60;

#[inline]
fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

/// Exact interval-censored Logistic-AFT NLL and analytic gradients
/// `(nll, d_nll / d_mu, d_nll / d_log_sigma)` for one observation.
///
/// Matches `gbt::aft_interval_nll` and `gbt::aft_interval_grad_hess` at fixed
/// `sigma = exp(log_sigma)` to machine precision.
pub fn hetero_aft_nll_and_grads(
    mu: f64,
    log_sigma: f64,
    value: f64,
    censor: Censor,
) -> (f64, f64, f64) {
    let ls = log_sigma.clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
    let sigma = ls.exp();
    let inv = 1.0 / sigma;
    match censor {
        Censor::AtMost => {
            let b = (value + 0.5 - mu) * inv;
            let nll = softplus(-b);
            let sb = sigmoid(-b);
            // db/dmu = -inv, db/dls = -b => d(-b)/dmu = inv, d(-b)/dls = b
            (nll, sb * inv, sb * b)
        }
        Censor::Above => {
            let a = (value + 0.5 - mu) * inv;
            let nll = softplus(a);
            let sa = sigmoid(a);
            // da/dmu = -inv, da/dls = -a
            (nll, -sa * inv, -sa * a)
        }
        Censor::Exact => {
            let a = (value - 0.5 - mu) * inv;
            let b = (value + 0.5 - mu) * inv;
            // nll = softplus(a) + softplus(-b) - ln(1 - exp(-inv))
            let em = (-inv).exp();
            let one_minus_em = -(-inv).exp_m1();
            let raw_nll = softplus(a) + softplus(-b) - one_minus_em.ln();
            let nll = if raw_nll < 0.0 { 0.0 } else { raw_nll };
            let sa = sigmoid(a);
            let sb = sigmoid(-b);
            let d_mu = (sb - sa) * inv;
            // d(-ln(1 - exp(-inv)))/d(ls) = -1 / (1 - exp(-inv)) * (-exp(-inv)) * (-inv)
            //   wait: d(inv)/d(ls) = -inv
            //   d(-inv)/d(ls) = +inv
            //   d(exp(-inv))/d(ls) = inv * exp(-inv)
            //   d(1 - exp(-inv))/d(ls) = -inv * exp(-inv)
            //   d(-ln(1 - exp(-inv)))/d(ls) = +inv * exp(-inv) / (1 - exp(-inv))
            let d_gap = (inv * em) / one_minus_em;
            let d_ls = -sa * a + sb * b + d_gap;
            (nll, d_mu, d_ls)
        }
    }
}

/// Fitted heteroscedastic interval-censored Logistic-AFT model.
#[derive(Clone, Debug, PartialEq)]
pub struct HeteroAftModel {
    pub intercept_mu: f64,
    pub intercept_log_sigma: f64,
    pub features: Vec<u32>,
    pub means: Vec<f64>,
    pub inv_stds: Vec<f64>,
    pub weights_mu: Vec<f64>,
    pub weights_log_sigma: Vec<f64>,
    pub lambda_mu: f64,
    pub lambda_sigma: f64,
    pub iterations: usize,
}

impl HeteroAftModel {
    /// Predicts `(mu, sigma)` for every sample column in `x`.
    pub fn predict_mu_sigma(&self, x: &BitMatrix) -> (Vec<f64>, Vec<f64>) {
        let p = self.features.len();
        assert_eq!(self.weights_mu.len(), p);
        assert_eq!(self.weights_log_sigma.len(), p);
        assert_eq!(self.means.len(), p);
        assert_eq!(self.inv_stds.len(), p);

        let mut off_mu = self.intercept_mu;
        let mut off_ls = self.intercept_log_sigma;
        for j in 0..p {
            let m_inv = self.means[j] * self.inv_stds[j];
            off_mu -= self.weights_mu[j] * m_inv;
            off_ls -= self.weights_log_sigma[j] * m_inv;
        }

        let mut mu = vec![off_mu; x.cols];
        let mut ls = vec![off_ls; x.cols];
        for j in 0..p {
            let f = self.features[j] as usize;
            let step_mu = self.weights_mu[j] * self.inv_stds[j];
            let step_ls = self.weights_log_sigma[j] * self.inv_stds[j];
            for (wi, &word) in x.row(f).iter().enumerate() {
                let mut bits_w = word;
                while bits_w != 0 {
                    let i = wi * 64 + bits_w.trailing_zeros() as usize;
                    if i < x.cols {
                        mu[i] += step_mu;
                        ls[i] += step_ls;
                    }
                    bits_w &= bits_w - 1;
                }
            }
        }
        let sigma: Vec<f64> = ls
            .into_iter()
            .map(|v| v.clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX).exp())
            .collect();
        (mu, sigma)
    }

    /// Probability `P(Y* > breakpoint_cut)` for each sample under the
    /// heteroscedastic Logistic-AFT distribution.
    pub fn predict_resistant_prob(&self, x: &BitMatrix, breakpoint_cut: f64) -> Vec<f64> {
        let (mu, sigma) = self.predict_mu_sigma(x);
        mu.iter()
            .zip(&sigma)
            .map(|(&m, &s)| sigmoid((m - breakpoint_cut) / s))
            .collect()
    }

    /// Per-isolate breakpoint crossing uncertainty `min(p_r, 1 - p_r) in [0, 0.5]`,
    /// directly usable as a selective-calling abstention score (higher = more uncertain).
    pub fn predict_breakpoint_uncertainty(&self, x: &BitMatrix, breakpoint_cut: f64) -> Vec<f64> {
        self.predict_resistant_prob(x, breakpoint_cut)
            .into_iter()
            .map(|p| p.min(1.0 - p))
            .collect()
    }

    /// Mean interval-censored NLL over `mask`.
    pub fn mean_nll(&self, x: &BitMatrix, value: &[f64], censor: &[Censor], mask: &Bits) -> f64 {
        let (mu, sigma) = self.predict_mu_sigma(x);
        let mut sum = 0.0;
        let mut count = 0usize;
        for i in mask.iter_ones() {
            sum += gbt::aft_interval_nll(mu[i], value[i], censor[i], sigma[i]);
            count += 1;
        }
        if count == 0 { 0.0 } else { sum / count as f64 }
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

/// Fits a heteroscedastic interval-censored Logistic-AFT model strictly on
/// `fit_mask` using deterministic L-BFGS with safeguarded Armijo backtracking.
///
/// Standardization statistics are computed strictly on `fit_mask`. When
/// `homoscedastic == true`, `weights_log_sigma` are held at zero (optimizing
/// only a single global `intercept_log_sigma` alongside `mu(x)`).
#[allow(clippy::too_many_arguments)]
pub fn fit_hetero_aft(
    x: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    fit_mask: &Bits,
    features: &[u32],
    lambda_mu: f64,
    lambda_sigma: f64,
    homoscedastic: bool,
) -> HeteroAftModel {
    assert!(lambda_mu.is_finite() && lambda_mu > 0.0);
    assert!(lambda_sigma.is_finite() && lambda_sigma > 0.0);
    assert_eq!(value.len(), x.cols);
    assert_eq!(censor.len(), x.cols);
    assert_eq!(fit_mask.len(), x.cols);

    let fit_indices: Vec<usize> = fit_mask.iter_ones().collect();
    let fit_value: Vec<f64> = fit_indices.iter().map(|&i| value[i]).collect();
    let fit_censor: Vec<Censor> = fit_indices.iter().map(|&i| censor[i]).collect();
    assert!(fit_value.iter().all(|v| v.is_finite()));

    let base_mu = gbt::aft_interval_base(value, censor, 1.0, fit_mask);
    let has_lower = fit_censor
        .iter()
        .any(|&c| matches!(c, Censor::Exact | Censor::Above));
    let has_upper = fit_censor
        .iter()
        .any(|&c| matches!(c, Censor::Exact | Censor::AtMost));
    if fit_indices.is_empty() || !has_lower || !has_upper {
        return HeteroAftModel {
            intercept_mu: base_mu,
            intercept_log_sigma: 0.0,
            features: Vec::new(),
            means: Vec::new(),
            inv_stds: Vec::new(),
            weights_mu: Vec::new(),
            weights_log_sigma: Vec::new(),
            lambda_mu,
            lambda_sigma,
            iterations: 0,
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
    // Parameter vector layout:
    //   [0] = intercept_mu
    //   [1] = intercept_log_sigma
    //   [2 .. 2 + p] = weights_mu
    //   [2 + p .. 2 + 2*p] = weights_log_sigma (omitted when homoscedastic)
    let d_len = if homoscedastic { 2 + p } else { 2 + 2 * p };
    let mut theta = vec![0.0; d_len];
    theta[0] = base_mu;
    theta[1] = 0.0;

    let eval_obj_grad = |params: &[f64]| -> (f64, Vec<f64>) {
        let b_mu = params[0];
        let b_ls = params[1].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
        let w_mu = &params[2..2 + p];
        let w_ls: &[f64] = if homoscedastic {
            &[]
        } else {
            &params[2 + p..2 + 2 * p]
        };

        let mut off_mu = b_mu;
        let mut off_ls = b_ls;
        let mut reg_mu = 0.0;
        let mut reg_ls = 0.0;
        for j in 0..p {
            let m_inv = means[j] * inv_stds[j];
            off_mu -= w_mu[j] * m_inv;
            reg_mu += w_mu[j] * w_mu[j];
            if !homoscedastic {
                off_ls -= w_ls[j] * m_inv;
                reg_ls += w_ls[j] * w_ls[j];
            }
        }

        let mut mu_v = vec![off_mu; m_len];
        let mut ls_v = vec![off_ls; m_len];
        for j in 0..p {
            let step_mu = w_mu[j] * inv_stds[j];
            let step_ls = if homoscedastic {
                0.0
            } else {
                w_ls[j] * inv_stds[j]
            };
            for &k in &carriers_local[j] {
                mu_v[k] += step_mu;
                if !homoscedastic {
                    ls_v[k] += step_ls;
                }
            }
        }

        let mut nll_sum = 0.0;
        let mut r_mu = vec![0.0; m_len];
        let mut r_ls = vec![0.0; m_len];
        let mut g_b_mu = 0.0;
        let mut g_b_ls = 0.0;

        for k in 0..m_len {
            let clamped = ls_v[k].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
            let (nll_k, d_mu_k, d_ls_k) =
                hetero_aft_nll_and_grads(mu_v[k], clamped, fit_value[k], fit_censor[k]);
            nll_sum += nll_k;
            let gm = d_mu_k * inv_m;
            // Outside `[LOG_SIGMA_MIN, LOG_SIGMA_MAX]`, the clamped log-scale is
            // locally constant so its likelihood derivative is identically zero
            // regardless of `d_ls_k`'s sign. At an exact boundary, zero outward
            // descent directions while allowing inward recovery.
            let gl = if !(LOG_SIGMA_MIN..=LOG_SIGMA_MAX).contains(&ls_v[k])
                || (ls_v[k] == LOG_SIGMA_MIN && d_ls_k > 0.0)
                || (ls_v[k] == LOG_SIGMA_MAX && d_ls_k < 0.0)
            {
                0.0
            } else {
                d_ls_k * inv_m
            };
            r_mu[k] = gm;
            r_ls[k] = gl;
            g_b_mu += gm;
            g_b_ls += gl;
        }

        // Mild barrier on intercept_log_sigma to prevent runaway variance on tiny folds.
        let b_ls_pen = 1e-4 * b_ls * b_ls;
        let obj =
            nll_sum * inv_m + 0.5 * lambda_mu * reg_mu + 0.5 * lambda_sigma * reg_ls + b_ls_pen;
        let mut grad = vec![0.0; d_len];
        grad[0] = g_b_mu;
        grad[1] = g_b_ls + 2e-4 * b_ls;

        for j in 0..p {
            let mut sum_pos_mu = 0.0;
            let mut sum_pos_ls = 0.0;
            for &k in &carriers_local[j] {
                sum_pos_mu += r_mu[k];
                if !homoscedastic {
                    sum_pos_ls += r_ls[k];
                }
            }
            grad[2 + j] = (sum_pos_mu - means[j] * g_b_mu) * inv_stds[j] + lambda_mu * w_mu[j];
            if !homoscedastic {
                grad[2 + p + j] =
                    (sum_pos_ls - means[j] * g_b_ls) * inv_stds[j] + lambda_sigma * w_ls[j];
            }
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
                theta_try[1] = theta_try[1].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX);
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
        let g_inf = g.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
        if g_inf <= LBFGS_GRAD_INF_TOL {
            break;
        }
        let mut q = g.clone();
        let mut alphas = vec![0.0; hist.len()];
        for (idx, (s, y_vec, rho)) in hist.iter().enumerate().rev() {
            let a = rho * dot(s, &q);
            alphas[idx] = a;
            for i in 0..d_len {
                q[i] -= a * y_vec[i];
            }
        }
        let scale = if let Some((s, y_vec, _)) = hist.back() {
            let yy = dot(y_vec, y_vec);
            if yy > 1e-20 { dot(s, y_vec) / yy } else { 1.0 }
        } else {
            1.0
        };
        let mut dir: Vec<f64> = q.iter().map(|&v| -scale * v).collect();
        for (idx, (s, y_vec, rho)) in hist.iter().enumerate() {
            // `dir` tracks `-r = -H g`, so `b = rho * y^T (-r) = -beta` and
            // updating `r += (alpha - beta) * s` corresponds to
            // `dir -= (alpha + b) * s`.
            let b = rho * dot(y_vec, &dir);
            let coef = alphas[idx] + b;
            for i in 0..d_len {
                dir[i] -= coef * s[i];
            }
        }
        let mut dg = dot(&g, &dir);
        if !dg.is_finite() || dg >= 0.0 {
            hist.clear();
            dir = g.iter().map(|&v| -v).collect();
            dg = dot(&g, &dir);
            if !dg.is_finite() || dg >= 0.0 {
                break;
            }
        }

        let next = match line_search(&theta, f_val, &dir, dg) {
            Some(v) => Some(v),
            None => {
                hist.clear();
                let sd: Vec<f64> = g.iter().map(|&v| -v).collect();
                let sd_dg = dot(&g, &sd);
                if sd_dg.is_finite() && sd_dg < 0.0 {
                    line_search(&theta, f_val, &sd, sd_dg)
                } else {
                    None
                }
            }
        };
        let Some((theta_next, f_next, g_next)) = next else {
            break;
        };
        let s: Vec<f64> = (0..d_len).map(|i| theta_next[i] - theta[i]).collect();
        let y_vec: Vec<f64> = (0..d_len).map(|i| g_next[i] - g[i]).collect();
        let sy = dot(&s, &y_vec);
        if sy > 1e-12 * dot(&y_vec, &y_vec).sqrt() * dot(&s, &s).sqrt() {
            if hist.len() == LBFGS_HISTORY {
                hist.pop_front();
            }
            hist.push_back((s, y_vec, 1.0 / sy));
        }
        theta = theta_next;
        f_val = f_next;
        g = g_next;
        iterations = iter + 1;
    }

    let weights_mu = theta[2..2 + p].to_vec();
    let weights_log_sigma = if homoscedastic {
        vec![0.0; p]
    } else {
        theta[2 + p..2 + 2 * p].to_vec()
    };

    HeteroAftModel {
        intercept_mu: theta[0],
        intercept_log_sigma: theta[1].clamp(LOG_SIGMA_MIN, LOG_SIGMA_MAX),
        features: kept_features,
        means,
        inv_stds,
        weights_mu,
        weights_log_sigma,
        lambda_mu,
        lambda_sigma,
        iterations,
    }
}

/// Tunes `(lambda_mu, lambda_sigma)` strictly on `(inner_fit, inner_val)` by
/// validation interval-censored NLL (also evaluating the homoscedastic baseline
/// so heteroscedastic variance only activates when inner validation supports it),
/// then refits on `outer_train`.
///
/// Returns `(model, val_nll)` where `val_nll` is the held-out `inner_val` NLL
/// of the winning `(inner_fit)` candidate prior to the final `outer_train`
/// refit (or `f64::INFINITY` if no candidate yielded a finite validation NLL).
pub fn select_and_fit_hetero_aft(
    x: &BitMatrix,
    value: &[f64],
    censor: &[Censor],
    outer_train: &Bits,
    inner_fit: &Bits,
    inner_val: &Bits,
    features: &[u32],
) -> (HeteroAftModel, f64) {
    let mut best_nll = f64::INFINITY;
    let mut best_cfg = (HETERO_MU_LAMBDAS[1], HETERO_SIGMA_LAMBDAS[2], true);

    for &l_mu in &HETERO_MU_LAMBDAS {
        // Homoscedastic candidate
        let homo = fit_hetero_aft(x, value, censor, inner_fit, features, l_mu, 1.0, true);
        let nll_h = homo.mean_nll(x, value, censor, inner_val);
        if nll_h.is_finite() && nll_h < best_nll {
            best_nll = nll_h;
            best_cfg = (l_mu, 1.0, true);
        }
        // Heteroscedastic candidates
        for &l_sig in &HETERO_SIGMA_LAMBDAS {
            let het = fit_hetero_aft(x, value, censor, inner_fit, features, l_mu, l_sig, false);
            let nll_het = het.mean_nll(x, value, censor, inner_val);
            if nll_het.is_finite() && nll_het < best_nll {
                best_nll = nll_het;
                best_cfg = (l_mu, l_sig, false);
            }
        }
    }
    let model = fit_hetero_aft(
        x,
        value,
        censor,
        outer_train,
        features,
        best_cfg.0,
        best_cfg.1,
        best_cfg.2,
    );
    (model, best_nll)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::Rng;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn analytic_gradients_match_finite_differences_and_gbt_nll() {
        let eps = 1e-6;
        for &censor in &[Censor::Exact, Censor::AtMost, Censor::Above] {
            for &mu in &[-3.5_f64, 0.0, 2.25] {
                for &ls in &[-1.2_f64, 0.0, 0.9] {
                    for &val in &[-2.0_f64, 1.0, 4.0] {
                        let sigma = ls.exp();
                        let (nll, d_mu, d_ls) = hetero_aft_nll_and_grads(mu, ls, val, censor);
                        let gbt_nll = gbt::aft_interval_nll(mu, val, censor, sigma);
                        let (gbt_d_mu, _) = gbt::aft_interval_grad_hess(mu, val, censor, sigma);
                        assert!(
                            (nll - gbt_nll).abs() < 1e-12,
                            "NLL mismatch for {censor:?}: {nll} vs {gbt_nll}"
                        );
                        assert!(
                            (d_mu - gbt_d_mu).abs() < 1e-12,
                            "d_mu mismatch vs gbt for {censor:?}: {d_mu} vs {gbt_d_mu}"
                        );

                        let (nll_pm, _, _) = hetero_aft_nll_and_grads(mu + eps, ls, val, censor);
                        let (nll_mm, _, _) = hetero_aft_nll_and_grads(mu - eps, ls, val, censor);
                        let fd_mu = (nll_pm - nll_mm) / (2.0 * eps);
                        assert!(
                            (d_mu - fd_mu).abs() < 1e-7,
                            "FD d_mu mismatch for {censor:?}: analytic={d_mu}, fd={fd_mu}"
                        );

                        let (nll_ps, _, _) = hetero_aft_nll_and_grads(mu, ls + eps, val, censor);
                        let (nll_ms, _, _) = hetero_aft_nll_and_grads(mu, ls - eps, val, censor);
                        let fd_ls = (nll_ps - nll_ms) / (2.0 * eps);
                        assert!(
                            (d_ls - fd_ls).abs() < 1e-7,
                            "FD d_ls mismatch for {censor:?}: analytic={d_ls}, fd={fd_ls}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn fold_leakage_invariance_is_bit_exact() {
        let mut rng = ChaCha8Rng::seed_from_u64(20261226);
        let n = 120;
        let p = 8;
        let mut rows = vec![Bits::zeros(n); p];
        for row in &mut rows {
            for i in 0..n {
                if rng.random_bool(0.35) {
                    row.insert(i);
                }
            }
        }
        let mut x1 = BitMatrix::with_cols(n);
        let mut x2 = BitMatrix::with_cols(n);
        for row in &rows {
            x1.push_row(row.words());
            let mut r2 = row.clone();
            // Aggressively mutate held-out samples 90..120
            for i in 90..n {
                if r2.contains(i) {
                    r2.remove(i);
                } else {
                    r2.insert(i);
                }
            }
            x2.push_row(r2.words());
        }
        let mut val1 = vec![0.0; n];
        let mut cen1 = vec![Censor::Exact; n];
        for i in 0..n {
            let mu = if rows[0].contains(i) { 3.0 } else { -1.0 };
            let u: f64 = rng.random_range(0.02..0.98);
            let y = mu + (u / (1.0 - u)).ln();
            if y <= -2.5 {
                val1[i] = -2.0;
                cen1[i] = Censor::AtMost;
            } else if y >= 4.5 {
                val1[i] = 4.0;
                cen1[i] = Censor::Above;
            } else {
                val1[i] = y.round();
                cen1[i] = Censor::Exact;
            }
        }
        let mut val2 = val1.clone();
        let mut cen2 = cen1.clone();
        for i in 90..n {
            val2[i] = 99.0;
            cen2[i] = Censor::Above;
        }
        let train = Bits::from_indices(n, 0..90);
        let feats: Vec<u32> = (0..p as u32).collect();

        let m1 = fit_hetero_aft(&x1, &val1, &cen1, &train, &feats, 0.1, 0.1, false);
        let m2 = fit_hetero_aft(&x2, &val2, &cen2, &train, &feats, 0.1, 0.1, false);
        assert_eq!(
            m1, m2,
            "heteroscedastic AFT fit must be bit-for-bit invariant to outer test"
        );
    }

    #[test]
    fn heteroscedastic_aft_improves_nll_and_captures_variance_driver() {
        let mut rng = ChaCha8Rng::seed_from_u64(777);
        let n = 800;
        let p = 6;
        let mut rows = vec![Bits::zeros(n); p];
        for row in &mut rows {
            for i in 0..n {
                if rng.random_bool(0.4) {
                    row.insert(i);
                }
            }
        }
        let mut x = BitMatrix::with_cols(n);
        for row in &rows {
            x.push_row(row.words());
        }
        let mut values = vec![0.0; n];
        let mut censors = vec![Censor::Exact; n];
        for i in 0..n {
            // f0 drives mean MIC; f1 drives residual dispersion (low vs high noise)
            let true_mu = -1.0 + if rows[0].contains(i) { 4.0 } else { 0.0 };
            let true_sigma = if rows[1].contains(i) { 2.4 } else { 0.45 };
            let u: f64 = rng.random_range(1e-4..1.0 - 1e-4);
            let y_star = true_mu + true_sigma * (u / (1.0 - u)).ln();
            if y_star <= -3.5 {
                values[i] = -3.0;
                censors[i] = Censor::AtMost;
            } else if y_star >= 5.5 {
                values[i] = 5.0;
                censors[i] = Censor::Above;
            } else {
                values[i] = y_star.round();
                censors[i] = Censor::Exact;
            }
        }
        let outer_train = Bits::from_indices(n, 0..600);
        let inner_fit = Bits::from_indices(n, 0..480);
        let inner_val = Bits::from_indices(n, 480..600);
        let outer_test = Bits::from_indices(n, 600..n);
        let feats: Vec<u32> = (0..p as u32).collect();

        let homo = fit_hetero_aft(&x, &values, &censors, &outer_train, &feats, 0.05, 1.0, true);
        let (hetero, hetero_val_nll) = select_and_fit_hetero_aft(
            &x,
            &values,
            &censors,
            &outer_train,
            &inner_fit,
            &inner_val,
            &feats,
        );
        assert!(
            hetero_val_nll.is_finite() && hetero_val_nll > 0.0,
            "held-out selection val_nll must be finite and positive: {hetero_val_nll}"
        );
        let nll_homo = homo.mean_nll(&x, &values, &censors, &outer_test);
        let nll_hetero = hetero.mean_nll(&x, &values, &censors, &outer_test);
        assert!(
            nll_hetero + 0.05 < nll_homo,
            "heteroscedastic AFT should beat homoscedastic NLL: hetero={nll_hetero:.4} vs homo={nll_homo:.4}"
        );

        let (_, sig_pred) = hetero.predict_mu_sigma(&x);
        let mut high_sum = 0.0;
        let mut high_n = 0usize;
        let mut low_sum = 0.0;
        let mut low_n = 0usize;
        for i in outer_test.iter_ones() {
            if rows[1].contains(i) {
                high_sum += sig_pred[i];
                high_n += 1;
            } else {
                low_sum += sig_pred[i];
                low_n += 1;
            }
        }
        let mean_high = high_sum / high_n as f64;
        let mean_low = low_sum / low_n as f64;
        assert!(
            mean_high > mean_low * 2.0,
            "predicted sigma should separate high-dispersion ({mean_high:.3}) from low-dispersion ({mean_low:.3})"
        );
        let unc = hetero.predict_breakpoint_uncertainty(&x, 1.5);
        assert!(
            unc.iter()
                .all(|&u| u.is_finite() && (0.0..=0.5).contains(&u))
        );
    }
}
