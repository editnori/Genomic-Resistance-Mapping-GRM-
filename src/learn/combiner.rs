//! Fold-safe ensemble combiners for GRM binary resistance learners.
//!
//! Provides two leak-free meta-learners that fit strictly on outer-training
//! out-of-fold (OOF) probability predictions and predict on held-out folds:
//!
//! 1. [`SimplexCombiner`] — Projected-gradient (Spectral Projected Gradient /
//!    Barzilai-Borwein with Armijo backtracking) convex minimization of clipped
//!    mean log loss over the probability simplex `{w >= 0, sum(w) = 1}`, with
//!    an exact Frank-Wolfe duality gap certificate.
//! 2. [`StackedLogisticCombiner`] — L2-regularized stacked logistic regression
//!    solved via damped Newton-Raphson with Cholesky factorization and Armijo
//!    backtracking, with automatic detection and exclusion of constant,
//!    null-fit, or non-finite base-learner columns on the training fold, plus
//!    optional inner-fold L2 regularization selection (`fit_cv`).
//!
//! Neither combiner ever reads predictions, labels, or group assignments for
//! samples outside the supplied `train: &Bits` mask.

use super::elastic_net::cholesky_solve;
use super::gbt::sigmoid;
use super::{fold_masks, training_folds, validate_folds};
use crate::bits::Bits;
use serde::{Deserialize, Serialize};

/// Sample weighting scheme for combiner training and log-loss evaluation.
fn normalized_weights(
    y: &Bits,
    mask: &Bits,
    class_balanced: bool,
) -> (Vec<usize>, Vec<f64>, Vec<f64>) {
    let samples: Vec<usize> = mask.iter_ones().collect();
    let n = samples.len();
    if n == 0 {
        return (samples, vec![], vec![]);
    }
    let yv: Vec<f64> = samples
        .iter()
        .map(|&i| y.contains(i) as u8 as f64)
        .collect();
    let pos: f64 = yv.iter().sum();
    let neg = n as f64 - pos;
    let weights: Vec<f64> = if class_balanced && pos > 0.0 && neg > 0.0 {
        yv.iter()
            .map(|&t| if t == 1.0 { 0.5 / pos } else { 0.5 / neg })
            .collect()
    } else {
        vec![1.0 / n as f64; n]
    };
    (samples, yv, weights)
}

/// Clipped weighted mean log loss over `mask` (class-balanced or uniform).
pub fn clipped_log_loss(
    scores: &[f64],
    y: &Bits,
    mask: &Bits,
    eps: f64,
    class_balanced: bool,
) -> f64 {
    assert_eq!(scores.len(), y.len());
    assert_eq!(scores.len(), mask.len());
    let (samples, yv, weights) = normalized_weights(y, mask, class_balanced);
    if samples.is_empty() {
        return 0.0;
    }
    let eps = eps.clamp(1e-15, 0.25);
    samples
        .iter()
        .zip(&yv)
        .zip(&weights)
        .map(|((&i, &t), &w)| {
            let raw = if scores[i].is_finite() {
                scores[i]
            } else {
                0.5
            };
            let p = raw.clamp(eps, 1.0 - eps);
            let l = if t == 1.0 { -p.ln() } else { -(1.0 - p).ln() };
            w * l
        })
        .sum()
}

/// Exact Euclidean projection onto the probability simplex
/// `{w in R^d : w_i >= 0, sum_i w_i = 1}` (Duchi et al., ICML 2008).
pub fn project_simplex(v: &[f64]) -> Vec<f64> {
    let d = v.len();
    if d == 0 {
        return vec![];
    }
    let mut u = v.to_vec();
    u.sort_by(|a, b| b.total_cmp(a));
    let mut cssv = 0.0;
    let mut rho = 0usize;
    let mut theta = 0.0;
    for (j, &uj) in u.iter().enumerate() {
        cssv += uj;
        let t = (cssv - 1.0) / (j + 1) as f64;
        if uj - t > 0.0 {
            rho = j;
            theta = t;
        }
    }
    let _ = rho;
    let mut out: Vec<f64> = v.iter().map(|&vi| (vi - theta).max(0.0)).collect();
    let sum: f64 = out.iter().sum();
    if sum > 0.0 && sum.is_finite() {
        for x in &mut out {
            *x /= sum;
        }
    } else {
        out.fill(1.0 / d as f64);
    }
    out
}

/// Configuration for [`SimplexCombiner`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SimplexConfig {
    /// Probability clipping margin `p in [eps, 1 - eps]`.
    pub eps: f64,
    /// Use class-balanced sample weights matching GRM's learners.
    pub class_balanced: bool,
    /// When true, drop base learners whose OOF predictions are constant on
    /// `train` (provided at least one non-constant finite learner exists).
    pub drop_constant: bool,
    /// Maximum projected-gradient iterations.
    pub max_iters: usize,
    /// Stopping tolerance on the exact Frank-Wolfe duality gap.
    pub tol: f64,
}

impl Default for SimplexConfig {
    fn default() -> Self {
        Self {
            eps: 1e-6,
            class_balanced: true,
            drop_constant: false,
            max_iters: 500,
            tol: 1e-10,
        }
    }
}

/// Non-negative convex probability combiner (`sum(weights) == 1`).
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct SimplexCombiner {
    pub weights: Vec<f64>,
    pub active: Vec<bool>,
    pub eps: f64,
    pub train_loss: f64,
    pub frank_wolfe_gap: f64,
    pub iters: usize,
    pub converged: bool,
}

impl SimplexCombiner {
    /// Fits simplex weights strictly on `train` using Spectral Projected
    /// Gradient (Barzilai-Borwein + Armijo backtracking) to minimize clipped
    /// mean log loss.
    pub fn fit(oof_preds: &[Vec<f64>], y: &Bits, train: &Bits, cfg: &SimplexConfig) -> Self {
        let m = oof_preds.len();
        assert!(m > 0, "combiner requires at least one base learner");
        assert_eq!(y.len(), train.len());
        for (idx, p) in oof_preds.iter().enumerate() {
            assert_eq!(
                p.len(),
                y.len(),
                "learner {idx} prediction length {} != {}",
                p.len(),
                y.len()
            );
        }
        let eps = cfg.eps.clamp(1e-12, 0.25);
        let (samples, yv, sw) = normalized_weights(y, train, cfg.class_balanced);
        let n = samples.len();

        // Screen columns strictly on `train`: exclude columns with any
        // non-finite training entry; optionally exclude constant columns when
        // at least one non-constant finite column exists.
        let mut finite_col = vec![true; m];
        let mut non_constant = vec![false; m];
        let mut cols: Vec<Vec<f64>> = Vec::with_capacity(m);
        for k in 0..m {
            let mut c = Vec::with_capacity(n);
            let mut min_v = f64::INFINITY;
            let mut max_v = f64::NEG_INFINITY;
            for &i in &samples {
                let raw = oof_preds[k][i];
                if !raw.is_finite() {
                    finite_col[k] = false;
                    break;
                }
                let p = raw.clamp(eps, 1.0 - eps);
                min_v = min_v.min(p);
                max_v = max_v.max(p);
                c.push(p);
            }
            if finite_col[k] && (max_v - min_v) > 1e-12 {
                non_constant[k] = true;
            }
            cols.push(c);
        }

        let any_non_constant = non_constant.iter().any(|&b| b);
        let active: Vec<bool> = (0..m)
            .map(|k| finite_col[k] && (!cfg.drop_constant || !any_non_constant || non_constant[k]))
            .collect();
        let active_idx: Vec<usize> = (0..m).filter(|&k| active[k]).collect();

        // Degenerate fallback: no samples or no finite columns.
        if n == 0 || active_idx.is_empty() {
            let weights = vec![1.0 / m as f64; m];
            return Self {
                weights,
                active,
                eps,
                train_loss: 0.0,
                frank_wolfe_gap: 0.0,
                iters: 0,
                converged: true,
            };
        }

        let d = active_idx.len();
        if d == 1 {
            let mut weights = vec![0.0; m];
            weights[active_idx[0]] = 1.0;
            let loss = simplex_loss(&cols[active_idx[0]], &yv, &sw, eps);
            return Self {
                weights,
                active,
                eps,
                train_loss: loss,
                frank_wolfe_gap: 0.0,
                iters: 0,
                converged: true,
            };
        }

        let eval_loss_grad = |w_act: &[f64]| -> (f64, Vec<f64>) {
            let mut loss = 0.0;
            let mut grad = vec![0.0; d];
            for j in 0..n {
                let mut pj = 0.0;
                for (a, &k) in active_idx.iter().enumerate() {
                    pj += w_act[a] * cols[k][j];
                }
                let pj = pj.clamp(eps, 1.0 - eps);
                let tj = yv[j];
                let wj = sw[j];
                loss += wj
                    * if tj == 1.0 {
                        -pj.ln()
                    } else {
                        -(1.0 - pj).ln()
                    };
                let factor = wj * (pj - tj) / (pj * (1.0 - pj));
                for (a, &k) in active_idx.iter().enumerate() {
                    grad[a] += factor * cols[k][j];
                }
            }
            (loss, grad)
        };

        let mut w_act = vec![1.0 / d as f64; d];
        let (mut loss, mut grad) = eval_loss_grad(&w_act);
        let mut step_alpha = 1.0f64;
        let mut fw_gap = frank_wolfe_gap(&w_act, &grad);
        let mut iters = 0usize;

        while iters < cfg.max_iters && fw_gap > cfg.tol {
            iters += 1;
            // Projected gradient candidate: d_k = proj(w - alpha * grad) - w.
            let trial_u: Vec<f64> = w_act
                .iter()
                .zip(&grad)
                .map(|(&wi, &gi)| wi - step_alpha * gi)
                .collect();
            let proj = project_simplex(&trial_u);
            let dir: Vec<f64> = proj.iter().zip(&w_act).map(|(&pi, &wi)| pi - wi).collect();
            let dir_deriv: f64 = grad.iter().zip(&dir).map(|(&gi, &di)| gi * di).sum();

            if !(dir_deriv < 0.0 && dir_deriv.is_finite()) {
                break;
            }

            // Armijo backtracking along the feasible simplex segment w + t * dir.
            let mut t = 1.0f64;
            let mut accepted = false;
            let mut next_w = w_act.clone();
            let mut next_loss = loss;
            let mut next_grad = grad.clone();
            for _ in 0..40 {
                for a in 0..d {
                    next_w[a] = w_act[a] + t * dir[a];
                }
                let (cand_loss, cand_grad) = eval_loss_grad(&next_w);
                if cand_loss.is_finite() && cand_loss <= loss + 1e-4 * t * dir_deriv {
                    next_loss = cand_loss;
                    next_grad = cand_grad;
                    accepted = true;
                    break;
                }
                t *= 0.5;
            }
            if !accepted {
                break;
            }

            // Barzilai-Borwein spectral step size for the next iteration.
            let mut ss = 0.0;
            let mut sy = 0.0;
            for a in 0..d {
                let s = next_w[a] - w_act[a];
                let y_diff = next_grad[a] - grad[a];
                ss += s * s;
                sy += s * y_diff;
            }
            step_alpha = if sy > 1e-16 && ss > 0.0 {
                (ss / sy).clamp(1e-6, 1e6)
            } else {
                1.0
            };

            w_act = next_w;
            loss = next_loss;
            grad = next_grad;
            fw_gap = frank_wolfe_gap(&w_act, &grad);
        }

        let mut weights = vec![0.0; m];
        for (a, &k) in active_idx.iter().enumerate() {
            weights[k] = w_act[a];
        }
        Self {
            weights,
            active,
            eps,
            train_loss: loss,
            frank_wolfe_gap: fw_gap,
            iters,
            converged: fw_gap.is_finite() && fw_gap <= cfg.tol * 100.0,
        }
    }

    /// Predicts combined probabilities on any evaluation matrix `preds`
    /// (`preds.len() == self.weights.len()`).
    pub fn predict_proba(&self, preds: &[Vec<f64>]) -> Vec<f64> {
        assert_eq!(preds.len(), self.weights.len());
        let n = preds.first().map_or(0, Vec::len);
        for p in preds {
            assert_eq!(p.len(), n);
        }
        let mut out = vec![0.0; n];
        for i in 0..n {
            let mut acc = 0.0;
            for (k, &w) in self.weights.iter().enumerate() {
                if w == 0.0 {
                    continue;
                }
                let raw = preds[k][i];
                let p = if raw.is_finite() {
                    raw.clamp(self.eps, 1.0 - self.eps)
                } else {
                    0.5
                };
                acc += w * p;
            }
            out[i] = acc.clamp(self.eps, 1.0 - self.eps);
        }
        out
    }
}

fn simplex_loss(p_col: &[f64], yv: &[f64], sw: &[f64], eps: f64) -> f64 {
    p_col
        .iter()
        .zip(yv)
        .zip(sw)
        .map(|((&p, &t), &w)| {
            let pc = p.clamp(eps, 1.0 - eps);
            w * if t == 1.0 { -pc.ln() } else { -(1.0 - pc).ln() }
        })
        .sum()
}

fn frank_wolfe_gap(w: &[f64], grad: &[f64]) -> f64 {
    let dot: f64 = w.iter().zip(grad).map(|(&wi, &gi)| wi * gi).sum();
    let min_g = grad.iter().copied().fold(f64::INFINITY, f64::min);
    (dot - min_g).max(0.0)
}

/// Input feature transformation applied to base-learner probabilities prior to
/// training-fold standardization inside [`StackedLogisticCombiner`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum StackTransform {
    /// Clipped log-odds `ln(p / (1 - p))`, natural for logistic stacking.
    Logit,
    /// Clipped raw probabilities `p in [eps, 1 - eps]`.
    Probability,
}

impl StackTransform {
    #[inline]
    fn apply(self, raw: f64, eps: f64) -> f64 {
        let p = raw.clamp(eps, 1.0 - eps);
        match self {
            StackTransform::Logit => (p / (1.0 - p)).ln(),
            StackTransform::Probability => p,
        }
    }
}

/// Configuration for [`StackedLogisticCombiner`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StackConfig {
    /// L2 regularization strength used by `fit`.
    pub l2_lambda: f64,
    /// Candidate L2 lambdas evaluated by `fit_cv` (ties prefer larger lambda).
    pub lambda_grid: Vec<f64>,
    /// Inner folds for `fit_cv`, built strictly inside `train`.
    pub inner_folds: usize,
    /// Deterministic RNG seed for `fit_cv` inner folds.
    pub seed: u64,
    /// Clipping margin before applying `transform`.
    pub eps: f64,
    /// Use class-balanced sample weights matching GRM's learners.
    pub class_balanced: bool,
    /// Probability-to-feature transformation.
    pub transform: StackTransform,
    /// Maximum Newton-Raphson iterations.
    pub max_iters: usize,
    /// Convergence tolerance on `||grad||_inf`.
    pub tol: f64,
}

impl Default for StackConfig {
    fn default() -> Self {
        Self {
            l2_lambda: 1.0,
            lambda_grid: vec![100.0, 30.0, 10.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.001],
            inner_folds: 5,
            seed: 42,
            eps: 1e-4,
            class_balanced: true,
            transform: StackTransform::Logit,
            max_iters: 100,
            tol: 1e-10,
        }
    }
}

/// L2-regularized stacked logistic meta-learner with automatic constant /
/// null-fit column exclusion on the training fold.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct StackedLogisticCombiner {
    pub intercept: f64,
    /// Standardized logistic weight per base learner (`0.0` for inactive/dropped).
    pub coef: Vec<f64>,
    /// Training-fold mean per base learner (after `transform`).
    pub mean: Vec<f64>,
    /// Training-fold std per base learner (`1.0` for inactive/dropped).
    pub sd: Vec<f64>,
    /// `false` when a base learner was constant, null-fit, or non-finite on `train`.
    pub active: Vec<bool>,
    pub l2_lambda: f64,
    pub eps: f64,
    pub transform: StackTransform,
    pub grad_norm: f64,
    pub iters: usize,
    pub converged: bool,
}

impl StackedLogisticCombiner {
    /// Fits L2-regularized stacked logistic regression at `cfg.l2_lambda`
    /// strictly on `train`, solved via damped Newton-Raphson with Cholesky
    /// factorization and Armijo backtracking.
    pub fn fit(oof_preds: &[Vec<f64>], y: &Bits, train: &Bits, cfg: &StackConfig) -> Self {
        let m = oof_preds.len();
        assert!(m > 0, "combiner requires at least one base learner");
        assert_eq!(y.len(), train.len());
        assert!(
            cfg.l2_lambda.is_finite() && cfg.l2_lambda > 0.0,
            "l2_lambda must be finite and positive"
        );
        for (idx, p) in oof_preds.iter().enumerate() {
            assert_eq!(
                p.len(),
                y.len(),
                "learner {idx} prediction length {} != {}",
                p.len(),
                y.len()
            );
        }
        let eps = cfg.eps.clamp(1e-12, 0.25);
        let (samples, yv, sw) = normalized_weights(y, train, cfg.class_balanced);
        let n = samples.len();

        let pos_count = yv.iter().filter(|&&t| t == 1.0).count();
        let two_class = pos_count > 0 && pos_count < n;
        let fallback_intercept = if n == 0 || (cfg.class_balanced && two_class) {
            0.0
        } else {
            let prev = (pos_count as f64 / n as f64).clamp(eps, 1.0 - eps);
            (prev / (1.0 - prev)).ln()
        };

        // Screen columns strictly on `train`: transform, standardize, and drop
        // any constant / null-fit / non-finite column.
        let mut mean = vec![0.0; m];
        let mut sd = vec![1.0; m];
        let mut active = vec![false; m];
        let mut z_cols: Vec<Vec<f64>> = Vec::with_capacity(m);

        if n > 0 {
            for k in 0..m {
                let mut raw_z = Vec::with_capacity(n);
                let mut all_finite = true;
                for &i in &samples {
                    let v = oof_preds[k][i];
                    if !v.is_finite() {
                        all_finite = false;
                        break;
                    }
                    raw_z.push(cfg.transform.apply(v, eps));
                }
                if !all_finite {
                    z_cols.push(vec![]);
                    continue;
                }
                let mu = raw_z.iter().sum::<f64>() / n as f64;
                let var = raw_z.iter().map(|&v| (v - mu) * (v - mu)).sum::<f64>() / n as f64;
                let sigma = var.sqrt();
                if sigma > 1e-12 && sigma.is_finite() {
                    mean[k] = mu;
                    sd[k] = sigma;
                    active[k] = true;
                    let std_col: Vec<f64> = raw_z.into_iter().map(|v| (v - mu) / sigma).collect();
                    z_cols.push(std_col);
                } else {
                    mean[k] = mu;
                    z_cols.push(vec![]);
                }
            }
        }

        let active_idx: Vec<usize> = (0..m).filter(|&k| active[k]).collect();
        if !two_class || active_idx.is_empty() {
            return Self {
                intercept: fallback_intercept,
                coef: vec![0.0; m],
                mean,
                sd,
                active: vec![false; m],
                l2_lambda: cfg.l2_lambda,
                eps,
                transform: cfg.transform,
                grad_norm: 0.0,
                iters: 0,
                converged: true,
            };
        }

        let d = active_idx.len();
        let dim = d + 1;
        let lam = cfg.l2_lambda;

        // Parameter vector `theta = [intercept, w_0, ..., w_{d-1}]`.
        let mut theta = vec![0.0; dim];
        theta[0] = fallback_intercept;

        let eval_obj_grad = |th: &[f64]| -> (f64, Vec<f64>) {
            let mut loss = 0.0;
            let mut grad = vec![0.0; dim];
            for j in 0..n {
                let mut eta = th[0];
                for (a, &k) in active_idx.iter().enumerate() {
                    eta += th[1 + a] * z_cols[k][j];
                }
                let tj = yv[j];
                let wj = sw[j];
                let u = if tj == 1.0 { -eta } else { eta };
                loss += wj * (u.max(0.0) + (-u.abs()).exp().ln_1p());
                let r = wj * (sigmoid(eta) - tj);
                grad[0] += r;
                for (a, &k) in active_idx.iter().enumerate() {
                    grad[1 + a] += r * z_cols[k][j];
                }
            }
            for a in 0..d {
                let wa = th[1 + a];
                loss += 0.5 * lam * wa * wa;
                grad[1 + a] += lam * wa;
            }
            (loss, grad)
        };

        let (mut obj, mut grad) = eval_obj_grad(&theta);
        let mut grad_norm = grad.iter().map(|g| g.abs()).fold(0.0f64, f64::max);
        let mut iters = 0usize;

        while iters < cfg.max_iters && grad_norm > cfg.tol {
            iters += 1;
            // Exact Hessian H = X^T W X + diag(0, lam, ..., lam).
            let mut hess = vec![0.0; dim * dim];
            for j in 0..n {
                let mut eta = theta[0];
                for (a, &k) in active_idx.iter().enumerate() {
                    eta += theta[1 + a] * z_cols[k][j];
                }
                let pj = sigmoid(eta);
                let curv = sw[j] * (pj * (1.0 - pj)).max(1e-12);
                hess[0] += curv;
                for (a, &ka) in active_idx.iter().enumerate() {
                    let za = z_cols[ka][j];
                    let cz = curv * za;
                    hess[1 + a] += cz;
                    hess[(1 + a) * dim] += cz;
                    for (b, &kb) in active_idx[a..].iter().enumerate() {
                        let idx_b = a + b;
                        let val = cz * z_cols[kb][j];
                        hess[(1 + a) * dim + (1 + idx_b)] += val;
                        if idx_b != a {
                            hess[(1 + idx_b) * dim + (1 + a)] += val;
                        }
                    }
                }
            }
            hess[0] += 1e-12; // Guard against extreme numerical separation.
            for a in 0..d {
                hess[(1 + a) * dim + (1 + a)] += lam;
            }
            let neg_grad: Vec<f64> = grad.iter().map(|&g| -g).collect();
            let Some(step) = cholesky_solve(&hess, &neg_grad, dim) else {
                break;
            };
            let dir_deriv: f64 = grad.iter().zip(&step).map(|(&g, &s)| g * s).sum();
            if !(dir_deriv < 0.0 && dir_deriv.is_finite()) {
                break;
            }

            // Armijo backtracking line search.
            let mut t = 1.0f64;
            let mut accepted = false;
            let mut next_theta = theta.clone();
            let mut next_obj = obj;
            let mut next_grad = grad.clone();
            for _ in 0..40 {
                for idx in 0..dim {
                    next_theta[idx] = theta[idx] + t * step[idx];
                }
                let (cand_obj, cand_grad) = eval_obj_grad(&next_theta);
                if cand_obj.is_finite() && cand_obj <= obj + 1e-4 * t * dir_deriv {
                    next_obj = cand_obj;
                    next_grad = cand_grad;
                    accepted = true;
                    break;
                }
                t *= 0.5;
            }
            if !accepted {
                break;
            }
            theta = next_theta;
            obj = next_obj;
            grad = next_grad;
            grad_norm = grad.iter().map(|g| g.abs()).fold(0.0f64, f64::max);
        }

        let mut coef = vec![0.0; m];
        for (a, &k) in active_idx.iter().enumerate() {
            coef[k] = theta[1 + a];
        }
        let finite = theta.iter().all(|v| v.is_finite());
        Self {
            intercept: theta[0],
            coef,
            mean,
            sd,
            active,
            l2_lambda: lam,
            eps,
            transform: cfg.transform,
            grad_norm,
            iters,
            converged: finite && grad_norm.is_finite() && grad_norm <= cfg.tol * 100.0,
        }
    }

    /// Selects L2 regularization strength from `cfg.lambda_grid` via inner
    /// cross-validation strictly inside `train`, then refits on full `train`.
    pub fn fit_cv(
        oof_preds: &[Vec<f64>],
        y: &Bits,
        train: &Bits,
        groups: Option<&[u32]>,
        cfg: &StackConfig,
    ) -> Self {
        if cfg.lambda_grid.is_empty() || train.count() < 4 {
            return Self::fit(oof_preds, y, train, cfg);
        }
        // Build valid inner folds strictly inside `train`.
        let mut parts: Option<Vec<(Bits, Bits)>> = None;
        for try_k in (2..=cfg.inner_folds.max(2)).rev() {
            let inner = training_folds(y, train, groups, try_k, cfg.seed);
            if validate_folds(y, train, &inner, try_k).is_ok() {
                parts = Some(
                    fold_masks(&inner, try_k)
                        .into_iter()
                        .map(|(f, v)| (f.and(train), v.and(train)))
                        .collect(),
                );
                break;
            }
        }
        let Some(parts) = parts else {
            return Self::fit(oof_preds, y, train, cfg);
        };

        // Evaluate candidate lambdas in descending order so ties keep stronger
        // regularization (simpler / better-shrunk meta-learner).
        let mut lambdas = cfg.lambda_grid.clone();
        lambdas.sort_by(|a, b| b.total_cmp(a));
        lambdas.dedup();

        let mut best_lambda = cfg.l2_lambda;
        let mut best_loss = f64::INFINITY;
        for &lam in &lambdas {
            if !(lam.is_finite() && lam > 0.0) {
                continue;
            }
            let inner_cfg = StackConfig {
                l2_lambda: lam,
                ..cfg.clone()
            };
            let mut inner_oof = vec![0.5; y.len()];
            for (fit_m, val_m) in &parts {
                let model = Self::fit(oof_preds, y, fit_m, &inner_cfg);
                let pred = model.predict_proba(oof_preds);
                for i in val_m.iter_ones() {
                    inner_oof[i] = pred[i];
                }
            }
            let loss = clipped_log_loss(&inner_oof, y, train, 1e-6, cfg.class_balanced);
            if loss.is_finite() && loss < best_loss - 1e-12 {
                best_loss = loss;
                best_lambda = lam;
            }
        }

        let final_cfg = StackConfig {
            l2_lambda: best_lambda,
            ..cfg.clone()
        };
        Self::fit(oof_preds, y, train, &final_cfg)
    }

    /// Predicts combined probabilities on `preds`. Non-finite entries in an
    /// active column default to the training mean (zero standardized signal).
    pub fn predict_proba(&self, preds: &[Vec<f64>]) -> Vec<f64> {
        assert_eq!(preds.len(), self.coef.len());
        let n = preds.first().map_or(0, Vec::len);
        for p in preds {
            assert_eq!(p.len(), n);
        }
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mut eta = self.intercept;
            for (k, pred_col) in preds.iter().enumerate() {
                if !self.active[k] || self.coef[k] == 0.0 {
                    continue;
                }
                let raw = pred_col[i];
                if raw.is_finite() {
                    let z = self.transform.apply(raw, self.eps);
                    eta += self.coef[k] * ((z - self.mean[k]) / self.sd[k]);
                }
            }
            out.push(sigmoid(eta));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn synthetic_oof(seed: u64, n: usize) -> (Vec<Vec<f64>>, Bits, Vec<u32>) {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let y_vec: Vec<bool> = (0..n).map(|_| rng.random_bool(0.35)).collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| y_vec[i]));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 6).collect();

        // Learner 0: strong on even samples, noisy on odd samples (complementary mechanism A).
        let p0: Vec<f64> = (0..n)
            .map(|i| {
                let amp = if i % 2 == 0 { 2.4 } else { 0.4 };
                let noise = if i % 2 == 0 { 0.8 } else { 1.8 };
                let z = if y_vec[i] { amp } else { -amp } + rng.random_range(-noise..noise);
                sigmoid(z)
            })
            .collect();
        // Learner 1: strong on odd samples, noisy on even samples (complementary mechanism B).
        let p1: Vec<f64> = (0..n)
            .map(|i| {
                let amp = if i % 2 == 1 { 2.4 } else { 0.4 };
                let noise = if i % 2 == 1 { 0.8 } else { 1.8 };
                let z = if y_vec[i] { amp } else { -amp } + rng.random_range(-noise..noise);
                sigmoid(z)
            })
            .collect();
        // Learner 2: weak noisy learner.
        let p2: Vec<f64> = (0..n)
            .map(|i| {
                let z = if y_vec[i] { 0.3 } else { -0.3 } + rng.random_range(-2.0..2.0);
                sigmoid(z)
            })
            .collect();
        // Learner 3: uninformative coin-flip noise.
        let p3: Vec<f64> = (0..n).map(|_| rng.random_range(0.1..0.9)).collect();
        (vec![p0, p1, p2, p3], y, groups)
    }

    #[test]
    fn simplex_projection_is_exact_and_non_negative() {
        for v in [
            vec![0.2, 0.3, 0.5],
            vec![10.0, -5.0, 0.0, 2.0],
            vec![-1.0, -2.0, -3.0],
            vec![0.0, 0.0, 0.0, 0.0],
        ] {
            let p = project_simplex(&v);
            assert!(p.iter().all(|&x| x >= 0.0 && x.is_finite()));
            let s: f64 = p.iter().sum();
            assert!((s - 1.0).abs() < 1e-12, "sum = {s}");
        }
        // Known exact projection: [2.0, 0.0] -> [1.0, 0.0].
        let p = project_simplex(&[2.0, 0.0]);
        assert!((p[0] - 1.0).abs() < 1e-12 && p[1].abs() < 1e-12);
    }

    #[test]
    fn simplex_combiner_converges_and_beats_individual_learners() {
        let (oof, y, _) = synthetic_oof(11, 300);
        let train = Bits::from_indices(300, 0..200);
        let test = train.not();

        let comb = SimplexCombiner::fit(&oof, &y, &train, &SimplexConfig::default());
        assert!(comb.converged, "fw_gap = {}", comb.frank_wolfe_gap);
        assert!(comb.frank_wolfe_gap <= 1e-8);
        assert!(comb.weights.iter().all(|&w| w >= 0.0));
        assert!((comb.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        // Strong complementary learners 0 & 1 should dominate noise learner 3.
        assert!(comb.weights[0] + comb.weights[1] > 0.85);
        assert!(comb.weights[3] < 0.05);

        let pred = comb.predict_proba(&oof);
        let ens_loss = clipped_log_loss(&pred, &y, &test, 1e-6, true);
        let best_single = oof
            .iter()
            .map(|p| clipped_log_loss(p, &y, &test, 1e-6, true))
            .fold(f64::INFINITY, f64::min);
        assert!(
            ens_loss < best_single,
            "ensemble test loss {ens_loss} should beat best single {best_single}"
        );
    }

    #[test]
    fn stacked_logistic_newton_converges_to_exact_stationarity() {
        let (oof, y, groups) = synthetic_oof(22, 300);
        let train = Bits::from_indices(300, 0..200);
        let test = train.not();

        let cfg = StackConfig {
            l2_lambda: 0.1,
            ..Default::default()
        };
        let model = StackedLogisticCombiner::fit(&oof, &y, &train, &cfg);
        assert!(model.converged, "grad_norm = {}", model.grad_norm);
        assert!(model.grad_norm <= 1e-9);
        assert!(model.active.iter().all(|&a| a));
        assert!(model.coef[0] > 0.5 && model.coef[1] > 0.5);

        let cv_model = StackedLogisticCombiner::fit_cv(&oof, &y, &train, Some(&groups), &cfg);
        assert!(cv_model.converged);
        let pred = cv_model.predict_proba(&oof);
        let ens_loss = clipped_log_loss(&pred, &y, &test, 1e-6, true);
        let best_single = oof
            .iter()
            .map(|p| clipped_log_loss(p, &y, &test, 1e-6, true))
            .fold(f64::INFINITY, f64::min);
        assert!(
            ens_loss < best_single,
            "stacked CV test loss {ens_loss} should beat best single {best_single}"
        );
    }

    /// Fold-leakage invariance: mutating outer test predictions, labels, and
    /// groups must leave both `SimplexCombiner` and `StackedLogisticCombiner`
    /// bit-for-bit identical.
    #[test]
    fn fold_leakage_invariance_is_bit_for_bit_exact() {
        let (oof, y, groups) = synthetic_oof(33, 240);
        let train = Bits::from_indices(240, (0..240).filter(|i| i % 5 != 0));

        let simplex_base = SimplexCombiner::fit(&oof, &y, &train, &SimplexConfig::default());
        let stack_base = StackedLogisticCombiner::fit_cv(
            &oof,
            &y,
            &train,
            Some(&groups),
            &StackConfig::default(),
        );

        let mut oof_mut = oof.clone();
        let mut y_mut = y.clone();
        let mut groups_mut = groups.clone();
        for i in 0..240 {
            if !train.contains(i) {
                for (m, col) in oof_mut.iter_mut().enumerate() {
                    col[i] = if m == 0 { f64::NAN } else { 1.0 - col[i] };
                }
                if y_mut.contains(i) {
                    y_mut.remove(i);
                } else {
                    y_mut.insert(i);
                }
                groups_mut[i] = 7777;
            }
        }

        let simplex_mut = SimplexCombiner::fit(&oof_mut, &y_mut, &train, &SimplexConfig::default());
        let stack_mut = StackedLogisticCombiner::fit_cv(
            &oof_mut,
            &y_mut,
            &train,
            Some(&groups_mut),
            &StackConfig::default(),
        );

        assert_eq!(simplex_base.weights.len(), simplex_mut.weights.len());
        for (&a, &b) in simplex_base.weights.iter().zip(&simplex_mut.weights) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        assert_eq!(
            stack_base.intercept.to_bits(),
            stack_mut.intercept.to_bits()
        );
        assert_eq!(
            stack_base.l2_lambda.to_bits(),
            stack_mut.l2_lambda.to_bits()
        );
        for (&a, &b) in stack_base.coef.iter().zip(&stack_mut.coef) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    /// Degenerate & null-fit fold handling:
    /// - Constant (null-fit prevalence) columns and NaN columns are excluded
    ///   automatically in `StackedLogisticCombiner` (weight = 0.0, active = false).
    /// - All-constant / all-null folds fall back cleanly to intercept-only
    ///   without NaNs or panics.
    /// - Single-class folds return finite predictions without panicking.
    #[test]
    fn degenerate_and_null_fit_columns_are_handled_gracefully() {
        let (mut oof, y, _) = synthetic_oof(44, 120);
        let train = Bits::from_indices(120, 0..90);
        // Replace learner 2 with a constant null-fit prevalence column and
        // learner 3 with NaNs.
        oof[2] = vec![0.35; 120];
        oof[3] = vec![f64::NAN; 120];

        let stack = StackedLogisticCombiner::fit(&oof, &y, &train, &StackConfig::default());
        assert!(stack.converged);
        assert_eq!(stack.active, vec![true, true, false, false]);
        assert_eq!(stack.coef[2], 0.0);
        assert_eq!(stack.coef[3], 0.0);
        let sp = stack.predict_proba(&oof);
        assert!(sp.iter().all(|v| v.is_finite() && *v > 0.0 && *v < 1.0));

        let simplex = SimplexCombiner::fit(
            &oof,
            &y,
            &train,
            &SimplexConfig {
                drop_constant: true,
                ..Default::default()
            },
        );
        assert!(simplex.converged);
        assert_eq!(simplex.active, vec![true, true, false, false]);
        assert_eq!(simplex.weights[2], 0.0);
        assert_eq!(simplex.weights[3], 0.0);
        assert!((simplex.weights[0] + simplex.weights[1] - 1.0).abs() < 1e-12);
        let mp = simplex.predict_proba(&oof);
        assert!(mp.iter().all(|v| v.is_finite() && *v > 0.0 && *v < 1.0));

        // All-constant (every base learner null-fit).
        let all_null = vec![vec![0.35; 120], vec![0.5; 120]];
        let stack_null =
            StackedLogisticCombiner::fit(&all_null, &y, &train, &StackConfig::default());
        assert!(stack_null.converged);
        assert_eq!(stack_null.active, vec![false, false]);
        assert_eq!(stack_null.coef, vec![0.0, 0.0]);
        assert!(
            stack_null
                .predict_proba(&all_null)
                .iter()
                .all(|v| v.is_finite())
        );

        let simplex_null = SimplexCombiner::fit(&all_null, &y, &train, &SimplexConfig::default());
        assert!(simplex_null.converged);
        assert!((simplex_null.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(
            simplex_null
                .predict_proba(&all_null)
                .iter()
                .all(|v| v.is_finite())
        );

        // Single-class fold.
        let y_one = Bits::ones(120);
        let stack_one = StackedLogisticCombiner::fit(&oof, &y_one, &train, &StackConfig::default());
        assert!(stack_one.converged);
        assert!(stack_one.predict_proba(&oof).iter().all(|v| v.is_finite()));
        let simplex_one = SimplexCombiner::fit(&oof, &y_one, &train, &SimplexConfig::default());
        assert!((simplex_one.weights.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(
            simplex_one
                .predict_proba(&oof)
                .iter()
                .all(|v| v.is_finite())
        );
    }
}
