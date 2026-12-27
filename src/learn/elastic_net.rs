//! Class-balanced Elastic Net logistic regression on binary presence features.
//!
//! Minimizes the class-balanced mean log loss plus the Elastic Net penalty on
//! training-fold-standardized features:
//!
//!   min_{b0, beta} (1/n) sum_j c_j log(1 + exp(-y_signed_j * eta_j))
//!                  + lambda * [ alpha * sum_k sd_k |beta_k|
//!                             + 0.5 * (1 - alpha) * sum_k sd_k^2 beta_k^2 ]
//!
//! where `alpha = l1_ratio in [0, 1]`, `sd_k = sqrt(p_k (1 - p_k)).max(1e-6)`
//! on the fitting samples, and `c_j` are the exact class-balancing weights used
//! across GRM's learners (`lasso`, `gbt`, `tree`).
//!
//! At `l1_ratio = 1.0`, the objective and KKT conditions match `learn::lasso`
//! identically. At `l1_ratio = 0.0`, the objective is strictly convex L2
//! (Ridge) logistic regression. For `0 < l1_ratio < 1`, the strictly convex L2
//! term induces the Elastic Net grouping effect, sharing weight across
//! correlated or identical causal markers rather than arbitrarily picking one.
//!
//! Optimization uses an IRLS (proximal Newton) outer loop with backtracking
//! line search on the exact penalized logistic objective. Each IRLS quadratic
//! subproblem is solved by active-set coordinate descent with an exact
//! Cholesky active-set polish step for strongly correlated features, verified
//! against the exact standardized KKT residual (`<= 1e-6`).
//!
//! All feature standardization, screening, inner-fold partitioning, and model
//! selection strictly read only samples inside the provided training mask.

use super::gbt::sigmoid;
use super::lasso::log_loss;
use super::{fold_masks, screen, training_folds, tuning_holdout, validate_folds};
use crate::bits::{BitMatrix, Bits};
use serde::{Deserialize, Serialize};

/// Outer IRLS and inner coordinate-descent guards. Neither is the stopping
/// rule: convergence requires the exact standardized KKT residual `<= KKT_TOL`.
const MAX_IRLS_STEPS: usize = 100;
const MAX_CD_SWEEPS: usize = 10_000;
const ACTIVE_POLISH_TRIGGER: usize = 40;
const ACTIVE_POLISH_MAX_DIM: usize = 256;

/// Standardized KKT residual tolerance for outer convergence (matches `lasso`).
pub const KKT_TOL: f64 = 1e-6;

/// Inner WLS subproblem KKT tolerance (1,000x tighter than `KKT_TOL`).
const INNER_TOL: f64 = 1e-9;

/// Lower bound on logistic curvature `p(1 - p)` in IRLS (matches `lasso`).
const WEIGHT_FLOOR: f64 = 1e-5;

/// Maximum step halvings in IRLS backtracking line search.
const HALVINGS: u32 = 30;

/// Minimum effective alpha used to anchor `lambda_max` when `l1_ratio` is near
/// or equal to zero (pure L2 has no finite lambda that zeros all weights).
const RIDGE_ALPHA_FLOOR: f64 = 0.01;

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ElasticNetModel {
    pub intercept: f64,
    /// Non-zero coefficients as `(feature_index, raw_weight)` sorted by
    /// candidate feature order.
    pub coef: Vec<(u32, f64)>,
    pub lambda: f64,
    pub l1_ratio: f64,
}

impl ElasticNetModel {
    /// Linear predictor `eta = intercept + X^T beta` for every sample in `x`.
    pub fn margin(&self, x: &BitMatrix) -> Vec<f64> {
        let mut eta = vec![self.intercept; x.cols];
        for &(f, w) in &self.coef {
            let row = x.row(f as usize);
            for (wi, &word) in row.iter().enumerate() {
                let mut word = word;
                while word != 0 {
                    eta[wi * 64 + word.trailing_zeros() as usize] += w;
                    word &= word - 1;
                }
            }
        }
        eta
    }

    /// Predicted resistant probabilities for every sample in `x`.
    pub fn predict_proba(&self, x: &BitMatrix) -> Vec<f64> {
        self.margin(x).into_iter().map(sigmoid).collect()
    }

    /// Number of non-zero feature weights.
    pub fn nonzero(&self) -> usize {
        self.coef.len()
    }
}

/// Convergence record for one `(lambda, l1_ratio)` fit.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Convergence {
    pub irls_steps: u32,
    pub inner_sweeps: u32,
    pub sweep_cap_hits: u32,
    pub kkt_residual: f64,
    pub converged: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ElasticNetFit {
    pub model: ElasticNetModel,
    pub convergence: Convergence,
}

/// Configuration for deterministic inner-fold `(lambda, l1_ratio)` selection.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ElasticNetConfig {
    /// Candidate L1 ratios in `[0.0, 1.0]`. Evaluated in order; ties prefer
    /// earlier entries and larger lambdas (more regularized models).
    pub l1_ratios: Vec<f64>,
    /// Number of log-spaced lambdas per `l1_ratio`.
    pub n_lambdas: usize,
    /// Ratio of smallest to largest lambda along each path.
    pub lambda_min_ratio: f64,
    /// Early-stopping cap on active non-zero features along L1-active paths.
    pub max_nonzero: usize,
    /// Number of inner CV folds built strictly inside the outer training fold.
    pub inner_folds: usize,
    /// Maximum chi-square-screened features per fit (screened inside each fit).
    pub screened_features: usize,
    /// Deterministic RNG seed for inner fold splits.
    pub seed: u64,
}

impl Default for ElasticNetConfig {
    fn default() -> Self {
        Self {
            l1_ratios: vec![0.1, 0.3, 0.5, 0.7, 0.9, 1.0],
            n_lambdas: 30,
            lambda_min_ratio: 1e-3,
            max_nonzero: 400,
            inner_folds: 3,
            screened_features: 4000,
            seed: 42,
        }
    }
}

/// Result of deterministic inner-fold `(lambda, l1_ratio)` selection + refit.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CvSelection {
    pub l1_ratio: f64,
    pub lambda: f64,
    pub inner_log_loss: f64,
    pub fit: ElasticNetFit,
    pub evaluated_pairs: usize,
}

struct Problem {
    /// Fitting-sample local indices (`0..samples.len()`) per candidate feature.
    /// Constant columns (0 or all fitting samples) are stored empty.
    columns: Vec<Vec<u32>>,
    features: Vec<u32>,
    sd: Vec<f64>,
    samples: Vec<usize>,
    y: Vec<f64>,
    class_weight: Vec<f64>,
}

impl Problem {
    fn new(x: &BitMatrix, y: &Bits, fit: &Bits, features: &[u32]) -> Self {
        assert_eq!(x.cols, y.len());
        assert_eq!(x.cols, fit.len());
        let samples: Vec<usize> = fit.iter_ones().collect();
        let mut local = vec![u32::MAX; x.cols];
        for (j, &i) in samples.iter().enumerate() {
            local[i] = j as u32;
        }
        let n = samples.len() as f64;
        let columns: Vec<Vec<u32>> = features
            .iter()
            .map(|&f| {
                let mut col = Vec::new();
                let row = x.row(f as usize);
                for (wi, (&r, &m)) in row.iter().zip(fit.words()).enumerate() {
                    let mut w = r & m;
                    while w != 0 {
                        col.push(local[wi * 64 + w.trailing_zeros() as usize]);
                        w &= w - 1;
                    }
                }
                // Constant features on the fitting fold have zero variance.
                if col.len() == samples.len() {
                    col.clear();
                }
                col
            })
            .collect();
        let sd: Vec<f64> = columns
            .iter()
            .map(|c| {
                if c.is_empty() {
                    1.0
                } else {
                    let p = c.len() as f64 / n;
                    (p * (1.0 - p)).sqrt().max(1e-6)
                }
            })
            .collect();
        let yv: Vec<f64> = samples
            .iter()
            .map(|&i| y.contains(i) as u8 as f64)
            .collect();
        let pos = yv.iter().sum::<f64>();
        let class_weight: Vec<f64> = yv
            .iter()
            .map(|&t| {
                if t == 1.0 {
                    n / (2.0 * pos.max(1.0))
                } else {
                    n / (2.0 * (n - pos).max(1.0))
                }
            })
            .collect();
        Problem {
            columns,
            features: features.to_vec(),
            sd,
            samples,
            y: yv,
            class_weight,
        }
    }

    /// Maximum standardized loss gradient magnitude at `beta = 0`, `b0 = 0`.
    fn max_null_gradient(&self) -> f64 {
        let n = self.samples.len() as f64;
        if n == 0.0 {
            return 0.0;
        }
        self.columns
            .iter()
            .zip(&self.sd)
            .filter(|(c, _)| !c.is_empty())
            .map(|(c, sd)| {
                let grad: f64 = c
                    .iter()
                    .map(|&j| self.class_weight[j as usize] * (self.y[j as usize] - 0.5))
                    .sum();
                grad.abs() / n / sd
            })
            .fold(0.0, f64::max)
    }

    /// Log-spaced descending lambda grid for a given `l1_ratio`.
    /// Matches `lasso.rs` exactly when `l1_ratio == 1.0` and `min_ratio == 1e-3`.
    fn lambda_grid(&self, l1_ratio: f64, n_lambdas: usize, min_ratio: f64) -> Vec<f64> {
        if n_lambdas == 0 {
            return vec![];
        }
        let gmax = self.max_null_gradient();
        if !(gmax > 0.0 && gmax.is_finite()) {
            return vec![];
        }
        let lmax = gmax / l1_ratio.max(RIDGE_ALPHA_FLOOR);
        (0..n_lambdas)
            .map(|k| lmax * min_ratio.powf(k as f64 / (n_lambdas - 1).max(1) as f64))
            .collect()
    }
}

fn has_both_classes(y: &Bits, fit: &Bits) -> bool {
    let pos = fit.and(y).count();
    pos > 0 && pos < fit.count()
}

fn validate_l1_ratio(l1_ratio: f64) {
    assert!(
        l1_ratio.is_finite() && (0.0..=1.0).contains(&l1_ratio),
        "l1_ratio must be finite and in [0.0, 1.0], got {l1_ratio}"
    );
}

/// Fits a warm-started Elastic Net path at `n_lambdas` descending lambdas.
pub fn fit_path(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    l1_ratio: f64,
    n_lambdas: usize,
    max_nonzero: usize,
) -> Vec<ElasticNetModel> {
    fit_path_with_status(x, y, fit, features, l1_ratio, n_lambdas, max_nonzero)
        .into_iter()
        .map(|f| f.model)
        .collect()
}

/// Fits a warm-started Elastic Net path, returning models with exact KKT
/// convergence diagnostics.
pub fn fit_path_with_status(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    l1_ratio: f64,
    n_lambdas: usize,
    max_nonzero: usize,
) -> Vec<ElasticNetFit> {
    fit_path_with_ratio(x, y, fit, features, l1_ratio, n_lambdas, 1e-3, max_nonzero)
}

#[allow(clippy::too_many_arguments)]
fn fit_path_with_ratio(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    l1_ratio: f64,
    n_lambdas: usize,
    lambda_min_ratio: f64,
    max_nonzero: usize,
) -> Vec<ElasticNetFit> {
    validate_l1_ratio(l1_ratio);
    assert!(
        lambda_min_ratio.is_finite() && lambda_min_ratio > 0.0 && lambda_min_ratio <= 1.0,
        "lambda_min_ratio must be in (0, 1], got {lambda_min_ratio}"
    );
    if n_lambdas == 0 || fit.count() == 0 || !has_both_classes(y, fit) {
        return vec![];
    }
    let prob = Problem::new(x, y, fit, features);
    let lambdas = prob.lambda_grid(l1_ratio, n_lambdas, lambda_min_ratio);
    if lambdas.is_empty() {
        return vec![];
    }
    solve_path(&prob, &lambdas, l1_ratio, max_nonzero)
}

/// Fits along an explicit sequence of positive `lambdas` with warm starts.
pub fn refit_path_with_status(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    l1_ratio: f64,
    lambdas: &[f64],
) -> Vec<ElasticNetFit> {
    validate_l1_ratio(l1_ratio);
    assert!(
        lambdas.iter().all(|v| v.is_finite() && *v > 0.0),
        "all lambdas must be finite and positive"
    );
    if lambdas.is_empty() || fit.count() == 0 || !has_both_classes(y, fit) {
        return vec![];
    }
    let prob = Problem::new(x, y, fit, features);
    solve_path(&prob, lambdas, l1_ratio, usize::MAX)
}

/// Fits a single `(lambda, l1_ratio)` Elastic Net model.
pub fn fit_single(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    lambda: f64,
    l1_ratio: f64,
) -> Option<ElasticNetFit> {
    refit_path_with_status(x, y, fit, features, l1_ratio, &[lambda])
        .into_iter()
        .next()
}

/// Computes the exact standardized KKT residual for an existing
/// `ElasticNetModel` evaluated on `fit` and `features`.
pub fn kkt_residual_for_model(
    x: &BitMatrix,
    y: &Bits,
    fit: &Bits,
    features: &[u32],
    model: &ElasticNetModel,
) -> f64 {
    let prob = Problem::new(x, y, fit, features);
    let mut beta = vec![0.0; features.len()];
    for &(feat, w) in &model.coef {
        if let Some(pos) = features.iter().position(|&f| f == feat) {
            beta[pos] = w;
        }
    }
    let mut eta = vec![0.0; prob.samples.len()];
    linear_predictor(&prob, model.intercept, &beta, &mut eta);
    kkt_residual(&prob, model.lambda, model.l1_ratio, &beta, &eta)
}

/// Deterministic inner-fold cross-validation over `(l1_ratio, lambda)` strictly
/// inside `train`, followed by refitting the selected pair on full `train`.
///
/// Guarantees zero leakage from any sample outside `train`: feature screening,
/// inner fold partitioning, standardization, lambda grid construction, and
/// validation loss scoring read only samples with `train.contains(i)`.
pub fn select_and_fit(
    x: &BitMatrix,
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    cfg: &ElasticNetConfig,
) -> Option<CvSelection> {
    assert_eq!(x.cols, y.len());
    assert_eq!(x.cols, train.len());
    assert!(!cfg.l1_ratios.is_empty(), "l1_ratios must be non-empty");
    for &a in &cfg.l1_ratios {
        validate_l1_ratio(a);
    }
    if train.count() < 2 || !has_both_classes(y, train) || cfg.n_lambdas == 0 {
        return None;
    }

    // Build leak-free inner partitions strictly inside `train`.
    let inner_parts = build_inner_partitions(y, train, groups, cfg.inner_folds, cfg.seed)?;

    // Screen outer-training features strictly on `train` for lambda grid scale
    // and final refit.
    let outer_feats = screen(x, y, train, cfg.screened_features);
    if outer_feats.is_empty() {
        return None;
    }
    let outer_prob = Problem::new(x, y, train, &outer_feats);
    if outer_prob.max_null_gradient() == 0.0 {
        return None;
    }

    // Pre-screen inside each inner training fold so inner fits have zero
    // cross-fold screening leakage too.
    let inner_screens: Vec<Vec<u32>> = inner_parts
        .iter()
        .map(|(fit_m, _)| screen(x, y, fit_m, cfg.screened_features))
        .collect();

    let mut best: Option<(f64, f64, usize, Vec<f64>)> = None;
    let mut evaluated_pairs = 0usize;

    for &l1_ratio in &cfg.l1_ratios {
        let lambdas = outer_prob.lambda_grid(l1_ratio, cfg.n_lambdas, cfg.lambda_min_ratio);
        if lambdas.is_empty() {
            continue;
        }
        let m = lambdas.len();
        // Per lambda index: pooled inner OOF scores and convergence status.
        let mut oof_scores = vec![vec![0.5; x.cols]; m];
        let mut all_converged = vec![true; m];
        let mut all_valid = vec![true; m];
        let mut val_covered = Bits::zeros(x.cols);

        for ((fit_m, val_m), feats) in inner_parts.iter().zip(&inner_screens) {
            val_covered = val_covered.or(val_m);
            let inner_prob = Problem::new(x, y, fit_m, feats);
            let max_nz = if l1_ratio == 0.0 {
                usize::MAX
            } else {
                cfg.max_nonzero
            };
            let path = solve_path(&inner_prob, &lambdas, l1_ratio, max_nz);
            for idx in 0..m {
                if let Some(fit) = path.get(idx) {
                    if !fit.convergence.converged {
                        all_converged[idx] = false;
                    }
                    let probs = fit.model.predict_proba(x);
                    for i in val_m.iter_ones() {
                        oof_scores[idx][i] = probs[i];
                    }
                } else {
                    all_valid[idx] = false;
                }
            }
        }

        // Prefer converged candidates; if none converged across every inner
        // fold, allow valid finite fits as fallback.
        let any_converged = (0..m).any(|i| all_valid[i] && all_converged[i]);
        for idx in 0..m {
            if !all_valid[idx] || (any_converged && !all_converged[idx]) {
                continue;
            }
            let loss = log_loss(&oof_scores[idx], y, &val_covered);
            if !loss.is_finite() {
                continue;
            }
            evaluated_pairs += 1;
            let better = match &best {
                None => true,
                Some((best_loss, _, _, _)) => loss < *best_loss - 1e-12,
            };
            if better {
                best = Some((loss, l1_ratio, idx, lambdas.clone()));
            }
        }
    }

    let (inner_log_loss, best_l1_ratio, best_idx, best_lambdas) = best?;
    let refit_path = solve_path(
        &outer_prob,
        &best_lambdas[..=best_idx],
        best_l1_ratio,
        usize::MAX,
    );
    let fit = refit_path.into_iter().last()?;
    Some(CvSelection {
        l1_ratio: best_l1_ratio,
        lambda: best_lambdas[best_idx],
        inner_log_loss,
        fit,
        evaluated_pairs,
    })
}

/// Builds valid inner `(fit_mask, val_mask)` partitions strictly inside
/// `train`. Tries `k` down to `2` via `training_folds`, falling back to a
/// single `tuning_holdout` split if small/clustered training sets cannot form
/// 2 balanced CV folds.
fn build_inner_partitions(
    y: &Bits,
    train: &Bits,
    groups: Option<&[u32]>,
    k: usize,
    seed: u64,
) -> Option<Vec<(Bits, Bits)>> {
    let max_k = k.max(2);
    for try_k in (2..=max_k).rev() {
        let folds = training_folds(y, train, groups, try_k, seed);
        if validate_folds(y, train, &folds, try_k).is_ok() {
            let parts = fold_masks(&folds, try_k)
                .into_iter()
                .map(|(f, v)| (f.and(train), v.and(train)))
                .collect();
            return Some(parts);
        }
    }
    // Single-holdout fallback (strictly inside `train`).
    if let Ok((f, v)) = tuning_holdout(train, y, groups, "group", 0.2, seed) {
        return Some(vec![(f, v)]);
    }
    if groups.is_some()
        && let Ok((f, v)) = tuning_holdout(train, y, None, "sample", 0.2, seed)
    {
        return Some(vec![(f, v)]);
    }
    None
}

fn solve_path(
    prob: &Problem,
    lambdas: &[f64],
    l1_ratio: f64,
    max_nonzero: usize,
) -> Vec<ElasticNetFit> {
    let two_class = prob.y.contains(&1.0) && prob.y.contains(&0.0);
    let p = prob.columns.len();
    let n = prob.samples.len();

    let mut beta = vec![0.0; p];
    let mut b0 = 0.0;
    let mut eta = vec![0.0; n];
    let mut path = Vec::with_capacity(lambdas.len());

    for &lambda in lambdas {
        let mut irls_steps = 0u32;
        let mut inner_sweeps = 0u32;
        let mut sweep_cap_hits = 0u32;
        let mut kkt = kkt_residual(prob, lambda, l1_ratio, &beta, &eta);

        while (kkt.is_nan() || kkt > KKT_TOL) && (irls_steps as usize) < MAX_IRLS_STEPS {
            irls_steps += 1;
            let (mut next_b0, mut next_beta) = (b0, beta.clone());
            let (solved, sweeps) =
                solve_wls(prob, lambda, l1_ratio, &eta, &mut next_b0, &mut next_beta);
            inner_sweeps = inner_sweeps.saturating_add(sweeps);
            if !solved {
                sweep_cap_hits += 1;
            }
            if !take_step(
                prob, lambda, l1_ratio, &mut b0, &mut beta, &mut eta, next_b0, &next_beta,
            ) {
                break;
            }
            kkt = kkt_residual(prob, lambda, l1_ratio, &beta, &eta);
        }

        let finite = b0.is_finite() && beta.iter().all(|b| b.is_finite());
        let converged = two_class && finite && kkt.is_finite() && kkt <= KKT_TOL;
        let coef: Vec<(u32, f64)> = beta
            .iter()
            .enumerate()
            .filter(|(_, b)| **b != 0.0)
            .map(|(k, b)| (prob.features[k], *b))
            .collect();
        let active = coef.len();
        path.push(ElasticNetFit {
            model: ElasticNetModel {
                intercept: b0,
                coef,
                lambda,
                l1_ratio,
            },
            convergence: Convergence {
                irls_steps,
                inner_sweeps,
                sweep_cap_hits,
                kkt_residual: kkt,
                converged,
            },
        });
        if active > max_nonzero {
            break;
        }
    }
    path
}

#[inline]
fn soft_threshold(v: f64, thresh: f64) -> f64 {
    if v > thresh {
        v - thresh
    } else if v < -thresh {
        v + thresh
    } else {
        0.0
    }
}

/// Exact standardized KKT residual of the penalized logistic objective at
/// `(beta, eta)`.
fn kkt_residual(prob: &Problem, lambda: f64, l1_ratio: f64, beta: &[f64], eta: &[f64]) -> f64 {
    let n = eta.len() as f64;
    let res: Vec<f64> = eta
        .iter()
        .zip(&prob.y)
        .zip(&prob.class_weight)
        .map(|((&e, &t), &cw)| cw * (sigmoid(e) - t) / n)
        .collect();
    let mut worst = res.iter().sum::<f64>().abs();
    if worst.is_nan() {
        return f64::NAN;
    }
    let l1_lam = lambda * l1_ratio;
    let l2_lam = lambda * (1.0 - l1_ratio);
    for (k, col) in prob.columns.iter().enumerate() {
        if col.is_empty() {
            continue;
        }
        let sd = prob.sd[k];
        let g_loss: f64 = col.iter().map(|&j| res[j as usize]).sum::<f64>() / sd;
        let b = beta[k];
        let v = if b != 0.0 {
            let g_smooth = g_loss + l2_lam * sd * b;
            (g_smooth + l1_lam * b.signum()).abs()
        } else {
            (g_loss.abs() - l1_lam).max(0.0)
        };
        if v.is_nan() {
            return f64::NAN;
        }
        worst = worst.max(v);
    }
    worst
}

/// Exact penalized class-balanced logistic objective.
fn objective(prob: &Problem, lambda: f64, l1_ratio: f64, beta: &[f64], eta: &[f64]) -> f64 {
    let loss: f64 = eta
        .iter()
        .zip(&prob.y)
        .zip(&prob.class_weight)
        .map(|((&e, &t), &cw)| {
            let z = if t == 1.0 { -e } else { e };
            cw * (z.max(0.0) + (-z.abs()).exp().ln_1p())
        })
        .sum();
    let l1_lam = lambda * l1_ratio;
    let l2_lam = lambda * (1.0 - l1_ratio);
    let mut pen = 0.0;
    for (k, (&b, &sd)) in beta.iter().zip(&prob.sd).enumerate() {
        if prob.columns[k].is_empty() || b == 0.0 {
            continue;
        }
        let sb = sd * b;
        pen += l1_lam * sb.abs() + 0.5 * l2_lam * sb * sb;
    }
    loss / eta.len() as f64 + pen
}

fn linear_predictor(prob: &Problem, b0: f64, beta: &[f64], eta: &mut [f64]) {
    eta.fill(b0);
    for (col, &b) in prob.columns.iter().zip(beta) {
        if b != 0.0 {
            for &j in col {
                eta[j as usize] += b;
            }
        }
    }
}

/// Backtracking line search along the IRLS direction, halving while the exact
/// penalized objective increases.
#[allow(clippy::too_many_arguments)]
fn take_step(
    prob: &Problem,
    lambda: f64,
    l1_ratio: f64,
    b0: &mut f64,
    beta: &mut Vec<f64>,
    eta: &mut Vec<f64>,
    next_b0: f64,
    next_beta: &[f64],
) -> bool {
    if next_b0 == *b0 && next_beta == beta.as_slice() {
        return false;
    }
    let current = objective(prob, lambda, l1_ratio, beta, eta);
    let slack = 1e-12 * current.abs().max(1.0);
    let (mut trial_b0, mut trial) = (next_b0, next_beta.to_vec());
    let mut trial_eta = vec![0.0; eta.len()];
    let mut t = 1.0;
    for _ in 0..=HALVINGS {
        linear_predictor(prob, trial_b0, &trial, &mut trial_eta);
        let val = objective(prob, lambda, l1_ratio, &trial, &trial_eta);
        if val.is_finite() && val <= current + slack {
            *b0 = trial_b0;
            *beta = trial;
            *eta = trial_eta;
            return true;
        }
        t *= 0.5;
        trial_b0 = *b0 + t * (next_b0 - *b0);
        for ((v, &a), &b) in trial.iter_mut().zip(beta.iter()).zip(next_beta) {
            *v = a + t * (b - a);
        }
    }
    false
}

/// Solves one IRLS weighted least-squares Elastic Net subproblem linearized at
/// `eta0`:
///
///   min_{b0, beta} sum_j r0_j (eta_j - eta0_j)
///                + 0.5 * sum_j w_j (eta_j - eta0_j)^2
///                + lambda * alpha * sum_k sd_k |beta_k|
///                + 0.5 * lambda * (1 - alpha) * sum_k sd_k^2 beta_k^2
///
/// Uses active-set coordinate descent with an exact Cholesky active-set polish
/// step for strongly correlated active columns. Returns `(converged, sweeps)`.
fn solve_wls(
    prob: &Problem,
    lambda: f64,
    l1_ratio: f64,
    eta0: &[f64],
    b0: &mut f64,
    beta: &mut [f64],
) -> (bool, u32) {
    let n = eta0.len();
    let nf = n as f64;
    let p = prob.columns.len();

    let mut w = Vec::with_capacity(n);
    let mut r0 = Vec::with_capacity(n);
    let mut sum_w = 0.0;
    for (j, &e0) in eta0.iter().enumerate() {
        let pj = sigmoid(e0);
        let vj = (pj * (1.0 - pj)).max(WEIGHT_FLOOR);
        let wj = prob.class_weight[j] * vj / nf;
        let rj = prob.class_weight[j] * (pj - prob.y[j]) / nf;
        w.push(wj);
        r0.push(rj);
        sum_w += wj;
    }
    if !(sum_w > 0.0 && sum_w.is_finite()) {
        return (false, 0);
    }

    let l1_lam = lambda * l1_ratio;
    let l2_lam = lambda * (1.0 - l1_ratio);

    // Precompute column curvatures `a_k = sum_{j in col[k]} w_j` and denominators.
    let mut col_w = vec![0.0; p];
    let mut denom = vec![0.0; p];
    let mut thresh = vec![0.0; p];
    for k in 0..p {
        if prob.columns[k].is_empty() {
            continue;
        }
        let ak: f64 = prob.columns[k].iter().map(|&j| w[j as usize]).sum();
        let sd = prob.sd[k];
        col_w[k] = ak;
        denom[k] = ak + l2_lam * sd * sd;
        thresh[k] = l1_lam * sd;
    }

    // `q[j] = -(r0[j] + w[j] * (eta_curr[j] - eta0[j]))`.
    // At initialization, `eta_curr == eta0` so `q[j] == -r0[j]` without any
    // division by `v_j`.
    let mut q: Vec<f64> = r0.iter().map(|&r| -r).collect();

    let mut in_active = vec![false; p];
    let mut active: Vec<usize> = Vec::new();
    for (k, &b) in beta.iter().enumerate() {
        if b != 0.0 && !prob.columns[k].is_empty() {
            in_active[k] = true;
            active.push(k);
        }
    }

    let mut sweeps = 0u32;
    let mut active_stagnant = 0usize;

    while (sweeps as usize) < MAX_CD_SWEEPS {
        // 1. Active-set coordinate descent sweeps.
        while (sweeps as usize) < MAX_CD_SWEEPS {
            sweeps += 1;
            active_stagnant += 1;

            // Update intercept.
            let q_sum: f64 = q.iter().sum();
            let db0 = q_sum / sum_w;
            if db0 != 0.0 {
                *b0 += db0;
                for (qj, &wj) in q.iter_mut().zip(&w) {
                    *qj -= wj * db0;
                }
            }

            // Update active coordinates.
            let mut active_viol = 0.0f64;
            for &k in &active {
                let col = &prob.columns[k];
                let old_b = beta[k];
                let q_col: f64 = col.iter().map(|&j| q[j as usize]).sum();
                let rhs = q_col + col_w[k] * old_b;
                let new_b = if denom[k] > 0.0 {
                    soft_threshold(rhs, thresh[k]) / denom[k]
                } else {
                    0.0
                };
                let db = new_b - old_b;
                if db != 0.0 {
                    beta[k] = new_b;
                    for &j in col {
                        let ji = j as usize;
                        q[ji] -= w[ji] * db;
                    }
                }
                let sd = prob.sd[k];
                let post_q = q_col - col_w[k] * db;
                let g_smooth = -post_q / sd + l2_lam * sd * new_b;
                let v = if new_b != 0.0 {
                    (g_smooth + l1_lam * new_b.signum()).abs()
                } else {
                    (g_smooth.abs() - l1_lam).max(0.0)
                };
                active_viol = active_viol.max(v);
            }
            let int_viol = q.iter().sum::<f64>().abs();
            active_viol = active_viol.max(int_viol);

            // Prune zeroed coordinates from the active set.
            active.retain(|&k| {
                if beta[k] == 0.0 {
                    in_active[k] = false;
                    false
                } else {
                    true
                }
            });

            if !active_viol.is_finite() {
                return (false, sweeps);
            }
            if active_viol <= INNER_TOL {
                active_stagnant = 0;
                break;
            }

            // Exact active-set Cholesky polish for strongly correlated active
            // blocks where cyclical coordinate descent converges slowly.
            if active_stagnant >= ACTIVE_POLISH_TRIGGER
                && !active.is_empty()
                && active.len() <= ACTIVE_POLISH_MAX_DIM
            {
                active_stagnant = 0;
                recompute_q(prob, &w, &r0, eta0, *b0, beta, &mut q);
                if polish_active_set(
                    prob, &w, &r0, eta0, l1_lam, l2_lam, &active, b0, beta, &mut q,
                ) {
                    active.retain(|&k| {
                        if beta[k] == 0.0 {
                            in_active[k] = false;
                            false
                        } else {
                            true
                        }
                    });
                }
            }
        }

        // Refresh `q` directly from `(b0, beta)` before full KKT check to remove
        // any accumulated floating-point drift from incremental updates.
        recompute_q(prob, &w, &r0, eta0, *b0, beta, &mut q);

        // 2. Full sweep over all non-constant coordinates to check/admit
        //    inactive violators.
        sweeps += 1;
        let mut entered = false;
        let mut max_viol = q.iter().sum::<f64>().abs();

        // Update intercept once before scanning all columns.
        let db0 = q.iter().sum::<f64>() / sum_w;
        if db0 != 0.0 {
            *b0 += db0;
            for (qj, &wj) in q.iter_mut().zip(&w) {
                *qj -= wj * db0;
            }
        }

        for k in 0..p {
            let col = &prob.columns[k];
            if col.is_empty() {
                continue;
            }
            let sd = prob.sd[k];
            let old_b = beta[k];
            let q_col: f64 = col.iter().map(|&j| q[j as usize]).sum();
            let g_smooth = -q_col / sd + l2_lam * sd * old_b;
            let v = if old_b != 0.0 {
                (g_smooth + l1_lam * old_b.signum()).abs()
            } else {
                (g_smooth.abs() - l1_lam).max(0.0)
            };
            if !v.is_finite() {
                return (false, sweeps);
            }
            max_viol = max_viol.max(v);
            if v > INNER_TOL {
                let rhs = q_col + col_w[k] * old_b;
                let new_b = if denom[k] > 0.0 {
                    soft_threshold(rhs, thresh[k]) / denom[k]
                } else {
                    0.0
                };
                let db = new_b - old_b;
                if db != 0.0 {
                    beta[k] = new_b;
                    for &j in col {
                        let ji = j as usize;
                        q[ji] -= w[ji] * db;
                    }
                    if new_b != 0.0 && !in_active[k] {
                        in_active[k] = true;
                        active.push(k);
                        entered = true;
                    }
                }
            }
        }

        if !entered && max_viol <= INNER_TOL {
            return (true, sweeps);
        }
        if !entered {
            // Re-evaluate exact WLS KKT after the full-sweep updates.
            let post_viol = wls_kkt_residual(prob, &q, beta, l1_lam, l2_lam);
            if post_viol.is_finite() && post_viol <= INNER_TOL {
                return (true, sweeps);
            }
        }
    }

    recompute_q(prob, &w, &r0, eta0, *b0, beta, &mut q);
    let final_viol = wls_kkt_residual(prob, &q, beta, l1_lam, l2_lam);
    (final_viol.is_finite() && final_viol <= INNER_TOL, sweeps)
}

fn recompute_q(
    prob: &Problem,
    w: &[f64],
    r0: &[f64],
    eta0: &[f64],
    b0: f64,
    beta: &[f64],
    q: &mut [f64],
) {
    let mut eta = vec![0.0; eta0.len()];
    linear_predictor(prob, b0, beta, &mut eta);
    for j in 0..eta0.len() {
        q[j] = -(r0[j] + w[j] * (eta[j] - eta0[j]));
    }
}

fn wls_kkt_residual(prob: &Problem, q: &[f64], beta: &[f64], l1_lam: f64, l2_lam: f64) -> f64 {
    let mut worst = q.iter().sum::<f64>().abs();
    if worst.is_nan() {
        return f64::NAN;
    }
    for (k, col) in prob.columns.iter().enumerate() {
        if col.is_empty() {
            continue;
        }
        let sd = prob.sd[k];
        let q_col: f64 = col.iter().map(|&j| q[j as usize]).sum();
        let b = beta[k];
        let g_smooth = -q_col / sd + l2_lam * sd * b;
        let v = if b != 0.0 {
            (g_smooth + l1_lam * b.signum()).abs()
        } else {
            (g_smooth.abs() - l1_lam).max(0.0)
        };
        if v.is_nan() {
            return f64::NAN;
        }
        worst = worst.max(v);
    }
    worst
}

#[allow(clippy::too_many_arguments)]
fn wls_objective(
    prob: &Problem,
    w: &[f64],
    r0: &[f64],
    eta0: &[f64],
    b0: f64,
    beta: &[f64],
    l1_lam: f64,
    l2_lam: f64,
) -> f64 {
    let mut eta = vec![0.0; eta0.len()];
    linear_predictor(prob, b0, beta, &mut eta);
    let mut quad = 0.0;
    for j in 0..eta0.len() {
        let d = eta[j] - eta0[j];
        quad += r0[j] * d + 0.5 * w[j] * d * d;
    }
    let mut pen = 0.0;
    for (k, (&b, &sd)) in beta.iter().zip(&prob.sd).enumerate() {
        if prob.columns[k].is_empty() || b == 0.0 {
            continue;
        }
        let sb = sd * b;
        pen += l1_lam * sb.abs() + 0.5 * l2_lam * sb * sb;
    }
    quad + pen
}

/// One exact sign-fixed Newton step on the active set via Cholesky factorization.
/// Accelerates convergence when active features are strongly correlated or identical.
#[allow(clippy::too_many_arguments)]
fn polish_active_set(
    prob: &Problem,
    w: &[f64],
    r0: &[f64],
    eta0: &[f64],
    l1_lam: f64,
    l2_lam: f64,
    active: &[usize],
    b0: &mut f64,
    beta: &mut [f64],
    q: &mut [f64],
) -> bool {
    let m = active.len();
    let dim = m + 1;
    let n = w.len();

    // Build dense weighted columns `rows[a]` = `w[j]` on active carriers for fast Gram products.
    let mut g = vec![0.0; dim * dim];
    let mut rhs = vec![0.0; dim];

    g[0] = w.iter().sum();
    rhs[0] = q.iter().sum();

    let mut dense = vec![vec![0.0; n]; m];
    for (a, &k) in active.iter().enumerate() {
        let col = &prob.columns[k];
        let sd = prob.sd[k];
        let b = beta[k];
        let mut sw = 0.0;
        let mut sq = 0.0;
        for &j in col {
            let ji = j as usize;
            dense[a][ji] = w[ji];
            sw += w[ji];
            sq += q[ji];
        }
        g[a + 1] = sw;
        g[(a + 1) * dim] = sw;
        rhs[a + 1] = sq - l2_lam * sd * sd * b - l1_lam * sd * b.signum();
    }

    for a in 0..m {
        let ka = active[a];
        let sda = prob.sd[ka];
        for b in a..m {
            let mut dot_ab = 0.0;
            for &j in &prob.columns[active[b]] {
                dot_ab += dense[a][j as usize];
            }
            if a == b {
                dot_ab += l2_lam * sda * sda;
            }
            g[(a + 1) * dim + (b + 1)] = dot_ab;
            g[(b + 1) * dim + (a + 1)] = dot_ab;
        }
    }

    let Some(delta) = cholesky_solve(&g, &rhs, dim) else {
        return false;
    };
    if !delta.iter().all(|v| v.is_finite()) {
        return false;
    }

    // Clamp step length to the first zero-crossing so fixed signs remain valid.
    let mut t = 1.0f64;
    for (a, &k) in active.iter().enumerate() {
        let bk = beta[k];
        let dk = delta[a + 1];
        if bk != 0.0 && bk * (bk + dk) <= 0.0 && dk != 0.0 {
            let cross = -bk / dk;
            if cross > 0.0 && cross < t {
                t = cross;
            }
        }
    }

    let before = wls_objective(prob, w, r0, eta0, *b0, beta, l1_lam, l2_lam);
    let mut trial_beta = beta.to_vec();
    let trial_b0 = *b0 + t * delta[0];
    for (a, &k) in active.iter().enumerate() {
        let bk = beta[k];
        let dk = delta[a + 1];
        let next = bk + t * dk;
        trial_beta[k] = if bk != 0.0 && (bk * next <= 0.0 || next.abs() <= 1e-15 * bk.abs()) {
            0.0
        } else {
            next
        };
    }
    let after = wls_objective(prob, w, r0, eta0, trial_b0, &trial_beta, l1_lam, l2_lam);
    if after.is_finite() && after <= before + 1e-13 * before.abs().max(1.0) {
        *b0 = trial_b0;
        beta.copy_from_slice(&trial_beta);
        recompute_q(prob, w, r0, eta0, *b0, beta, q);
        true
    } else {
        false
    }
}

/// Solves symmetric positive-definite `A x = b` via lower-triangular Cholesky
/// factorization. Returns `None` if `A` is not numerically positive definite.
pub(crate) fn cholesky_solve(a: &[f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i * n + j];
            for k in 0..j {
                sum -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if !(sum > 1e-14 && sum.is_finite()) {
                    return None;
                }
                l[i * n + j] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i * n + k] * y[k];
        }
        y[i] = sum / l[i * n + i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = y[i];
        for k in (i + 1)..n {
            sum -= l[k * n + i] * x[k];
        }
        x[i] = sum / l[i * n + i];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::learn::lasso;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn synthetic_cohort(seed: u64, n: usize, p_noise: usize) -> (BitMatrix, Bits, Vec<u32>) {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let y_vec: Vec<bool> = (0..n).map(|_| rng.random_bool(0.35)).collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| y_vec[i]));
        let groups: Vec<u32> = (0..n as u32).map(|i| i / 5).collect();
        let mut x = BitMatrix::with_cols(n);
        // Feature 0 & 1: correlated causal markers (~85% concordant with y).
        let base_causal: Vec<bool> = (0..n).map(|i| y_vec[i] != rng.random_bool(0.12)).collect();
        let corr_causal: Vec<bool> = (0..n)
            .map(|i| base_causal[i] != rng.random_bool(0.05))
            .collect();
        x.push_row(Bits::from_indices(n, (0..n).filter(|&i| base_causal[i])).words());
        x.push_row(Bits::from_indices(n, (0..n).filter(|&i| corr_causal[i])).words());
        // Feature 2: secondary independent causal marker.
        let sec_causal: Vec<bool> = (0..n).map(|i| y_vec[i] != rng.random_bool(0.25)).collect();
        x.push_row(Bits::from_indices(n, (0..n).filter(|&i| sec_causal[i])).words());
        // Noise features.
        for _ in 0..p_noise {
            let prev = rng.random_range(0.08..0.85);
            let row = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(prev)));
            x.push_row(row.words());
        }
        (x, y, groups)
    }

    /// Pure L1 limit (`l1_ratio = 1.0`) must match `learn::lasso` in objective,
    /// predictions, and exact KKT optimality.
    #[test]
    fn pure_l1_limit_matches_lasso_and_kkt() {
        let (x, y, _) = synthetic_cohort(101, 160, 20);
        let fit = Bits::from_indices(160, 0..120);
        let feats: Vec<u32> = (0..x.rows as u32).collect();

        let lasso_path = lasso::fit_path_with_status(&x, &y, &fit, &feats, 12, 100, &mut |_| {});
        let lambdas: Vec<f64> = lasso_path.iter().map(|f| f.model.lambda).collect();
        let enet_path = refit_path_with_status(&x, &y, &fit, &feats, 1.0, &lambdas);

        assert_eq!(lasso_path.len(), enet_path.len());
        for (lf, ef) in lasso_path.iter().zip(&enet_path) {
            assert!(lf.convergence.converged);
            assert!(
                ef.convergence.converged,
                "enet unconverged: {:?}",
                ef.convergence
            );
            assert!(
                ef.convergence.kkt_residual <= KKT_TOL,
                "kkt = {}",
                ef.convergence.kkt_residual
            );
            let recheck = kkt_residual_for_model(&x, &y, &fit, &feats, &ef.model);
            assert!(recheck <= KKT_TOL, "recheck kkt = {recheck}");

            // Predictions on all samples must agree tightly.
            let lp = lf.model.predict_proba(&x);
            let ep = ef.model.predict_proba(&x);
            let max_diff = lp
                .iter()
                .zip(&ep)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0f64, f64::max);
            assert!(
                max_diff < 1e-4,
                "lambda {}: max prob diff = {max_diff}",
                lf.model.lambda
            );
        }
    }

    /// Pure L2 limit (`l1_ratio = 0.0`) must satisfy the exact smooth Ridge
    /// stationarity gradient condition `||grad||_inf <= KKT_TOL` and keep
    /// dense shrunk weights.
    #[test]
    fn pure_l2_limit_converges_to_exact_ridge_stationarity() {
        let (x, y, _) = synthetic_cohort(202, 140, 15);
        let fit = Bits::from_indices(140, 0..100);
        let feats: Vec<u32> = (0..x.rows as u32).collect();

        let path = fit_path_with_status(&x, &y, &fit, &feats, 0.0, 10, usize::MAX);
        assert_eq!(path.len(), 10);
        for f in &path {
            assert!(
                f.convergence.converged,
                "ridge point unconverged: {:?}",
                f.convergence
            );
            assert!(f.convergence.kkt_residual <= KKT_TOL);
            let recheck = kkt_residual_for_model(&x, &y, &fit, &feats, &f.model);
            assert!(recheck <= KKT_TOL, "recheck = {recheck}");
            // Pure L2 assigns non-zero weights to correlated & active features.
            assert!(f.model.nonzero() >= 10);
        }
        // Check monotonicity of L2 norm as lambda decreases.
        let norms: Vec<f64> = path
            .iter()
            .map(|f| f.model.coef.iter().map(|(_, w)| w * w).sum::<f64>().sqrt())
            .collect();
        assert!(norms.last().unwrap() > norms.first().unwrap());
    }

    /// Correlated-feature recovery: with two identical (or near-identical)
    /// causal markers, pure L1 puts all weight on one marker while Elastic Net
    /// (`l1_ratio = 0.5`) shares positive non-zero weights equally across both.
    #[test]
    fn correlated_causal_markers_get_shared_weights_unlike_pure_l1() {
        let n = 160;
        let mut rng = ChaCha8Rng::seed_from_u64(303);
        let y_vec: Vec<bool> = (0..n).map(|i| i % 2 == 0).collect();
        let y = Bits::from_indices(n, (0..n).filter(|&i| y_vec[i]));
        let causal: Vec<bool> = (0..n).map(|i| y_vec[i] != rng.random_bool(0.1)).collect();
        let causal_bits = Bits::from_indices(n, (0..n).filter(|&i| causal[i]));
        let mut x = BitMatrix::with_cols(n);
        // Columns 0 and 1 are identical causal markers.
        x.push_row(causal_bits.words());
        x.push_row(causal_bits.words());
        // Column 2 is strongly correlated (~96% identical) to columns 0 & 1.
        let near_bits = Bits::from_indices(n, (0..n).filter(|&i| causal[i] != (i % 25 == 0)));
        x.push_row(near_bits.words());
        // Noise columns.
        for _ in 0..8 {
            let row = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(0.4)));
            x.push_row(row.words());
        }

        let fit = Bits::ones(n);
        let feats: Vec<u32> = (0..x.rows as u32).collect();

        // Pure L1 (`lasso`) collapses identical columns to feature 0 alone.
        let lasso_fit = lasso::refit_path_with_status(&x, &y, &fit, &feats, &[0.05], &mut |_| {})
            .pop()
            .unwrap();
        let l1_w0 = lasso_fit
            .model
            .coef
            .iter()
            .find(|&&(f, _)| f == 0)
            .map_or(0.0, |c| c.1);
        let l1_w1 = lasso_fit
            .model
            .coef
            .iter()
            .find(|&&(f, _)| f == 1)
            .map_or(0.0, |c| c.1);
        assert!(l1_w0 > 0.0);
        assert_eq!(l1_w1, 0.0, "pure L1 leaves duplicate marker at zero");

        // Elastic Net (`l1_ratio = 0.5`) shares equal positive weight across
        // identical markers 0 & 1 and positive weight on correlated marker 2.
        let enet_fit = fit_single(&x, &y, &fit, &feats, 0.05, 0.5).unwrap();
        assert!(enet_fit.convergence.converged);
        let w = |f: u32| {
            enet_fit
                .model
                .coef
                .iter()
                .find(|&&(id, _)| id == f)
                .map_or(0.0, |c| c.1)
        };
        assert!(w(0) > 0.1 && w(1) > 0.1 && w(2) > 0.05);
        assert!(
            (w(0) - w(1)).abs() < 1e-6,
            "identical markers must get equal weights: w0={}, w1={}",
            w(0),
            w(1)
        );
    }

    /// Fold-leakage invariance: mutating outer test labels, outer test feature
    /// bits, and outer test groups must leave `select_and_fit`'s fitted model
    /// bit-for-bit identical.
    #[test]
    fn fold_leakage_invariance_is_bit_for_bit_exact() {
        let (x, y, groups) = synthetic_cohort(404, 180, 25);
        let train = Bits::from_indices(180, (0..180).filter(|i| i % 5 != 0));
        let cfg = ElasticNetConfig {
            l1_ratios: vec![0.2, 0.5, 0.8, 1.0],
            n_lambdas: 10,
            inner_folds: 3,
            screened_features: 20,
            seed: 77,
            ..Default::default()
        };

        let base = select_and_fit(&x, &y, &train, Some(&groups), &cfg).unwrap();
        assert!(base.fit.convergence.converged);

        // Mutate every outer test sample's label, every feature bit, and group.
        let mut y_mut = y.clone();
        let mut groups_mut = groups.clone();
        let mut x_mut = BitMatrix::with_cols(x.cols);
        for f in 0..x.rows {
            let row = Bits::from_indices(
                x.cols,
                (0..x.cols).filter(|&i| {
                    if train.contains(i) {
                        x.get(f, i)
                    } else {
                        !x.get(f, i)
                    }
                }),
            );
            x_mut.push_row(row.words());
        }
        for (i, grp) in groups_mut.iter_mut().enumerate().take(x.cols) {
            if !train.contains(i) {
                if y_mut.contains(i) {
                    y_mut.remove(i);
                } else {
                    y_mut.insert(i);
                }
                *grp = 9999;
            }
        }

        let mutated = select_and_fit(&x_mut, &y_mut, &train, Some(&groups_mut), &cfg).unwrap();
        assert_eq!(base.l1_ratio.to_bits(), mutated.l1_ratio.to_bits());
        assert_eq!(base.lambda.to_bits(), mutated.lambda.to_bits());
        assert_eq!(
            base.inner_log_loss.to_bits(),
            mutated.inner_log_loss.to_bits()
        );
        assert_eq!(
            base.fit.model.intercept.to_bits(),
            mutated.fit.model.intercept.to_bits()
        );
        assert_eq!(base.fit.model.coef.len(), mutated.fit.model.coef.len());
        for (&(f1, w1), &(f2, w2)) in base.fit.model.coef.iter().zip(&mutated.fit.model.coef) {
            assert_eq!(f1, f2);
            assert_eq!(w1.to_bits(), w2.to_bits());
        }
    }

    /// One-class training fold cleanly returns empty / None without panicking
    /// or producing non-finite weights.
    #[test]
    fn one_class_and_constant_features_are_handled_safely() {
        let n = 40;
        let mut x = BitMatrix::with_cols(n);
        x.push_row(Bits::ones(n).words()); // all 1s
        x.push_row(Bits::zeros(n).words()); // all 0s
        let y_one = Bits::ones(n);
        let fit = Bits::ones(n);
        assert!(fit_path(&x, &y_one, &fit, &[0, 1], 0.5, 5, 10).is_empty());
        assert!(select_and_fit(&x, &y_one, &fit, None, &ElasticNetConfig::default()).is_none());

        // Two classes but only constant features -> empty path.
        let y_two = Bits::from_indices(n, 0..20);
        assert!(fit_path(&x, &y_two, &fit, &[0, 1], 0.5, 5, 10).is_empty());
        assert!(select_and_fit(&x, &y_two, &fit, None, &ElasticNetConfig::default()).is_none());
    }
}
