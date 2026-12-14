//! Burden and familiar-neighborhood discovery, with a silencing mixture.
//!
//! Four parts, each usable alone:
//!
//! * **Collapse (Block X, Block N).** `collapse_lof_units` turns rare
//!   truncation sites into one `any_lof` flag and one `count_lof` per unit,
//!   `collapse_aa_states` ORs synonymous DNA variants into one amino-acid
//!   state, and `copy_number_dosage` encodes copy number as
//!   `[present, present * log2(max(copy, 0.125))]`.
//! * **Unit scan.** `scan_units` tests every unit against a logistic null
//!   with one intercept per cluster: a saddlepoint score test on `any_lof`,
//!   a count burden, SKAT, SKAT-O over `SKAT_O_RHOS`, a variance-component
//!   test made orthogonal to the burden, and the amino-acid states. The
//!   omnibus p is the Bonferroni minimum of the LoF, orthogonal and
//!   amino-acid p-values. Units are declared step-down; the hypermutator
//!   guard stratifies on the hit count in the units not yet declared.
//! * **Familiar neighborhood.** `familiar_neighborhood_search` fits the
//!   catalog main effects, screens pairwise products of the familiar
//!   features at `alpha / pairs`, then sweeps the anonymous Block K columns
//!   at `alpha / columns`, all with one intercept per cluster.
//! * **Silencing mixture.** `fit_hierarchical_r` fits a global silencing
//!   rate and one rate per family; `SilencingModel::recalibrate_global_r`
//!   refits the global rate alone on target data; `silencing_report` applies
//!   the abstention band.
//!
//! Limits measured on the prototypes this follows. The neutral-pool guard
//! holds when a sample's rate multiplies every unit by the same factor and
//! the causal units are strong enough to be declared. It fails when one unit
//! has its own extra rate, when hits arrive in runs of adjacent sites, and
//! when many weak causal units stay in the pool; `NeutralPoolDiagnostics`
//! reports the drift that the last two produce. The silencing rate is
//! identified by isolates that carry more than one family, and it does not
//! say whether the cause is silencing or a failed assay.
//!
//! Nothing here reads samples outside the cohort mask, and no existing
//! learner calls this module.

// Dense linear algebra on flat row-major buffers reads best with indices.
#![allow(clippy::needless_range_loop)]

use crate::bits::{self, BitMatrix, Bits};
use crate::learn::eval::{EvalConfig, Role, SplitResult};
use crate::learn::{
    BinaryMetrics, NoCall, binary_metrics, fold_masks, screen, training_candidates,
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::{PI, SQRT_2};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::time::Instant;

/// Contract name carried by every report in this module.
pub const CONTRACT: &str = "grm-burden-neighborhood-v1";

/// Output format identifier for `grm learn --exp-burden` files.
pub const EXP_FORMAT: &str = "grm-burden-exp-v1";

/// Maximum carried silencing families per isolate supported by exact subset enumeration.
pub const MAX_SILENCING_FAMILIES: usize = 16;

/// Hard upper bound on distinct silencing families per isolate or composite fit.
/// Isolates carrying more than `MAX_SILENCING_FAMILIES` families are evaluated via
/// exact subset enumeration of the highest-impact families plus a deterministic
/// mean-field tail.
pub const MAX_TOTAL_SILENCING_FAMILIES: usize = 4096;

/// Default cap on automatically assigned silencing families in composite fits.
pub const DEFAULT_MAX_SILENCING_FAMILIES: usize = 8;

/// Default cap on features entering the composite silencing model.
pub const DEFAULT_MAX_SILENCING_FEATURES: usize = 16;

/// Number of top training-screened features used as familiar features when
/// `grm learn --exp-burden` runs without `--exp-burden-units`.
pub const DEFAULT_FALLBACK_FAMILIAR: usize = 8;

/// Burden weights of the SKAT-O grid: 0 is SKAT, 1 is the count burden.
pub const SKAT_O_RHOS: [f64; 4] = [0.0, 0.25, 0.5, 1.0];

/// Copy numbers below this are raised to it before the log.
pub const COPY_FLOOR: f64 = 0.125;

/// Score tests at or above this |z| get the saddlepoint p-value.
const SPA_Z_CUTOFF: f64 = 1.8;
/// Penalty on every null-model coefficient; it keeps the Hessian positive
/// definite when a cluster has one outcome only.
const NULL_RIDGE: f64 = 1e-6;
const NULL_MAX_ITERS: usize = 60;
const PROB_EPS: f64 = 1e-12;
/// Minimum null score variance for a Tier 2A interaction pair candidate; guards
/// complete and quasi-complete separation where saturated null probabilities
/// collapse the denominator and inflate |z|.
const INTERACTION_MIN_VAR: f64 = 0.20;
/// Minimum expected case and control count under the null inside a Tier 2A
/// interaction cell.
const INTERACTION_MIN_EXPECTED: f64 = 0.25;
/// Boundary floor below which a shrinking global silencing rate snaps to 0.0.
const SILENCING_BOUNDARY_FLOOR: f64 = 1e-9;
/// Maximum carrier count for exact carrier-pair cubic third-cumulant summation
/// in binary quadratic-form tests; above this, CLT dominates off-diagonal terms.
const CUBIC_CARRIER_CAP: usize = 128;

// ---------------------------------------------------------------------------
// Distribution functions
// ---------------------------------------------------------------------------

fn sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

fn softplus(x: f64) -> f64 {
    if x > 30.0 { x } else { x.exp().ln_1p() }
}

/// Complementary error function, fractional error below 1.2e-7.
fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = -z * z - 1.26551223
        + t * (1.00002368
            + t * (0.37409196
                + t * (0.09678418
                    + t * (-0.18628806
                        + t * (0.27886807
                            + t * (-1.13520398
                                + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))));
    let tail = t * poly.exp();
    if x >= 0.0 { tail } else { 2.0 - tail }
}

fn normal_sf(z: f64) -> f64 {
    0.5 * erfc(z / SQRT_2)
}

fn ln_gamma(x: f64) -> f64 {
    const COF: [f64; 6] = [
        76.1800917294715,
        -86.5053203294168,
        24.0140982408309,
        -1.23173957245016,
        0.00120865097386618,
        -0.000005395239384953,
    ];
    let tmp = x + 5.5;
    let tmp = tmp - (x + 0.5) * tmp.ln();
    let mut ser = 1.00000000019002;
    let mut y = x;
    for c in COF {
        y += 1.0;
        ser += c / y;
    }
    -tmp + ((2.0 * PI).sqrt() * ser / x).ln()
}

/// Regularized upper incomplete gamma function Q(a, x).
fn gamma_q(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let scale = (-x + a * x.ln() - ln_gamma(a)).exp();
    if x < a + 1.0 {
        let mut ap = a;
        let mut del = 1.0 / a;
        let mut sum = del;
        for _ in 0..5000 {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        (1.0 - sum * scale).clamp(0.0, 1.0)
    } else {
        let tiny = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / tiny;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..5000 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < tiny {
                d = tiny;
            }
            c = b + an / c;
            if c.abs() < tiny {
                c = tiny;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        (scale * h).clamp(0.0, 1.0)
    }
}

fn chi2_sf(x: f64, df: f64) -> f64 {
    gamma_q(0.5 * df, 0.5 * x)
}

/// Upper tail of a positive mixture of chi-squares with power sums `c`
/// (`c[k]` is the sum of the eigenvalues to the power `k + 1`), by matching
/// mean, variance and kurtosis to one chi-square.
#[cfg(test)]
fn liu_sf(q: f64, c: [f64; 4]) -> f64 {
    if c[0] <= 0.0 || c[1] <= 0.0 || c[3] <= 0.0 {
        return 1.0;
    }
    let df = c[1] * c[1] / c[3];
    let x = (q - c[0]) / (2.0 * c[1]).sqrt() * (2.0 * df).sqrt() + df;
    if x <= 0.0 { 1.0 } else { chi2_sf(x, df) }
}

/// Upper tail of a quadratic form in independent centered binary residuals by
/// matching exact finite-sample mean, variance, and third cumulant (skewness)
/// to a shifted-scaled chi-square (`df = 8 / skew^2`). Falls back to the
/// fourth-moment Gaussian kurtosis degrees of freedom or normal tail when the
/// third cumulant is non-positive or the distribution is nearly symmetric.
fn moment_matched_chi2_sf(q: f64, mean: f64, var: f64, k3: f64, tr2: f64, tr4: f64) -> f64 {
    if !q.is_finite() || !mean.is_finite() || mean <= 0.0 {
        return 1.0;
    }
    if !var.is_finite() || var <= 1e-15 {
        return if q <= mean + 1e-12 * (1.0 + mean.abs()) {
            1.0
        } else {
            0.0
        };
    }
    let sd = var.sqrt();
    if !k3.is_finite() || k3 <= 1e-15 {
        if tr4 > 0.0 && tr2 > 0.0 {
            let df = tr2 * tr2 / tr4;
            if df.is_finite() && df > 0.0 && df <= 1e6 {
                let x = (q - mean) / sd * (2.0 * df).sqrt() + df;
                return if x <= 0.0 { 1.0 } else { chi2_sf(x, df) };
            }
        }
        return normal_sf((q - mean) / sd);
    }
    let skew = k3 / (var * sd);
    let df = 8.0 / (skew * skew);
    if !df.is_finite() || df <= 0.0 || df > 1e6 {
        return normal_sf((q - mean) / sd);
    }
    let x = (q - mean) / sd * (2.0 * df).sqrt() + df;
    if x <= 0.0 { 1.0 } else { chi2_sf(x, df) }
}

// ---------------------------------------------------------------------------
// Linear algebra and the null model
// ---------------------------------------------------------------------------

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x * y).sum()
}

/// Lower Cholesky factor of a symmetric positive definite matrix.
struct Cholesky {
    n: usize,
    l: Vec<f64>,
    jittered: bool,
}

impl Cholesky {
    /// Strict Cholesky factorization of `a + jitter * I`. Returns `None` if
    /// any pivot is non-finite or non-positive.
    fn factor_strict(a: &[f64], n: usize, jitter: f64) -> Option<Cholesky> {
        if n.checked_mul(n) != Some(a.len()) || !jitter.is_finite() || jitter < 0.0 {
            return None;
        }
        let mut l = vec![0.0; n * n];
        for j in 0..n {
            let mut d = a[j * n + j] + jitter;
            for k in 0..j {
                d -= l[j * n + k] * l[j * n + k];
            }
            if !d.is_finite() || d <= 0.0 {
                return None;
            }
            let d = d.sqrt();
            l[j * n + j] = d;
            for i in j + 1..n {
                let mut s = a[i * n + j];
                for k in 0..j {
                    s -= l[i * n + k] * l[j * n + k];
                }
                let entry = s / d;
                if !entry.is_finite() {
                    return None;
                }
                l[i * n + j] = entry;
            }
        }
        Some(Cholesky {
            n,
            l,
            jittered: jitter > 0.0,
        })
    }

    /// Factors a symmetric positive definite matrix, retrying with escalating
    /// diagonal jitter (`1e-10`, `1e-8`, `1e-6`, `1e-4`) and flagging
    /// `jittered = true` if raw factorization fails. Returns `None` if the
    /// matrix remains non-PSD.
    fn factor(a: &[f64], n: usize) -> Option<Cholesky> {
        if let Some(chol) = Self::factor_strict(a, n, 0.0) {
            return Some(chol);
        }
        for jitter in [1e-10, 1e-8, 1e-6, 1e-4] {
            if let Some(chol) = Self::factor_strict(a, n, jitter) {
                return Some(chol);
            }
        }
        None
    }

    fn solve(&self, b: &mut [f64]) {
        let n = self.n;
        for i in 0..n {
            let mut s = b[i];
            for k in 0..i {
                s -= self.l[i * n + k] * b[k];
            }
            b[i] = s / self.l[i * n + i];
        }
        for i in (0..n).rev() {
            let mut s = b[i];
            for k in i + 1..n {
                s -= self.l[k * n + i] * b[k];
            }
            b[i] = s / self.l[i * n + i];
        }
    }
}

/// Design matrix with few non-zeros per row: indicator columns for each
/// factor, then the dense covariates.
struct Design {
    p: usize,
    start: Vec<usize>,
    col: Vec<u32>,
    val: Vec<f64>,
}

struct Factor<'a> {
    level: &'a [u32],
    levels: usize,
    /// Level 0 is the reference and gets no column.
    drop_first: bool,
}

impl Design {
    fn build(n: usize, factors: &[Factor<'_>], dense: &[&[f64]]) -> Design {
        let mut offsets = Vec::with_capacity(factors.len());
        let mut p = 0;
        for f in factors {
            offsets.push(p);
            p += f.levels.saturating_sub(usize::from(f.drop_first));
        }
        let dense_start = p;
        p += dense.len();
        let mut start = Vec::with_capacity(n + 1);
        let mut col = Vec::new();
        let mut val = Vec::new();
        start.push(0);
        for i in 0..n {
            for (f, &off) in factors.iter().zip(&offsets) {
                let level = f.level[i] as usize;
                if !f.drop_first {
                    col.push((off + level) as u32);
                    val.push(1.0);
                } else if level > 0 {
                    col.push((off + level - 1) as u32);
                    val.push(1.0);
                }
            }
            for (j, d) in dense.iter().enumerate() {
                if d[i] != 0.0 {
                    col.push((dense_start + j) as u32);
                    val.push(d[i]);
                }
            }
            start.push(col.len());
        }
        Design { p, start, col, val }
    }

    fn row(&self, i: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        (self.start[i]..self.start[i + 1]).map(move |k| (self.col[k] as usize, self.val[k]))
    }

    fn row_dot(&self, i: usize, v: &[f64]) -> f64 {
        self.row(i).map(|(c, x)| x * v[c]).sum()
    }
}

/// Samples, outcome and cluster index of one cohort. A sample is active
/// when it is in the mask and its cluster holds both outcomes; a cluster
/// with one outcome carries no information once it has its own intercept.
struct Frame {
    n: usize,
    y: Vec<bool>,
    active: Vec<bool>,
    cluster: Vec<u32>,
    n_clusters: usize,
    n_masked: usize,
    n_active: usize,
}

impl Frame {
    fn new(cohort: &Cohort<'_>) -> Frame {
        let n = cohort.resistant.len();
        assert_eq!(cohort.clusters.len(), n, "one cluster id per sample");
        assert_eq!(cohort.mask.len(), n, "mask length must match samples");
        let mut ids: Vec<u32> = cohort
            .mask
            .iter_ones()
            .map(|i| cohort.clusters[i])
            .collect();
        let n_masked = ids.len();
        ids.sort_unstable();
        ids.dedup();
        let mut cluster = vec![0u32; n];
        let mut total = vec![0u32; ids.len()];
        let mut positive = vec![0u32; ids.len()];
        for i in cohort.mask.iter_ones() {
            let c = ids
                .binary_search(&cohort.clusters[i])
                .expect("cluster id was collected from the mask");
            cluster[i] = c as u32;
            total[c] += 1;
            if cohort.resistant.contains(i) {
                positive[c] += 1;
            }
        }
        let mut active = vec![false; n];
        let mut n_active = 0;
        for i in cohort.mask.iter_ones() {
            let c = cluster[i] as usize;
            if positive[c] > 0 && positive[c] < total[c] {
                active[i] = true;
                n_active += 1;
            }
        }
        Frame {
            n,
            y: (0..n).map(|i| cohort.resistant.contains(i)).collect(),
            active,
            cluster,
            n_clusters: ids.len(),
            n_masked,
            n_active,
        }
    }

    fn cluster_factor(&self) -> Factor<'_> {
        Factor {
            level: &self.cluster,
            levels: self.n_clusters,
            drop_first: false,
        }
    }

    fn sparse_bits(&self, words: &[u64]) -> SparseCol {
        let idx: Vec<u32> = ones(words)
            .filter(|&i| i < self.n && self.active[i])
            .map(|i| i as u32)
            .collect();
        let val = vec![1.0; idx.len()];
        SparseCol { idx, val }
    }

    fn sparse_dense(&self, values: &[f64]) -> SparseCol {
        let mut idx = Vec::new();
        let mut val = Vec::new();
        for i in 0..self.n {
            if self.active[i] && values[i] != 0.0 {
                idx.push(i as u32);
                val.push(values[i]);
            }
        }
        SparseCol { idx, val }
    }
}

fn ones(words: &[u64]) -> impl Iterator<Item = usize> + '_ {
    words.iter().enumerate().flat_map(|(wi, &word)| {
        let mut w = word;
        std::iter::from_fn(move || {
            if w == 0 {
                return None;
            }
            let t = w.trailing_zeros() as usize;
            w &= w - 1;
            Some(wi * 64 + t)
        })
    })
}

/// One feature over the active samples: sample indices and their values.
struct SparseCol {
    idx: Vec<u32>,
    val: Vec<f64>,
}

struct ScoreStat {
    z: f64,
    p: f64,
    var: f64,
    spa_fallback: bool,
}

/// Penalized Newton/IRLS maximization with backtracking line search.
///
/// Sets `converged = true` only when a stationary condition holds
/// (`grad_norm < 1e-10`, an accepted full Newton step with `largest < 1e-8`,
/// or a valid accepted step with `0 <= gain < 1e-10` and `grad_norm < 1e-5`).
/// A stalled or failed line search or non-PSD Hessian never sets `converged = true`.
fn run_newton_irls<F, H>(p: usize, max_iters: usize, loglik: F, hessian: H) -> (Vec<f64>, bool)
where
    F: Fn(&[f64]) -> f64,
    H: Fn(&[f64], &mut [f64]) -> Vec<f64>,
{
    let mut beta = vec![0.0; p];
    let mut ll = loglik(&beta);
    if !ll.is_finite() {
        return (beta, false);
    }
    let mut converged = false;
    let mut check_small_gain = false;
    for _ in 0..max_iters {
        let mut grad = vec![0.0; p];
        let hess = hessian(&beta, &mut grad);
        let grad_norm = grad.iter().fold(0.0f64, |m, g| m.max(g.abs()));
        if !grad_norm.is_finite() {
            break;
        }
        if check_small_gain && grad_norm < 1e-5 {
            converged = true;
            break;
        }
        check_small_gain = false;

        if grad_norm < 1e-10 {
            converged = true;
            break;
        }
        let Some(chol) = Cholesky::factor(&hess, p) else {
            break;
        };
        let mut step = grad.clone();
        chol.solve(&mut step);
        let raw_step_norm = step.iter().fold(0.0f64, |m, s| m.max(s.abs()));
        if !raw_step_norm.is_finite() {
            break;
        }
        if raw_step_norm < 1e-8 && grad_norm < 1e-5 {
            converged = true;
            break;
        }
        let dir = dot(&grad, &step);
        if !dir.is_finite() || dir <= 0.0 {
            break;
        }
        // Scale-invariant Newton decrement check: when the quadratic upper
        // bound on remaining log-likelihood gain `0.5 * grad^T H^{-1} grad` is
        // at or below f64 summation rounding noise relative to `1 + |ll|` and
        // the un-jittered Newton step is already tiny, the iterate is at the
        // machine-precision optimum.
        if !chol.jittered
            && raw_step_norm < 1e-6
            && grad_norm < 1e-3
            && 0.5 * dir <= 1e-10 * (1.0 + ll.abs())
        {
            converged = true;
            break;
        }

        let mut scale = 1.0;
        let mut moved = None;
        for _ in 0..30 {
            let cand: Vec<f64> = beta.iter().zip(&step).map(|(b, s)| b + scale * s).collect();
            let ll_cand = loglik(&cand);
            if ll_cand.is_finite() && ll_cand > ll {
                moved = Some((cand, ll_cand, scale));
                break;
            }
            if scale == 1.0
                && ll_cand.is_finite()
                && ll_cand >= ll
                && !chol.jittered
                && (raw_step_norm < 1e-8 || (grad_norm < 1e-5 && raw_step_norm < 1e-6))
            {
                moved = Some((cand, ll_cand, scale));
                break;
            }
            scale *= 0.5;
        }
        let Some((cand, ll_cand, accepted_scale)) = moved else {
            break;
        };
        let largest = accepted_scale * raw_step_norm;
        let gain = ll_cand - ll;
        beta = cand;
        ll = ll_cand;
        if accepted_scale == 1.0 && largest < 1e-8 {
            converged = true;
            break;
        }
        if (0.0..1e-10).contains(&gain) {
            check_small_gain = true;
        }
    }
    if !converged && check_small_gain {
        let mut grad = vec![0.0; p];
        let _ = hessian(&beta, &mut grad);
        let grad_norm = grad.iter().fold(0.0f64, |m, g| m.max(g.abs()));
        if grad_norm.is_finite() && grad_norm < 1e-5 {
            converged = true;
        }
    }
    (beta, converged)
}

/// Whether a cluster of `nc` active samples and `mc` cases under a pure
/// cluster-intercept null has a small exact conditional hypergeometric
/// support (`nc <= 4`, or a single case/control `mc == 1 || mc + 1 == nc`).
fn is_exact_small_cluster(nc: usize, mc: usize) -> bool {
    nc >= 2 && mc > 0 && mc < nc && (nc <= 4 || mc == 1 || mc + 1 == nc)
}

/// Exact conditional score outcomes of one cluster under fixed case count `m_c`.
struct ExactCluster {
    /// Distinct score outcomes sorted ascending, paired with multiplicity.
    outcomes: Vec<(f64, usize)>,
    /// Total equiprobable subsets (`sum` of multiplicities).
    total: usize,
}

fn build_exact_cluster(
    members: &[usize],
    adjusted: &[f64],
    mean_g: f64,
    mc: usize,
) -> Option<ExactCluster> {
    let nc = members.len();
    let mut raw: Vec<f64> = if mc == 1 {
        members.iter().map(|&i| adjusted[i] - mean_g).collect()
    } else if mc + 1 == nc {
        members.iter().map(|&i| mean_g - adjusted[i]).collect()
    } else {
        debug_assert!(nc == 4 && mc == 2);
        let mut pairs = Vec::with_capacity(6);
        for a in 0..4 {
            let ga = adjusted[members[a]] - mean_g;
            for b in a + 1..4 {
                let gb = adjusted[members[b]] - mean_g;
                pairs.push(ga + gb);
            }
        }
        pairs
    };
    raw.sort_by(f64::total_cmp);
    let total = raw.len();
    if total < 2 {
        return None;
    }
    let scale = raw[0].abs().max(raw[total - 1].abs());
    let tol = 1e-12 * (1.0 + scale);
    if raw[total - 1] - raw[0] <= tol {
        return None;
    }
    let mut outcomes: Vec<(f64, usize)> = Vec::new();
    let mut run_start = raw[0];
    let mut run_sum = raw[0];
    let mut run_cnt = 1usize;
    for &x in &raw[1..] {
        if (x - run_start).abs() <= tol {
            run_sum += x;
            run_cnt += 1;
        } else {
            outcomes.push((run_sum / run_cnt as f64, run_cnt));
            run_start = x;
            run_sum = x;
            run_cnt = 1;
        }
    }
    outcomes.push((run_sum / run_cnt as f64, run_cnt));
    if outcomes.len() < 2 {
        return None;
    }
    Some(ExactCluster { outcomes, total })
}

fn approx_gcd(mut a: f64, mut b: f64, scale: f64) -> Option<f64> {
    let tol = 1e-8 * scale.max(1.0);
    for _ in 0..32 {
        if a < b {
            std::mem::swap(&mut a, &mut b);
        }
        if b <= tol {
            return Some(a);
        }
        let rem = a % b;
        let rem = if b - rem <= tol { 0.0 } else { rem };
        a = b;
        b = rem;
    }
    None
}

fn detect_lattice_step(clusters: &[ExactCluster]) -> Option<f64> {
    let mut step: Option<f64> = None;
    let mut max_gap = 0.0f64;
    for c in clusters {
        let base = c.outcomes[0].0;
        for &(val, _) in &c.outcomes[1..] {
            let gap = val - base;
            if !gap.is_finite() || gap <= 0.0 {
                return None;
            }
            max_gap = max_gap.max(gap);
            step = Some(match step {
                None => gap,
                Some(cur) => approx_gcd(cur, gap, max_gap)?,
            });
        }
    }
    let h = step?;
    if !h.is_finite() || h <= 0.0 || max_gap / h > 64.0 {
        return None;
    }
    for c in clusters {
        let base = c.outcomes[0].0;
        for &(val, _) in &c.outcomes[1..] {
            let ratio = (val - base) / h;
            if (ratio - ratio.round()).abs() > 1e-7 * ratio.abs().max(1.0) {
                return None;
            }
        }
    }
    Some(h)
}

/// Detects a common positive lattice step `h` across active non-zero weights
/// in a Bernoulli score sum `sum_i adjusted[i] * (Y_i - mu_i)`.
fn detect_bernoulli_lattice_step(active: &[bool], adjusted: &[f64]) -> Option<f64> {
    let n = active.len().min(adjusted.len());
    let mut step: Option<f64> = None;
    let mut max_abs = 0.0f64;
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let v = adjusted[i];
        if !v.is_finite() {
            return None;
        }
        let av = v.abs();
        if av == 0.0 {
            continue;
        }
        max_abs = max_abs.max(av);
        step = Some(match step {
            None => av,
            Some(cur) => approx_gcd(cur, av, max_abs)?,
        });
    }
    let h = step?;
    if !h.is_finite() || h <= 0.0 || max_abs / h > 64.0 {
        return None;
    }
    for i in 0..n {
        if !active[i] {
            continue;
        }
        let av = adjusted[i].abs();
        if av == 0.0 {
            continue;
        }
        let ratio = av / h;
        if (ratio - ratio.round()).abs() > 1e-7 * ratio.abs().max(1.0) {
            return None;
        }
    }
    Some(h)
}

/// Lugannani-Rice tail `P(sign * S >= q)` for `q > 0`, summing exact
/// conditional hypergeometric CGFs for small/skewed clusters and
/// independent-Bernoulli CGFs for remaining large clusters.
fn saddlepoint_exact_tail(
    exact_clusters: &[ExactCluster],
    bernoulli_terms: &[(f64, f64, f64)],
    q: f64,
    sign: f64,
    lattice_h: Option<f64>,
) -> Option<f64> {
    if !q.is_finite() || q <= 0.0 {
        return None;
    }
    let mut sup_tail = 0.0;
    let mut boundary_log_p = 0.0;
    let mut largest = 0.0f64;
    for c in exact_clusters {
        let (lo_val, lo_cnt) = c.outcomes[0];
        let (hi_val, hi_cnt) = c.outcomes[c.outcomes.len() - 1];
        largest = largest.max(lo_val.abs()).max(hi_val.abs());
        let (max_signed, max_cnt) = if sign > 0.0 {
            (hi_val, hi_cnt)
        } else {
            (-lo_val, lo_cnt)
        };
        sup_tail += max_signed;
        boundary_log_p += (max_cnt as f64 / c.total as f64).ln();
    }
    for &(g_scaled, _, mu_i) in bernoulli_terms {
        largest = largest.max(g_scaled.abs());
        let g = sign * g_scaled;
        if g > 0.0 {
            sup_tail += g * (1.0 - mu_i);
            boundary_log_p += mu_i.max(PROB_EPS).ln();
        } else if g < 0.0 {
            sup_tail += -g * mu_i;
            boundary_log_p += (1.0 - mu_i).max(PROB_EPS).ln();
        }
    }
    if !largest.is_finite() || largest <= 0.0 || !sup_tail.is_finite() {
        return None;
    }
    let sup_tol = 1e-12 * (1.0 + sup_tail.abs());
    let q = match lattice_h {
        Some(h) if q <= sup_tail + sup_tol => {
            let steps_down = ((sup_tail - q) / h + 1e-7).floor().max(0.0);
            let snapped = sup_tail - steps_down * h;
            if snapped > 0.0 { snapped } else { q }
        }
        _ => q,
    };
    if q > sup_tail + sup_tol {
        return Some(0.0);
    }
    if q >= sup_tail - sup_tol {
        return Some(boundary_log_p.exp().clamp(0.0, 1.0));
    }
    let mut weights: Vec<f64> = Vec::new();
    let mut cgf = |t: f64| -> (f64, f64, f64) {
        let (mut k0, mut k1, mut k2) = (0.0, 0.0, 0.0);
        for c in exact_clusters {
            let mut m = f64::NEG_INFINITY;
            for &(s, _) in &c.outcomes {
                m = m.max(t * sign * s);
            }
            weights.clear();
            let mut z_sum = 0.0;
            let mut s_sum = 0.0;
            for &(s, cnt) in &c.outcomes {
                let xs = sign * s;
                let w = cnt as f64 * (t * xs - m).exp();
                weights.push(w);
                z_sum += w;
                s_sum += w * xs;
            }
            let c0 = m + (z_sum / c.total as f64).ln();
            let c1 = s_sum / z_sum;
            let mut s2_sum = 0.0;
            for (&(s, _), &w) in c.outcomes.iter().zip(&weights) {
                let d = sign * s - c1;
                s2_sum += w * d * d;
            }
            let c2 = s2_sum / z_sum;
            k0 += c0;
            k1 += c1;
            k2 += c2;
        }
        for &(g_scaled, eta_i, mu_i) in bernoulli_terms {
            let g = sign * g_scaled;
            let shifted = eta_i + g * t;
            let pi = sigmoid(shifted);
            k0 += softplus(shifted) - softplus(eta_i) - mu_i * g * t;
            k1 += g * (pi - mu_i);
            k2 += g * g * pi * (1.0 - pi);
        }
        (k0, k1, k2)
    };
    let mut lo = 0.0;
    let mut hi = 1.0 / largest;
    let mut bracketed = false;
    for _ in 0..80 {
        if !hi.is_finite() {
            break;
        }
        if cgf(hi).1 >= q {
            bracketed = true;
            break;
        }
        lo = hi;
        hi *= 2.0;
    }
    if !bracketed {
        return None;
    }
    let mut t = 0.5 * (lo + hi);
    for _ in 0..100 {
        let (_, k1, k2) = cgf(t);
        let f = k1 - q;
        if f.abs() < 1e-10 * (1.0 + q) {
            break;
        }
        if f > 0.0 {
            hi = t;
        } else {
            lo = t;
        }
        let newton = t - f / k2;
        t = if k2 > 0.0 && newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        if hi - lo < 1e-12 * (1.0 + hi) {
            break;
        }
    }
    let (k0, _, k2) = cgf(t);
    let w2 = 2.0 * (t * q - k0);
    if w2.is_nan() || w2 <= 1e-12 {
        return None;
    }
    if w2 > 1450.0 {
        return Some(0.0);
    }
    if k2.is_nan() || k2 <= 0.0 {
        return None;
    }
    let w = w2.sqrt();
    let v = match lattice_h {
        Some(h) if h > 0.0 => (-(-h * t).exp_m1() / h) * k2.sqrt(),
        _ => t * k2.sqrt(),
    };
    if !v.is_finite() || v <= 0.0 {
        return None;
    }
    let p = normal_sf(w + (v / w).ln() / w);
    (p.is_finite() && (0.0..1.0).contains(&p)).then_some(p)
}

/// Fitted logistic null model, held at its optimum for score tests.
struct NullModel {
    design: Design,
    active: Vec<bool>,
    cluster: Vec<u32>,
    /// Active sample count `n_c` per cluster `c` in `0..n_clusters`.
    cluster_sizes: Vec<usize>,
    /// True when `design` contains only one indicator intercept per cluster
    /// and no extra factors or dense covariates.
    pure_cluster_design: bool,
    /// Active sample indices per cluster (populated only when
    /// `pure_cluster_design` has at least one exact small/skewed cluster).
    cluster_members: Vec<Vec<usize>>,
    /// Active case count `m_c` per cluster (populated only when
    /// `pure_cluster_design` is true).
    cluster_cases: Vec<usize>,
    beta: Vec<f64>,
    eta: Vec<f64>,
    mu: Vec<f64>,
    /// Finite-population adjusted score weights `w_eff[i] = w[i] * n_c / (n_c - 1)`.
    w_eff: Vec<f64>,
    resid: Vec<f64>,
    /// Cholesky factor of `X' W_eff X + NULL_RIDGE * I`, or `None` if non-PSD.
    chol_eff: Option<Cholesky>,
    converged: bool,
}

impl NullModel {
    fn fit(design: Design, frame: &Frame) -> NullModel {
        let n = frame.n;
        let p = design.p;
        let (y, active) = (&frame.y, &frame.active);
        let loglik = |beta: &[f64]| -> f64 {
            let mut ll = 0.0;
            for i in 0..n {
                if active[i] {
                    let eta = design.row_dot(i, beta);
                    ll -= softplus(if y[i] { -eta } else { eta });
                }
            }
            ll - 0.5 * NULL_RIDGE * dot(beta, beta)
        };
        let hessian = |beta: &[f64], grad: &mut [f64]| -> Vec<f64> {
            let mut hess = vec![0.0; p * p];
            for i in 0..n {
                if !active[i] {
                    continue;
                }
                let mu = sigmoid(design.row_dot(i, beta));
                let (r, w) = (f64::from(u8::from(y[i])) - mu, mu * (1.0 - mu));
                for (c, x) in design.row(i) {
                    grad[c] += x * r;
                    for (c2, x2) in design.row(i) {
                        hess[c * p + c2] += w * x * x2;
                    }
                }
            }
            for j in 0..p {
                grad[j] -= NULL_RIDGE * beta[j];
                hess[j * p + j] += NULL_RIDGE;
            }
            hess
        };

        let (beta, mut converged) = run_newton_irls(p, NULL_MAX_ITERS, loglik, hessian);

        let mut cluster_sizes = vec![0usize; frame.n_clusters];
        let mut cluster_cases = vec![0usize; frame.n_clusters];
        for i in 0..n {
            if active[i] {
                let c = frame.cluster[i] as usize;
                cluster_sizes[c] += 1;
                cluster_cases[c] += usize::from(y[i]);
            }
        }
        let pure_cluster_design = design.p == frame.n_clusters
            && (0..n).all(|i| {
                if !active[i] {
                    return true;
                }
                let start = design.start[i];
                let end = design.start[i + 1];
                end == start + 1
                    && design.col[start] == frame.cluster[i]
                    && design.val[start] == 1.0
            });
        let has_exact_small = pure_cluster_design
            && cluster_sizes
                .iter()
                .zip(&cluster_cases)
                .any(|(&nc, &mc)| is_exact_small_cluster(nc, mc));
        let cluster_members = if has_exact_small {
            let mut members: Vec<Vec<usize>> = cluster_sizes
                .iter()
                .map(|&nc| Vec::with_capacity(nc))
                .collect();
            for i in 0..n {
                if active[i] {
                    members[frame.cluster[i] as usize].push(i);
                }
            }
            members
        } else {
            Vec::new()
        };
        if !pure_cluster_design {
            cluster_cases.clear();
        }
        let mut eta = vec![0.0; n];
        let mut mu = vec![0.0; n];
        let mut w_eff = vec![0.0; n];
        let mut resid = vec![0.0; n];
        let mut hess_eff = vec![0.0; p * p];
        for i in 0..n {
            if active[i] {
                eta[i] = design.row_dot(i, &beta);
                mu[i] = sigmoid(eta[i]);
                let w = mu[i] * (1.0 - mu[i]);
                let nc = cluster_sizes[frame.cluster[i] as usize];
                let fpc = if nc >= 2 {
                    nc as f64 / (nc - 1) as f64
                } else {
                    1.0
                };
                w_eff[i] = w * fpc;
                resid[i] = f64::from(u8::from(y[i])) - mu[i];
                for (c, x) in design.row(i) {
                    for (c2, x2) in design.row(i) {
                        hess_eff[c * p + c2] += w_eff[i] * x * x2;
                    }
                }
            }
        }
        for j in 0..p {
            hess_eff[j * p + j] += NULL_RIDGE;
        }
        let chol_eff = Cholesky::factor(&hess_eff, p);
        if chol_eff.as_ref().is_none_or(|c| c.jittered) {
            converged = false;
        }
        NullModel {
            design,
            active: active.clone(),
            cluster: frame.cluster.clone(),
            cluster_sizes,
            pure_cluster_design,
            cluster_members,
            cluster_cases,
            beta,
            eta,
            mu,
            w_eff,
            resid,
            chol_eff,
            converged,
        }
    }

    fn has_exact_small_clusters(&self) -> bool {
        self.pure_cluster_design && !self.cluster_members.is_empty()
    }

    /// Exact ridge-free conditional score `sum_c sum_{i in c} (g_i - gbar_c) * resid[i]`
    /// for a pure cluster-intercept design. Because `sum_{i in c} (g_i - gbar_c) == 0`,
    /// this equals `sum_c sum_{i in c} (g_i - gbar_c) * (Y_i - m_c / n_c)` identically,
    /// eliminating the O(NULL_RIDGE) drift between `s` and the exact conditional support.
    fn conditional_cluster_score(&self, adjusted: &[f64]) -> f64 {
        let mut total = 0.0;
        for members in &self.cluster_members {
            let nc = members.len();
            if nc < 2 {
                continue;
            }
            let mean_g = members.iter().map(|&i| adjusted[i]).sum::<f64>() / nc as f64;
            for &i in members {
                total += (adjusted[i] - mean_g) * self.resid[i];
            }
        }
        total
    }

    /// Within-cluster finite-population variance factor `n_c / (n_c - 1)` for
    /// active sample `i` in a cluster of size `n_c >= 2`, or `1.0` otherwise.
    fn sample_fpc(&self, i: usize) -> f64 {
        if !self.active[i] {
            return 1.0;
        }
        let nc = self.cluster_sizes[self.cluster[i] as usize];
        if nc >= 2 {
            nc as f64 / (nc - 1) as f64
        } else {
            1.0
        }
    }

    /// Score test of one feature given the null covariates. The p-value is
    /// the saddlepoint one from `SPA_Z_CUTOFF` up, normal below it.
    fn score(&self, col: &SparseCol) -> ScoreStat {
        let Some(chol) = self.chol_eff.as_ref() else {
            return ScoreStat {
                z: 0.0,
                p: 1.0,
                var: 0.0,
                spa_fallback: false,
            };
        };
        let p = self.design.p;
        let mut u = vec![0.0; p];
        let (mut s, mut gwg) = (0.0, 0.0);
        for (&i, &g) in col.idx.iter().zip(&col.val) {
            let i = i as usize;
            s += g * self.resid[i];
            let wg = self.w_eff[i] * g;
            gwg += wg * g;
            for (c, x) in self.design.row(i) {
                u[c] += wg * x;
            }
        }
        let mut a = u.clone();
        chol.solve(&mut a);
        let var = gwg - dot(&u, &a);
        if !var.is_finite() || var <= 1e-10 {
            return ScoreStat {
                z: 0.0,
                p: 1.0,
                var: 0.0,
                spa_fallback: false,
            };
        }
        let z = s / var.sqrt();
        let mut p_value = (2.0 * normal_sf(z.abs())).min(1.0);
        let mut spa_fallback = false;
        if z.abs() >= SPA_Z_CUTOFF {
            let mut adjusted = vec![0.0; self.active.len()];
            for i in 0..adjusted.len() {
                if self.active[i] {
                    adjusted[i] = -self.design.row_dot(i, &a);
                }
            }
            for (&i, &g) in col.idx.iter().zip(&col.val) {
                adjusted[i as usize] += g;
            }
            let s_spa = if self.has_exact_small_clusters() {
                self.conditional_cluster_score(&adjusted)
            } else {
                s
            };
            if let Some(spa) = self.saddlepoint_two_sided(&adjusted, s_spa) {
                p_value = spa;
            } else {
                spa_fallback = true;
            }
        }
        ScoreStat {
            z,
            p: p_value,
            var,
            spa_fallback,
        }
    }

    fn saddlepoint_exact_small_clusters(&self, adjusted: &[f64], s: f64) -> Option<f64> {
        if adjusted.len() < self.active.len() {
            return None;
        }
        let mut exact: Vec<ExactCluster> = Vec::new();
        let mut bern: Vec<(f64, f64, f64)> = Vec::new();
        for (c, members) in self.cluster_members.iter().enumerate() {
            let nc = members.len();
            if nc < 2 {
                continue;
            }
            for &i in members {
                if !adjusted[i].is_finite() || !self.eta[i].is_finite() || !self.mu[i].is_finite() {
                    return None;
                }
            }
            let mc = self.cluster_cases[c];
            let mean_g = members.iter().map(|&i| adjusted[i]).sum::<f64>() / nc as f64;
            if is_exact_small_cluster(nc, mc) {
                if let Some(ec) = build_exact_cluster(members, adjusted, mean_g, mc) {
                    exact.push(ec);
                }
            } else {
                let fpc_sqrt = (nc as f64 / (nc - 1) as f64).sqrt();
                for &i in members {
                    let g_tilde = adjusted[i] - mean_g;
                    if g_tilde != 0.0 {
                        bern.push((g_tilde * fpc_sqrt, self.eta[i], self.mu[i]));
                    }
                }
            }
        }
        if exact.is_empty() && bern.is_empty() {
            return None;
        }
        let lattice_h = if bern.is_empty() {
            detect_lattice_step(&exact)
        } else {
            None
        };
        let q = s.abs();
        let upper = saddlepoint_exact_tail(&exact, &bern, q, 1.0, lattice_h)?;
        let lower = saddlepoint_exact_tail(&exact, &bern, q, -1.0, lattice_h)?;
        let p = upper + lower;
        (p.is_finite() && p >= 0.0).then_some(p.clamp(f64::MIN_POSITIVE, 1.0))
    }

    fn saddlepoint_two_sided(&self, adjusted: &[f64], s: f64) -> Option<f64> {
        if !s.is_finite() {
            return None;
        }
        if self.has_exact_small_clusters() {
            return self.saddlepoint_exact_small_clusters(adjusted, s);
        }
        let n = adjusted.len().min(self.active.len());
        let scaled: Vec<f64> = (0..n)
            .map(|i| {
                if self.active[i] {
                    adjusted[i] * self.sample_fpc(i).sqrt()
                } else {
                    0.0
                }
            })
            .collect();
        let lattice_h = detect_bernoulli_lattice_step(&self.active, &scaled);
        let upper = self.saddlepoint_tail_with_step(&scaled, s.abs(), 1.0, lattice_h)?;
        let lower = self.saddlepoint_tail_with_step(&scaled, s.abs(), -1.0, lattice_h)?;
        let p = upper + lower;
        (p.is_finite() && p >= 0.0).then_some(p.clamp(f64::MIN_POSITIVE, 1.0))
    }

    /// Lugannani-Rice estimate of P(sign * S >= q) for q > 0, where S is
    /// the sum of `adjusted[i] * (Y_i - mu_i)` over independent Bernoulli
    /// outcomes. Automatically applies the Daniels/Barndorff-Nielsen discrete
    /// lattice continuity correction when active weights share a lattice step.
    #[cfg(test)]
    fn saddlepoint_tail(&self, adjusted: &[f64], q: f64, sign: f64) -> Option<f64> {
        let lattice_h = detect_bernoulli_lattice_step(&self.active, adjusted);
        self.saddlepoint_tail_with_step(adjusted, q, sign, lattice_h)
    }

    /// Lugannani-Rice / Daniels estimate of P(sign * S >= q) for q > 0,
    /// applying the discrete lattice continuity correction `v = (1 - exp(-h*t))/h * sqrt(k2)`
    /// when `lattice_h` is `Some(h)`. Returns `Some(0.0)` when q lies strictly
    /// beyond the discrete support of `sign * S`, exact boundary probability at
    /// the boundary, and `None` only when the approximation itself is unusable.
    fn saddlepoint_tail_with_step(
        &self,
        adjusted: &[f64],
        q: f64,
        sign: f64,
        lattice_h: Option<f64>,
    ) -> Option<f64> {
        let n = adjusted.len().min(self.active.len());
        let mut largest = 0.0f64;
        // Exact upper support bound of sign * S = sum_i g_i * (Y_i - mu_i).
        let mut sup_tail = 0.0;
        let mut boundary_log_p = 0.0;
        for i in 0..n {
            if !self.active[i] {
                continue;
            }
            if !adjusted[i].is_finite() || !self.eta[i].is_finite() || !self.mu[i].is_finite() {
                return None;
            }
            let g = sign * adjusted[i];
            largest = largest.max(g.abs());
            if g > 0.0 {
                sup_tail += g * (1.0 - self.mu[i]);
                boundary_log_p += self.mu[i].max(PROB_EPS).ln();
            } else if g < 0.0 {
                sup_tail += -g * self.mu[i];
                boundary_log_p += (1.0 - self.mu[i]).max(PROB_EPS).ln();
            }
        }
        if largest <= 0.0 || !q.is_finite() || q <= 0.0 {
            return None;
        }
        if q > sup_tail + 1e-12 * (1.0 + sup_tail.abs()) {
            return Some(0.0);
        }
        if q >= sup_tail - 1e-12 * (1.0 + sup_tail.abs()) {
            return Some(boundary_log_p.exp().clamp(0.0, 1.0));
        }
        // Cumulant generating function of sign * S with two derivatives.
        let cgf = |t: f64| -> (f64, f64, f64) {
            let (mut k0, mut k1, mut k2) = (0.0, 0.0, 0.0);
            for i in 0..n {
                if !self.active[i] {
                    continue;
                }
                let g = sign * adjusted[i];
                let shifted = self.eta[i] + g * t;
                let pi = sigmoid(shifted);
                k0 += softplus(shifted) - softplus(self.eta[i]) - self.mu[i] * g * t;
                k1 += g * (pi - self.mu[i]);
                k2 += g * g * pi * (1.0 - pi);
            }
            (k0, k1, k2)
        };
        let mut lo = 0.0;
        let mut hi = 1.0 / largest;
        let mut bracketed = false;
        for _ in 0..60 {
            if cgf(hi).1 >= q {
                bracketed = true;
                break;
            }
            lo = hi;
            hi *= 2.0;
        }
        if !bracketed {
            return None;
        }
        let mut t = 0.5 * (lo + hi);
        for _ in 0..100 {
            let (_, k1, k2) = cgf(t);
            let f = k1 - q;
            if f.abs() < 1e-10 * (1.0 + q) {
                break;
            }
            if f > 0.0 {
                hi = t;
            } else {
                lo = t;
            }
            let newton = t - f / k2;
            t = if k2 > 0.0 && newton > lo && newton < hi {
                newton
            } else {
                0.5 * (lo + hi)
            };
            if hi - lo < 1e-12 * (1.0 + hi) {
                break;
            }
        }
        let (k0, _, k2) = cgf(t);
        let w2 = 2.0 * (t * q - k0);
        if w2.is_nan() || w2 <= 1e-12 {
            return None;
        }
        // Chernoff bound: P(sign * S >= q) <= exp(-w2 / 2). When w2 > 1450,
        // the exact tail probability is < exp(-725) < 1e-314 (underflows f64
        // cleanly to 0.0) even if k2 also underflows to 0.0 at saturated logits.
        if w2 > 1450.0 {
            return Some(0.0);
        }
        if k2.is_nan() || k2 <= 0.0 {
            return None;
        }
        let w = w2.sqrt();
        let v = match lattice_h {
            Some(h) if h > 0.0 => (-(-h * t).exp_m1() / h) * k2.sqrt(),
            _ => t * k2.sqrt(),
        };
        if !v.is_finite() || v <= 0.0 {
            return None;
        }
        let p = normal_sf(w + (v / w).ln() / w);
        (p.is_finite() && (0.0..1.0).contains(&p)).then_some(p)
    }

    fn log_loss(&self, frame: &Frame) -> f64 {
        let mut loss = 0.0;
        for i in 0..frame.n {
            if frame.active[i] {
                loss += softplus(if frame.y[i] {
                    -self.eta[i]
                } else {
                    self.eta[i]
                });
            }
        }
        loss / frame.n_active.max(1) as f64
    }
}

// ---------------------------------------------------------------------------
// Component A: collapse and copy-number dosage
// ---------------------------------------------------------------------------

/// Samples, outcome and lineage shared by the scans. `resistant`, `clusters`
/// and `mask` cover the same samples; only masked samples are read.
#[derive(Clone, Copy, Debug)]
pub struct Cohort<'a> {
    pub resistant: &'a Bits,
    pub clusters: &'a [u32],
    pub mask: &'a Bits,
}

/// Per-unit loss-of-function summaries of rare truncation sites.
#[derive(Clone, Debug, PartialEq)]
pub struct UnitCollapse {
    /// Unit u is hit in sample i when any of its kept sites is.
    pub any_lof: Vec<Bits>,
    /// Number of kept sites of unit u hit in sample i.
    pub count_lof: Vec<Vec<u16>>,
    /// Rows of the site matrix kept for each unit.
    pub sites_of_unit: Vec<Vec<u32>>,
    /// Sites left out because more than the allowed share of masked samples
    /// carry them.
    pub dropped_common_sites: usize,
}

/// Collapses truncation sites (rows of `sites`) into one flag and one count
/// per unit. A site carried by more than `max_site_frequency` of the masked
/// samples is not a rare truncation and is left out.
pub fn collapse_lof_units(
    sites: &BitMatrix,
    unit_of_site: &[u32],
    n_units: usize,
    mask: &Bits,
    max_site_frequency: f64,
) -> UnitCollapse {
    assert_eq!(unit_of_site.len(), sites.rows, "one unit per site row");
    assert_eq!(mask.len(), sites.cols, "mask length must match samples");
    let n = sites.cols;
    let masked = f64::from(mask.count()).max(1.0);
    let mut out = UnitCollapse {
        any_lof: vec![Bits::zeros(n); n_units],
        count_lof: vec![vec![0u16; n]; n_units],
        sites_of_unit: vec![Vec::new(); n_units],
        dropped_common_sites: 0,
    };
    for (site, &unit) in unit_of_site.iter().enumerate() {
        let unit = unit as usize;
        assert!(unit < n_units, "site unit out of range");
        let row = sites.row(site);
        if f64::from(bits::and_count(row, mask.words())) / masked > max_site_frequency {
            out.dropped_common_sites += 1;
            continue;
        }
        out.sites_of_unit[unit].push(site as u32);
        for i in ones(row).filter(|&i| i < n) {
            out.any_lof[unit].insert(i);
            out.count_lof[unit][i] += 1;
        }
    }
    out
}

/// Amino-acid states: row s is carried when any synonymous DNA variant of
/// state s is.
#[derive(Clone, Debug)]
pub struct AaStates {
    pub states: BitMatrix,
    pub unit_of_state: Vec<u32>,
}

/// ORs the DNA variant rows that encode the same amino-acid state.
/// `unit_of_state[s]` names the unit state s belongs to.
pub fn collapse_aa_states(
    dna: &BitMatrix,
    state_of_variant: &[u32],
    unit_of_state: &[u32],
) -> AaStates {
    assert_eq!(state_of_variant.len(), dna.rows, "one state per DNA row");
    let mut rows = vec![vec![0u64; dna.words]; unit_of_state.len()];
    for (variant, &state) in state_of_variant.iter().enumerate() {
        let target = &mut rows[state as usize];
        for (t, &w) in target.iter_mut().zip(dna.row(variant)) {
            *t |= w;
        }
    }
    let mut states = BitMatrix::with_cols(dna.cols);
    for row in &rows {
        states.push_row(row);
    }
    AaStates {
        states,
        unit_of_state: unit_of_state.to_vec(),
    }
}

/// Block N basis of one locus: `present` and `present * log2(copy)`.
#[derive(Clone, Debug, PartialEq)]
pub struct CopyDosage {
    pub present: Vec<f64>,
    pub log2_copy: Vec<f64>,
}

/// Encodes copy number as a presence column plus a log2 dosage column that
/// is zero for absent loci, so the presence effect has its own intercept.
/// Copies below `COPY_FLOOR` are raised to it.
pub fn copy_number_dosage(copy: &[f64]) -> CopyDosage {
    let mut out = CopyDosage {
        present: Vec::with_capacity(copy.len()),
        log2_copy: Vec::with_capacity(copy.len()),
    };
    for &c in copy {
        assert!(c.is_finite() && c >= 0.0, "copy number must be finite");
        let present = c > 0.0;
        out.present.push(f64::from(u8::from(present)));
        out.log2_copy.push(if present {
            c.max(COPY_FLOOR).log2()
        } else {
            0.0
        });
    }
    out
}

// ---------------------------------------------------------------------------
// Component B: unit scan
// ---------------------------------------------------------------------------

/// Adjustment for a per-sample mutation rate.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HypermutatorGuard {
    /// Cluster intercepts only.
    ClusterOnly,
    /// Total hit count over every unit as one covariate. The total is a
    /// common effect of the causal units and the tested unit, so it biases
    /// null units downward. Kept so a run can show that failure.
    TotalBurden,
    /// Integer strata of the hit count in the units not yet declared.
    NeutralPool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BurdenScanConfig {
    /// Family-wise level; a unit is declared below `alpha / units`.
    pub alpha: f64,
    pub guard: HypermutatorGuard,
    /// Pool counts at or above this share one stratum.
    pub strata_cap: usize,
    /// Smallest stratum; smaller ones merge with the next lower count.
    pub min_stratum: usize,
    /// Most units declared. 0 tests every unit once with nothing declared.
    pub max_declared: usize,
    /// A unit needs this many carriers and this many non-carriers.
    pub min_carriers: usize,
}

impl Default for BurdenScanConfig {
    fn default() -> Self {
        BurdenScanConfig {
            alpha: 0.05,
            guard: HypermutatorGuard::NeutralPool,
            strata_cap: 14,
            min_stratum: 8,
            max_declared: 8,
            min_carriers: 5,
        }
    }
}

/// Tests of one unit, from the round that declared it or the last round.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct UnitTest {
    pub unit: u32,
    pub carriers: u32,
    pub tested_sites: u32,
    pub z_lof: f64,
    pub p_lof: f64,
    pub z_count: f64,
    pub p_count: f64,
    pub p_skat: f64,
    /// Smallest p over `SKAT_O_RHOS`, times the grid size.
    pub p_skat_o: f64,
    pub skat_o_rho: f64,
    /// Variance component with the count burden projected out.
    pub p_vc_perp: f64,
    /// Smallest amino-acid state p, times the unit's state count.
    pub p_aa: Option<f64>,
    pub aa_state: Option<u32>,
    /// Smallest of `p_lof`, `p_vc_perp` and `p_aa`, times their number.
    pub p_omnibus: f64,
    pub declared_round: Option<u32>,
    /// True when any saddlepoint p-value for this unit fell back to the normal p-value.
    pub spa_fallback: bool,
}

/// How the undeclared units behave after the last round. Their z values
/// should look standard normal if the pool is neutral.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct NeutralPoolDiagnostics {
    pub strata: usize,
    pub undeclared_units: usize,
    pub mean_z: f64,
    /// `mean_z * sqrt(undeclared_units)`.
    pub drift_z: f64,
    /// Mean squared z.
    pub dispersion: f64,
    pub dispersion_p: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BurdenScanReport {
    pub contract: &'static str,
    pub guard: HypermutatorGuard,
    pub alpha: f64,
    pub unit_threshold: f64,
    pub samples: usize,
    /// Masked samples in clusters that hold both outcomes.
    pub informative_samples: usize,
    pub clusters: usize,
    pub rounds: u32,
    pub declared_units: Vec<u32>,
    /// True when `max_declared` stopped step-down declaration while additional
    /// units remained below `unit_threshold`.
    #[serde(default)]
    pub declared_cap_hit: bool,
    /// Total units passing `unit_threshold` (declared units plus any remaining
    /// significant units in the final round).
    #[serde(default)]
    pub total_significant_units: usize,
    pub units: Vec<UnitTest>,
    pub neutral_pool: Option<NeutralPoolDiagnostics>,
    pub warnings: Vec<String>,
}

/// Drift beyond this many standard errors, or dispersion below this p,
/// raises the neutral-pool warning.
const DRIFT_Z_LIMIT: f64 = 3.0;
const DISPERSION_P_LIMIT: f64 = 0.01;

struct Declared {
    unit: usize,
    aa_state: Option<u32>,
}

/// Tests every unit given cluster and declares units step-down.
///
/// Each round fits one null model: an intercept per cluster, the declared
/// units as covariates, and the guard. With `NeutralPool` the guard is the
/// hit count summed over the units not yet declared, as integer strata. If
/// a sample's rate multiplies every unit alike, a unit's hits given that
/// count do not depend on the rate, so a null unit stays null at any rate.
/// The unit with the smallest omnibus p below `alpha / units` is declared
/// and leaves the pool, and the round repeats.
pub fn scan_units(
    cohort: &Cohort<'_>,
    sites: &BitMatrix,
    units: &UnitCollapse,
    aa: Option<&AaStates>,
    cfg: &BurdenScanConfig,
) -> BurdenScanReport {
    let frame = Frame::new(cohort);
    let n = frame.n;
    assert_eq!(sites.cols, n, "site matrix must cover the cohort");
    let n_units = units.any_lof.len();
    let threshold = cfg.alpha / n_units.max(1) as f64;
    let mut declared: Vec<Declared> = Vec::new();
    let mut settled: Vec<Option<UnitTest>> = vec![None; n_units];
    let mut warnings = Vec::new();
    let mut rounds = 0u32;
    let mut diagnostics = None;

    let (declared_cap_hit, total_significant_units) = loop {
        rounds += 1;
        let is_declared = |u: usize| declared.iter().any(|d| d.unit == u);
        let mut covariates: Vec<Vec<f64>> = Vec::new();
        for d in &declared {
            let any: Vec<f64> = (0..n)
                .map(|i| f64::from(u8::from(units.any_lof[d.unit].contains(i))))
                .collect();
            let count: Vec<f64> = units.count_lof[d.unit]
                .iter()
                .map(|&c| f64::from(c))
                .collect();
            if (0..n).any(|i| frame.active[i] && count[i] != any[i]) {
                covariates.push(count);
            }
            covariates.push(any);
            if let (Some(state), Some(aa)) = (d.aa_state, aa) {
                let row = aa.states.row(state as usize);
                covariates.push(
                    (0..n)
                        .map(|i| f64::from(u8::from(bits::get(row, i))))
                        .collect(),
                );
            }
        }
        let pool_total = |pooled: &dyn Fn(usize) -> bool| -> Vec<u32> {
            let mut total = vec![0u32; n];
            for u in (0..n_units).filter(|&u| pooled(u)) {
                for (t, &c) in total.iter_mut().zip(&units.count_lof[u]) {
                    *t += u32::from(c);
                }
            }
            total
        };
        let mut strata = None;
        match cfg.guard {
            HypermutatorGuard::ClusterOnly => {}
            HypermutatorGuard::TotalBurden => {
                covariates.push(pool_total(&|_| true).into_iter().map(f64::from).collect());
            }
            HypermutatorGuard::NeutralPool => {
                let total = pool_total(&|u| !is_declared(u));
                strata = Some(pool_strata(&total, &frame, cfg.strata_cap, cfg.min_stratum));
            }
        }
        let mut factors = vec![frame.cluster_factor()];
        if let Some((level, levels)) = &strata {
            factors.push(Factor {
                level,
                levels: *levels,
                drop_first: true,
            });
        }
        let dense: Vec<&[f64]> = covariates.iter().map(Vec::as_slice).collect();
        let null = NullModel::fit(Design::build(n, &factors, &dense), &frame);
        if !null.converged {
            warnings.push(format!("null model of round {rounds} did not converge"));
        }

        let round_tests: Vec<UnitTest> = (0..n_units)
            .filter(|&u| !is_declared(u))
            .map(|u| test_unit(&null, &frame, sites, units, aa, u, cfg.min_carriers))
            .collect();
        let best = round_tests.iter().min_by(|a, b| {
            a.p_omnibus
                .total_cmp(&b.p_omnibus)
                .then(a.unit.cmp(&b.unit))
        });
        let declare = best.filter(|t| declared.len() < cfg.max_declared && t.p_omnibus < threshold);
        if let Some(test) = declare {
            let by_aa = test
                .p_aa
                .is_some_and(|p| p <= test.p_lof && p <= test.p_vc_perp);
            declared.push(Declared {
                unit: test.unit as usize,
                aa_state: test.aa_state.filter(|_| by_aa),
            });
            let mut test = test.clone();
            test.declared_round = Some(rounds);
            let unit = test.unit as usize;
            settled[unit] = Some(test);
            continue;
        }

        if let Some((_, levels)) = &strata {
            let z: Vec<f64> = round_tests
                .iter()
                .filter(|t| t.carriers as usize >= cfg.min_carriers)
                .map(|t| t.z_lof)
                .collect();
            if !z.is_empty() {
                let k = z.len() as f64;
                let mean_z = z.iter().sum::<f64>() / k;
                let sum_sq: f64 = z.iter().map(|v| v * v).sum();
                let d = NeutralPoolDiagnostics {
                    strata: *levels,
                    undeclared_units: z.len(),
                    mean_z,
                    drift_z: mean_z * k.sqrt(),
                    dispersion: sum_sq / k,
                    dispersion_p: chi2_sf(sum_sq, k),
                };
                if d.drift_z.abs() > DRIFT_Z_LIMIT || d.dispersion_p < DISPERSION_P_LIMIT {
                    warnings.push(format!(
                        "neutral pool is not neutral: the {} undeclared units have mean z {:.2} \
                         (drift {:.2}) and mean squared z {:.2} (p {:.2e}). Causal units too weak \
                         to declare are still in the pool (polygenic resistance), or unit rates \
                         are not proportional across samples. Do not read undeclared units as null.",
                        d.undeclared_units, d.mean_z, d.drift_z, d.dispersion, d.dispersion_p
                    ));
                }
                diagnostics = Some(d);
            }
        }
        let remaining_significant = round_tests
            .iter()
            .filter(|t| t.p_omnibus < threshold)
            .count();
        let total_significant_units = declared.len() + remaining_significant;
        let declared_cap_hit = declared.len() >= cfg.max_declared && remaining_significant > 0;
        if declared_cap_hit && cfg.max_declared > 0 {
            warnings.push(format!(
                "declared unit cap ({}) reached with {} additional significant unit(s) \
                 remaining ({} total significant)",
                cfg.max_declared, remaining_significant, total_significant_units
            ));
        }
        for test in round_tests {
            let unit = test.unit as usize;
            settled[unit] = Some(test);
        }
        break (declared_cap_hit, total_significant_units);
    };

    BurdenScanReport {
        contract: CONTRACT,
        guard: cfg.guard,
        alpha: cfg.alpha,
        unit_threshold: threshold,
        samples: frame.n_masked,
        informative_samples: frame.n_active,
        clusters: frame.n_clusters,
        rounds,
        declared_units: declared.iter().map(|d| d.unit as u32).collect(),
        declared_cap_hit,
        total_significant_units,
        units: settled.into_iter().flatten().collect(),
        neutral_pool: diagnostics,
        warnings,
    }
}

/// Integer strata of the pool count over the active samples. Counts at or
/// above `cap` share a stratum, and from the top down a stratum is closed
/// once it has `min_stratum` samples and both outcomes. Level 0 is the
/// lowest count.
fn pool_strata(total: &[u32], frame: &Frame, cap: usize, min_stratum: usize) -> (Vec<u32>, usize) {
    let cap = cap.max(1);
    let mut size = vec![0usize; cap + 1];
    let mut positive = vec![0usize; cap + 1];
    for i in 0..frame.n {
        if frame.active[i] {
            let t = (total[i] as usize).min(cap);
            size[t] += 1;
            positive[t] += usize::from(frame.y[i]);
        }
    }
    let mut bin_of = vec![0u32; cap + 1];
    let mut bins = 0u32;
    let mut open_until = cap + 1;
    let (mut n_open, mut pos_open) = (0usize, 0usize);
    for t in (0..=cap).rev() {
        n_open += size[t];
        pos_open += positive[t];
        if n_open >= min_stratum && pos_open > 0 && pos_open < n_open {
            for b in &mut bin_of[t..open_until] {
                *b = bins;
            }
            bins += 1;
            open_until = t;
            (n_open, pos_open) = (0, 0);
        }
    }
    // Counts left open at the bottom join the lowest closed stratum.
    let lowest = bins.saturating_sub(1);
    for b in &mut bin_of[..open_until] {
        *b = lowest;
    }
    let bins = bins.max(1);
    let level = (0..frame.n)
        .map(|i| {
            if frame.active[i] {
                bins - 1 - bin_of[(total[i] as usize).min(cap)]
            } else {
                0
            }
        })
        .collect();
    (level, bins as usize)
}

fn test_unit(
    null: &NullModel,
    frame: &Frame,
    sites: &BitMatrix,
    units: &UnitCollapse,
    aa: Option<&AaStates>,
    unit: usize,
    min_carriers: usize,
) -> UnitTest {
    let any = frame.sparse_bits(units.any_lof[unit].words());
    let carriers = any.idx.len();
    let mut test = UnitTest {
        unit: unit as u32,
        carriers: carriers as u32,
        tested_sites: 0,
        z_lof: 0.0,
        p_lof: 1.0,
        z_count: 0.0,
        p_count: 1.0,
        p_skat: 1.0,
        p_skat_o: 1.0,
        skat_o_rho: 0.0,
        p_vc_perp: 1.0,
        p_aa: None,
        aa_state: None,
        p_omnibus: 1.0,
        declared_round: None,
        spa_fallback: false,
    };
    if carriers >= min_carriers && frame.n_active - carriers >= min_carriers {
        let lof = null.score(&any);
        (test.z_lof, test.p_lof) = (lof.z, lof.p);
        test.spa_fallback |= lof.spa_fallback;
        let count = SparseCol {
            val: any
                .idx
                .iter()
                .map(|&i| f64::from(units.count_lof[unit][i as usize]))
                .collect(),
            idx: any.idx,
        };
        let burden = null.score(&count);
        (test.z_count, test.p_count) = (burden.z, burden.p);
        test.spa_fallback |= burden.spa_fallback;
        let cols: Vec<SparseCol> = units.sites_of_unit[unit]
            .iter()
            .map(|&s| frame.sparse_bits(sites.row(s as usize)))
            .filter(|c| !c.idx.is_empty())
            .collect();
        test.tested_sites = cols.len() as u32;
        let kernel = kernel_tests(null, &cols, burden.p);
        test.p_skat = kernel.p_skat;
        test.p_skat_o = kernel.p_skat_o;
        test.skat_o_rho = kernel.rho;
        test.p_vc_perp = kernel.p_vc_perp;
    }
    let mut components = vec![test.p_lof, test.p_vc_perp];
    if let Some(aa) = aa {
        let states: Vec<usize> = (0..aa.unit_of_state.len())
            .filter(|&s| aa.unit_of_state[s] as usize == unit)
            .collect();
        let mut best: Option<(f64, usize, bool)> = None;
        for &s in &states {
            let col = frame.sparse_bits(aa.states.row(s));
            let k = col.idx.len();
            if k < min_carriers || frame.n_active - k < min_carriers {
                continue;
            }
            let stat = null.score(&col);
            if best.is_none_or(|(b, _, _)| stat.p < b) {
                best = Some((stat.p, s, stat.spa_fallback));
            }
        }
        if let Some((p, s, aa_fallback)) = best {
            let p_aa = (p * states.len() as f64).min(1.0);
            test.p_aa = Some(p_aa);
            test.aa_state = Some(s as u32);
            test.spa_fallback |= aa_fallback;
            components.push(p_aa);
        }
    }
    let smallest = components.iter().fold(1.0f64, |m, &p| m.min(p));
    test.p_omnibus = (smallest * components.len() as f64).min(1.0);
    test
}

struct KernelTests {
    p_skat: f64,
    p_skat_o: f64,
    rho: f64,
    p_vc_perp: f64,
}

struct QuadContext<'a> {
    null: &'a NullModel,
    /// Non-zero `(sample_idx, site_idx, value)` entries sorted by `(sample_idx, site_idx)`.
    hits: &'a [(u32, u32, f64)],
    /// Distinct active carrier sample indices sorted ascending.
    carriers: &'a [usize],
    /// Site projection coefficients `a_proj[j * p + c]`, shape `m x p`.
    a_proj: &'a [f64],
    m: usize,
}

/// Finite-sample binary quadratic-form p-value for `Q = r^T A r` where
/// `A = G_tilde R G_tilde^T`, `M = R K` (or any matrix sharing the eigenvalues
/// of `A V`), and `B = R K R`. Computes exact Bernoulli mean, exact finite-sample
/// variance including the fourth-cumulant term `sum_i A_ii^2 v_i (1 - 6 v_i)`,
/// and exact third cumulant without materializing the `n x n` matrix `A`.
fn binary_quadratic_sf(
    ctx: &QuadContext<'_>,
    r_mat: &[f64],
    m_mat: &[f64],
    b_mat: &[f64],
    q: f64,
) -> f64 {
    let m = ctx.m;
    let p = ctx.null.design.p;
    let n = ctx.null.active.len();
    let traces = trace_power_sums(m_mat, m);

    let mut q_r = vec![0.0; m * p];
    let mut q_b = vec![0.0; m * p];
    for j in 0..m {
        for k in 0..m {
            let r_jk = r_mat[j * m + k];
            let b_jk = b_mat[j * m + k];
            if r_jk == 0.0 && b_jk == 0.0 {
                continue;
            }
            let a_row = &ctx.a_proj[k * p..(k + 1) * p];
            let qr_row = &mut q_r[j * p..(j + 1) * p];
            let qb_row = &mut q_b[j * p..(j + 1) * p];
            for c in 0..p {
                qr_row[c] += r_jk * a_row[c];
                qb_row[c] += b_jk * a_row[c];
            }
        }
    }
    let mut p_r = vec![0.0; p * p];
    let mut p_b = vec![0.0; p * p];
    for k in 0..m {
        let a_row = &ctx.a_proj[k * p..(k + 1) * p];
        let qr_row = &q_r[k * p..(k + 1) * p];
        let qb_row = &q_b[k * p..(k + 1) * p];
        for c in 0..p {
            let a_kc = a_row[c];
            if a_kc == 0.0 {
                continue;
            }
            for d in 0..p {
                p_r[c * p + d] += a_kc * qr_row[d];
                p_b[c * p + d] += a_kc * qb_row[d];
            }
        }
    }

    let use_carrier_cubic = ctx.carriers.len() <= CUBIC_CARRIER_CAP;
    let mut mean = 0.0;
    let mut var_excess = 0.0;
    let mut k3_a3k6 = 0.0;
    let mut k3_ak4u = 0.0;
    let mut k3_cub = 0.0;
    let mut z_g = vec![0.0; m];
    let mut z_x = vec![0.0; p];
    let mut hit_pos = 0usize;

    for i in 0..n {
        while hit_pos < ctx.hits.len() && (ctx.hits[hit_pos].0 as usize) < i {
            hit_pos += 1;
        }
        let hit_start = hit_pos;
        while hit_pos < ctx.hits.len() && (ctx.hits[hit_pos].0 as usize) == i {
            hit_pos += 1;
        }
        if !ctx.null.active[i] {
            continue;
        }
        let sample_hits = &ctx.hits[hit_start..hit_pos];
        let mut a_i = 0.0;
        let mut u_ku_i = 0.0;
        for (c, xc) in ctx.null.design.row(i) {
            for (d, xd) in ctx.null.design.row(i) {
                let xx = xc * xd;
                a_i += xx * p_r[c * p + d];
                u_ku_i += xx * p_b[c * p + d];
            }
        }
        if !sample_hits.is_empty() {
            for &(_, j, gj) in sample_hits {
                let ju = j as usize;
                for &(_, k, gk) in sample_hits {
                    let gg = gj * gk;
                    let ku = k as usize;
                    a_i += gg * r_mat[ju * m + ku];
                    u_ku_i += gg * b_mat[ju * m + ku];
                }
                for (c, xc) in ctx.null.design.row(i) {
                    let gx = 2.0 * gj * xc;
                    a_i -= gx * q_r[ju * p + c];
                    u_ku_i -= gx * q_b[ju * p + c];
                }
            }
        }
        if a_i < 0.0 {
            a_i = 0.0;
        }
        let mu_i = ctx.null.mu[i];
        let w_i = mu_i * (1.0 - mu_i);
        let fpc = ctx.null.sample_fpc(i);
        let v_i = ctx.null.w_eff[i];
        let fpc2 = fpc * fpc;
        let k3_i = fpc * fpc.sqrt() * w_i * (1.0 - 2.0 * mu_i);
        let k4_i = fpc2 * w_i * (1.0 - 6.0 * w_i);
        let k6_i = fpc2 * fpc * w_i * (1.0 - 30.0 * w_i + 120.0 * w_i * w_i);

        mean += a_i * v_i;
        var_excess += a_i * a_i * k4_i;
        let a3 = a_i * a_i * a_i;
        k3_a3k6 += a3 * k6_i;
        k3_ak4u += a_i * k4_i * u_ku_i;
        let ak3 = a_i * k3_i;
        for &(_, j, gj) in sample_hits {
            z_g[j as usize] += ak3 * gj;
        }
        for (c, xc) in ctx.null.design.row(i) {
            z_x[c] += ak3 * xc;
        }
        if !(use_carrier_cubic && !sample_hits.is_empty()) {
            k3_cub += a3 * k3_i * k3_i;
        }
    }

    let mut z = z_g;
    for j in 0..m {
        z[j] -= dot(&ctx.a_proj[j * p..(j + 1) * p], &z_x);
    }
    let mut k3_w = 0.0;
    for j in 0..m {
        let zj = z[j];
        if zj == 0.0 {
            continue;
        }
        for k in 0..m {
            k3_w += zj * r_mat[j * m + k] * z[k];
        }
    }

    if use_carrier_cubic && !ctx.carriers.is_empty() {
        let nc = ctx.carriers.len();
        let mut tg = vec![0.0; nc * m];
        let mut k3_c = vec![0.0; nc];
        let mut hpos = 0usize;
        for (ci, &i) in ctx.carriers.iter().enumerate() {
            let mu_i = ctx.null.mu[i];
            let w_i = mu_i * (1.0 - mu_i);
            let fpc = ctx.null.sample_fpc(i);
            k3_c[ci] = fpc * fpc.sqrt() * w_i * (1.0 - 2.0 * mu_i);
            let row = &mut tg[ci * m..(ci + 1) * m];
            for (c, xc) in ctx.null.design.row(i) {
                for j in 0..m {
                    row[j] -= xc * ctx.a_proj[j * p + c];
                }
            }
            while hpos < ctx.hits.len() && (ctx.hits[hpos].0 as usize) < i {
                hpos += 1;
            }
            while hpos < ctx.hits.len() && (ctx.hits[hpos].0 as usize) == i {
                row[ctx.hits[hpos].1 as usize] += ctx.hits[hpos].2;
                hpos += 1;
            }
        }
        let mut r_tg = vec![0.0; nc * m];
        for ci in 0..nc {
            let src = &tg[ci * m..(ci + 1) * m];
            let dst = &mut r_tg[ci * m..(ci + 1) * m];
            for j in 0..m {
                dst[j] = dot(&r_mat[j * m..(j + 1) * m], src);
            }
        }
        for ci in 0..nc {
            let t_ci = &tg[ci * m..(ci + 1) * m];
            let k3_ci = k3_c[ci];
            let a_diag = dot(t_ci, &r_tg[ci * m..(ci + 1) * m]);
            k3_cub += a_diag * a_diag * a_diag * k3_ci * k3_ci;
            for cj in ci + 1..nc {
                let a_ij = dot(t_ci, &r_tg[cj * m..(cj + 1) * m]);
                k3_cub += 2.0 * a_ij * a_ij * a_ij * k3_ci * k3_c[cj];
            }
        }
    }

    let var = 2.0 * traces[1] + var_excess;
    let k3 = 8.0 * traces[2] + k3_a3k6 + 12.0 * k3_ak4u + 6.0 * k3_w + 4.0 * k3_cub;
    moment_matched_chi2_sf(q, mean, var, k3, traces[1], traces[3])
}

/// SKAT, the SKAT-O grid and the burden-orthogonal variance component for
/// one unit's sites, with flat site weights. The site scores have
/// covariance `K = G' W_eff G - G' W_eff X (X' W_eff X)^-1 X' W_eff G`; each
/// quadratic form is calibrated with exact finite-sample binary moments
/// (Bernoulli excess variance and third cumulant) so rare/skewed binary
/// outcomes stay well-calibrated.
fn kernel_tests(null: &NullModel, cols: &[SparseCol], p_count: f64) -> KernelTests {
    let m = cols.len();
    let p = null.design.p;
    let mut out = KernelTests {
        p_skat: 1.0,
        p_skat_o: 1.0,
        rho: 0.0,
        p_vc_perp: 1.0,
    };
    if m == 0 {
        return out;
    }
    let Some(chol) = null.chol_eff.as_ref() else {
        return out;
    };
    let mut score = vec![0.0; m];
    let mut u = vec![0.0; m * p];
    let mut a = vec![0.0; m * p];
    let mut hits: Vec<(u32, u32, f64)> = Vec::new();
    for (j, col) in cols.iter().enumerate() {
        for (&i, &g) in col.idx.iter().zip(&col.val) {
            score[j] += g * null.resid[i as usize];
            let wg = null.w_eff[i as usize] * g;
            for (c, x) in null.design.row(i as usize) {
                u[j * p + c] += wg * x;
            }
            hits.push((i, j as u32, g));
        }
        a[j * p..(j + 1) * p].copy_from_slice(&u[j * p..(j + 1) * p]);
        chol.solve(&mut a[j * p..(j + 1) * p]);
    }
    let mut kern = vec![0.0; m * m];
    hits.sort_unstable_by_key(|h| (h.0, h.1));
    let mut carriers: Vec<usize> = Vec::new();
    let mut lo = 0;
    while lo < hits.len() {
        let sample = hits[lo].0 as usize;
        let mut hi = lo;
        while hi < hits.len() && hits[hi].0 == hits[lo].0 {
            hi += 1;
        }
        if null.active[sample] {
            carriers.push(sample);
        }
        let w = null.w_eff[sample];
        for x in &hits[lo..hi] {
            for z in &hits[lo..hi] {
                kern[x.1 as usize * m + z.1 as usize] += w * x.2 * z.2;
            }
        }
        lo = hi;
    }
    for j in 0..m {
        for k in 0..m {
            kern[j * m + k] -= dot(&u[j * p..(j + 1) * p], &a[k * p..(k + 1) * p]);
        }
    }

    let row_sum: Vec<f64> = (0..m)
        .map(|j| kern[j * m..(j + 1) * m].iter().sum())
        .collect();
    let total: f64 = row_sum.iter().sum();
    let sum_s: f64 = score.iter().sum();
    let sum_s2: f64 = score.iter().map(|s| s * s).sum();

    let ctx = QuadContext {
        null,
        hits: &hits,
        carriers: &carriers,
        a_proj: &a,
        m,
    };

    let mut best = (f64::INFINITY, 0.0);
    for rho in SKAT_O_RHOS {
        let q = (1.0 - rho) * sum_s2 + rho * sum_s * sum_s;
        let p_rho = if rho >= 1.0 {
            if total > 0.0 { p_count } else { 1.0 }
        } else {
            let mut r_mat = vec![rho; m * m];
            for j in 0..m {
                r_mat[j * m + j] = 1.0;
            }
            let mut m_mat = vec![0.0; m * m];
            for j in 0..m {
                for k in 0..m {
                    m_mat[j * m + k] = (1.0 - rho) * kern[j * m + k] + rho * row_sum[k];
                }
            }
            let mut b_mat = vec![0.0; m * m];
            for j in 0..m {
                let m_rs = (1.0 - rho) * row_sum[j] + rho * total;
                for k in 0..m {
                    b_mat[j * m + k] = (1.0 - rho) * m_mat[j * m + k] + rho * m_rs;
                }
            }
            binary_quadratic_sf(&ctx, &r_mat, &m_mat, &b_mat, q)
        };
        if rho == 0.0 {
            out.p_skat = p_rho;
        }
        if p_rho < best.0 {
            best = (p_rho, rho);
        }
    }
    out.p_skat_o = (best.0 * SKAT_O_RHOS.len() as f64).min(1.0);
    out.rho = best.1;

    out.p_vc_perp = if total > 1e-12 && m > 1 {
        let mut perp = kern.clone();
        for j in 0..m {
            for k in 0..m {
                perp[j * m + k] -= row_sum[j] * row_sum[k] / total;
            }
        }
        let c_vec: Vec<f64> = row_sum.iter().map(|&rs| rs / total).collect();
        let c2: f64 = c_vec.iter().map(|&c| c * c).sum();
        let mut r_perp = vec![0.0; m * m];
        for j in 0..m {
            for k in 0..m {
                r_perp[j * m + k] = f64::from(u8::from(j == k)) - c_vec[j] - c_vec[k] + c2;
            }
        }
        let pc: Vec<f64> = (0..m)
            .map(|j| dot(&perp[j * m..(j + 1) * m], &c_vec))
            .collect();
        let cpc = dot(&c_vec, &pc);
        let mut b_perp = vec![0.0; m * m];
        for j in 0..m {
            for k in 0..m {
                b_perp[j * m + k] = perp[j * m + k] - pc[j] - pc[k] + cpc;
            }
        }
        let q: f64 = (0..m)
            .map(|j| {
                let s = score[j] - c_vec[j] * sum_s;
                s * s
            })
            .sum();
        binary_quadratic_sf(&ctx, &r_perp, &perp, &b_perp, q)
    } else {
        1.0
    };
    out
}

/// Traces of the first four powers of a square matrix.
fn trace_power_sums(mat: &[f64], m: usize) -> [f64; 4] {
    let mut sq = vec![0.0; m * m];
    for i in 0..m {
        for k in 0..m {
            let a = mat[i * m + k];
            if a != 0.0 {
                for j in 0..m {
                    sq[i * m + j] += a * mat[k * m + j];
                }
            }
        }
    }
    let mut c = [0.0; 4];
    for i in 0..m {
        c[0] += mat[i * m + i];
        c[1] += sq[i * m + i];
        for j in 0..m {
            c[2] += sq[i * m + j] * mat[j * m + i];
            c[3] += sq[i * m + j] * sq[j * m + i];
        }
    }
    c
}

/// Score of one feature column given cluster.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct ColumnScore {
    pub column: u32,
    pub carriers: u32,
    pub z: f64,
    pub p: f64,
    /// True when the saddlepoint p-value fell back to the normal p-value.
    pub spa_fallback: bool,
}

/// Tests every row of `features` given one intercept per cluster. Rows with
/// fewer than `min_carriers` carriers or non-carriers among the informative
/// samples get z 0 and p 1.
pub fn cluster_conditioned_scores(
    cohort: &Cohort<'_>,
    features: &BitMatrix,
    min_carriers: usize,
) -> Vec<ColumnScore> {
    let frame = Frame::new(cohort);
    assert_eq!(features.cols, frame.n, "features must cover the cohort");
    let design = Design::build(frame.n, &[frame.cluster_factor()], &[]);
    let null = NullModel::fit(design, &frame);
    sweep(&null, &frame, features, min_carriers)
}

fn sweep(
    null: &NullModel,
    frame: &Frame,
    features: &BitMatrix,
    min_carriers: usize,
) -> Vec<ColumnScore> {
    (0..features.rows)
        .map(|r| {
            let col = frame.sparse_bits(features.row(r));
            let carriers = col.idx.len();
            let testable = carriers >= min_carriers && frame.n_active - carriers >= min_carriers;
            let stat = if testable {
                null.score(&col)
            } else {
                ScoreStat {
                    z: 0.0,
                    p: 1.0,
                    var: 0.0,
                    spa_fallback: false,
                }
            };
            ColumnScore {
                column: r as u32,
                carriers: carriers as u32,
                z: stat.z,
                p: stat.p,
                spa_fallback: stat.spa_fallback,
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Component C: familiar neighborhood
// ---------------------------------------------------------------------------

/// One curated per-locus summary: presence, log2 copy, any-truncation,
/// promoter state and the like.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FamiliarFeature {
    pub name: String,
    pub values: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct NeighborhoodConfig {
    pub alpha: f64,
    /// A product or a Block K column needs this many carriers and
    /// non-carriers, and a product must differ from each of its two
    /// features in this many samples.
    pub min_cell: usize,
    pub max_pairs: usize,
    pub max_block_k_hits: usize,
}

impl Default for NeighborhoodConfig {
    fn default() -> Self {
        NeighborhoodConfig {
            alpha: 0.05,
            min_cell: 5,
            max_pairs: 8,
            max_block_k_hits: 8,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct PairHit {
    pub a: String,
    pub b: String,
    pub carriers: u32,
    pub z: f64,
    pub chi_square: f64,
    pub p: f64,
    /// True when the saddlepoint p-value fell back to the normal p-value.
    pub spa_fallback: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BlockKHit {
    pub column: u32,
    pub carriers: u32,
    pub z: f64,
    pub p: f64,
    /// True when the saddlepoint p-value fell back to the normal p-value.
    pub spa_fallback: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Coefficient {
    pub term: String,
    pub estimate: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct NeighborhoodReport {
    pub contract: &'static str,
    pub samples: usize,
    pub informative_samples: usize,
    pub clusters: usize,
    /// Familiar features that vary; these are the catalog main effects.
    pub catalog_terms: Vec<String>,
    pub narrowed_pairs: usize,
    pub pair_alpha: f64,
    pub pairs: Vec<PairHit>,
    pub block_k_tested: usize,
    pub block_k_alpha: f64,
    pub block_k_hits: Vec<BlockKHit>,
    /// Mean in-sample log-loss of the catalog model and of the final one.
    pub catalog_log_loss: f64,
    pub final_log_loss: f64,
    /// Log-odds of every term of the final model, cluster intercepts aside.
    pub coefficients: Vec<Coefficient>,
    /// True when the Stage 1 or refitted neighborhood null IRLS failed to
    /// converge, gating further interaction or Block K scoring.
    #[serde(default)]
    pub interaction_null_unconverged: bool,
}

/// Two-tier search around a curated list of familiar loci.
///
/// Stage 1 fits the familiar features as main effects with one intercept
/// per cluster. Tier 2A scores the product of every pair of familiar
/// features against that model and keeps, one at a time, those below
/// `alpha / pairs`. Tier 2B scores every Block K row against the model with
/// the kept pairs and keeps, one at a time, those below `alpha / rows`.
/// Each kept term joins the model before the next scan. The cluster
/// intercepts are what keep Tier 2B silent on a Block K with lineage
/// structure and no effect.
///
/// A locus missing from `familiar` cannot enter a pair; Tier 2B can then
/// only find its sites as main effects.
pub fn familiar_neighborhood_search(
    cohort: &Cohort<'_>,
    familiar: &[FamiliarFeature],
    block_k: &BitMatrix,
    cfg: &NeighborhoodConfig,
) -> NeighborhoodReport {
    let frame = Frame::new(cohort);
    let n = frame.n;
    assert_eq!(block_k.cols, n, "Block K must cover the cohort");
    let varies = |v: &[f64]| {
        let mut seen = (0..n).filter(|&i| frame.active[i]).map(|i| v[i]);
        seen.next().is_some_and(|first| seen.any(|x| x != first))
    };
    let mains: Vec<&FamiliarFeature> = familiar
        .iter()
        .inspect(|f| assert_eq!(f.values.len(), n, "familiar feature length"))
        .filter(|f| varies(&f.values))
        .collect();
    let catalog_terms: Vec<String> = mains.iter().map(|f| f.name.clone()).collect();
    let mut terms = catalog_terms.clone();
    let mut columns: Vec<Vec<f64>> = mains.iter().map(|f| f.values.clone()).collect();
    let fit = |columns: &[Vec<f64>]| {
        let dense: Vec<&[f64]> = columns.iter().map(Vec::as_slice).collect();
        NullModel::fit(Design::build(n, &[frame.cluster_factor()], &dense), &frame)
    };
    let mut null = fit(&columns);
    let catalog_log_loss = null.log_loss(&frame);
    let mut interaction_null_unconverged = !null.converged;

    // Tier 2A: products inside the familiar neighborhood.
    let mut candidates: Vec<(usize, usize, Vec<f64>)> = Vec::new();
    for a in 0..mains.len() {
        for b in a + 1..mains.len() {
            let product = product_column(&mains[a].values, &mains[b].values, &frame, cfg.min_cell);
            if let Some(product) = product {
                candidates.push((a, b, product));
            }
        }
    }
    let narrowed_pairs = candidates.len();
    let pair_alpha = cfg.alpha / narrowed_pairs.max(1) as f64;
    let mut pairs = Vec::new();
    while null.converged && pairs.len() < cfg.max_pairs {
        let best = candidates
            .iter()
            .enumerate()
            .filter_map(|(k, c)| {
                let col = frame.sparse_dense(&c.2);
                let (exp_pos, exp_neg) = expected_cell_counts(&null, &col);
                if exp_pos < INTERACTION_MIN_EXPECTED || exp_neg < INTERACTION_MIN_EXPECTED {
                    return None;
                }
                let stat = null.score(&col);
                if !stat.var.is_finite() || stat.var < INTERACTION_MIN_VAR {
                    return None;
                }
                Some((k, col.idx.len(), stat))
            })
            .min_by(|x, y| x.2.p.total_cmp(&y.2.p).then(x.0.cmp(&y.0)));
        let Some((k, carriers, stat)) = best.filter(|b| b.2.p < pair_alpha) else {
            break;
        };
        let (a, b, product) = candidates.remove(k);
        pairs.push(PairHit {
            a: mains[a].name.clone(),
            b: mains[b].name.clone(),
            carriers: carriers as u32,
            z: stat.z,
            chi_square: stat.z * stat.z,
            p: stat.p,
            spa_fallback: stat.spa_fallback,
        });
        terms.push(format!("{} x {}", mains[a].name, mains[b].name));
        columns.push(product);
        null = fit(&columns);
        if !null.converged {
            interaction_null_unconverged = true;
            break;
        }
    }

    // Tier 2B: anonymous Block K rows on what the familiar model leaves.
    let testable = |r: usize| {
        let k = ones(block_k.row(r))
            .filter(|&i| i < n && frame.active[i])
            .count();
        k >= cfg.min_cell && frame.n_active - k >= cfg.min_cell
    };
    let block_k_tested = (0..block_k.rows).filter(|&r| testable(r)).count();
    let block_k_alpha = cfg.alpha / block_k_tested.max(1) as f64;
    let mut block_k_hits: Vec<BlockKHit> = Vec::new();
    while null.converged && block_k_hits.len() < cfg.max_block_k_hits {
        let best = sweep(&null, &frame, block_k, cfg.min_cell)
            .into_iter()
            .filter(|s| block_k_hits.iter().all(|h| h.column != s.column))
            .min_by(|x, y| x.p.total_cmp(&y.p).then(x.column.cmp(&y.column)));
        let Some(hit) = best.filter(|s| s.p < block_k_alpha) else {
            break;
        };
        let row = block_k.row(hit.column as usize);
        columns.push(
            (0..n)
                .map(|i| f64::from(u8::from(bits::get(row, i))))
                .collect(),
        );
        terms.push(format!("block_k[{}]", hit.column));
        block_k_hits.push(BlockKHit {
            column: hit.column,
            carriers: hit.carriers,
            z: hit.z,
            p: hit.p,
            spa_fallback: hit.spa_fallback,
        });
        null = fit(&columns);
        if !null.converged {
            interaction_null_unconverged = true;
            break;
        }
    }

    let coefficients = terms
        .into_iter()
        .enumerate()
        .map(|(j, term)| Coefficient {
            term,
            estimate: null.beta[frame.n_clusters + j],
        })
        .collect();
    NeighborhoodReport {
        contract: CONTRACT,
        samples: frame.n_masked,
        informative_samples: frame.n_active,
        clusters: frame.n_clusters,
        catalog_terms,
        narrowed_pairs,
        pair_alpha,
        pairs,
        block_k_tested,
        block_k_alpha,
        block_k_hits,
        catalog_log_loss,
        final_log_loss: null.log_loss(&frame),
        coefficients,
        interaction_null_unconverged,
    }
}

/// Expected case and control counts under `null` inside the non-zero entries
/// of `col`.
fn expected_cell_counts(null: &NullModel, col: &SparseCol) -> (f64, f64) {
    let (mut exp_pos, mut exp_neg) = (0.0, 0.0);
    for &i in &col.idx {
        let mu = null.mu[i as usize];
        exp_pos += mu;
        exp_neg += 1.0 - mu;
    }
    (exp_pos, exp_neg)
}

/// The product of two familiar features, or `None` when it cannot be told
/// apart from a constant or from one of the two features.
fn product_column(a: &[f64], b: &[f64], frame: &Frame, min_cell: usize) -> Option<Vec<f64>> {
    let mut product = vec![0.0; frame.n];
    let (mut nonzero, mut zero, mut off_a, mut off_b) = (0, 0, 0, 0);
    for i in 0..frame.n {
        if !frame.active[i] {
            continue;
        }
        let v = a[i] * b[i];
        product[i] = v;
        if v != 0.0 {
            nonzero += 1;
        } else {
            zero += 1;
        }
        off_a += usize::from(v != a[i]);
        off_b += usize::from(v != b[i]);
    }
    [nonzero, zero, off_a, off_b]
        .iter()
        .all(|&c| c >= min_cell)
        .then_some(product)
}

// ---------------------------------------------------------------------------
// Component D: hierarchical silencing mixture
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct SilencingConfig {
    /// Fit the global rate; `false` holds it at 0.
    pub fit_global: bool,
    /// Fit one rate per family; `false` holds them at 0.
    pub fit_family: bool,
    /// Upper bound on every rate.
    pub r_max: f64,
    /// L2 penalty on the feature weights, on the scale of the summed
    /// log-likelihood.
    pub l2: f64,
    /// Pseudo-count of unsilenced carriers per family. It pulls a family
    /// rate to 0 when the data cannot tell it from the global rate.
    pub family_prior: f64,
    pub max_iters: usize,
    pub tol: f64,
    /// At or below `tau_lo` the call is susceptible, at or above `tau_hi`
    /// resistant, between them none.
    pub tau_lo: f64,
    pub tau_hi: f64,
}

impl Default for SilencingConfig {
    fn default() -> Self {
        SilencingConfig {
            fit_global: true,
            fit_family: true,
            r_max: 0.95,
            l2: 1e-3,
            family_prior: 2.0,
            max_iters: 4000,
            tol: 1e-6,
            tau_lo: 0.2,
            tau_hi: 0.8,
        }
    }
}

/// Logistic model whose carried determinants can be silenced.
///
/// With probability `r_global` nothing an isolate carries acts and it sits
/// at the baseline. Otherwise each carried family g is silenced on its own
/// with probability `r_family[g]`, and the families left act through the
/// logistic weights.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SilencingModel {
    pub intercept: f64,
    pub weights: Vec<f64>,
    pub family_of_column: Vec<u32>,
    pub r_global: f64,
    /// True when `fit_global` (or recalibration) placed `r_global` on the zero boundary (`0.0`).
    #[serde(default)]
    pub r_global_at_boundary: bool,
    pub r_family: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
}

/// Number of highest-impact carried families enumerated exactly when an
/// isolate carries more than `MAX_SILENCING_FAMILIES` families; remaining
/// carried families are absorbed via deterministic mean-field survival.
const OVERFLOW_EXACT_FAMILIES: usize = 6;

/// Split of one pattern's carried families into an exact subset-enumerated
/// core and a deterministic mean-field tail (empty when `carried.len() <= 16`).
struct PatternPartition {
    enum_slots: Vec<usize>,
    tail_slots: Vec<usize>,
    effects: Vec<f64>,
}

/// One distinct feature row with its outcome counts.
struct Pattern {
    x: Vec<f64>,
    /// Families with a non-zero column, ascending.
    carried: Vec<u32>,
    /// Non-zero columns of each carried family.
    columns: Vec<Vec<usize>>,
    resistant: f64,
    susceptible: f64,
}

impl Pattern {
    fn new(x: &[f64], family_of_column: &[u32]) -> Pattern {
        let mut carried: Vec<u32> = (0..x.len())
            .filter(|&c| x[c] != 0.0)
            .map(|c| family_of_column[c])
            .collect();
        carried.sort_unstable();
        carried.dedup();
        let columns = carried
            .iter()
            .map(|&g| {
                (0..x.len())
                    .filter(|&c| x[c] != 0.0 && family_of_column[c] == g)
                    .collect()
            })
            .collect();
        Pattern {
            x: x.to_vec(),
            carried,
            columns,
            resistant: 0.0,
            susceptible: 0.0,
        }
    }

    /// Partitions carried families into exact subset-enumerated slots and
    /// mean-field tail slots. When at most `MAX_SILENCING_FAMILIES` families
    /// are carried, every carried family is enumerated exactly.
    fn partition(&self, weights: &[f64], r_family: &[f64]) -> PatternPartition {
        let k = self.carried.len();
        let effects: Vec<f64> = self
            .columns
            .iter()
            .map(|cols| cols.iter().map(|&c| self.x[c] * weights[c]).sum())
            .collect();
        if k <= MAX_SILENCING_FAMILIES {
            return PatternPartition {
                enum_slots: (0..k).collect(),
                tail_slots: Vec::new(),
                effects,
            };
        }
        let mut ranked: Vec<_> = (0..k)
            .filter_map(|slot| {
                let g = self.carried[slot];
                let r = r_family[g as usize];
                if !r.is_finite() || r <= 0.0 || r >= 1.0 {
                    return None;
                }
                let e = effects[slot];
                let impact = r * (1.0 - r) * e * e;
                let cols = &self.columns[slot];
                let x_norm: f64 = cols.iter().map(|&c| self.x[c].abs()).sum();
                Some((impact, e.abs(), x_norm, g, slot))
            })
            .collect();
        ranked.sort_by(|a, b| {
            b.0.total_cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| b.2.total_cmp(&a.2))
                .then_with(|| a.3.cmp(&b.3))
        });
        let mut in_enum = vec![false; k];
        let mut enum_slots: Vec<usize> = ranked
            .into_iter()
            .take(OVERFLOW_EXACT_FAMILIES)
            .map(|(_, _, _, _, slot)| {
                in_enum[slot] = true;
                slot
            })
            .collect();
        enum_slots.sort_unstable();
        let tail_slots: Vec<usize> = (0..k).filter(|&slot| !in_enum[slot]).collect();
        PatternPartition {
            enum_slots,
            tail_slots,
            effects,
        }
    }

    /// Every subset of the enumerated carried families that can stay active, as
    /// `(subset mask, prior probability given no global silencing, eta, P(resistant))`.
    fn configurations(
        &self,
        intercept: f64,
        r_family: &[f64],
        part: &PatternPartition,
    ) -> Vec<(u32, f64, f64, f64)> {
        let k = part.enum_slots.len();
        let eta_tail: f64 = part
            .tail_slots
            .iter()
            .map(|&slot| (1.0 - r_family[self.carried[slot] as usize]) * part.effects[slot])
            .sum();
        (0..1u32 << k)
            .map(|mask| {
                let (mut prior, mut eta) = (1.0, intercept + eta_tail);
                for (bit, &slot) in part.enum_slots.iter().enumerate() {
                    let r = r_family[self.carried[slot] as usize];
                    if mask >> bit & 1 == 1 {
                        prior *= 1.0 - r;
                        eta += part.effects[slot];
                    } else {
                        prior *= r;
                    }
                }
                (mask, prior, eta, sigmoid(eta))
            })
            .collect()
    }

    /// P(resistant) when the isolate is not globally silenced.
    fn unsilenced_probability(&self, model: &SilencingModel) -> f64 {
        let part = self.partition(&model.weights, &model.r_family);
        self.configurations(model.intercept, &model.r_family, &part)
            .iter()
            .map(|&(_, prior, _, p)| prior * p)
            .sum()
    }
}

fn distinct_patterns(
    rows: &[Vec<f64>],
    resistant: &[bool],
    family_of_column: &[u32],
) -> Vec<Pattern> {
    let mut order: Vec<usize> = (0..rows.len()).collect();
    let compare = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .map(|(x, y)| x.total_cmp(y))
            .find(|o| o.is_ne())
            .unwrap_or(std::cmp::Ordering::Equal)
    };
    order.sort_by(|&a, &b| compare(&rows[a], &rows[b]).then(a.cmp(&b)));
    let mut patterns: Vec<Pattern> = Vec::new();
    for i in order {
        let fresh = patterns
            .last()
            .is_none_or(|p| compare(&p.x, &rows[i]).is_ne());
        if fresh {
            patterns.push(Pattern::new(&rows[i], family_of_column));
        }
        let last = patterns.last_mut().expect("a pattern was just pushed");
        if resistant[i] {
            last.resistant += 1.0;
        } else {
            last.susceptible += 1.0;
        }
    }
    patterns
}

#[derive(Clone)]
struct SilencingState {
    intercept: f64,
    weights: Vec<f64>,
    r_global: f64,
    r_family: Vec<f64>,
}

fn silencing_params_finite(st: &SilencingState) -> bool {
    st.intercept.is_finite()
        && st.r_global.is_finite()
        && st.weights.iter().all(|w| w.is_finite())
        && st.r_family.iter().all(|r| r.is_finite())
}

fn silencing_max_diff(a: &SilencingState, b: &SilencingState) -> f64 {
    let mut change = (a.intercept - b.intercept)
        .abs()
        .max((a.r_global - b.r_global).abs());
    for (x, y) in a.weights.iter().zip(&b.weights) {
        change = change.max((x - y).abs());
    }
    for (x, y) in a.r_family.iter().zip(&b.r_family) {
        change = change.max((x - y).abs());
    }
    change
}

fn pack_silencing_state(st: &SilencingState) -> Vec<f64> {
    let mut out = Vec::with_capacity(2 + st.weights.len() + st.r_family.len());
    out.push(st.intercept);
    out.extend_from_slice(&st.weights);
    out.push(st.r_global);
    out.extend_from_slice(&st.r_family);
    out
}

fn unpack_silencing_state(
    v: &[f64],
    n_cols: usize,
    n_families: usize,
    prev_rg: f64,
    cfg: &SilencingConfig,
) -> SilencingState {
    let intercept = v[0];
    let weights = v[1..1 + n_cols].to_vec();
    let rg_lo = SILENCING_BOUNDARY_FLOOR.min(cfg.r_max);
    let r_global = if cfg.fit_global {
        let raw = v[1 + n_cols];
        if prev_rg == 0.0 && raw <= 0.0 {
            0.0
        } else {
            raw.clamp(rg_lo, cfg.r_max)
        }
    } else {
        0.0
    };
    let rf_lo = 1e-12_f64.min(cfg.r_max);
    let r_family = if cfg.fit_family {
        v[2 + n_cols..2 + n_cols + n_families]
            .iter()
            .map(|&r| r.clamp(rf_lo, cfg.r_max))
            .collect()
    } else {
        vec![0.0; n_families]
    };
    SilencingState {
        intercept,
        weights,
        r_global,
        r_family,
    }
}

fn silencing_objective(patterns: &[Pattern], st: &SilencingState, cfg: &SilencingConfig) -> f64 {
    let baseline = sigmoid(st.intercept);
    let mut ll = 0.0;
    for pat in patterns {
        let part = pat.partition(&st.weights, &st.r_family);
        let unsilenced: f64 = pat
            .configurations(st.intercept, &st.r_family, &part)
            .iter()
            .map(|&(_, prior, _, p)| prior * p)
            .sum();
        let p = (st.r_global * baseline + (1.0 - st.r_global) * unsilenced)
            .clamp(PROB_EPS, 1.0 - PROB_EPS);
        if pat.resistant > 0.0 {
            ll += pat.resistant * p.ln();
        }
        if pat.susceptible > 0.0 {
            ll += pat.susceptible * (1.0 - p).ln();
        }
    }
    ll -= 0.5 * cfg.l2 * st.weights.iter().map(|w| w * w).sum::<f64>();
    if cfg.fit_family {
        for &r in &st.r_family {
            ll += cfg.family_prior * (1.0 - r).max(PROB_EPS).ln();
        }
    }
    ll
}

/// Directional derivative of the log-likelihood with respect to `r_global`
/// evaluated at the boundary `r_global = 0`. A non-positive value confirms
/// KKT optimality at the zero boundary.
fn global_silencing_zero_grad(patterns: &[Pattern], st: &SilencingState) -> f64 {
    let baseline = sigmoid(st.intercept);
    let mut grad = 0.0;
    for pat in patterns {
        if pat.carried.is_empty() {
            continue;
        }
        let part = pat.partition(&st.weights, &st.r_family);
        let unsilenced: f64 = pat
            .configurations(st.intercept, &st.r_family, &part)
            .iter()
            .map(|&(_, prior, _, p)| prior * p)
            .sum();
        let u = unsilenced.clamp(PROB_EPS, 1.0 - PROB_EPS);
        grad += pat.resistant * (baseline - u) / u + pat.susceptible * (u - baseline) / (1.0 - u);
    }
    grad
}

fn silencing_em_step(
    patterns: &[Pattern],
    before: &SilencingState,
    cfg: &SilencingConfig,
) -> (SilencingState, bool) {
    let n_cols = before.weights.len();
    let n_families = before.r_family.len();
    let d = 1 + n_cols;
    let mut cur = before.clone();
    if cfg.fit_global
        && cur.r_global == 0.0
        && cfg.r_max > 0.0
        && global_silencing_zero_grad(patterns, &cur) > 1e-6
    {
        cur.r_global = 1e-4_f64.min(cfg.r_max);
    }

    // E-step: posterior weight of each configuration of each pattern.
    let baseline = sigmoid(cur.intercept);
    let partitions: Vec<PatternPartition> = patterns
        .iter()
        .map(|pat| pat.partition(&cur.weights, &cur.r_family))
        .collect();
    let mut pseudo: Vec<(usize, Option<u32>, f64, f64)> = Vec::new();
    let (mut global_num, mut global_den) = (0.0, 0.0);
    let mut family_num = vec![0.0; n_families];
    let mut family_den = vec![0.0; n_families];
    for (index, (pat, part)) in patterns.iter().zip(&partitions).enumerate() {
        let configs = pat.configurations(cur.intercept, &cur.r_family, part);
        let unsilenced: f64 = configs.iter().map(|&(_, prior, _, p)| prior * p).sum();
        let p = (cur.r_global * baseline + (1.0 - cur.r_global) * unsilenced)
            .clamp(PROB_EPS, 1.0 - PROB_EPS);
        let global_r = pat.resistant * cur.r_global * baseline / p;
        let global_s = pat.susceptible * cur.r_global * (1.0 - baseline) / (1.0 - p);
        for &(mask, prior, eta, p_config) in &configs {
            let share = (1.0 - cur.r_global) * prior;
            let mut w_r = pat.resistant * share * p_config / p;
            let mut w_s = pat.susceptible * share * (1.0 - p_config) / (1.0 - p);
            for (bit, &slot) in part.enum_slots.iter().enumerate() {
                let g = pat.carried[slot] as usize;
                family_den[g] += w_r + w_s;
                if mask >> bit & 1 == 0 {
                    family_num[g] += w_r + w_s;
                }
            }
            for &slot in &part.tail_slots {
                let g = pat.carried[slot] as usize;
                let r = cur.r_family[g];
                let e = part.effects[slot];
                let p1 = sigmoid(eta + r * e);
                let p0 = sigmoid(eta - (1.0 - r) * e);
                let dr = r * p0 + (1.0 - r) * p1;
                let ds = r * (1.0 - p0) + (1.0 - r) * (1.0 - p1);
                let psil_r = if dr > 0.0 { r * p0 / dr } else { r };
                let psil_s = if ds > 0.0 { r * (1.0 - p0) / ds } else { r };
                family_den[g] += w_r + w_s;
                family_num[g] += w_r * psil_r + w_s * psil_s;
            }
            if mask == 0 && part.tail_slots.is_empty() {
                w_r += global_r;
                w_s += global_s;
            }
            pseudo.push((index, Some(mask), w_r, w_s));
        }
        if !part.tail_slots.is_empty() && (global_r > 0.0 || global_s > 0.0) {
            pseudo.push((index, None, global_r, global_s));
        }
        if !pat.carried.is_empty() {
            global_num += global_r + global_s;
            global_den += pat.resistant + pat.susceptible;
        }
    }

    // M-step: rates in closed form, weights by Newton steps.
    let mut next = cur.clone();
    if cfg.fit_global {
        if global_den > 0.0 {
            let mut cand = (global_num / global_den).clamp(0.0, cfg.r_max);
            if cand < SILENCING_BOUNDARY_FLOOR && cand <= cur.r_global {
                cand = 0.0;
            }
            next.r_global = cand;
        } else {
            next.r_global = 0.0;
        }
    }
    if cfg.fit_family {
        for g in 0..n_families {
            if family_den[g] > 0.0 {
                let r = family_num[g] / (family_den[g] + cfg.family_prior);
                next.r_family[g] = r.clamp(0.0, cfg.r_max);
            }
        }
    }
    let mut newton_failed = false;
    for _ in 0..3 {
        let mut grad = vec![0.0; d];
        let mut hess = vec![0.0; d * d];
        let mut entries: Vec<(usize, f64)> = Vec::new();
        for &(index, mask, w_r, w_s) in &pseudo {
            let pat = &patterns[index];
            let part = &partitions[index];
            entries.clear();
            entries.push((0, 1.0));
            if let Some(mask) = mask {
                for (bit, &slot) in part.enum_slots.iter().enumerate() {
                    if mask >> bit & 1 == 1 {
                        entries.extend(pat.columns[slot].iter().map(|&c| (1 + c, pat.x[c])));
                    }
                }
                for &slot in &part.tail_slots {
                    let keep = 1.0 - cur.r_family[pat.carried[slot] as usize];
                    if keep > 0.0 {
                        for &c in &pat.columns[slot] {
                            entries.push((1 + c, keep * pat.x[c]));
                        }
                    }
                }
            }
            let eta: f64 = entries
                .iter()
                .map(|&(j, x)| {
                    x * if j == 0 {
                        next.intercept
                    } else {
                        next.weights[j - 1]
                    }
                })
                .sum();
            let s = sigmoid(eta);
            let (r, h) = (w_r * (1.0 - s) - w_s * s, (w_r + w_s) * s * (1.0 - s));
            for &(j, x) in &entries {
                grad[j] += r * x;
                for &(j2, x2) in &entries {
                    hess[j * d + j2] += h * x * x2;
                }
            }
        }
        hess[0] += 1e-9;
        for c in 0..n_cols {
            grad[1 + c] -= cfg.l2 * next.weights[c];
            hess[(1 + c) * d + 1 + c] += cfg.l2;
        }
        let Some(chol) = Cholesky::factor(&hess, d) else {
            newton_failed = true;
            break;
        };
        chol.solve(&mut grad);
        let largest = grad.iter().fold(0.0f64, |m, s| m.max(s.abs()));
        if !largest.is_finite() {
            newton_failed = true;
            break;
        }
        let step_cap = if chol.jittered { 0.5 } else { 2.0 };
        let scale = if largest > step_cap {
            step_cap / largest
        } else {
            1.0
        };
        next.intercept += scale * grad[0];
        for c in 0..n_cols {
            next.weights[c] += scale * grad[1 + c];
        }
        if largest < 1e-10 {
            break;
        }
    }
    (next, newton_failed)
}

/// Fits the silencing mixture by expectation-maximization with SQUAREM
/// acceleration and clean boundary-zero detection.
///
/// `rows[i]` holds the feature values of isolate i and `family_of_column[c]`
/// the family of column c; a family is carried when any of its columns is
/// non-zero. With both `fit_global` and `fit_family` off this is a plain
/// logistic regression.
pub fn fit_hierarchical_r(
    rows: &[Vec<f64>],
    resistant: &[bool],
    family_of_column: &[u32],
    cfg: &SilencingConfig,
) -> SilencingModel {
    assert_eq!(rows.len(), resistant.len(), "one outcome per isolate");
    let n_cols = family_of_column.len();
    assert!(rows.iter().all(|r| r.len() == n_cols), "row width");
    let n_families = family_of_column
        .iter()
        .map(|&g| g as usize + 1)
        .max()
        .unwrap_or(0);
    let patterns = distinct_patterns(rows, resistant, family_of_column);

    let prevalence = resistant.iter().filter(|&&y| y).count() as f64 / rows.len().max(1) as f64;
    let prevalence = prevalence.clamp(0.01, 0.99);
    let mut state = SilencingState {
        intercept: (prevalence / (1.0 - prevalence)).ln(),
        weights: vec![0.0; n_cols],
        r_global: if cfg.fit_global {
            0.1_f64.min(cfg.r_max)
        } else {
            0.0
        },
        r_family: vec![
            if cfg.fit_family {
                0.1_f64.min(cfg.r_max)
            } else {
                0.0
            };
            n_families
        ],
    };
    let mut iterations = 0usize;
    let mut converged = false;

    for iteration in 1..=cfg.max_iters {
        iterations = iteration;
        let (s1, nf1) = silencing_em_step(&patterns, &state, cfg);
        if nf1 || !silencing_params_finite(&s1) {
            continue;
        }
        if silencing_max_diff(&s1, &state) < cfg.tol {
            state = s1;
            converged = true;
            break;
        }
        if !cfg.fit_global && !cfg.fit_family {
            state = s1;
            continue;
        }
        let (s2, nf2) = silencing_em_step(&patterns, &s1, cfg);
        if nf2 || !silencing_params_finite(&s2) {
            state = s1;
            continue;
        }
        if silencing_max_diff(&s2, &s1) < cfg.tol {
            state = s2;
            converged = true;
            break;
        }
        let t0 = pack_silencing_state(&state);
        let t1 = pack_silencing_state(&s1);
        let t2 = pack_silencing_state(&s2);
        let mut r_norm2 = 0.0;
        let mut v_norm2 = 0.0;
        let mut r_vec = Vec::with_capacity(t0.len());
        let mut v_vec = Vec::with_capacity(t0.len());
        for idx in 0..t0.len() {
            let r = t1[idx] - t0[idx];
            let v = (t2[idx] - t1[idx]) - r;
            r_norm2 += r * r;
            v_norm2 += v * v;
            r_vec.push(r);
            v_vec.push(v);
        }
        let mut accepted = false;
        if v_norm2 > 1e-24 && r_norm2 > 0.0 {
            let mut alpha = -(r_norm2 / v_norm2).sqrt().clamp(1.0, 50.0);
            if alpha < -1.0 - 1e-6 {
                let obj2 = silencing_objective(&patterns, &s2, cfg);
                if obj2.is_finite() {
                    for _ in 0..3 {
                        let tp: Vec<f64> = (0..t0.len())
                            .map(|idx| {
                                t0[idx] - 2.0 * alpha * r_vec[idx] + alpha * alpha * v_vec[idx]
                            })
                            .collect();
                        let sp = unpack_silencing_state(&tp, n_cols, n_families, s2.r_global, cfg);
                        if silencing_params_finite(&sp) {
                            let (s_stab, nf_s) = silencing_em_step(&patterns, &sp, cfg);
                            if !nf_s && silencing_params_finite(&s_stab) {
                                let obj_s = silencing_objective(&patterns, &s_stab, cfg);
                                if obj_s.is_finite() && obj_s >= obj2 - 1e-10 {
                                    state = s_stab;
                                    accepted = true;
                                    break;
                                }
                            }
                        }
                        alpha = 0.5 * (alpha - 1.0);
                        if alpha > -1.05 {
                            break;
                        }
                    }
                }
            }
        }
        if !accepted {
            state = s2;
        }
    }

    if cfg.fit_global
        && state.r_global > 0.0
        && state.r_global < SILENCING_BOUNDARY_FLOOR
        && global_silencing_zero_grad(&patterns, &state) <= 0.0
    {
        state.r_global = 0.0;
    }
    if cfg.fit_family {
        for r in &mut state.r_family {
            if *r < SILENCING_BOUNDARY_FLOOR {
                *r = 0.0;
            }
        }
    }
    let r_global_at_boundary = cfg.fit_global && state.r_global == 0.0;

    SilencingModel {
        intercept: state.intercept,
        weights: state.weights,
        family_of_column: family_of_column.to_vec(),
        r_global: state.r_global,
        r_global_at_boundary,
        r_family: state.r_family,
        iterations,
        converged,
    }
}

impl SilencingModel {
    /// P(resistant) for one isolate.
    pub fn predict(&self, row: &[f64]) -> f64 {
        assert_eq!(row.len(), self.weights.len(), "row width");
        let unsilenced = Pattern::new(row, &self.family_of_column).unsilenced_probability(self);
        self.r_global * sigmoid(self.intercept) + (1.0 - self.r_global) * unsilenced
    }

    /// The largest P(resistant) any isolate can get, however much it
    /// carries: the global rate leaves `r_global` of the carriers at the
    /// baseline.
    pub fn p_max(&self) -> f64 {
        1.0 - self.r_global * (1.0 - sigmoid(self.intercept))
    }

    /// Refits the global rate alone on target-domain isolates, with the
    /// weights and the family rates held. One number moves, so a few
    /// hundred labelled target isolates are enough.
    pub fn recalibrate_global_r(
        &self,
        rows: &[Vec<f64>],
        resistant: &[bool],
        cfg: &SilencingConfig,
    ) -> SilencingModel {
        assert_eq!(rows.len(), resistant.len(), "one outcome per isolate");
        let baseline = sigmoid(self.intercept);
        let unsilenced: Vec<f64> = rows
            .iter()
            .map(|row| Pattern::new(row, &self.family_of_column).unsilenced_probability(self))
            .collect();
        let loglik = |r: f64| -> f64 {
            unsilenced
                .iter()
                .zip(resistant)
                .map(|(&u, &y)| {
                    let p = (r * baseline + (1.0 - r) * u).clamp(PROB_EPS, 1.0 - PROB_EPS);
                    if y { p.ln() } else { (1.0 - p).ln() }
                })
                .sum()
        };
        // The likelihood is concave in r, so a golden-section search finds
        // its maximum on [0, r_max].
        let ratio = (5f64.sqrt() - 1.0) / 2.0;
        let (mut lo, mut hi) = (0.0, cfg.r_max);
        let mut left = hi - ratio * (hi - lo);
        let mut right = lo + ratio * (hi - lo);
        let (mut f_left, mut f_right) = (loglik(left), loglik(right));
        for _ in 0..80 {
            if f_left > f_right {
                hi = right;
                right = left;
                f_right = f_left;
                left = hi - ratio * (hi - lo);
                f_left = loglik(left);
            } else {
                lo = left;
                left = right;
                f_left = f_right;
                right = lo + ratio * (hi - lo);
                f_right = loglik(right);
            }
        }
        let inner = 0.5 * (lo + hi);
        let mut model = self.clone();
        if loglik(0.0) >= loglik(inner) || inner < SILENCING_BOUNDARY_FLOOR {
            model.r_global = 0.0;
            model.r_global_at_boundary = true;
        } else {
            model.r_global = inner;
            model.r_global_at_boundary = false;
        }
        model
    }
}

/// Mean prediction against observed rate in one carrier group.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SubgroupCalibration {
    /// `none`, `pure_family_<g>` or `multi`.
    pub group: String,
    pub isolates: usize,
    pub mean_predicted: f64,
    pub observed_rate: f64,
    pub signed_error: f64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SilencingReport {
    pub contract: &'static str,
    pub r_global: f64,
    #[serde(default)]
    pub r_global_at_boundary: bool,
    pub r_family: Vec<f64>,
    pub tau_lo: f64,
    pub tau_hi: f64,
    pub p_max: f64,
    /// False when `p_max` is under `tau_hi`: no isolate can be called
    /// resistant, and carriers above `tau_lo` get no call.
    pub resistant_calls_reachable: bool,
    pub isolates: usize,
    pub resistant_calls: usize,
    pub susceptible_calls: usize,
    pub abstentions: usize,
    /// Share of the resistant calls that are resistant.
    pub resistant_call_ppv: Option<f64>,
    pub log_loss: f64,
    /// Expected calibration error over 10 equal-width bins.
    pub ece: f64,
    pub subgroups: Vec<SubgroupCalibration>,
}

/// Scores `model` on labelled isolates and applies the abstention band.
/// The subgroup rows show calibration errors that cancel in the total.
pub fn silencing_report(
    model: &SilencingModel,
    rows: &[Vec<f64>],
    resistant: &[bool],
    cfg: &SilencingConfig,
) -> SilencingReport {
    assert_eq!(rows.len(), resistant.len(), "one outcome per isolate");
    let n_families = model.r_family.len();
    // Groups: none, one per family carried alone, several families.
    let mut groups = vec![(0usize, 0.0f64, 0usize); n_families + 2];
    let mut bins = [(0usize, 0.0f64, 0usize); 10];
    let (mut called_r, mut called_r_true, mut called_s) = (0, 0, 0);
    let mut loss = 0.0;
    for (row, &y) in rows.iter().zip(resistant) {
        let p = model.predict(row);
        if p >= cfg.tau_hi {
            called_r += 1;
            called_r_true += usize::from(y);
        } else if p <= cfg.tau_lo {
            called_s += 1;
        }
        let clamped = p.clamp(PROB_EPS, 1.0 - PROB_EPS);
        loss -= if y {
            clamped.ln()
        } else {
            (1.0 - clamped).ln()
        };
        let carried = Pattern::new(row, &model.family_of_column).carried;
        let group = match carried.as_slice() {
            [] => 0,
            [g] => 1 + *g as usize,
            _ => n_families + 1,
        };
        for slot in [&mut groups[group], &mut bins[((p * 10.0) as usize).min(9)]] {
            slot.0 += 1;
            slot.1 += p;
            slot.2 += usize::from(y);
        }
    }
    let n = rows.len().max(1) as f64;
    let ece = bins
        .iter()
        .filter(|b| b.0 > 0)
        .map(|b| (b.1 - b.2 as f64).abs() / n)
        .sum();
    let subgroups = groups
        .iter()
        .enumerate()
        .filter(|(_, g)| g.0 > 0)
        .map(|(index, g)| {
            let size = g.0 as f64;
            SubgroupCalibration {
                group: match index {
                    0 => "none".to_string(),
                    i if i == n_families + 1 => "multi".to_string(),
                    i => format!("pure_family_{}", i - 1),
                },
                isolates: g.0,
                mean_predicted: g.1 / size,
                observed_rate: g.2 as f64 / size,
                signed_error: (g.1 - g.2 as f64) / size,
            }
        })
        .collect();
    SilencingReport {
        contract: CONTRACT,
        r_global: model.r_global,
        r_global_at_boundary: model.r_global_at_boundary,
        r_family: model.r_family.clone(),
        tau_lo: cfg.tau_lo,
        tau_hi: cfg.tau_hi,
        p_max: model.p_max(),
        resistant_calls_reachable: model.p_max() >= cfg.tau_hi,
        isolates: rows.len(),
        resistant_calls: called_r,
        susceptible_calls: called_s,
        abstentions: rows.len() - called_r - called_s,
        resistant_call_ppv: (called_r > 0).then(|| called_r_true as f64 / called_r as f64),
        log_loss: loss / n,
        ece,
        subgroups,
    }
}

// ---------------------------------------------------------------------------
// Held-out scoring, unified composite model, standalone spec API & CV hooks
// ---------------------------------------------------------------------------

/// Call produced by applying the silencing abstention band `[tau_lo, tau_hi]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SilencingCall {
    Susceptible,
    Resistant,
    Abstain,
}

impl SilencingModel {
    /// Applies `[cfg.tau_lo, cfg.tau_hi]` to a resistance probability:
    /// `p >= tau_hi` -> `Resistant`, `p <= tau_lo` -> `Susceptible`, else `Abstain`.
    pub fn call_for_probability(p: f64, cfg: &SilencingConfig) -> SilencingCall {
        if p >= cfg.tau_hi {
            SilencingCall::Resistant
        } else if p <= cfg.tau_lo {
            SilencingCall::Susceptible
        } else {
            SilencingCall::Abstain
        }
    }

    /// Scores one isolate and applies the abstention band.
    pub fn predict_with_call(&self, row: &[f64], cfg: &SilencingConfig) -> (f64, SilencingCall) {
        let p = self.predict(row);
        (p, Self::call_for_probability(p, cfg))
    }
}

/// One held-out sample's silencing-aware prediction and abstention call.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HeldOutSample {
    pub index: usize,
    pub probability: f64,
    pub call: SilencingCall,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub truth: Option<bool>,
}

/// Calibrated held-out evaluation of a silencing-aware resistance model.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct HeldOutEvaluation {
    pub n: usize,
    pub called: usize,
    pub resistant_calls: usize,
    pub susceptible_calls: usize,
    pub abstentions: usize,
    pub abstention_rate: f64,
    pub coverage: f64,
    pub p_max: f64,
    pub resistant_calls_reachable: bool,
    /// Metrics over all held-out samples at the 0.5 cutoff (head-to-head vs rev14).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub all_metrics: Option<BinaryMetrics>,
    /// Metrics strictly over called (non-abstained) held-out samples.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub called_metrics: Option<BinaryMetrics>,
    /// Abstained samples split by true label, when truth is supplied.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub abstained_by_class: Option<NoCall>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub log_loss: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ece: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub silencing_report: Option<SilencingReport>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub samples: Vec<HeldOutSample>,
}

fn log_loss_and_ece(probs: &[f64], truth: &[bool]) -> (f64, f64) {
    assert_eq!(probs.len(), truth.len());
    if probs.is_empty() {
        return (0.0, 0.0);
    }
    let mut loss = 0.0;
    let mut bins = [(0usize, 0.0f64, 0usize); 10];
    for (&p, &y) in probs.iter().zip(truth) {
        let clamped = p.clamp(PROB_EPS, 1.0 - PROB_EPS);
        loss -= if y {
            clamped.ln()
        } else {
            (1.0 - clamped).ln()
        };
        let bin = &mut bins[((p * 10.0) as usize).min(9)];
        bin.0 += 1;
        bin.1 += p;
        bin.2 += usize::from(y);
    }
    let n = probs.len() as f64;
    let ece = bins
        .iter()
        .filter(|b| b.0 > 0)
        .map(|b| (b.1 - b.2 as f64).abs() / n)
        .sum();
    (loss / n, ece)
}

/// Evaluates `model` on held-out feature rows, computing silencing-aware
/// probabilities, abstention calls, calibration metrics, and both full-cohort
/// and called-only `BinaryMetrics` when `truth` is supplied.
pub fn evaluate_silencing_predictions(
    model: &SilencingModel,
    rows: &[Vec<f64>],
    sample_indices: &[usize],
    truth: Option<&[bool]>,
    cfg: &SilencingConfig,
    include_samples: bool,
) -> HeldOutEvaluation {
    assert_eq!(rows.len(), sample_indices.len());
    if let Some(t) = truth {
        assert_eq!(t.len(), rows.len());
    }
    let n = rows.len();
    let mut probs = Vec::with_capacity(n);
    let mut calls = Vec::with_capacity(n);
    let (mut resistant_calls, mut susceptible_calls, mut abstentions) = (0usize, 0usize, 0usize);
    let mut samples = if include_samples {
        Vec::with_capacity(n)
    } else {
        Vec::new()
    };
    for (pos, row) in rows.iter().enumerate() {
        let (p, call) = model.predict_with_call(row, cfg);
        match call {
            SilencingCall::Resistant => resistant_calls += 1,
            SilencingCall::Susceptible => susceptible_calls += 1,
            SilencingCall::Abstain => abstentions += 1,
        }
        probs.push(p);
        calls.push(call);
        if include_samples {
            samples.push(HeldOutSample {
                index: sample_indices[pos],
                probability: p,
                call,
                truth: truth.map(|t| t[pos]),
            });
        }
    }
    let called = resistant_calls + susceptible_calls;
    let abstention_rate = if n == 0 {
        0.0
    } else {
        abstentions as f64 / n as f64
    };
    let coverage = if n == 0 {
        0.0
    } else {
        called as f64 / n as f64
    };
    let (all_metrics, called_metrics, abstained_by_class, log_loss, ece, report) =
        if let Some(t) = truth {
            let all_m = (!t.is_empty()).then(|| binary_metrics(t, &probs, 0.5, true));
            let (called_t, called_p): (Vec<bool>, Vec<f64>) = t
                .iter()
                .zip(&probs)
                .zip(&calls)
                .filter(|((_, _), c)| **c != SilencingCall::Abstain)
                .map(|((&y, &p), _)| (y, p))
                .unzip();
            let called_m = (!called_t.is_empty())
                .then(|| binary_metrics(&called_t, &called_p, cfg.tau_hi, true));
            let abs_r = t
                .iter()
                .zip(&calls)
                .filter(|&(&y, &c)| y && c == SilencingCall::Abstain)
                .count();
            let abs_s = abstentions - abs_r;
            let (ll, e) = log_loss_and_ece(&probs, t);
            let sr = (!t.is_empty()).then(|| silencing_report(model, rows, t, cfg));
            (
                all_m,
                called_m,
                Some(NoCall {
                    resistant: abs_r,
                    susceptible: abs_s,
                }),
                Some(ll),
                Some(e),
                sr,
            )
        } else {
            (None, None, None, None, None, None)
        };
    HeldOutEvaluation {
        n,
        called,
        resistant_calls,
        susceptible_calls,
        abstentions,
        abstention_rate,
        coverage,
        p_max: model.p_max(),
        resistant_calls_reachable: model.p_max() >= cfg.tau_hi,
        all_metrics,
        called_metrics,
        abstained_by_class,
        log_loss,
        ece,
        silencing_report: report,
        samples,
    }
}

/// One predictive column retained by a fitted `BurdenNeighborhoodModel`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ModelFeature {
    /// Collapsed LoF presence (`any_lof`) of a declared burden unit.
    UnitAnyLof { unit: u32, name: String },
    /// Collapsed amino-acid state of a declared burden unit.
    UnitAaState { unit: u32, state: u32, name: String },
    /// Familiar catalog feature indexed into the `familiar` slice.
    Familiar { index: usize, name: String },
    /// Pairwise interaction between two familiar catalog features.
    FamiliarPair {
        a_index: usize,
        b_index: usize,
        name: String,
    },
    /// Anonymous Block K feature row discovered in Tier 2B.
    BlockK { column: u32, name: String },
}

impl ModelFeature {
    pub fn name(&self) -> &str {
        match self {
            ModelFeature::UnitAnyLof { name, .. }
            | ModelFeature::UnitAaState { name, .. }
            | ModelFeature::Familiar { name, .. }
            | ModelFeature::FamiliarPair { name, .. }
            | ModelFeature::BlockK { name, .. } => name,
        }
    }
}

/// Configuration for fitting a composite `BurdenNeighborhoodModel`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BurdenNeighborhoodConfig {
    pub burden: BurdenScanConfig,
    pub neighborhood: NeighborhoodConfig,
    pub silencing: SilencingConfig,
    /// Cap on distinct silencing families automatically assigned
    /// (`1..=MAX_TOTAL_SILENCING_FAMILIES`).
    pub max_silencing_families: usize,
    /// Cap on total predictive columns passed to `fit_hierarchical_r`.
    pub max_silencing_features: usize,
}

impl Default for BurdenNeighborhoodConfig {
    fn default() -> Self {
        Self {
            burden: BurdenScanConfig::default(),
            neighborhood: NeighborhoodConfig::default(),
            silencing: SilencingConfig::default(),
            max_silencing_families: DEFAULT_MAX_SILENCING_FAMILIES,
            max_silencing_features: DEFAULT_MAX_SILENCING_FEATURES,
        }
    }
}

/// Pre-collapsed unit inputs for `BurdenNeighborhoodModel::fit`.
/// `units` must have been collapsed strictly on `cohort.mask`.
pub struct BurdenUnitInputs<'a> {
    pub sites: &'a BitMatrix,
    pub units: &'a UnitCollapse,
    pub aa: Option<&'a AaStates>,
    pub unit_names: Option<&'a [String]>,
    pub unit_families: Option<&'a [Option<u32>]>,
}

/// Composite model uniting burden unit discovery (`scan_units`), familiar
/// neighborhood discovery (`familiar_neighborhood_search`), and hierarchical
/// silencing (`fit_hierarchical_r`), fit strictly on a training cohort mask
/// and ready to score held-out isolates.
#[derive(Clone, Debug, Serialize)]
pub struct BurdenNeighborhoodModel {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub burden_scan: Option<BurdenScanReport>,
    pub neighborhood: NeighborhoodReport,
    pub features: Vec<ModelFeature>,
    pub family_names: Vec<String>,
    pub silencing: SilencingModel,
    pub silencing_config: SilencingConfig,
}

fn validate_silencing_config(cfg: &SilencingConfig) -> Result<()> {
    ensure!(
        cfg.r_max.is_finite() && (0.0..=1.0).contains(&cfg.r_max),
        "silencing r_max must be finite in [0, 1], got {}",
        cfg.r_max
    );
    ensure!(
        cfg.l2.is_finite() && cfg.l2 >= 0.0,
        "silencing l2 must be finite and >= 0, got {}",
        cfg.l2
    );
    ensure!(
        cfg.family_prior.is_finite() && cfg.family_prior >= 0.0,
        "silencing family_prior must be finite and >= 0, got {}",
        cfg.family_prior
    );
    ensure!(
        cfg.tau_lo.is_finite()
            && cfg.tau_hi.is_finite()
            && 0.0 <= cfg.tau_lo
            && cfg.tau_lo <= cfg.tau_hi
            && cfg.tau_hi <= 1.0,
        "silencing thresholds must satisfy 0 <= tau_lo <= tau_hi <= 1, got ({}, {})",
        cfg.tau_lo,
        cfg.tau_hi
    );
    ensure!(
        cfg.max_iters > 0 && cfg.tol.is_finite() && cfg.tol > 0.0,
        "silencing max_iters and tol must be positive"
    );
    Ok(())
}

fn check_carried_family_cap(rows: &[Vec<f64>], family_of_column: &[u32]) -> Result<()> {
    for (row_idx, row) in rows.iter().enumerate() {
        ensure!(
            row.len() == family_of_column.len(),
            "row {row_idx} width {} differs from family_of_column length {}",
            row.len(),
            family_of_column.len()
        );
        let mut carried: Vec<u32> = row
            .iter()
            .enumerate()
            .filter_map(|(c, &v)| (v != 0.0).then_some(family_of_column[c]))
            .collect();
        carried.sort_unstable();
        carried.dedup();
        ensure!(
            carried.len() <= MAX_TOTAL_SILENCING_FAMILIES,
            "isolate {row_idx} carries {} distinct silencing families (max {MAX_TOTAL_SILENCING_FAMILIES})",
            carried.len()
        );
    }
    Ok(())
}

fn locus_family_key(name: &str) -> String {
    name.split('.').next().unwrap_or(name).to_string()
}

fn assign_silencing_families(
    entries: &[(ModelFeature, Option<u32>)],
    max_families: usize,
) -> (Vec<u32>, Vec<String>) {
    let cap = max_families.clamp(1, MAX_TOTAL_SILENCING_FAMILIES);
    let mut name_to_id: HashMap<String, u32> = HashMap::new();
    let mut family_names: Vec<String> = Vec::new();
    let mut overflow_id: Option<u32> = None;
    let mut family_of_column = Vec::with_capacity(entries.len());

    let raw_key = |feat: &ModelFeature, explicit: Option<u32>| -> String {
        if let Some(f) = explicit {
            return format!("family_{f}");
        }
        match feat {
            ModelFeature::UnitAnyLof { name, .. }
            | ModelFeature::UnitAaState { name, .. }
            | ModelFeature::Familiar { name, .. } => locus_family_key(name),
            ModelFeature::FamiliarPair { name, .. } => format!("pair:{name}"),
            ModelFeature::BlockK { name, .. } => name.clone(),
        }
    };

    // Count distinct logical keys first so we only reserve an overflow bucket
    // when distinct keys actually exceed `cap`.
    let distinct_keys: BTreeSet<String> = entries.iter().map(|(f, e)| raw_key(f, *e)).collect();
    let reserve_overflow = distinct_keys.len() > cap && cap > 1;
    let direct_limit = if reserve_overflow { cap - 1 } else { cap };

    for (feat, explicit) in entries {
        let key = raw_key(feat, *explicit);
        let id = if let Some(&existing) = name_to_id.get(&key) {
            existing
        } else if family_names.len() < direct_limit {
            let next = family_names.len() as u32;
            name_to_id.insert(key.clone(), next);
            family_names.push(key);
            next
        } else if let Some(ov) = overflow_id {
            ov
        } else {
            let ov = family_names.len() as u32;
            family_names.push("other".to_string());
            overflow_id = Some(ov);
            ov
        };
        family_of_column.push(id);
    }

    (family_of_column, family_names)
}

fn eval_model_feature(
    feat: &ModelFeature,
    sample_idx: usize,
    units: Option<&UnitCollapse>,
    aa: Option<&AaStates>,
    familiar: &[FamiliarFeature],
    block_k: &BitMatrix,
) -> f64 {
    match feat {
        ModelFeature::UnitAnyLof { unit, .. } => {
            let u = units.expect("UnitCollapse required for UnitAnyLof feature");
            f64::from(u8::from(u.any_lof[*unit as usize].contains(sample_idx)))
        }
        ModelFeature::UnitAaState { state, .. } => {
            let a = aa.expect("AaStates required for UnitAaState feature");
            f64::from(u8::from(bits::get(
                a.states.row(*state as usize),
                sample_idx,
            )))
        }
        ModelFeature::Familiar { index, .. } => familiar[*index].values[sample_idx],
        ModelFeature::FamiliarPair {
            a_index, b_index, ..
        } => familiar[*a_index].values[sample_idx] * familiar[*b_index].values[sample_idx],
        ModelFeature::BlockK { column, .. } => f64::from(u8::from(bits::get(
            block_k.row(*column as usize),
            sample_idx,
        ))),
    }
}

impl BurdenNeighborhoodModel {
    /// Fits the burden scan (when `burden_inputs` is provided), familiar
    /// neighborhood search, and `HierarchicalR` silencing mixture strictly on
    /// `cohort.mask` (zero test-fold leakage).
    pub fn fit(
        cohort: &Cohort<'_>,
        burden_inputs: Option<&BurdenUnitInputs<'_>>,
        familiar: &[FamiliarFeature],
        familiar_families: Option<&[Option<u32>]>,
        block_k: &BitMatrix,
        cfg: &BurdenNeighborhoodConfig,
    ) -> Result<Self> {
        let n = cohort.resistant.len();
        ensure!(n > 0, "cohort must contain at least one sample");
        ensure!(
            cohort.clusters.len() == n && cohort.mask.len() == n,
            "cohort dimensions differ"
        );
        ensure!(
            block_k.cols == n,
            "block_k columns {} differ from cohort size {n}",
            block_k.cols
        );
        ensure!(
            cohort.mask.count() > 0,
            "training cohort mask must contain at least one sample"
        );
        validate_silencing_config(&cfg.silencing)?;
        ensure!(
            (1..=MAX_TOTAL_SILENCING_FAMILIES).contains(&cfg.max_silencing_families),
            "max_silencing_families must be in 1..={MAX_TOTAL_SILENCING_FAMILIES}"
        );
        if let Some(ff) = familiar_families {
            ensure!(
                ff.len() == familiar.len(),
                "familiar_families length {} differs from familiar length {}",
                ff.len(),
                familiar.len()
            );
        }

        let burden_scan =
            burden_inputs.map(|bi| scan_units(cohort, bi.sites, bi.units, bi.aa, &cfg.burden));
        let neighborhood =
            familiar_neighborhood_search(cohort, familiar, block_k, &cfg.neighborhood);

        let train_indices: Vec<usize> = cohort.mask.iter_ones().collect();
        let train_y: Vec<bool> = train_indices
            .iter()
            .map(|&i| cohort.resistant.contains(i))
            .collect();
        let units_ref = burden_inputs.map(|bi| bi.units);
        let aa_ref = burden_inputs.and_then(|bi| bi.aa);

        let varies_on_train = |feat: &ModelFeature| -> bool {
            let mut it = train_indices
                .iter()
                .map(|&i| eval_model_feature(feat, i, units_ref, aa_ref, familiar, block_k));
            it.next().is_some_and(|first| it.any(|v| v != first))
        };

        struct SelectedCandidate {
            feature: ModelFeature,
            explicit_fam: Option<u32>,
            p_value: f64,
            strength: f64,
            tier: u8,
            order: usize,
        }

        // Lookup familiar feature indices by name (first occurrence for determinism).
        let mut fam_index: HashMap<&str, usize> = HashMap::new();
        for (idx, f) in familiar.iter().enumerate() {
            fam_index.entry(f.name.as_str()).or_insert(idx);
        }

        // Pool 1: Declared burden units (one primary feature per unit first, then
        // secondary LoF/AA features so 8 units cannot monopolize all 16 slots).
        let mut unit_primary: Vec<SelectedCandidate> = Vec::new();
        let mut unit_secondary: Vec<SelectedCandidate> = Vec::new();
        if let (Some(scan), Some(bi)) = (&burden_scan, burden_inputs) {
            let n_units_f = scan.units.len().max(1) as f64;
            for (ord, &u) in scan.declared_units.iter().enumerate() {
                let u_idx = u as usize;
                let unit_name = bi
                    .unit_names
                    .and_then(|names| names.get(u_idx))
                    .cloned()
                    .unwrap_or_else(|| format!("unit_{u}"));
                let explicit_fam = bi
                    .unit_families
                    .and_then(|fams| fams.get(u_idx).copied().flatten());
                let ut = scan.units.iter().find(|t| t.unit == u);
                let lof_feat = ModelFeature::UnitAnyLof {
                    unit: u,
                    name: format!("{unit_name}.any_lof"),
                };
                let lof_cand = if varies_on_train(&lof_feat) {
                    Some(SelectedCandidate {
                        feature: lof_feat,
                        explicit_fam,
                        p_value: ut.map_or(1.0, |t| t.p_lof.min(t.p_omnibus)),
                        strength: ut.map_or(0.0, |t| t.z_lof.abs()),
                        tier: 2,
                        order: ord * 2,
                    })
                } else {
                    None
                };
                let aa_cand = ut.and_then(|t| {
                    let state = t.aa_state?;
                    let p_aa = t.p_aa?;
                    let keep = (p_aa <= t.p_lof && p_aa <= t.p_vc_perp)
                        || p_aa < cfg.burden.alpha / n_units_f;
                    if !(keep && bi.aa.is_some()) {
                        return None;
                    }
                    let aa_feat = ModelFeature::UnitAaState {
                        unit: u,
                        state,
                        name: format!("{unit_name}.aa_{state}"),
                    };
                    if varies_on_train(&aa_feat) {
                        Some(SelectedCandidate {
                            feature: aa_feat,
                            explicit_fam,
                            p_value: p_aa,
                            strength: (-p_aa.max(f64::MIN_POSITIVE).ln()).max(0.0),
                            tier: 2,
                            order: ord * 2 + 1,
                        })
                    } else {
                        None
                    }
                });
                match (lof_cand, aa_cand) {
                    (Some(lof), Some(aa)) => {
                        let aa_first = aa.p_value <= lof.p_value;
                        if aa_first {
                            unit_primary.push(aa);
                            let mut sec = lof;
                            sec.tier = 3;
                            unit_secondary.push(sec);
                        } else {
                            unit_primary.push(lof);
                            let mut sec = aa;
                            sec.tier = 3;
                            unit_secondary.push(sec);
                        }
                    }
                    (Some(lof), None) => unit_primary.push(lof),
                    (None, Some(aa)) => unit_primary.push(aa),
                    (None, None) => {}
                }
            }
        }
        let cmp_sig = |a: &SelectedCandidate, b: &SelectedCandidate| {
            a.p_value
                .total_cmp(&b.p_value)
                .then_with(|| b.strength.total_cmp(&a.strength))
                .then_with(|| a.tier.cmp(&b.tier))
                .then_with(|| a.order.cmp(&b.order))
        };
        unit_primary.sort_by(cmp_sig);
        unit_secondary.sort_by(cmp_sig);
        let mut unit_cands = unit_primary;
        unit_cands.extend(unit_secondary);

        // Pool 2: Discovered pairwise epistasis terms from Tier 2A.
        let mut pair_cands: Vec<SelectedCandidate> = Vec::new();
        for (ord, pair) in neighborhood.pairs.iter().enumerate() {
            if let (Some(&a_index), Some(&b_index)) = (
                fam_index.get(pair.a.as_str()),
                fam_index.get(pair.b.as_str()),
            ) {
                let feat = ModelFeature::FamiliarPair {
                    a_index,
                    b_index,
                    name: format!("{} x {}", pair.a, pair.b),
                };
                if varies_on_train(&feat) {
                    pair_cands.push(SelectedCandidate {
                        feature: feat,
                        explicit_fam: None,
                        p_value: pair.p,
                        strength: pair.z.abs(),
                        tier: 1,
                        order: ord,
                    });
                }
            }
        }
        pair_cands.sort_by(cmp_sig);

        // Pool 3: Discovered anonymous Block K columns from Tier 2B.
        let mut block_k_cands: Vec<SelectedCandidate> = Vec::new();
        for (ord, hit) in neighborhood.block_k_hits.iter().enumerate() {
            let feat = ModelFeature::BlockK {
                column: hit.column,
                name: format!("block_k[{}]", hit.column),
            };
            if varies_on_train(&feat) {
                block_k_cands.push(SelectedCandidate {
                    feature: feat,
                    explicit_fam: None,
                    p_value: hit.p,
                    strength: hit.z.abs(),
                    tier: 1,
                    order: ord,
                });
            }
        }
        block_k_cands.sort_by(cmp_sig);

        // Pool 4: Varying familiar catalog features ranked by |estimate| from
        // the cluster-conditioned neighborhood fit (deterministic tie-break).
        let coef_abs: HashMap<&str, f64> = neighborhood
            .coefficients
            .iter()
            .map(|c| (c.term.as_str(), c.estimate.abs()))
            .collect();
        let mut catalog_ranked: Vec<(f64, usize)> = neighborhood
            .catalog_terms
            .iter()
            .filter_map(|name| {
                fam_index
                    .get(name.as_str())
                    .map(|&idx| (coef_abs.get(name.as_str()).copied().unwrap_or(0.0), idx))
            })
            .collect();
        catalog_ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        let mut familiar_cands: Vec<SelectedCandidate> = Vec::new();
        for (ord, (abs_est, idx)) in catalog_ranked.into_iter().enumerate() {
            let feat = ModelFeature::Familiar {
                index: idx,
                name: familiar[idx].name.clone(),
            };
            if varies_on_train(&feat) {
                let explicit_fam = familiar_families.and_then(|ff| ff[idx]);
                familiar_cands.push(SelectedCandidate {
                    feature: feat,
                    explicit_fam,
                    p_value: 1.0,
                    strength: abs_est,
                    tier: 4,
                    order: ord,
                });
            }
        }

        // Balanced budget allocation: Phase 1 reserves an equal round-robin
        // share across every non-empty source (familiar, Block K, pairs, units)
        // so declared burden units never evict primary canonical/familiar or
        // Block K hits. Phase 2 fills remaining slots up to `max_silencing_features`
        // by training significance across discovered hits, then remaining familiar
        // catalog markers.
        let cap = cfg.max_silencing_features;
        let mut selected: Vec<(ModelFeature, Option<u32>)> = Vec::new();
        let mut seen_names: BTreeSet<String> = BTreeSet::new();
        let pools: [&[SelectedCandidate]; 4] =
            [&familiar_cands, &block_k_cands, &pair_cands, &unit_cands];
        let mut pos = [0usize; 4];
        let active_pools = pools.iter().filter(|p| !p.is_empty()).count();
        if active_pools > 0 && cap > 0 {
            let base_share = (cap / active_pools).max(1);
            for _ in 0..base_share {
                if selected.len() >= cap {
                    break;
                }
                for pool_idx in 0..4 {
                    if selected.len() >= cap {
                        break;
                    }
                    let pool = pools[pool_idx];
                    while pos[pool_idx] < pool.len() {
                        let cand = &pool[pos[pool_idx]];
                        pos[pool_idx] += 1;
                        if seen_names.insert(cand.feature.name().to_string()) {
                            selected.push((cand.feature.clone(), cand.explicit_fam));
                            break;
                        }
                    }
                }
            }
        }
        if selected.len() < cap {
            let mut discovered_rest: Vec<&SelectedCandidate> = Vec::new();
            discovered_rest.extend(&block_k_cands[pos[1]..]);
            discovered_rest.extend(&pair_cands[pos[2]..]);
            discovered_rest.extend(&unit_cands[pos[3]..]);
            discovered_rest.sort_by(|a, b| cmp_sig(a, b));
            for cand in discovered_rest {
                if selected.len() >= cap {
                    break;
                }
                if seen_names.insert(cand.feature.name().to_string()) {
                    selected.push((cand.feature.clone(), cand.explicit_fam));
                }
            }
            for cand in &familiar_cands[pos[0]..] {
                if selected.len() >= cap {
                    break;
                }
                if seen_names.insert(cand.feature.name().to_string()) {
                    selected.push((cand.feature.clone(), cand.explicit_fam));
                }
            }
        }

        let (family_of_column, family_names) =
            assign_silencing_families(&selected, cfg.max_silencing_families);
        let features: Vec<ModelFeature> = selected.into_iter().map(|(f, _)| f).collect();

        let train_rows: Vec<Vec<f64>> = train_indices
            .iter()
            .map(|&i| {
                features
                    .iter()
                    .map(|f| eval_model_feature(f, i, units_ref, aa_ref, familiar, block_k))
                    .collect()
            })
            .collect();
        check_carried_family_cap(&train_rows, &family_of_column)?;

        // When no predictive features were retained (e.g., pure-cluster null),
        // disable silencing rates so the intercept-only model predicts exact
        // training prevalence without an unidentifiable nonzero `r_global`.
        let fit_cfg = if features.is_empty() {
            SilencingConfig {
                fit_global: false,
                fit_family: false,
                ..cfg.silencing.clone()
            }
        } else {
            cfg.silencing.clone()
        };
        let silencing = fit_hierarchical_r(&train_rows, &train_y, &family_of_column, &fit_cfg);

        Ok(Self {
            burden_scan,
            neighborhood,
            features,
            family_names,
            silencing,
            silencing_config: cfg.silencing.clone(),
        })
    }

    /// Evaluates the model's feature vector for sample `sample_idx` purely from
    /// that sample's own entries (zero dependence on any other sample).
    pub fn extract_row(
        &self,
        sample_idx: usize,
        units: Option<&UnitCollapse>,
        aa: Option<&AaStates>,
        familiar: &[FamiliarFeature],
        block_k: &BitMatrix,
    ) -> Vec<f64> {
        self.features
            .iter()
            .map(|f| eval_model_feature(f, sample_idx, units, aa, familiar, block_k))
            .collect()
    }

    /// Produces a calibrated resistance probability and abstention call for one isolate.
    pub fn predict_sample(
        &self,
        sample_idx: usize,
        units: Option<&UnitCollapse>,
        aa: Option<&AaStates>,
        familiar: &[FamiliarFeature],
        block_k: &BitMatrix,
    ) -> (f64, SilencingCall) {
        let row = self.extract_row(sample_idx, units, aa, familiar, block_k);
        self.silencing
            .predict_with_call(&row, &self.silencing_config)
    }

    /// Scores held-out sample indices and returns calibrated probabilities,
    /// abstention calls, calibration errors, and `BinaryMetrics` (all & called).
    #[allow(clippy::too_many_arguments)]
    pub fn score_held_out(
        &self,
        indices: &[usize],
        truth: Option<&[bool]>,
        units: Option<&UnitCollapse>,
        aa: Option<&AaStates>,
        familiar: &[FamiliarFeature],
        block_k: &BitMatrix,
        include_samples: bool,
    ) -> HeldOutEvaluation {
        let rows: Vec<Vec<f64>> = indices
            .iter()
            .map(|&i| self.extract_row(i, units, aa, familiar, block_k))
            .collect();
        evaluate_silencing_predictions(
            &self.silencing,
            &rows,
            indices,
            truth,
            &self.silencing_config,
            include_samples,
        )
    }

    /// Refits only `r_global` on target-domain calibration samples while holding
    /// feature weights and family rates fixed.
    pub fn recalibrate_global_r(
        &self,
        indices: &[usize],
        truth: &[bool],
        units: Option<&UnitCollapse>,
        aa: Option<&AaStates>,
        familiar: &[FamiliarFeature],
        block_k: &BitMatrix,
    ) -> Self {
        let rows: Vec<Vec<f64>> = indices
            .iter()
            .map(|&i| self.extract_row(i, units, aa, familiar, block_k))
            .collect();
        let mut out = self.clone();
        out.silencing = self
            .silencing
            .recalibrate_global_r(&rows, truth, &self.silencing_config);
        out
    }
}

// ---------------------------------------------------------------------------
// Standalone specification runner (`grm burden --input ... --out ...`)
// ---------------------------------------------------------------------------

fn default_max_site_frequency() -> f64 {
    0.5
}

/// Binary feature rows over `n` samples in JSON: sparse carrier index lists
/// (`[[0, 3], ...]` or `{"carriers": [...]}`) or dense 0/1 rows (`{"dense": [...]}`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum BinaryMatrixSpec {
    Carriers { carriers: Vec<Vec<usize>> },
    Dense { dense: Vec<Vec<u8>> },
    SparseList(Vec<Vec<usize>>),
}

impl Default for BinaryMatrixSpec {
    fn default() -> Self {
        BinaryMatrixSpec::SparseList(Vec::new())
    }
}

impl BinaryMatrixSpec {
    fn to_bit_matrix(&self, n: usize, label: &str) -> Result<BitMatrix> {
        let mut mat = BitMatrix::with_cols(n);
        match self {
            BinaryMatrixSpec::Carriers { carriers } | BinaryMatrixSpec::SparseList(carriers) => {
                for (r, row) in carriers.iter().enumerate() {
                    let mut bits = Bits::zeros(n);
                    for &idx in row {
                        ensure!(
                            idx < n,
                            "{label} row {r} carrier index {idx} out of range for {n} samples"
                        );
                        bits.insert(idx);
                    }
                    mat.push_row(bits.words());
                }
            }
            BinaryMatrixSpec::Dense { dense } => {
                for (r, row) in dense.iter().enumerate() {
                    ensure!(
                        row.len() == n,
                        "{label} dense row {r} length {} differs from {n} samples",
                        row.len()
                    );
                    let mut bits = Bits::zeros(n);
                    for (i, &v) in row.iter().enumerate() {
                        ensure!(
                            v <= 1,
                            "{label} dense row {r} entry {i} must be 0 or 1, got {v}"
                        );
                        if v == 1 {
                            bits.insert(i);
                        }
                    }
                    mat.push_row(bits.words());
                }
            }
        }
        Ok(mat)
    }
}

/// Loss-of-function truncation site definitions for `BurdenSpec`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LofSpec {
    #[serde(default)]
    pub n_units: Option<usize>,
    #[serde(default)]
    pub unit_names: Vec<String>,
    #[serde(default)]
    pub unit_families: Vec<Option<u32>>,
    pub sites: BinaryMatrixSpec,
    pub unit_of_site: Vec<u32>,
    #[serde(default = "default_max_site_frequency")]
    pub max_site_frequency: f64,
}

/// Synonymous DNA variant to amino-acid state collapse definitions for `BurdenSpec`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AaSpec {
    pub dna: BinaryMatrixSpec,
    pub state_of_variant: Vec<u32>,
    pub unit_of_state: Vec<u32>,
}

/// Copy-number locus encoded into `[present, present * log2(max(copy, COPY_FLOOR))]`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CopyNumberSpec {
    pub name: String,
    pub copy: Vec<f64>,
    #[serde(default)]
    pub family: Option<u32>,
}

/// Structured JSON input for `burden_neighborhood::run_spec` and `grm burden`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BurdenSpec {
    /// Binary resistance labels (`true` = resistant, `false` = susceptible).
    pub resistant: Vec<bool>,
    /// Cluster ID per sample for cluster-intercept conditioning (defaults to all 0).
    #[serde(default)]
    pub clusters: Vec<u32>,
    /// Optional training mask (length `n`). When omitted, all samples train.
    #[serde(default)]
    pub train_mask: Option<Vec<bool>>,
    /// Optional held-out test mask (length `n`, disjoint from `train_mask`).
    /// When `train_mask` is supplied and `test_mask` is omitted, defaults to `!train_mask`
    /// if any sample lies outside `train_mask`.
    #[serde(default)]
    pub test_mask: Option<Vec<bool>>,
    /// Optional target-domain recalibration mask (disjoint from train & test)
    /// used to refit `r_global` alone via `SilencingModel::recalibrate_global_r`.
    #[serde(default)]
    pub recalibration_mask: Option<Vec<bool>>,
    /// Optional LoF truncation site definitions for `collapse_lof_units` + `scan_units`.
    #[serde(default)]
    pub lof: Option<LofSpec>,
    /// Optional DNA -> AA state definitions for `collapse_aa_states`.
    #[serde(default)]
    pub aa: Option<AaSpec>,
    /// Optional copy-number loci for `copy_number_dosage` (added to familiar features).
    #[serde(default)]
    pub copy_number: Vec<CopyNumberSpec>,
    /// Curated familiar catalog features.
    #[serde(default)]
    pub familiar: Vec<FamiliarFeature>,
    /// Anonymous binary Block K rows.
    #[serde(default)]
    pub block_k: Option<BinaryMatrixSpec>,
    /// Optional row indices in `block_k` to promote into `familiar` and exclude from Block K.
    #[serde(default)]
    pub familiar_indices: Vec<usize>,
    /// Optional direct per-sample feature matrix for `fit_hierarchical_r` (bypasses
    /// auto-assembly from unit/neighborhood hits when supplied).
    #[serde(default)]
    pub silencing_rows: Option<Vec<Vec<f64>>>,
    /// Optional silencing family ID per column (matches `silencing_rows` width when
    /// `silencing_rows` is given, else matches `familiar` length).
    #[serde(default)]
    pub silencing_families: Option<Vec<u32>>,
    #[serde(default)]
    pub burden_config: BurdenScanConfig,
    #[serde(default)]
    pub neighborhood_config: NeighborhoodConfig,
    #[serde(default)]
    pub silencing_config: SilencingConfig,
    #[serde(default)]
    pub max_silencing_families: Option<usize>,
    #[serde(default)]
    pub max_silencing_features: Option<usize>,
}

/// Complete JSON report returned by `burden_neighborhood::run_spec` and `grm burden`.
#[derive(Clone, Debug, Serialize)]
pub struct BurdenSpecReport {
    pub contract: &'static str,
    pub samples: usize,
    pub train_samples: usize,
    pub test_samples: usize,
    pub recalibration_samples: usize,
    pub dropped_common_lof_sites: usize,
    pub copy_number_loci: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub burden_scan: Option<BurdenScanReport>,
    pub neighborhood: NeighborhoodReport,
    pub model_features: Vec<ModelFeature>,
    pub family_names: Vec<String>,
    pub silencing_model: SilencingModel,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub recalibrated_model: Option<SilencingModel>,
    pub train_silencing_report: SilencingReport,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub held_out: Option<HeldOutEvaluation>,
}

/// Runs the full burden + familiar neighborhood + `HierarchicalR` silencing
/// pipeline on a structured `BurdenSpec`.
pub fn run_spec(spec: &BurdenSpec) -> Result<BurdenSpecReport> {
    let n = spec.resistant.len();
    ensure!(n > 0, "spec.resistant must be non-empty");
    let clusters: Vec<u32> = if spec.clusters.is_empty() {
        vec![0u32; n]
    } else {
        ensure!(
            spec.clusters.len() == n,
            "spec.clusters length {} differs from samples {n}",
            spec.clusters.len()
        );
        spec.clusters.clone()
    };
    validate_silencing_config(&spec.silencing_config)?;
    ensure!(
        spec.burden_config.alpha.is_finite()
            && spec.burden_config.alpha > 0.0
            && spec.burden_config.alpha < 1.0,
        "burden_config.alpha must be in (0, 1)"
    );
    ensure!(
        spec.neighborhood_config.alpha.is_finite()
            && spec.neighborhood_config.alpha > 0.0
            && spec.neighborhood_config.alpha < 1.0,
        "neighborhood_config.alpha must be in (0, 1)"
    );

    let train_bool: Vec<bool> = match &spec.train_mask {
        Some(m) => {
            ensure!(
                m.len() == n,
                "train_mask length {} differs from {n}",
                m.len()
            );
            m.clone()
        }
        None => vec![true; n],
    };
    let recal_bool: Vec<bool> = match &spec.recalibration_mask {
        Some(m) => {
            ensure!(
                m.len() == n,
                "recalibration_mask length {} differs from {n}",
                m.len()
            );
            m.clone()
        }
        None => vec![false; n],
    };
    let test_bool: Vec<bool> = match &spec.test_mask {
        Some(m) => {
            ensure!(
                m.len() == n,
                "test_mask length {} differs from {n}",
                m.len()
            );
            m.clone()
        }
        None => {
            if spec.train_mask.is_some() {
                (0..n).map(|i| !train_bool[i] && !recal_bool[i]).collect()
            } else {
                vec![false; n]
            }
        }
    };
    for i in 0..n {
        ensure!(
            !(train_bool[i] && test_bool[i]),
            "sample {i} is in both train_mask and test_mask"
        );
        ensure!(
            !(train_bool[i] && recal_bool[i]),
            "sample {i} is in both train_mask and recalibration_mask"
        );
        ensure!(
            !(test_bool[i] && recal_bool[i]),
            "sample {i} is in both test_mask and recalibration_mask"
        );
    }
    let train_indices: Vec<usize> = (0..n).filter(|&i| train_bool[i]).collect();
    let test_indices: Vec<usize> = (0..n).filter(|&i| test_bool[i]).collect();
    let recal_indices: Vec<usize> = (0..n).filter(|&i| recal_bool[i]).collect();
    ensure!(
        !train_indices.is_empty(),
        "train_mask must select at least one sample"
    );

    let y_bits = Bits::from_indices(n, (0..n).filter(|&i| spec.resistant[i]));
    let train_mask = Bits::from_indices(n, train_indices.iter().copied());
    let train_cohort = Cohort {
        resistant: &y_bits,
        clusters: &clusters,
        mask: &train_mask,
    };

    // Component A: AA collapse & LoF unit collapse strictly filtered on train_mask.
    let aa_collapsed = if let Some(aa_spec) = &spec.aa {
        let dna = aa_spec.dna.to_bit_matrix(n, "aa.dna")?;
        ensure!(
            aa_spec.state_of_variant.len() == dna.rows,
            "aa.state_of_variant length {} differs from aa.dna rows {}",
            aa_spec.state_of_variant.len(),
            dna.rows
        );
        let n_states = aa_spec.unit_of_state.len();
        ensure!(
            aa_spec
                .state_of_variant
                .iter()
                .all(|&s| (s as usize) < n_states),
            "aa.state_of_variant contains state index >= unit_of_state.len() ({n_states})"
        );
        Some(collapse_aa_states(
            &dna,
            &aa_spec.state_of_variant,
            &aa_spec.unit_of_state,
        ))
    } else {
        None
    };

    let (lof_sites, lof_collapsed, lof_unit_names, lof_unit_families) =
        if let Some(lof_spec) = &spec.lof {
            ensure!(
                lof_spec.max_site_frequency.is_finite()
                    && (0.0..=1.0).contains(&lof_spec.max_site_frequency),
                "lof.max_site_frequency must be in [0, 1]"
            );
            let sites = lof_spec.sites.to_bit_matrix(n, "lof.sites")?;
            ensure!(
                lof_spec.unit_of_site.len() == sites.rows,
                "lof.unit_of_site length {} differs from lof.sites rows {}",
                lof_spec.unit_of_site.len(),
                sites.rows
            );
            let inferred_units = lof_spec
                .unit_of_site
                .iter()
                .map(|&u| u as usize + 1)
                .max()
                .unwrap_or(0)
                .max(lof_spec.unit_names.len())
                .max(
                    aa_collapsed
                        .as_ref()
                        .and_then(|a| a.unit_of_state.iter().map(|&u| u as usize + 1).max())
                        .unwrap_or(0),
                );
            let n_units = lof_spec.n_units.unwrap_or(inferred_units);
            ensure!(
                lof_spec
                    .unit_of_site
                    .iter()
                    .all(|&u| (u as usize) < n_units),
                "lof.unit_of_site contains unit >= n_units ({n_units})"
            );
            if let Some(a) = &aa_collapsed {
                ensure!(
                    a.unit_of_state.iter().all(|&u| (u as usize) < n_units),
                    "aa.unit_of_state contains unit >= n_units ({n_units})"
                );
            }
            if !lof_spec.unit_names.is_empty() {
                ensure!(
                    lof_spec.unit_names.len() == n_units,
                    "lof.unit_names length {} differs from n_units {n_units}",
                    lof_spec.unit_names.len()
                );
            }
            if !lof_spec.unit_families.is_empty() {
                ensure!(
                    lof_spec.unit_families.len() == n_units,
                    "lof.unit_families length {} differs from n_units {n_units}",
                    lof_spec.unit_families.len()
                );
            }
            let units = collapse_lof_units(
                &sites,
                &lof_spec.unit_of_site,
                n_units,
                &train_mask,
                lof_spec.max_site_frequency,
            );
            (
                Some(sites),
                Some(units),
                (!lof_spec.unit_names.is_empty()).then_some(lof_spec.unit_names.clone()),
                (!lof_spec.unit_families.is_empty()).then_some(lof_spec.unit_families.clone()),
            )
        } else if let Some(a) = &aa_collapsed {
            let n_units = a
                .unit_of_state
                .iter()
                .map(|&u| u as usize + 1)
                .max()
                .unwrap_or(0);
            let sites = BitMatrix::with_cols(n);
            let units = collapse_lof_units(&sites, &[], n_units, &train_mask, 0.5);
            (Some(sites), Some(units), None, None)
        } else {
            (None, None, None, None)
        };
    let dropped_common_lof_sites = lof_collapsed.as_ref().map_or(0, |u| u.dropped_common_sites);

    // Familiar features + copy-number dosage + promoted block_k familiar_indices.
    let mut familiar: Vec<FamiliarFeature> = Vec::new();
    let mut familiar_families: Vec<Option<u32>> = Vec::new();
    let explicit_fam_for_familiar = if spec.silencing_rows.is_none()
        && let Some(ff) = spec.silencing_families.as_ref()
    {
        ensure!(
            ff.len() == spec.familiar.len(),
            "silencing_families length {} must match familiar length {} when silencing_rows is omitted",
            ff.len(),
            spec.familiar.len()
        );
        Some(ff.as_slice())
    } else {
        None
    };
    for (idx, f) in spec.familiar.iter().enumerate() {
        ensure!(
            f.values.len() == n,
            "familiar feature {:?} length {} differs from {n}",
            f.name,
            f.values.len()
        );
        ensure!(
            f.values.iter().all(|v| v.is_finite()),
            "familiar feature {:?} contains non-finite value",
            f.name
        );
        familiar.push(f.clone());
        familiar_families.push(explicit_fam_for_familiar.map(|ff| ff[idx]));
    }
    let mut copy_number_loci = Vec::with_capacity(spec.copy_number.len());
    for cn in &spec.copy_number {
        ensure!(
            cn.copy.len() == n,
            "copy_number {:?} length {} differs from {n}",
            cn.name,
            cn.copy.len()
        );
        ensure!(
            cn.copy.iter().all(|&c| c.is_finite() && c >= 0.0),
            "copy_number {:?} must hold finite non-negative numbers",
            cn.name
        );
        let dosage = copy_number_dosage(&cn.copy);
        copy_number_loci.push(cn.name.clone());
        familiar.push(FamiliarFeature {
            name: format!("{}.present", cn.name),
            values: dosage.present,
        });
        familiar_families.push(cn.family);
        familiar.push(FamiliarFeature {
            name: format!("{}.log2_copy", cn.name),
            values: dosage.log2_copy,
        });
        familiar_families.push(cn.family);
    }

    let raw_block_k = match &spec.block_k {
        Some(bk) => bk.to_bit_matrix(n, "block_k")?,
        None => BitMatrix::with_cols(n),
    };
    let mut promoted: BTreeSet<usize> = BTreeSet::new();
    for &idx in &spec.familiar_indices {
        ensure!(
            idx < raw_block_k.rows,
            "familiar_indices entry {idx} out of range for block_k rows {}",
            raw_block_k.rows
        );
        if promoted.insert(idx) {
            let row = raw_block_k.row(idx);
            familiar.push(FamiliarFeature {
                name: format!("catalog_row_{idx}"),
                values: (0..n)
                    .map(|i| f64::from(u8::from(bits::get(row, i))))
                    .collect(),
            });
            familiar_families.push(None);
        }
    }
    let block_k = if promoted.is_empty() {
        raw_block_k
    } else {
        let mut filtered = BitMatrix::with_cols(n);
        for r in 0..raw_block_k.rows {
            if !promoted.contains(&r) {
                filtered.push_row(raw_block_k.row(r));
            }
        }
        filtered
    };

    let burden_inputs = match (&lof_sites, &lof_collapsed) {
        (Some(sites), Some(units)) => Some(BurdenUnitInputs {
            sites,
            units,
            aa: aa_collapsed.as_ref(),
            unit_names: lof_unit_names.as_deref(),
            unit_families: lof_unit_families.as_deref(),
        }),
        _ => None,
    };

    // Direct silencing matrix path vs composite model path.
    if let Some(direct_rows) = &spec.silencing_rows {
        ensure!(
            direct_rows.len() == n,
            "silencing_rows length {} differs from samples {n}",
            direct_rows.len()
        );
        let width = direct_rows.first().map_or(0, Vec::len);
        for (i, r) in direct_rows.iter().enumerate() {
            ensure!(
                r.len() == width,
                "silencing_rows[{i}] width {} differs from {width}",
                r.len()
            );
            ensure!(
                r.iter().all(|v| v.is_finite()),
                "silencing_rows[{i}] contains non-finite value"
            );
        }
        let family_of_column: Vec<u32> = match &spec.silencing_families {
            Some(ff) => {
                ensure!(
                    ff.len() == width,
                    "silencing_families length {} differs from silencing_rows width {width}",
                    ff.len()
                );
                ff.clone()
            }
            None => (0..width as u32).collect(),
        };
        check_carried_family_cap(direct_rows, &family_of_column)?;

        let burden_scan = burden_inputs.as_ref().map(|bi| {
            scan_units(
                &train_cohort,
                bi.sites,
                bi.units,
                bi.aa,
                &spec.burden_config,
            )
        });
        let neighborhood = familiar_neighborhood_search(
            &train_cohort,
            &familiar,
            &block_k,
            &spec.neighborhood_config,
        );

        let train_rows: Vec<Vec<f64>> = train_indices
            .iter()
            .map(|&i| direct_rows[i].clone())
            .collect();
        let train_y: Vec<bool> = train_indices.iter().map(|&i| spec.resistant[i]).collect();
        let fit_cfg = if width == 0 {
            SilencingConfig {
                fit_global: false,
                fit_family: false,
                ..spec.silencing_config.clone()
            }
        } else {
            spec.silencing_config.clone()
        };
        let silencing_model =
            fit_hierarchical_r(&train_rows, &train_y, &family_of_column, &fit_cfg);
        let train_silencing_report = silencing_report(
            &silencing_model,
            &train_rows,
            &train_y,
            &spec.silencing_config,
        );
        let recalibrated_model = if !recal_indices.is_empty() {
            let recal_rows: Vec<Vec<f64>> = recal_indices
                .iter()
                .map(|&i| direct_rows[i].clone())
                .collect();
            let recal_y: Vec<bool> = recal_indices.iter().map(|&i| spec.resistant[i]).collect();
            Some(silencing_model.recalibrate_global_r(
                &recal_rows,
                &recal_y,
                &spec.silencing_config,
            ))
        } else {
            None
        };
        let active_model = recalibrated_model.as_ref().unwrap_or(&silencing_model);
        let held_out = if !test_indices.is_empty() {
            let test_rows: Vec<Vec<f64>> = test_indices
                .iter()
                .map(|&i| direct_rows[i].clone())
                .collect();
            let test_y: Vec<bool> = test_indices.iter().map(|&i| spec.resistant[i]).collect();
            Some(evaluate_silencing_predictions(
                active_model,
                &test_rows,
                &test_indices,
                Some(&test_y),
                &spec.silencing_config,
                true,
            ))
        } else {
            None
        };
        let n_fam = family_of_column
            .iter()
            .map(|&g| g as usize + 1)
            .max()
            .unwrap_or(0);
        let family_names = (0..n_fam).map(|g| format!("family_{g}")).collect();
        return Ok(BurdenSpecReport {
            contract: CONTRACT,
            samples: n,
            train_samples: train_indices.len(),
            test_samples: test_indices.len(),
            recalibration_samples: recal_indices.len(),
            dropped_common_lof_sites,
            copy_number_loci,
            burden_scan,
            neighborhood,
            model_features: Vec::new(),
            family_names,
            silencing_model,
            recalibrated_model,
            train_silencing_report,
            held_out,
        });
    }

    let model_cfg = BurdenNeighborhoodConfig {
        burden: spec.burden_config.clone(),
        neighborhood: spec.neighborhood_config.clone(),
        silencing: spec.silencing_config.clone(),
        max_silencing_families: spec
            .max_silencing_families
            .unwrap_or(DEFAULT_MAX_SILENCING_FAMILIES),
        max_silencing_features: spec
            .max_silencing_features
            .unwrap_or(DEFAULT_MAX_SILENCING_FEATURES),
    };
    let fam_slice = familiar_families
        .iter()
        .any(Option::is_some)
        .then_some(familiar_families.as_slice());
    let model = BurdenNeighborhoodModel::fit(
        &train_cohort,
        burden_inputs.as_ref(),
        &familiar,
        fam_slice,
        &block_k,
        &model_cfg,
    )?;

    let train_rows: Vec<Vec<f64>> = train_indices
        .iter()
        .map(|&i| {
            model.extract_row(
                i,
                lof_collapsed.as_ref(),
                aa_collapsed.as_ref(),
                &familiar,
                &block_k,
            )
        })
        .collect();
    let train_y: Vec<bool> = train_indices.iter().map(|&i| spec.resistant[i]).collect();
    let train_silencing_report = silencing_report(
        &model.silencing,
        &train_rows,
        &train_y,
        &model.silencing_config,
    );

    let recalibrated = if !recal_indices.is_empty() {
        let recal_y: Vec<bool> = recal_indices.iter().map(|&i| spec.resistant[i]).collect();
        Some(model.recalibrate_global_r(
            &recal_indices,
            &recal_y,
            lof_collapsed.as_ref(),
            aa_collapsed.as_ref(),
            &familiar,
            &block_k,
        ))
    } else {
        None
    };
    let scoring_model = recalibrated.as_ref().unwrap_or(&model);
    let held_out = if !test_indices.is_empty() {
        let test_y: Vec<bool> = test_indices.iter().map(|&i| spec.resistant[i]).collect();
        Some(scoring_model.score_held_out(
            &test_indices,
            Some(&test_y),
            lof_collapsed.as_ref(),
            aa_collapsed.as_ref(),
            &familiar,
            &block_k,
            true,
        ))
    } else {
        None
    };

    Ok(BurdenSpecReport {
        contract: CONTRACT,
        samples: n,
        train_samples: train_indices.len(),
        test_samples: test_indices.len(),
        recalibration_samples: recal_indices.len(),
        dropped_common_lof_sites,
        copy_number_loci,
        burden_scan: model.burden_scan,
        neighborhood: model.neighborhood,
        model_features: model.features,
        family_names: model.family_names,
        silencing_model: model.silencing,
        recalibrated_model: recalibrated.map(|m| m.silencing),
        train_silencing_report,
        held_out,
    })
}

/// Reads a `BurdenSpec` JSON file from `input`, runs `run_spec`, and writes
/// the resulting `BurdenSpecReport` atomically to `out`.
pub fn run_spec_file(input: &Path, out: &Path) -> Result<BurdenSpecReport> {
    let bytes = std::fs::read(input).with_context(|| format!("read {}", input.display()))?;
    let spec: BurdenSpec =
        serde_json::from_slice(&bytes).with_context(|| format!("parse {}", input.display()))?;
    let report = run_spec(&spec)?;
    if let Some(parent) = out.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent).with_context(|| format!("create {}", parent.display()))?;
    }
    let json = serde_json::to_vec_pretty(&report)?;
    let tmp = out.with_extension("json.tmp");
    std::fs::write(&tmp, &json).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, out).with_context(|| format!("replace {}", out.display()))?;
    Ok(report)
}

// ---------------------------------------------------------------------------
// Opt-in `grm learn --exp-burden` pipeline integration
// ---------------------------------------------------------------------------

/// One gene/unit LoF definition in `--exp-burden-units <UNITS_JSON>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UnitDefinition {
    pub name: String,
    /// Each truncation site lists the genome IDs carrying that site.
    #[serde(default)]
    pub sites: Vec<Vec<String>>,
    #[serde(default)]
    pub family: Option<u32>,
}

/// One amino-acid state definition in `--exp-burden-units <UNITS_JSON>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AaStateDefinition {
    /// Name of a unit declared in `BurdenUnitsFile::units`.
    pub unit: String,
    #[serde(default)]
    pub name: Option<String>,
    /// Synonymous DNA variants; each lists the genome IDs carrying that variant.
    pub variants: Vec<Vec<String>>,
}

/// One copy-number locus in `--exp-burden-units <UNITS_JSON>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CopyNumberLocus {
    pub name: String,
    /// Genome ID -> copy number (genomes absent from map default to 0.0).
    pub values: BTreeMap<String, f64>,
    #[serde(default)]
    pub family: Option<u32>,
}

/// One named numeric familiar catalog feature in `--exp-burden-units <UNITS_JSON>`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NamedGenomeFeature {
    pub name: String,
    /// Genome ID -> numeric value (genomes absent from map default to 0.0).
    pub values: BTreeMap<String, f64>,
    #[serde(default)]
    pub family: Option<u32>,
}

/// Structured unit/LoF/AA/copy-number/familiar-catalog file supplied to
/// `grm learn --exp-burden-units <UNITS_JSON>`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BurdenUnitsFile {
    /// Optional dataset id guard; when present it must match the evaluated dataset.
    #[serde(default)]
    pub dataset: Option<String>,
    #[serde(default)]
    pub units: Vec<UnitDefinition>,
    #[serde(default)]
    pub aa_states: Vec<AaStateDefinition>,
    #[serde(default)]
    pub copy_number: Vec<CopyNumberLocus>,
    #[serde(default)]
    pub familiar_features: Vec<NamedGenomeFeature>,
    /// Optional dataset matrix row indices promoted into the familiar set.
    #[serde(default)]
    pub familiar_matrix_rows: Vec<usize>,
    #[serde(default = "default_max_site_frequency")]
    pub max_site_frequency: f64,
    #[serde(default)]
    pub guard: Option<HypermutatorGuard>,
    #[serde(default)]
    pub silencing: Option<SilencingConfig>,
}

#[derive(Clone, Debug)]
struct BurdenExpState {
    dir: PathBuf,
    units: Option<BurdenUnitsFile>,
    units_sha256: Option<String>,
    alpha: f64,
}

static EXP_SINK: OnceLock<BurdenExpState> = OnceLock::new();

#[cfg(test)]
struct TestExpCapture {
    units: Option<BurdenUnitsFile>,
    units_sha256: Option<String>,
    alpha: f64,
    files: Vec<(String, String)>,
}

#[cfg(test)]
thread_local! {
    static EXP_CAPTURED: std::cell::RefCell<Option<TestExpCapture>> = const { std::cell::RefCell::new(None) };
}

/// Enables `grm learn --exp-burden` for this process. Creates `dir` if missing.
pub fn enable_exp(dir: &Path, units_path: Option<&Path>, alpha: f64) -> Result<()> {
    ensure!(
        alpha.is_finite() && alpha > 0.0 && alpha < 1.0,
        "--exp-burden-alpha must be finite in (0, 1), got {alpha}"
    );
    let (units, units_sha256) = match units_path {
        Some(path) => {
            let bytes = std::fs::read(path)
                .with_context(|| format!("read --exp-burden-units {}", path.display()))?;
            let parsed: BurdenUnitsFile = serde_json::from_slice(&bytes)
                .with_context(|| format!("parse --exp-burden-units {}", path.display()))?;
            validate_units_file(&parsed)?;
            (Some(parsed), Some(crate::research::sha256(&bytes)))
        }
        None => (None, None),
    };
    std::fs::create_dir_all(dir).with_context(|| format!("create {}", dir.display()))?;
    EXP_SINK
        .set(BurdenExpState {
            dir: dir.to_path_buf(),
            units,
            units_sha256,
            alpha,
        })
        .map_err(|_| anyhow::anyhow!("the burden experiment output folder is already set"))
}

fn validate_units_file(file: &BurdenUnitsFile) -> Result<()> {
    ensure!(
        file.max_site_frequency.is_finite() && (0.0..=1.0).contains(&file.max_site_frequency),
        "units max_site_frequency must be finite in [0, 1]"
    );
    if let Some(s) = &file.silencing {
        validate_silencing_config(s)?;
    }
    let mut unit_names = BTreeSet::new();
    for u in &file.units {
        ensure!(!u.name.is_empty(), "unit name must be non-empty");
        ensure!(
            unit_names.insert(u.name.as_str()),
            "duplicate unit name {:?}",
            u.name
        );
    }
    for aa in &file.aa_states {
        ensure!(
            unit_names.contains(aa.unit.as_str()),
            "aa_state references unknown unit {:?}",
            aa.unit
        );
    }
    for cn in &file.copy_number {
        ensure!(!cn.name.is_empty(), "copy_number name must be non-empty");
        ensure!(
            cn.values.values().all(|&v| v.is_finite() && v >= 0.0),
            "copy_number {:?} contains negative or non-finite value",
            cn.name
        );
    }
    for f in &file.familiar_features {
        ensure!(
            !f.name.is_empty(),
            "familiar_features name must be non-empty"
        );
        ensure!(
            f.values.values().all(|v| v.is_finite()),
            "familiar_features {:?} contains non-finite value",
            f.name
        );
    }
    Ok(())
}

/// Whether `grm learn --exp-burden` is active.
pub fn exp_enabled() -> bool {
    EXP_SINK.get().is_some() || exp_capturing()
}

#[cfg(not(test))]
fn exp_capturing() -> bool {
    false
}

#[cfg(test)]
fn exp_capturing() -> bool {
    EXP_CAPTURED.with(|c| c.borrow().is_some())
}

#[cfg(test)]
#[allow(dead_code)]
pub(crate) fn capture_exp<R>(
    units: Option<BurdenUnitsFile>,
    alpha: f64,
    f: impl FnOnce() -> R,
) -> (R, Vec<(String, String)>) {
    let units_sha256 = units
        .as_ref()
        .map(|u| crate::research::sha256(&serde_json::to_vec(u).unwrap()));
    EXP_CAPTURED.with(|c| {
        *c.borrow_mut() = Some(TestExpCapture {
            units,
            units_sha256,
            alpha,
            files: Vec::new(),
        })
    });
    let result = f();
    let files = EXP_CAPTURED
        .with(|c| c.borrow_mut().take())
        .map(|cap| cap.files)
        .unwrap_or_default();
    (result, files)
}

fn current_exp_params() -> (Option<BurdenUnitsFile>, Option<String>, f64) {
    #[cfg(test)]
    {
        let from_cap = EXP_CAPTURED.with(|c| {
            c.borrow()
                .as_ref()
                .map(|cap| (cap.units.clone(), cap.units_sha256.clone(), cap.alpha))
        });
        if let Some(params) = from_cap {
            return params;
        }
    }
    let state = EXP_SINK.get().expect("burden experiment enabled");
    (state.units.clone(), state.units_sha256.clone(), state.alpha)
}

fn write_exp_result(name: &str, text: String) -> Result<()> {
    #[cfg(test)]
    {
        let taken = EXP_CAPTURED.with(|c| {
            c.borrow_mut()
                .as_mut()
                .map(|cap| cap.files.push((name.to_string(), text.clone())))
                .is_some()
        });
        if taken {
            return Ok(());
        }
    }
    let state = EXP_SINK.get().expect("burden experiment enabled");
    let path = state.dir.join(name);
    let tmp = state.dir.join(format!("{name}.tmp"));
    std::fs::write(&tmp, text).with_context(|| format!("write {}", tmp.display()))?;
    std::fs::rename(&tmp, &path).with_context(|| format!("replace {}", path.display()))
}

/// Output filename for one dataset, split scheme, and evaluation seed:
/// `<dataset>.<scheme>-s<seed>.burden.json`.
pub fn exp_file_name(dataset: &str, scheme: &str, seed: u64) -> String {
    format!("{dataset}.{scheme}-s{seed}.burden.json")
}

/// Per-outer-fold result emitted inside `<dataset>.<scheme>-s<seed>.burden.json`.
#[derive(Clone, Debug, Serialize)]
pub struct BurdenFoldResult {
    pub fold: usize,
    pub train_samples: usize,
    pub test_samples: usize,
    pub candidates: usize,
    pub familiar_count: usize,
    pub block_k_rows: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub burden_scan: Option<BurdenScanReport>,
    pub neighborhood: NeighborhoodReport,
    pub model_features: Vec<ModelFeature>,
    pub family_names: Vec<String>,
    pub silencing_model: SilencingModel,
    pub held_out: HeldOutEvaluation,
}

/// Split-level result written by `grm learn --exp-burden <OUT_DIR>` to
/// `<OUT_DIR>/<dataset>.<scheme>-s<seed>.burden.json`.
/// Holds zero genome IDs and never alters rev14 dataset reports.
#[derive(Clone, Debug, Serialize)]
pub struct BurdenSplitResult {
    pub format: &'static str,
    pub contract: &'static str,
    pub evaluation_revision: u32,
    pub dataset: String,
    pub species_slug: String,
    pub antibiotic: String,
    pub scheme: String,
    pub seed: u64,
    pub alpha: f64,
    /// `"units"` when `--exp-burden-units` was supplied, else `"fallback"`.
    pub mode: &'static str,
    pub min_support: u32,
    pub screened_features: usize,
    pub folds_requested: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub units_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fold_file_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub companion_report_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unavailable_reason: Option<String>,
    pub tested_samples: usize,
    pub called_samples: usize,
    pub resistant_calls: usize,
    pub susceptible_calls: usize,
    pub abstentions: usize,
    pub abstention_rate: f64,
    pub coverage: f64,
    /// Pooled OOF metrics over all tested samples at 0.5 (direct comparison vs rev14).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_all_metrics: Option<BinaryMetrics>,
    /// Pooled OOF metrics strictly over called (non-abstained) tested samples.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_called_metrics: Option<BinaryMetrics>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_abstained_by_class: Option<NoCall>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_log_loss: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pooled_ece: Option<f64>,
    pub fold_balanced_accuracy: Vec<f64>,
    pub fold_called_balanced_accuracy: Vec<Option<f64>>,
    /// Out-of-fold silencing-calibrated resistant probability per tested sample.
    pub scores: Vec<f64>,
    /// Out-of-fold abstention call per tested sample.
    pub calls: Vec<SilencingCall>,
    pub folds: Vec<BurdenFoldResult>,
    pub seconds: f64,
}

struct AlignedUnits {
    sites: BitMatrix,
    unit_of_site: Vec<u32>,
    n_units: usize,
    unit_names: Vec<String>,
    unit_families: Vec<Option<u32>>,
    aa: Option<AaStates>,
    familiar_base: Vec<FamiliarFeature>,
    familiar_families: Vec<Option<u32>>,
    familiar_matrix_rows: BTreeSet<usize>,
    max_site_frequency: f64,
    guard: HypermutatorGuard,
    silencing: SilencingConfig,
}

fn align_units_to_cohort(
    file: &BurdenUnitsFile,
    dataset: &str,
    sample_ids: &[String],
    x: &BitMatrix,
) -> Result<AlignedUnits> {
    validate_units_file(file)?;
    if let Some(ds) = &file.dataset {
        ensure!(
            ds == dataset,
            "--exp-burden-units targets dataset {ds:?}, not {dataset:?}"
        );
    }
    let n = sample_ids.len();
    let idx_of: HashMap<&str, usize> = sample_ids
        .iter()
        .enumerate()
        .map(|(i, id)| (id.as_str(), i))
        .collect();

    let n_units = file.units.len();
    let mut unit_id_of: HashMap<&str, u32> = HashMap::new();
    let mut unit_names = Vec::with_capacity(n_units);
    let mut unit_families = Vec::with_capacity(n_units);
    let mut sites = BitMatrix::with_cols(n);
    let mut unit_of_site = Vec::new();
    for (u, def) in file.units.iter().enumerate() {
        unit_id_of.insert(def.name.as_str(), u as u32);
        unit_names.push(def.name.clone());
        unit_families.push(def.family);
        for site in &def.sites {
            let mut bits = Bits::zeros(n);
            for gid in site {
                if let Some(&i) = idx_of.get(gid.as_str()) {
                    bits.insert(i);
                }
            }
            sites.push_row(bits.words());
            unit_of_site.push(u as u32);
        }
    }

    let aa = if !file.aa_states.is_empty() {
        let mut dna = BitMatrix::with_cols(n);
        let mut state_of_variant = Vec::new();
        let mut unit_of_state = Vec::with_capacity(file.aa_states.len());
        for (s, def) in file.aa_states.iter().enumerate() {
            unit_of_state.push(unit_id_of[def.unit.as_str()]);
            for var in &def.variants {
                let mut bits = Bits::zeros(n);
                for gid in var {
                    if let Some(&i) = idx_of.get(gid.as_str()) {
                        bits.insert(i);
                    }
                }
                dna.push_row(bits.words());
                state_of_variant.push(s as u32);
            }
        }
        Some(collapse_aa_states(&dna, &state_of_variant, &unit_of_state))
    } else {
        None
    };

    let mut familiar_base = Vec::new();
    let mut familiar_families = Vec::new();
    for cn in &file.copy_number {
        let copy: Vec<f64> = sample_ids
            .iter()
            .map(|id| cn.values.get(id).copied().unwrap_or(0.0))
            .collect();
        let dosage = copy_number_dosage(&copy);
        familiar_base.push(FamiliarFeature {
            name: format!("{}.present", cn.name),
            values: dosage.present,
        });
        familiar_families.push(cn.family);
        familiar_base.push(FamiliarFeature {
            name: format!("{}.log2_copy", cn.name),
            values: dosage.log2_copy,
        });
        familiar_families.push(cn.family);
    }
    for feat in &file.familiar_features {
        let values: Vec<f64> = sample_ids
            .iter()
            .map(|id| feat.values.get(id).copied().unwrap_or(0.0))
            .collect();
        familiar_base.push(FamiliarFeature {
            name: feat.name.clone(),
            values,
        });
        familiar_families.push(feat.family);
    }

    let mut familiar_matrix_rows = BTreeSet::new();
    for &r in &file.familiar_matrix_rows {
        ensure!(
            r < x.rows,
            "familiar_matrix_rows entry {r} out of range for dataset matrix rows {}",
            x.rows
        );
        if familiar_matrix_rows.insert(r) {
            let row = x.row(r);
            familiar_base.push(FamiliarFeature {
                name: format!("kmer_row_{r}"),
                values: (0..n)
                    .map(|i| f64::from(u8::from(bits::get(row, i))))
                    .collect(),
            });
            familiar_families.push(None);
        }
    }

    Ok(AlignedUnits {
        sites,
        unit_of_site,
        n_units,
        unit_names,
        unit_families,
        aa,
        familiar_base,
        familiar_families,
        familiar_matrix_rows,
        max_site_frequency: file.max_site_frequency,
        guard: file.guard.unwrap_or(HypermutatorGuard::NeutralPool),
        silencing: file.silencing.clone().unwrap_or_default(),
    })
}

/// Evaluates the burden + familiar neighborhood + `HierarchicalR` silencing
/// pipeline strictly inside each outer CV fold (`trains[f]`), using `groups`
/// (lineage clusters) as cluster intercepts and scoring each fold's held-out
/// test samples with zero test-fold leakage.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_split_cv(
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    scheme: &str,
    sample_ids: &[String],
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    trains: &[Bits],
    tested: &[usize],
    test_fold: &[usize],
    unavailable_reason: Option<String>,
    fold_file_sha256: Option<String>,
    companion_report_sha256: Option<String>,
    min_support: u32,
    cfg: &EvalConfig,
    units_file: Option<&BurdenUnitsFile>,
    units_sha256: Option<String>,
    alpha: f64,
) -> Result<BurdenSplitResult> {
    let started = Instant::now();
    let mode = if units_file.is_some() {
        "units"
    } else {
        "fallback"
    };
    if let Some(reason) = unavailable_reason {
        return Ok(BurdenSplitResult {
            format: EXP_FORMAT,
            contract: CONTRACT,
            evaluation_revision: crate::analysis::EVALUATION_REVISION,
            dataset: dataset.to_string(),
            species_slug: species_slug.to_string(),
            antibiotic: antibiotic.to_string(),
            scheme: scheme.to_string(),
            seed: cfg.seed,
            alpha,
            mode,
            min_support,
            screened_features: cfg.screened_features,
            folds_requested: cfg.folds,
            units_sha256,
            fold_file_sha256,
            companion_report_sha256,
            unavailable_reason: Some(reason),
            tested_samples: 0,
            called_samples: 0,
            resistant_calls: 0,
            susceptible_calls: 0,
            abstentions: 0,
            abstention_rate: 0.0,
            coverage: 0.0,
            pooled_all_metrics: None,
            pooled_called_metrics: None,
            pooled_abstained_by_class: None,
            pooled_log_loss: None,
            pooled_ece: None,
            fold_balanced_accuracy: Vec::new(),
            fold_called_balanced_accuracy: Vec::new(),
            scores: Vec::new(),
            calls: Vec::new(),
            folds: Vec::new(),
            seconds: started.elapsed().as_secs_f64(),
        });
    }

    let n = x.cols;
    ensure!(
        y.len() == n && groups.len() == n && sample_ids.len() == n,
        "burden CV input dimensions differ"
    );
    ensure!(
        tested.len() == test_fold.len(),
        "tested and test_fold lengths differ"
    );
    let aligned = match units_file {
        Some(f) => Some(align_units_to_cohort(f, dataset, sample_ids, x)?),
        None => None,
    };

    let n_folds = trains.len();
    let mut pooled_scores = vec![f64::NAN; tested.len()];
    let mut pooled_calls = vec![SilencingCall::Abstain; tested.len()];
    let mut fold_results = Vec::with_capacity(n_folds);
    let mut fold_ba = Vec::with_capacity(n_folds);
    let mut fold_called_ba = Vec::with_capacity(n_folds);
    let silencing_cfg = aligned
        .as_ref()
        .map(|a| a.silencing.clone())
        .unwrap_or_default();

    for (fi, train) in trains.iter().enumerate() {
        let test_positions: Vec<usize> = (0..tested.len())
            .filter(|&pos| test_fold[pos] == fi)
            .collect();
        let test_indices: Vec<usize> = test_positions.iter().map(|&pos| tested[pos]).collect();
        for &idx in &test_indices {
            ensure!(
                !train.contains(idx),
                "outer fold {fi} test sample {idx} appears in training mask"
            );
        }
        let test_truth: Vec<bool> = test_indices.iter().map(|&i| y.contains(i)).collect();
        let train_cohort = Cohort {
            resistant: y,
            clusters: groups,
            mask: train,
        };

        // Screen matrix candidates strictly inside `train` (zero test leakage).
        let (cx, cand_rows) = training_candidates(x, train, min_support);
        let candidates = cx.rows;
        let screened = screen(&cx, y, train, cfg.screened_features);
        let min_cell = if train.count() >= 100 {
            5
        } else {
            (min_support as usize).clamp(2, 5)
        };

        let (model, held_out, familiar_count, block_k_rows) = if let Some(au) = &aligned {
            let collapsed = (au.n_units > 0).then(|| {
                collapse_lof_units(
                    &au.sites,
                    &au.unit_of_site,
                    au.n_units,
                    train,
                    au.max_site_frequency,
                )
            });
            let mut familiar = au.familiar_base.clone();
            let mut familiar_families = au.familiar_families.clone();
            // When no explicit familiar features were supplied alongside units,
            // expose collapsed unit any_lof indicators to the neighborhood tier
            // so pairwise unit epistasis can also be discovered.
            if familiar.is_empty()
                && let Some(units) = &collapsed
            {
                for u in 0..au.n_units {
                    familiar.push(FamiliarFeature {
                        name: format!("{}.any_lof", au.unit_names[u]),
                        values: (0..n)
                            .map(|i| f64::from(u8::from(units.any_lof[u].contains(i))))
                            .collect(),
                    });
                    familiar_families.push(au.unit_families[u]);
                }
            }
            let mut block_k = BitMatrix::with_cols(n);
            for &s_idx in &screened {
                let orig = cand_rows[s_idx as usize] as usize;
                if !au.familiar_matrix_rows.contains(&orig) {
                    block_k.push_row(cx.row(s_idx as usize));
                }
            }
            let burden_inputs = collapsed.as_ref().map(|units| BurdenUnitInputs {
                sites: &au.sites,
                units,
                aa: au.aa.as_ref(),
                unit_names: Some(&au.unit_names),
                unit_families: Some(&au.unit_families),
            });
            let bcfg = BurdenNeighborhoodConfig {
                burden: BurdenScanConfig {
                    alpha,
                    guard: au.guard,
                    min_carriers: min_cell,
                    ..BurdenScanConfig::default()
                },
                neighborhood: NeighborhoodConfig {
                    alpha,
                    min_cell,
                    ..NeighborhoodConfig::default()
                },
                silencing: silencing_cfg.clone(),
                ..BurdenNeighborhoodConfig::default()
            };
            let fam_slice = familiar_families
                .iter()
                .any(Option::is_some)
                .then_some(familiar_families.as_slice());
            let model = BurdenNeighborhoodModel::fit(
                &train_cohort,
                burden_inputs.as_ref(),
                &familiar,
                fam_slice,
                &block_k,
                &bcfg,
            )?;
            let mut held_out = model.score_held_out(
                &test_indices,
                Some(&test_truth),
                collapsed.as_ref(),
                au.aa.as_ref(),
                &familiar,
                &block_k,
                true,
            );
            for (&pos, sample) in test_positions.iter().zip(&held_out.samples) {
                pooled_scores[pos] = sample.probability;
                pooled_calls[pos] = sample.call;
            }
            held_out.samples.clear();
            (model, held_out, familiar.len(), block_k.rows)
        } else {
            // Deterministic fallback partition strictly on `train`: top screened
            // features as familiar set, remaining screened rows as Block K.
            let n_fam = DEFAULT_FALLBACK_FAMILIAR.min(screened.len());
            let familiar: Vec<FamiliarFeature> = screened[..n_fam]
                .iter()
                .map(|&s_idx| {
                    let row = cx.row(s_idx as usize);
                    FamiliarFeature {
                        name: format!("kmer_row_{}", cand_rows[s_idx as usize]),
                        values: (0..n)
                            .map(|i| f64::from(u8::from(bits::get(row, i))))
                            .collect(),
                    }
                })
                .collect();
            let mut block_k = BitMatrix::with_cols(n);
            for &s_idx in &screened[n_fam..] {
                block_k.push_row(cx.row(s_idx as usize));
            }
            let bcfg = BurdenNeighborhoodConfig {
                burden: BurdenScanConfig {
                    alpha,
                    min_carriers: min_cell,
                    ..BurdenScanConfig::default()
                },
                neighborhood: NeighborhoodConfig {
                    alpha,
                    min_cell,
                    ..NeighborhoodConfig::default()
                },
                silencing: silencing_cfg.clone(),
                ..BurdenNeighborhoodConfig::default()
            };
            let model = BurdenNeighborhoodModel::fit(
                &train_cohort,
                None,
                &familiar,
                None,
                &block_k,
                &bcfg,
            )?;
            let mut held_out = model.score_held_out(
                &test_indices,
                Some(&test_truth),
                None,
                None,
                &familiar,
                &block_k,
                true,
            );
            for (&pos, sample) in test_positions.iter().zip(&held_out.samples) {
                pooled_scores[pos] = sample.probability;
                pooled_calls[pos] = sample.call;
            }
            held_out.samples.clear();
            (model, held_out, familiar.len(), block_k.rows)
        };

        fold_ba.push(
            held_out
                .all_metrics
                .as_ref()
                .map_or(0.0, |m| m.balanced_accuracy),
        );
        fold_called_ba.push(
            held_out
                .called_metrics
                .as_ref()
                .map(|m| m.balanced_accuracy),
        );
        fold_results.push(BurdenFoldResult {
            fold: fi,
            train_samples: train.count() as usize,
            test_samples: test_indices.len(),
            candidates,
            familiar_count,
            block_k_rows,
            burden_scan: model.burden_scan,
            neighborhood: model.neighborhood,
            model_features: model.features,
            family_names: model.family_names,
            silencing_model: model.silencing,
            held_out,
        });
    }

    ensure!(
        pooled_scores.iter().all(|s| s.is_finite()),
        "a tested sample received no out-of-fold burden prediction"
    );
    let truth_tested: Vec<bool> = tested.iter().map(|&i| y.contains(i)).collect();
    let resistant_calls = pooled_calls
        .iter()
        .filter(|&&c| c == SilencingCall::Resistant)
        .count();
    let susceptible_calls = pooled_calls
        .iter()
        .filter(|&&c| c == SilencingCall::Susceptible)
        .count();
    let abstentions = pooled_calls
        .iter()
        .filter(|&&c| c == SilencingCall::Abstain)
        .count();
    let called_samples = resistant_calls + susceptible_calls;
    let total_tested = tested.len();
    let abstention_rate = if total_tested == 0 {
        0.0
    } else {
        abstentions as f64 / total_tested as f64
    };
    let coverage = if total_tested == 0 {
        0.0
    } else {
        called_samples as f64 / total_tested as f64
    };
    let pooled_all_metrics = (!truth_tested.is_empty())
        .then(|| binary_metrics(&truth_tested, &pooled_scores, 0.5, true));
    let (called_t, called_p): (Vec<bool>, Vec<f64>) = truth_tested
        .iter()
        .zip(&pooled_scores)
        .zip(&pooled_calls)
        .filter(|((_, _), c)| **c != SilencingCall::Abstain)
        .map(|((&t, &p), _)| (t, p))
        .unzip();
    let pooled_called_metrics = (!called_t.is_empty())
        .then(|| binary_metrics(&called_t, &called_p, silencing_cfg.tau_hi, true));
    let abs_r = truth_tested
        .iter()
        .zip(&pooled_calls)
        .filter(|&(&t, &c)| t && c == SilencingCall::Abstain)
        .count();
    let pooled_abstained_by_class = Some(NoCall {
        resistant: abs_r,
        susceptible: abstentions - abs_r,
    });
    let (ll, ece) = log_loss_and_ece(&pooled_scores, &truth_tested);

    Ok(BurdenSplitResult {
        format: EXP_FORMAT,
        contract: CONTRACT,
        evaluation_revision: crate::analysis::EVALUATION_REVISION,
        dataset: dataset.to_string(),
        species_slug: species_slug.to_string(),
        antibiotic: antibiotic.to_string(),
        scheme: scheme.to_string(),
        seed: cfg.seed,
        alpha,
        mode,
        min_support,
        screened_features: cfg.screened_features,
        folds_requested: n_folds,
        units_sha256,
        fold_file_sha256,
        companion_report_sha256,
        unavailable_reason: None,
        tested_samples: total_tested,
        called_samples,
        resistant_calls,
        susceptible_calls,
        abstentions,
        abstention_rate,
        coverage,
        pooled_all_metrics,
        pooled_called_metrics,
        pooled_abstained_by_class,
        pooled_log_loss: Some(ll),
        pooled_ece: Some(ece),
        fold_balanced_accuracy: fold_ba,
        fold_called_balanced_accuracy: fold_called_ba,
        scores: pooled_scores,
        calls: pooled_calls,
        folds: fold_results,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// Hook for drawn splits (`random` and `lineage`): writes
/// `<OUT_DIR>/<dataset>.<scheme>-s<seed>.burden.json` per split.
#[allow(clippy::too_many_arguments)]
pub fn record_drawn(
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    sample_ids: &[String],
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    min_support: u32,
    cfg: &EvalConfig,
    splits: &[SplitResult],
    companion_report_sha256: Option<String>,
) -> Result<()> {
    let (units, units_sha256, alpha) = current_exp_params();
    let all: Vec<usize> = (0..x.cols).collect();
    for split in splits {
        let started = Instant::now();
        let trains: Vec<Bits> = if split.unavailable_reason.is_none() {
            fold_masks(&split.test_fold, split.folds)
                .into_iter()
                .map(|(train, _)| train)
                .collect()
        } else {
            Vec::new()
        };
        let result = evaluate_split_cv(
            dataset,
            species_slug,
            antibiotic,
            &split.scheme,
            sample_ids,
            x,
            y,
            groups,
            &trains,
            &all,
            &split.test_fold,
            split.unavailable_reason.clone(),
            None,
            companion_report_sha256.clone(),
            min_support,
            cfg,
            units.as_ref(),
            units_sha256.clone(),
            alpha,
        )?;
        write_exp_result(
            &exp_file_name(dataset, &split.scheme, cfg.seed),
            serde_json::to_string(&result)?,
        )?;
        if !exp_capturing() {
            eprintln!(
                "    {dataset}.{}: burden done ({:.2}s)",
                split.scheme,
                started.elapsed().as_secs_f64()
            );
        }
    }
    Ok(())
}

/// Hook for `--fold-file` supplied splits: writes
/// `<OUT_DIR>/<dataset>.<scheme>-s<seed>.burden.json`.
#[allow(clippy::too_many_arguments)]
pub fn record_assigned(
    dataset: &str,
    species_slug: &str,
    antibiotic: &str,
    scheme: &str,
    fold_file_sha256: &str,
    sample_ids: &[String],
    x: &BitMatrix,
    y: &Bits,
    groups: &[u32],
    roles: &[Role],
    folds: usize,
    tested: &[usize],
    test_fold: &[usize],
    min_support: u32,
    cfg: &EvalConfig,
    companion_report_sha256: Option<String>,
) -> Result<()> {
    let started = Instant::now();
    let (units, units_sha256, alpha) = current_exp_params();
    let n = x.cols;
    let mut trains = Vec::with_capacity(folds);
    for f in 0..folds {
        let train = Bits::from_indices(
            n,
            (0..n).filter(|&i| match roles[i] {
                Role::Test(g) => g != f,
                Role::Train => true,
                Role::Unused => false,
            }),
        );
        trains.push(train);
    }
    let result = evaluate_split_cv(
        dataset,
        species_slug,
        antibiotic,
        scheme,
        sample_ids,
        x,
        y,
        groups,
        &trains,
        tested,
        test_fold,
        None,
        Some(fold_file_sha256.to_string()),
        companion_report_sha256,
        min_support,
        cfg,
        units.as_ref(),
        units_sha256,
        alpha,
    )?;
    write_exp_result(
        &exp_file_name(dataset, scheme, cfg.seed),
        serde_json::to_string(&result)?,
    )?;
    if !exp_capturing() {
        eprintln!(
            "    {dataset}.{scheme}: burden done ({:.2}s)",
            started.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// Checks whether drawn split burden outputs (`random` and `lineage`) already
/// exist in the enabled output directory and match the current settings.
pub fn outputs_exist_drawn(
    dataset: &str,
    cfg: &EvalConfig,
    min_support: u32,
    companion_report_sha256: &str,
) -> bool {
    let Some(state) = EXP_SINK.get() else {
        return false;
    };
    let want_mode = if state.units.is_some() {
        "units"
    } else {
        "fallback"
    };
    ["random", "lineage"].iter().all(|scheme| {
        let path = state.dir.join(exp_file_name(dataset, scheme, cfg.seed));
        let Ok(bytes) = std::fs::read(&path) else {
            return false;
        };
        let Ok(val) = serde_json::from_slice::<serde_json::Value>(&bytes) else {
            return false;
        };
        val["format"].as_str() == Some(EXP_FORMAT)
            && val["contract"].as_str() == Some(CONTRACT)
            && val["evaluation_revision"].as_u64()
                == Some(u64::from(crate::analysis::EVALUATION_REVISION))
            && val["dataset"].as_str() == Some(dataset)
            && val["scheme"].as_str() == Some(*scheme)
            && val["seed"].as_u64() == Some(cfg.seed)
            && val["alpha"].as_f64() == Some(state.alpha)
            && val["mode"].as_str() == Some(want_mode)
            && val["min_support"].as_u64() == Some(u64::from(min_support))
            && val["screened_features"].as_u64() == Some(cfg.screened_features as u64)
            && val["units_sha256"].as_str() == state.units_sha256.as_deref()
            && val["companion_report_sha256"].as_str() == Some(companion_report_sha256)
    })
}

/// Removes earlier `<dataset>.<scheme>-s<seed>.burden.json` outputs for `dataset`.
pub fn remove_dataset_outputs(dataset: &str) -> Result<usize> {
    let Some(state) = EXP_SINK.get() else {
        return Ok(0);
    };
    let entries = match std::fs::read_dir(&state.dir) {
        Ok(entries) => entries,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(0),
        Err(e) => return Err(e).with_context(|| format!("read {}", state.dir.display())),
    };
    let prefix = format!("{dataset}.");
    let suffix = ".burden.json";
    let mut matches = Vec::new();
    for entry in entries {
        let entry = entry.with_context(|| format!("read {}", state.dir.display()))?;
        let name = entry.file_name();
        let Some(name_str) = name.to_str() else {
            continue;
        };
        if let Some(rest) = name_str.strip_prefix(&prefix)
            && let Some(middle) = rest.strip_suffix(suffix)
            && !middle.is_empty()
            && !middle.contains('.')
        {
            matches.push(entry.path());
        }
    }
    matches.sort();
    let mut removed = 0usize;
    for path in matches {
        if crate::layout::remove_if_present(&path)
            .with_context(|| format!("remove {}", path.display()))?
        {
            removed += 1;
        }
    }
    Ok(removed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn rows_of(n: usize, carriers: &[Vec<usize>]) -> BitMatrix {
        let mut m = BitMatrix::with_cols(n);
        for c in carriers {
            m.push_row(Bits::from_indices(n, c.iter().copied()).words());
        }
        m
    }

    fn draw_carriers(rng: &mut ChaCha8Rng, n: usize, rate: impl Fn(usize) -> f64) -> Vec<usize> {
        (0..n).filter(|&i| rng.random_bool(rate(i))).collect()
    }

    fn draw_outcome(rng: &mut ChaCha8Rng, n: usize, logit: impl Fn(usize) -> f64) -> Bits {
        let hit: Vec<usize> = (0..n)
            .filter(|&i| rng.random::<f64>() < sigmoid(logit(i)))
            .collect();
        Bits::from_indices(n, hit)
    }

    fn cohort<'a>(y: &'a Bits, clusters: &'a [u32], mask: &'a Bits) -> Cohort<'a> {
        Cohort {
            resistant: y,
            clusters,
            mask,
        }
    }

    /// Known values: P(Z > 1.959964) = 0.025, the 5% points of chi-square
    /// with 1, 10 and 100 degrees of freedom, and a one-eigenvalue mixture
    /// (2 times a chi-square with 1 df), which the moment match gets exactly.
    #[test]
    fn tail_functions_match_known_quantiles() {
        assert!((normal_sf(1.959964) - 0.025).abs() < 1e-6);
        assert!((normal_sf(-1.959964) - 0.975).abs() < 1e-6);
        for (x, df) in [(3.841459, 1.0), (18.307038, 10.0), (124.342113, 100.0)] {
            assert!((chi2_sf(x, df) - 0.05).abs() < 1e-5, "chi2_sf({x}, {df})");
        }
        let p = liu_sf(2.0 * 3.841459, [2.0, 4.0, 8.0, 16.0]);
        assert!((p - 0.05).abs() < 1e-5, "one-eigenvalue mixture gave {p}");
    }

    /// 30 carriers at risk 0.1 with nothing to adjust for, so the score is
    /// a Binomial(30, 0.1) count minus 3. The exact P(count >= 9) is
    /// 0.00202. The normal tail at the same point is 0.00013, 15 times too
    /// small; with lattice continuity correction the saddlepoint tail must
    /// track exact within 15% on both Binomial(30, 0.1) and Binomial(100, 0.05).
    #[test]
    fn the_saddlepoint_tail_tracks_a_sparse_binomial() {
        let n = 30;
        let y = Bits::from_indices(n, 0..3);
        let clusters = vec![0u32; n];
        let mask = Bits::ones(n);
        let frame = Frame::new(&cohort(&y, &clusters, &mask));
        let null = NullModel::fit(Design::build(n, &[frame.cluster_factor()], &[]), &frame);
        assert!((null.mu[0] - 0.1).abs() < 1e-4);

        let mut exact = 0.0;
        let mut term = 0.9f64.powi(30);
        for k in 0..=30 {
            if k >= 9 {
                exact += term;
            }
            term *= (30 - k) as f64 / (k + 1) as f64 * (0.1 / 0.9);
        }
        assert!(
            (exact - 0.0020198).abs() < 1e-5,
            "exact Bin(30, 0.1) P(>=9)={exact}"
        );
        let adjusted = vec![1.0; n];
        let spa = null
            .saddlepoint_tail(&adjusted, 6.0, 1.0)
            .expect("9 is in reach");
        let normal = normal_sf(6.0 / (30.0 * 0.09f64).sqrt());
        assert!(
            exact / normal > 10.0,
            "normal {normal} against exact {exact}"
        );
        assert!(
            spa / exact > 0.85 && spa / exact < 1.15,
            "Bin(30, 0.1) P(>=9) saddlepoint {spa} against exact {exact} (ratio {:.4})",
            spa / exact
        );

        // Also check a larger skewed discrete sum: Binomial(100, 0.05), P(count >= 12).
        let n2 = 100;
        let y2 = Bits::from_indices(n2, 0..5);
        let clusters2 = vec![0u32; n2];
        let mask2 = Bits::ones(n2);
        let frame2 = Frame::new(&cohort(&y2, &clusters2, &mask2));
        let null2 = NullModel::fit(Design::build(n2, &[frame2.cluster_factor()], &[]), &frame2);
        assert!((null2.mu[0] - 0.05).abs() < 1e-4);

        let mut exact2 = 0.0;
        let mut term2 = 0.95f64.powi(100);
        for k in 0..=100 {
            if k >= 12 {
                exact2 += term2;
            }
            term2 *= (100 - k) as f64 / (k + 1) as f64 * (0.05 / 0.95);
        }
        let adjusted2 = vec![1.0; n2];
        let spa2 = null2
            .saddlepoint_tail(&adjusted2, 7.0, 1.0)
            .expect("12 is in reach");
        assert!(
            spa2 / exact2 > 0.85 && spa2 / exact2 < 1.15,
            "Bin(100, 0.05) P(>=12) saddlepoint {spa2} against exact {exact2} (ratio {:.4})",
            spa2 / exact2
        );
    }

    /// 6 samples, 4 truncation sites in 2 units. Site 3 is carried by 5 of
    /// 6 and is dropped as common. 3 DNA variants in 2 amino-acid states.
    /// Copies 0, 1, 4 and 0.05 give log2 dosages 0, 0, 2 and -3.
    #[test]
    fn collapse_and_dosage_give_the_hand_computed_values() {
        let n = 6;
        let sites = rows_of(n, &[vec![0, 1], vec![1, 2], vec![3], vec![0, 1, 2, 3, 4]]);
        let units = collapse_lof_units(&sites, &[0, 0, 1, 1], 2, &Bits::ones(n), 0.5);
        assert_eq!(units.any_lof[0], Bits::from_indices(n, [0, 1, 2]));
        assert_eq!(units.any_lof[1], Bits::from_indices(n, [3]));
        assert_eq!(units.count_lof[0], vec![1, 2, 1, 0, 0, 0]);
        assert_eq!(units.count_lof[1], vec![0, 0, 0, 1, 0, 0]);
        assert_eq!(units.sites_of_unit, vec![vec![0, 1], vec![2]]);
        assert_eq!(units.dropped_common_sites, 1);

        let dna = rows_of(n, &[vec![0], vec![4], vec![2]]);
        let aa = collapse_aa_states(&dna, &[0, 0, 1], &[0, 0]);
        assert_eq!(aa.states.row(0), Bits::from_indices(n, [0, 4]).words());
        assert_eq!(aa.states.row(1), Bits::from_indices(n, [2]).words());

        let dosage = copy_number_dosage(&[0.0, 1.0, 4.0, 0.05]);
        assert_eq!(dosage.present, vec![0.0, 1.0, 1.0, 1.0]);
        assert_eq!(dosage.log2_copy, vec![0.0, 0.0, 2.0, -3.0]);
    }

    struct SiteCohort {
        y: Bits,
        clusters: Vec<u32>,
        sites: BitMatrix,
        unit_of_site: Vec<u32>,
    }

    impl SiteCohort {
        fn scan(&self, cfg: &BurdenScanConfig) -> BurdenScanReport {
            let mask = Bits::ones(self.y.len());
            let n_units = *self.unit_of_site.iter().max().unwrap() as usize + 1;
            let units = collapse_lof_units(&self.sites, &self.unit_of_site, n_units, &mask, 0.5);
            scan_units(
                &cohort(&self.y, &self.clusters, &mask),
                &self.sites,
                &units,
                None,
                cfg,
            )
        }
    }

    /// 1,500 isolates in 10 clusters, 10 units of 60 truncation sites, each
    /// site carried by about 1 isolate. Any hit in unit 0 adds 3.0 to the
    /// log-odds.
    fn scattered_lof(seed: u64) -> SiteCohort {
        let (n, k, n_units, per_unit) = (1500, 10, 10, 60);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let carriers: Vec<Vec<usize>> = (0..n_units * per_unit)
            .map(|_| draw_carriers(&mut rng, n, |_| 0.0008))
            .collect();
        let mut hit0 = vec![false; n];
        for site in &carriers[..per_unit] {
            for &i in site {
                hit0[i] = true;
            }
        }
        let y = draw_outcome(&mut rng, n, |i| {
            -1.6 + 0.08 * f64::from(clusters[i]) + if hit0[i] { 3.0 } else { 0.0 }
        });
        SiteCohort {
            y,
            clusters,
            sites: rows_of(n, &carriers),
            unit_of_site: (0..n_units * per_unit)
                .map(|s| (s / per_unit) as u32)
                .collect(),
        }
    }

    /// On 5 draws of the scattered design the unit scan declares unit 0 and
    /// only unit 0 every time, while none of the 60 causal sites passes the
    /// single-site threshold of 0.05 / 600.
    #[test]
    fn scattered_rare_lof_is_found_by_the_unit_and_missed_by_every_site() {
        for seed in 11..16 {
            let data = scattered_lof(seed);
            let report = data.scan(&BurdenScanConfig::default());
            assert_eq!(report.declared_units, vec![0], "seed {seed}");
            assert_eq!(report.units.len(), 10);

            let mask = Bits::ones(data.y.len());
            let scores =
                cluster_conditioned_scores(&cohort(&data.y, &data.clusters, &mask), &data.sites, 1);
            let passing = scores[..60].iter().filter(|s| s.p < 0.05 / 600.0).count();
            assert_eq!(passing, 0, "seed {seed}: a single site passed");
        }
    }

    /// One unit of 60 sites, each carried by about 6 of 1,500 isolates.
    /// `effect(site)` is the log-odds a hit at that site adds.
    fn one_unit(seed: u64, baseline: f64, effect: impl Fn(usize) -> f64) -> SiteCohort {
        let (n, k, m) = (1500, 10, 60);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let carriers: Vec<Vec<usize>> = (0..m)
            .map(|_| draw_carriers(&mut rng, n, |_| 0.004))
            .collect();
        let mut shift = vec![0.0; n];
        for (site, hit) in carriers.iter().enumerate() {
            for &i in hit {
                shift[i] += effect(site);
            }
        }
        let y = draw_outcome(&mut rng, n, |i| {
            baseline + 0.04 * (f64::from(clusters[i]) - 4.5) + shift[i]
        });
        SiteCohort {
            y,
            clusters,
            sites: rows_of(n, &carriers),
            unit_of_site: vec![0; m],
        }
    }

    /// Two designs, 20 draws each, both judged at 0.05 / 30.
    /// Dilution: 6 of the 60 sites add 3.0 and the other 54 (90%) add
    /// nothing. Bidirectional: 30 sites add 2.5 and 30 take 2.5 away at a
    /// 50% baseline, so the count burden expects no shift at all.
    #[test]
    fn skat_o_keeps_the_power_the_count_burden_loses() {
        let threshold = 0.05 / 30.0;
        let single_pass = BurdenScanConfig {
            max_declared: 0,
            ..BurdenScanConfig::default()
        };
        let tally = |design: &dyn Fn(u64) -> SiteCohort| {
            let (mut skat_o, mut burden) = (0, 0);
            for seed in 0..20 {
                let unit = design(seed).scan(&single_pass).units.remove(0);
                skat_o += usize::from(unit.p_skat_o < threshold);
                burden += usize::from(unit.p_count < threshold);
            }
            (skat_o, burden)
        };
        let dilution = tally(&|seed| one_unit(100 + seed, -1.4, |s| if s < 6 { 3.0 } else { 0.0 }));
        let opposed = tally(&|seed| one_unit(200 + seed, 0.0, |s| if s < 30 { 2.5 } else { -2.5 }));
        assert!(dilution.0 >= 14 && dilution.1 <= 4, "dilution {dilution:?}");
        assert!(opposed.0 == 20 && opposed.1 <= 2, "opposed {opposed:?}");
    }

    /// 1,600 isolates in 16 clusters, 12 units of 12 sites. 15% of every
    /// cluster are hypermutators: their rate at every site is `multiplier`
    /// times higher and their log-odds are 2.0 higher. Units 0 and 2 are
    /// causal (3.0 each). Unit 1 is the decoy: no effect, the highest rate.
    fn hypermutator(seed: u64, multiplier: f64) -> SiteCohort {
        let (n, k, n_units, per_unit) = (1600, 16, 12, 12);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let hyper: Vec<bool> = (0..n).map(|_| rng.random_bool(0.15)).collect();
        let mut carriers = Vec::new();
        let mut causal_hit = vec![0.0; n];
        for unit in 0..n_units {
            let rate = match unit {
                0 | 2 => 0.02,
                1 => 0.05,
                _ => 0.012,
            };
            let mut any = vec![false; n];
            for _ in 0..per_unit {
                let hit = draw_carriers(&mut rng, n, |i| {
                    (rate * if hyper[i] { multiplier } else { 1.0 }).min(0.9)
                });
                for &i in &hit {
                    any[i] = true;
                }
                carriers.push(hit);
            }
            if unit == 0 || unit == 2 {
                for i in 0..n {
                    causal_hit[i] += f64::from(u8::from(any[i]));
                }
            }
        }
        let y = draw_outcome(&mut rng, n, |i| {
            -1.8 + 0.06 * f64::from(clusters[i])
                + if hyper[i] { 2.0 } else { 0.0 }
                + 3.0 * causal_hit[i]
        });
        SiteCohort {
            y,
            clusters,
            sites: rows_of(n, &carriers),
            unit_of_site: (0..n_units * per_unit)
                .map(|s| (s / per_unit) as u32)
                .collect(),
        }
    }

    /// 16 draws at a 2x and 16 at a 4x hypermutator rate. The decoy's LoF
    /// test at 0.05 is counted under three adjustments. Cluster alone
    /// rejects it, in the risk direction. The total hit count as a
    /// covariate rejects it, in the protective direction. The neutral pool
    /// keeps it near 5%, never declares it, and declares both causal units
    /// in every draw.
    #[test]
    fn the_neutral_pool_clears_a_hypermutator_decoy_that_two_adjustments_reject() {
        let naive = |guard| BurdenScanConfig {
            guard,
            max_declared: 0,
            ..BurdenScanConfig::default()
        };
        for (multiplier, cluster_floor, total_floor) in [(2.0, 6, 6), (4.0, 12, 6)] {
            let (mut by_cluster, mut by_total, mut by_pool, mut warned) = (0, 0, 0, 0);
            for seed in 0..16 {
                let data = hypermutator(300 + seed, multiplier);
                let decoy = |report: &BurdenScanReport| report.units[1].clone();

                let cluster = decoy(&data.scan(&naive(HypermutatorGuard::ClusterOnly)));
                by_cluster += usize::from(cluster.p_lof < 0.05 && cluster.z_lof > 0.0);
                let total = decoy(&data.scan(&naive(HypermutatorGuard::TotalBurden)));
                by_total += usize::from(total.p_lof < 0.05 && total.z_lof < 0.0);

                let pool = data.scan(&BurdenScanConfig::default());
                assert!(
                    pool.declared_units.contains(&0) && pool.declared_units.contains(&2),
                    "{multiplier}x seed {seed}: declared {:?}",
                    pool.declared_units
                );
                assert!(
                    !pool.declared_units.contains(&1),
                    "{multiplier}x seed {seed}"
                );
                by_pool += usize::from(decoy(&pool).p_lof < 0.05);
                warned += usize::from(!pool.warnings.is_empty());
            }
            assert!(
                by_cluster >= cluster_floor,
                "{multiplier}x cluster-only {by_cluster}/16"
            );
            assert!(
                by_total >= total_floor,
                "{multiplier}x total burden {by_total}/16"
            );
            assert!(by_pool <= 2, "{multiplier}x neutral pool {by_pool}/16");
            assert!(
                warned <= 1,
                "{multiplier}x neutral pool warned in {warned}/16"
            );
        }
    }

    /// 3,200 isolates, 20 units, no hypermutators. 12 units each add 0.25
    /// to the log-odds, too little to be declared at 0.05 / 20, so they stay
    /// in the pool. The pool count then stands for their summed effect and
    /// the z values of the undeclared units spread wider than a standard
    /// normal: their mean square is 2.26 where 1 is expected. The scan
    /// declares null unit 16 on this draw, and it has to raise the warning.
    #[test]
    fn weak_causal_units_left_in_the_pool_raise_the_drift_warning() {
        let (n, k, n_units, per_unit) = (3200, 16, 20, 12);
        let mut rng = ChaCha8Rng::seed_from_u64(77);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let mut carriers = Vec::new();
        let mut weak_hits = vec![0.0; n];
        for unit in 0..n_units {
            let mut any = vec![false; n];
            for _ in 0..per_unit {
                let hit = draw_carriers(&mut rng, n, |_| 0.02);
                for &i in &hit {
                    any[i] = true;
                }
                carriers.push(hit);
            }
            if unit < 12 {
                for i in 0..n {
                    weak_hits[i] += f64::from(u8::from(any[i]));
                }
            }
        }
        let y = draw_outcome(&mut rng, n, |i| {
            -1.5 + 0.05 * f64::from(clusters[i]) + 0.25 * weak_hits[i]
        });
        let data = SiteCohort {
            y,
            clusters,
            sites: rows_of(n, &carriers),
            unit_of_site: (0..n_units * per_unit)
                .map(|s| (s / per_unit) as u32)
                .collect(),
        };
        let report = data.scan(&BurdenScanConfig::default());
        let pool = report
            .neutral_pool
            .as_ref()
            .expect("neutral-pool diagnostics");
        assert!(
            report.declared_units.len() <= 3,
            "declared {:?}",
            report.declared_units
        );
        assert!(
            report
                .warnings
                .iter()
                .any(|w| w.contains("neutral pool is not neutral")),
            "no warning; diagnostics {pool:?}"
        );
    }

    /// 2,400 isolates, 8 amino-acid states of 24 synonymous DNA variants,
    /// each variant in about 8 isolates. State 0 adds 1.2 to the log-odds.
    fn synonymous(seed: u64) -> (Bits, Vec<u32>, BitMatrix, Vec<u32>) {
        let (n, k, states, per_state) = (2400, 12, 8, 24);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let carriers: Vec<Vec<usize>> = (0..states * per_state)
            .map(|_| draw_carriers(&mut rng, n, |_| 1.0 / 300.0))
            .collect();
        let mut state0 = vec![false; n];
        for variant in &carriers[..per_state] {
            for &i in variant {
                state0[i] = true;
            }
        }
        let y = draw_outcome(&mut rng, n, |i| {
            -1.3 + 0.05 * f64::from(clusters[i]) + if state0[i] { 1.2 } else { 0.0 }
        });
        let state_of_variant = (0..states * per_state)
            .map(|v| (v / per_state) as u32)
            .collect();
        (y, clusters, rows_of(n, &carriers), state_of_variant)
    }

    /// Over 5 draws the collapsed state passes 0.05 / 8 every time, while at
    /// most 1 in 10 of its 120 DNA columns passes 0.05 / 192. In the unit
    /// scan the state is what declares its unit.
    #[test]
    fn the_amino_acid_state_is_found_where_its_dna_columns_fail() {
        let mut dna_hits = 0;
        for seed in 40..45 {
            let (y, clusters, dna, state_of_variant) = synonymous(seed);
            let mask = Bits::ones(y.len());
            let cohort = cohort(&y, &clusters, &mask);
            let aa = collapse_aa_states(&dna, &state_of_variant, &[0, 0, 0, 0, 1, 1, 1, 1]);
            let state_scores = cluster_conditioned_scores(&cohort, &aa.states, 5);
            assert!(
                state_scores[0].p < 0.05 / 8.0,
                "seed {seed}: p {}",
                state_scores[0].p
            );
            let dna_scores = cluster_conditioned_scores(&cohort, &dna, 1);
            dna_hits += dna_scores[..24]
                .iter()
                .filter(|s| s.p < 0.05 / 192.0)
                .count();

            if seed == 40 {
                // Two units with no truncation sites: only the states speak.
                let sites = BitMatrix::with_cols(y.len());
                let units = collapse_lof_units(&sites, &[], 2, &mask, 0.5);
                let report = scan_units(
                    &cohort,
                    &sites,
                    &units,
                    Some(&aa),
                    &BurdenScanConfig::default(),
                );
                assert_eq!(report.declared_units, vec![0]);
                assert_eq!(report.units[0].aa_state, Some(0));
            }
        }
        assert!(dna_hits <= 12, "{dna_hits} of 120 DNA columns passed");
    }

    struct Neighborhood {
        y: Bits,
        clusters: Vec<u32>,
        familiar: Vec<FamiliarFeature>,
        block_k: BitMatrix,
    }

    const NOVEL_K: u32 = 77;

    /// 2,400 isolates in 20 clusters; the first 10 have the higher
    /// baseline. gene_B and porin_P loss add 0.3 each and 1.6 more
    /// together. Block K rows 1 to 20 are the clonal trap: carried by 85%
    /// of the high-baseline clusters and 15% of the others, no effect. Row
    /// 77 adds 3.0 when `novel` is set.
    fn neighborhood(seed: u64, n_k: usize, novel: bool) -> Neighborhood {
        let (n, k) = (2400, 20);
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let high = |i: usize| clusters[i] < 10;
        let flag = |rng: &mut ChaCha8Rng, p: f64| -> Vec<f64> {
            (0..n)
                .map(|_| f64::from(u8::from(rng.random_bool(p))))
                .collect()
        };

        let a_present = flag(&mut rng, 0.4);
        let copy: Vec<f64> = (0..n)
            .map(|i| a_present[i] * (1.0 + 7.0 * rng.random::<f64>()))
            .collect();
        let a_dosage = copy_number_dosage(&copy);
        let a_lof: Vec<f64> = flag(&mut rng, 0.3)
            .iter()
            .zip(&a_present)
            .map(|(l, p)| l * p)
            .collect();
        let b_present = flag(&mut rng, 0.3);
        let porin_sites: Vec<Vec<usize>> = (0..12)
            .map(|_| draw_carriers(&mut rng, n, |_| 0.024))
            .collect();
        let porin = collapse_lof_units(&rows_of(n, &porin_sites), &[0; 12], 1, &Bits::ones(n), 0.5);
        let porin_lof: Vec<f64> = (0..n)
            .map(|i| f64::from(u8::from(porin.any_lof[0].contains(i))))
            .collect();
        let c_promoter = flag(&mut rng, 0.1);

        let feature = |name: &str, values: &[f64]| FamiliarFeature {
            name: name.to_string(),
            values: values.to_vec(),
        };
        let mut familiar = vec![
            feature("gene_A.present", &a_dosage.present),
            feature("gene_A.log2_copy", &a_dosage.log2_copy),
            feature("gene_A.any_lof", &a_lof),
            feature("gene_B.present", &b_present),
            feature("porin_P.any_lof", &porin_lof),
            feature("gene_C.promoter_up", &c_promoter),
        ];
        for locus in 0..3 {
            let name = format!("bystander_{locus}");
            familiar.push(feature(&format!("{name}.present"), &flag(&mut rng, 0.3)));
            familiar.push(feature(&format!("{name}.any_lof"), &flag(&mut rng, 0.15)));
        }

        let k_rows: Vec<Vec<usize>> = (0..n_k)
            .map(|r| {
                let frequency = 0.05 + 0.4 * rng.random::<f64>();
                draw_carriers(&mut rng, n, |i| match r {
                    1..=20 => {
                        if high(i) {
                            0.85
                        } else {
                            0.15
                        }
                    }
                    r if r == NOVEL_K as usize => 0.06,
                    _ => frequency,
                })
            })
            .collect();
        let mut novel_hit = vec![0.0; n];
        for &i in &k_rows[NOVEL_K as usize] {
            novel_hit[i] = 1.0;
        }
        let y = draw_outcome(&mut rng, n, |i| {
            (if high(i) { -0.8 } else { -2.0 })
                + 1.0 * a_dosage.present[i]
                + 0.5 * a_dosage.log2_copy[i]
                - 1.5 * a_lof[i]
                + 0.3 * b_present[i]
                + 0.3 * porin_lof[i]
                + 1.6 * b_present[i] * porin_lof[i]
                + 2.0 * c_promoter[i]
                + if novel { 3.0 * novel_hit[i] } else { 0.0 }
        });
        Neighborhood {
            y,
            clusters,
            familiar,
            block_k: rows_of(n, &k_rows),
        }
    }

    impl Neighborhood {
        fn search(&self) -> NeighborhoodReport {
            let mask = Bits::ones(self.y.len());
            familiar_neighborhood_search(
                &cohort(&self.y, &self.clusters, &mask),
                &self.familiar,
                &self.block_k,
                &NeighborhoodConfig::default(),
            )
        }
    }

    /// With the novel gene in Block K the search keeps the gene_B by
    /// porin_P pair and Block K row 77, and none of the 20 trap rows. With
    /// the same genotypes and no effect in Block K it keeps the pair and no
    /// Block K row at all.
    #[test]
    fn the_two_tiers_find_the_pair_and_the_novel_gene_and_stay_silent_on_null_block_k() {
        let is_epistasis = |p: &PairHit| p.a == "gene_B.present" && p.b == "porin_P.any_lof";

        let with_novel = neighborhood(801, 1200, true).search();
        assert!(
            with_novel.pairs.iter().any(is_epistasis),
            "pairs {:?}",
            with_novel.pairs
        );
        let columns: Vec<u32> = with_novel.block_k_hits.iter().map(|h| h.column).collect();
        assert_eq!(columns, vec![NOVEL_K]);
        assert_eq!(with_novel.block_k_tested, 1200);
        assert!(with_novel.final_log_loss < with_novel.catalog_log_loss);

        let null_k = neighborhood(801, 1200, false).search();
        assert!(
            null_k.pairs.iter().any(is_epistasis),
            "pairs {:?}",
            null_k.pairs
        );
        assert!(
            null_k.block_k_hits.is_empty(),
            "hits {:?}",
            null_k.block_k_hits
        );
    }

    const FAMILY_WEIGHTS: [f64; 4] = [4.2, 4.5, 4.0, 4.8];

    /// Isolates with 4 binary families, each carried by 25%. The baseline
    /// log-odds are -3. With probability `r_global` everything an isolate
    /// carries is silenced; otherwise family g is silenced with probability
    /// `r_family[g]`.
    fn silenced(
        seed: u64,
        n: usize,
        r_global: f64,
        r_family: [f64; 4],
    ) -> (Vec<Vec<f64>>, Vec<bool>) {
        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let mut rows = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        for _ in 0..n {
            let row: Vec<f64> = (0..4)
                .map(|_| f64::from(u8::from(rng.random_bool(0.25))))
                .collect();
            let all_silent = rng.random_bool(r_global);
            let mut logit = -3.0;
            for g in 0..4 {
                let silent = rng.random_bool(r_family[g]);
                if row[g] == 1.0 && !all_silent && !silent {
                    logit += FAMILY_WEIGHTS[g];
                }
            }
            y.push(rng.random::<f64>() < sigmoid(logit));
            rows.push(row);
        }
        (rows, y)
    }

    const FAMILIES: [u32; 4] = [0, 1, 2, 3];

    fn plain_logistic() -> SilencingConfig {
        SilencingConfig {
            fit_global: false,
            fit_family: false,
            ..SilencingConfig::default()
        }
    }

    /// Global silencing at 0.30 caps every carrier at 1 - 0.30 * 0.95 =
    /// 0.715. The mixture finds the rate, so its largest reachable
    /// probability is under 0.80 and it calls no isolate resistant. A plain
    /// logistic fit on the same isolates makes hundreds of calls at 0.80 or
    /// above, and fewer than 80% of them are resistant.
    #[test]
    fn global_silencing_is_recovered_and_no_dishonest_resistant_call_is_made() {
        let (rows, y) = silenced(501, 12_000, 0.30, [0.0; 4]);
        let cfg = SilencingConfig::default();
        let model = fit_hierarchical_r(&rows, &y, &FAMILIES, &cfg);
        let report = silencing_report(&model, &rows, &y, &cfg);
        assert!(
            (0.24..=0.36).contains(&model.r_global),
            "r_global {}",
            model.r_global
        );
        assert!(report.p_max < 0.80 && !report.resistant_calls_reachable);
        assert_eq!(report.resistant_calls, 0);
        assert!(
            report.abstentions > 1000,
            "abstentions {}",
            report.abstentions
        );

        let logistic = fit_hierarchical_r(&rows, &y, &FAMILIES, &plain_logistic());
        let naive = silencing_report(&logistic, &rows, &y, &cfg);
        assert!(
            naive.resistant_calls > 300,
            "calls {}",
            naive.resistant_calls
        );
        assert!(naive.resistant_call_ppv.unwrap() < 0.80);
        assert!(report.log_loss < naive.log_loss);
    }

    /// Family 0 alone is silenced, at 0.45. The mixture puts the rate on
    /// family 0 and leaves the global rate and the other families near 0,
    /// and no carrier group is off by more than 0.02. A model with the
    /// global rate only has to spread the rate and is off by more.
    #[test]
    fn family_specific_silencing_is_recovered_without_subgroup_distortion() {
        let (rows, y) = silenced(502, 12_000, 0.0, [0.45, 0.0, 0.0, 0.0]);
        let cfg = SilencingConfig::default();
        let model = fit_hierarchical_r(&rows, &y, &FAMILIES, &cfg);
        let report = silencing_report(&model, &rows, &y, &cfg);
        assert!(model.r_global < 0.08, "r_global {}", model.r_global);
        assert!(
            (0.35..=0.55).contains(&model.r_family[0]),
            "r_family {:?}",
            model.r_family
        );
        assert!(
            model.r_family[1..].iter().all(|&r| r < 0.10),
            "r_family {:?}",
            model.r_family
        );
        let worst = |r: &SilencingReport| {
            r.subgroups
                .iter()
                .fold(0.0f64, |m, g| m.max(g.signed_error.abs()))
        };
        assert_eq!(report.subgroups.len(), 6);
        assert!(
            worst(&report) < 0.02,
            "worst subgroup error {}",
            worst(&report)
        );

        let global_only = SilencingConfig {
            fit_family: false,
            ..SilencingConfig::default()
        };
        let scalar = fit_hierarchical_r(&rows, &y, &FAMILIES, &global_only);
        let scalar_report = silencing_report(&scalar, &rows, &y, &cfg);
        assert!(worst(&report) < worst(&scalar_report));
    }

    /// A model fit where nothing is silenced meets a target domain silenced
    /// at 0.30. Unchanged, it calls carriers resistant at 0.80 or above and
    /// under 80% of those are. Refitting the one global rate on 600 target
    /// isolates finds a rate near 0.30, removes every resistant call and
    /// cuts the log-loss on 6,000 other target isolates by more than 0.05.
    #[test]
    fn one_scalar_recalibration_cures_a_silencing_shift() {
        let cfg = SilencingConfig::default();
        let (source_rows, source_y) = silenced(503, 12_000, 0.0, [0.0; 4]);
        let source = fit_hierarchical_r(&source_rows, &source_y, &FAMILIES, &cfg);
        assert!(
            source.r_global < 0.05,
            "source r_global {}",
            source.r_global
        );

        let (cal_rows, cal_y) = silenced(504, 600, 0.30, [0.0; 4]);
        let (eval_rows, eval_y) = silenced(505, 6000, 0.30, [0.0; 4]);
        let before = silencing_report(&source, &eval_rows, &eval_y, &cfg);
        let target = source.recalibrate_global_r(&cal_rows, &cal_y, &cfg);
        let after = silencing_report(&target, &eval_rows, &eval_y, &cfg);
        assert!(before.resistant_calls > 300 && before.resistant_call_ppv.unwrap() < 0.80);
        assert!(
            (0.22..=0.38).contains(&target.r_global),
            "r_global {}",
            target.r_global
        );
        assert_eq!(target.weights, source.weights);
        assert_eq!(after.resistant_calls, 0);
        assert!(before.log_loss - after.log_loss > 0.05);
    }

    /// Each of the three reports, built twice from the same inputs,
    /// serializes to the same bytes and names the contract.
    #[test]
    fn reports_serialize_to_identical_json_on_repeated_calls() {
        let burden = || {
            serde_json::to_string(&scattered_lof(11).scan(&BurdenScanConfig::default())).unwrap()
        };
        let search = || serde_json::to_string(&neighborhood(801, 120, true).search()).unwrap();
        let silencing = || {
            let (rows, y) = silenced(501, 3000, 0.30, [0.0; 4]);
            let cfg = SilencingConfig::default();
            let model = fit_hierarchical_r(&rows, &y, &FAMILIES, &cfg);
            serde_json::to_string(&silencing_report(&model, &rows, &y, &cfg)).unwrap()
        };
        for (name, json) in [
            ("burden", burden()),
            ("search", search()),
            ("silencing", silencing()),
        ] {
            assert!(
                json.contains("\"contract\":\"grm-burden-neighborhood-v1\""),
                "{name}"
            );
            let again = match name {
                "burden" => burden(),
                "search" => search(),
                _ => silencing(),
            };
            assert_eq!(json, again, "{name} report changed between calls");
        }
    }

    fn bit_matrix_to_carriers(mat: &BitMatrix) -> Vec<Vec<usize>> {
        (0..mat.rows)
            .map(|r| {
                let row = mat.row(r);
                (0..mat.cols).filter(|&i| bits::get(row, i)).collect()
            })
            .collect()
    }

    fn assert_silencing_models_bit_equal(a: &SilencingModel, b: &SilencingModel, label: &str) {
        assert_eq!(
            a.intercept.to_bits(),
            b.intercept.to_bits(),
            "{label}: intercept differed ({} vs {})",
            a.intercept,
            b.intercept
        );
        assert_eq!(
            a.r_global.to_bits(),
            b.r_global.to_bits(),
            "{label}: r_global differed ({} vs {})",
            a.r_global,
            b.r_global
        );
        assert_eq!(a.weights.len(), b.weights.len(), "{label}: weights len");
        for (i, (&wa, &wb)) in a.weights.iter().zip(&b.weights).enumerate() {
            assert_eq!(
                wa.to_bits(),
                wb.to_bits(),
                "{label}: weight[{i}] differed ({wa} vs {wb})"
            );
        }
        assert_eq!(a.r_family.len(), b.r_family.len(), "{label}: r_family len");
        for (i, (&ra, &rb)) in a.r_family.iter().zip(&b.r_family).enumerate() {
            assert_eq!(
                ra.to_bits(),
                rb.to_bits(),
                "{label}: r_family[{i}] differed ({ra} vs {rb})"
            );
        }
        assert_eq!(a.family_of_column, b.family_of_column, "{label}: families");
    }

    /// Zero test-fold leakage in `run_spec` / `BurdenNeighborhoodModel`:
    /// flipping every test-fold label AND perturbing test-fold clusters, LoF
    /// carriers, AA variants, copy-number values, familiar features, and Block K
    /// bits must change every trained parameter by 0.0 bit-for-bit.
    #[test]
    fn zero_test_fold_leakage_in_model_and_run_spec() {
        let n = 400usize;
        let mut rng = ChaCha8Rng::seed_from_u64(9001);
        let clusters: Vec<u32> = (0..n).map(|i| (i % 8) as u32).collect();
        let train_mask: Vec<bool> = (0..n).map(|i| i % 5 != 0).collect();
        let test_mask: Vec<bool> = train_mask.iter().map(|&t| !t).collect();

        // 4 LoF units x 12 sites; unit 0 is causal.
        let mut lof_carriers: Vec<Vec<usize>> = Vec::new();
        let mut unit_of_site = Vec::new();
        let mut hit_u0 = vec![false; n];
        for u in 0..4u32 {
            for _ in 0..12 {
                let c = draw_carriers(&mut rng, n, |_| 0.015);
                if u == 0 {
                    for &i in &c {
                        hit_u0[i] = true;
                    }
                }
                lof_carriers.push(c);
                unit_of_site.push(u);
            }
        }
        // Synonymous DNA variants collapsed to 2 AA states in unit 1.
        let aa_carriers: Vec<Vec<usize>> = (0..6)
            .map(|_| draw_carriers(&mut rng, n, |_| 0.03))
            .collect();
        let copy: Vec<f64> = (0..n)
            .map(|_| {
                if rng.random_bool(0.3) {
                    1.0 + 4.0 * rng.random::<f64>()
                } else {
                    0.0
                }
            })
            .collect();
        let fam_a: Vec<f64> = (0..n)
            .map(|_| f64::from(u8::from(rng.random_bool(0.35))))
            .collect();
        let fam_b: Vec<f64> = (0..n)
            .map(|_| f64::from(u8::from(rng.random_bool(0.30))))
            .collect();
        let block_k_carriers: Vec<Vec<usize>> = (0..15)
            .map(|_| draw_carriers(&mut rng, n, |_| 0.15))
            .collect();
        let y_bits = draw_outcome(&mut rng, n, |i| {
            -1.8 + 0.1 * f64::from(clusters[i])
                + if hit_u0[i] { 2.8 } else { 0.0 }
                + 1.6 * fam_a[i]
                + 1.4 * fam_a[i] * fam_b[i]
                + if copy[i] > 0.0 { 0.9 } else { 0.0 }
        });
        let resistant: Vec<bool> = (0..n).map(|i| y_bits.contains(i)).collect();

        let base_spec = BurdenSpec {
            resistant: resistant.clone(),
            clusters: clusters.clone(),
            train_mask: Some(train_mask.clone()),
            test_mask: Some(test_mask.clone()),
            recalibration_mask: None,
            lof: Some(LofSpec {
                n_units: Some(4),
                unit_names: (0..4).map(|u| format!("gene_{u}")).collect(),
                unit_families: vec![Some(0), Some(1), Some(2), Some(3)],
                sites: BinaryMatrixSpec::Carriers {
                    carriers: lof_carriers.clone(),
                },
                unit_of_site: unit_of_site.clone(),
                max_site_frequency: 0.5,
            }),
            aa: Some(AaSpec {
                dna: BinaryMatrixSpec::Carriers {
                    carriers: aa_carriers.clone(),
                },
                state_of_variant: vec![0, 0, 0, 1, 1, 1],
                unit_of_state: vec![1, 1],
            }),
            copy_number: vec![CopyNumberSpec {
                name: "amp_locus".into(),
                copy: copy.clone(),
                family: Some(4),
            }],
            familiar: vec![
                FamiliarFeature {
                    name: "cat_a".into(),
                    values: fam_a.clone(),
                },
                FamiliarFeature {
                    name: "cat_b".into(),
                    values: fam_b.clone(),
                },
            ],
            block_k: Some(BinaryMatrixSpec::Carriers {
                carriers: block_k_carriers.clone(),
            }),
            familiar_indices: Vec::new(),
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig {
                min_carriers: 3,
                ..BurdenScanConfig::default()
            },
            neighborhood_config: NeighborhoodConfig {
                min_cell: 3,
                ..NeighborhoodConfig::default()
            },
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };

        // Perturb EVERY test sample's label, cluster, LoF sites, AA variants,
        // copy number, familiar values, and Block K bits.
        let mut perturbed = base_spec.clone();
        for i in 0..n {
            if test_mask[i] {
                perturbed.resistant[i] = !perturbed.resistant[i];
                perturbed.clusters[i] = 99;
                perturbed.copy_number[0].copy[i] = 16.0;
                perturbed.familiar[0].values[i] = 1.0 - perturbed.familiar[0].values[i];
                perturbed.familiar[1].values[i] = 1.0 - perturbed.familiar[1].values[i];
            }
        }
        if let Some(lof) = perturbed.lof.as_mut()
            && let BinaryMatrixSpec::Carriers { carriers } = &mut lof.sites
        {
            for site in carriers.iter_mut() {
                site.retain(|&i| !test_mask[i]);
                for (i, &is_test) in test_mask.iter().enumerate() {
                    if is_test {
                        site.push(i);
                    }
                }
            }
        }
        if let Some(aa) = perturbed.aa.as_mut()
            && let BinaryMatrixSpec::Carriers { carriers } = &mut aa.dna
        {
            for var in carriers.iter_mut() {
                var.retain(|&i| !test_mask[i]);
            }
        }
        if let Some(BinaryMatrixSpec::Carriers { carriers }) = perturbed.block_k.as_mut() {
            for row in carriers.iter_mut() {
                row.retain(|&i| !test_mask[i]);
                for (i, &is_test) in test_mask.iter().enumerate() {
                    if is_test {
                        row.push(i);
                    }
                }
            }
        }

        let rep_a = run_spec(&base_spec).unwrap();
        let rep_b = run_spec(&perturbed).unwrap();

        assert_eq!(
            serde_json::to_string(&rep_a.burden_scan).unwrap(),
            serde_json::to_string(&rep_b.burden_scan).unwrap(),
            "burden_scan leaked test data"
        );
        assert_eq!(
            serde_json::to_string(&rep_a.neighborhood).unwrap(),
            serde_json::to_string(&rep_b.neighborhood).unwrap(),
            "neighborhood leaked test data"
        );
        assert_eq!(rep_a.model_features, rep_b.model_features);
        assert_eq!(rep_a.family_names, rep_b.family_names);
        assert_eq!(
            rep_a.dropped_common_lof_sites,
            rep_b.dropped_common_lof_sites
        );
        assert_silencing_models_bit_equal(
            &rep_a.silencing_model,
            &rep_b.silencing_model,
            "run_spec",
        );
        assert_eq!(
            serde_json::to_string(&rep_a.train_silencing_report).unwrap(),
            serde_json::to_string(&rep_b.train_silencing_report).unwrap(),
            "train_silencing_report leaked test data"
        );
    }

    /// Zero test-fold leakage in `evaluate_split_cv` (both fallback mode and
    /// `--exp-burden-units` mode): flipping every test-fold label and
    /// perturbing test-fold genotypes/clusters/unit annotations on outer fold 0
    /// changes fold 0's training fit by 0.0 bit-for-bit.
    #[test]
    fn zero_test_fold_leakage_in_evaluate_split_cv_units_and_fallback() {
        let n = 200usize;
        let folds = 5usize;
        let mut rng = ChaCha8Rng::seed_from_u64(9002);
        let sample_ids: Vec<String> = (0..n).map(|i| format!("iso_{i}")).collect();
        let groups: Vec<u32> = (0..n).map(|i| (i % 10) as u32).collect();
        let test_fold: Vec<usize> = (0..n).map(|i| i % folds).collect();
        let tested: Vec<usize> = (0..n).collect();
        let trains: Vec<Bits> = fold_masks(&test_fold, folds)
            .into_iter()
            .map(|(tr, _)| tr)
            .collect();

        let mut x_rows: Vec<Vec<usize>> = Vec::new();
        for r in 0..40 {
            let p = if r < 4 { 0.35 } else { 0.2 };
            x_rows.push(draw_carriers(&mut rng, n, |_| p));
        }
        let x = rows_of(n, &x_rows);
        let row0 = x.row(0);
        let row1 = x.row(1);
        let y = draw_outcome(&mut rng, n, |i| {
            -1.4 + 0.08 * f64::from(groups[i])
                + if bits::get(row0, i) { 2.4 } else { 0.0 }
                + if bits::get(row1, i) { 1.8 } else { 0.0 }
        });

        let mut u0_sites: Vec<Vec<String>> = Vec::new();
        for _ in 0..8 {
            let c = draw_carriers(&mut rng, n, |i| if y.contains(i) { 0.06 } else { 0.005 });
            u0_sites.push(c.into_iter().map(|i| sample_ids[i].clone()).collect());
        }
        let mut u1_sites: Vec<Vec<String>> = Vec::new();
        for _ in 0..8 {
            let c = draw_carriers(&mut rng, n, |_| 0.02);
            u1_sites.push(c.into_iter().map(|i| sample_ids[i].clone()).collect());
        }
        let mut fam_vals = BTreeMap::new();
        for (i, id) in sample_ids.iter().enumerate() {
            if bits::get(row0, i) {
                fam_vals.insert(id.clone(), 1.0);
            }
        }
        let units = BurdenUnitsFile {
            dataset: Some("syn__drug".into()),
            units: vec![
                UnitDefinition {
                    name: "gene_causal".into(),
                    sites: u0_sites,
                    family: Some(0),
                },
                UnitDefinition {
                    name: "gene_null".into(),
                    sites: u1_sites,
                    family: Some(1),
                },
            ],
            aa_states: Vec::new(),
            copy_number: Vec::new(),
            familiar_features: vec![NamedGenomeFeature {
                name: "cat_hit".into(),
                values: fam_vals,
                family: Some(2),
            }],
            familiar_matrix_rows: vec![1],
            max_site_frequency: 0.5,
            guard: Some(HypermutatorGuard::NeutralPool),
            silencing: None,
        };

        // Perturb fold 0's test samples (y, x, groups, and units_file).
        let mut y_pert = Bits::zeros(n);
        let mut groups_pert = groups.clone();
        for i in 0..n {
            let lab = if test_fold[i] == 0 {
                !y.contains(i)
            } else {
                y.contains(i)
            };
            if lab {
                y_pert.insert(i);
            }
            if test_fold[i] == 0 {
                groups_pert[i] = 777;
            }
        }
        let mut x_pert_rows = x_rows.clone();
        for row in &mut x_pert_rows {
            row.retain(|&i| test_fold[i] != 0);
            for (i, &f) in test_fold.iter().enumerate() {
                if f == 0 {
                    row.push(i);
                }
            }
        }
        let x_pert = rows_of(n, &x_pert_rows);
        let mut units_pert = units.clone();
        let fold0_ids: BTreeSet<&str> = (0..n)
            .filter(|&i| test_fold[i] == 0)
            .map(|i| sample_ids[i].as_str())
            .collect();
        for u in &mut units_pert.units {
            for site in &mut u.sites {
                site.retain(|gid| !fold0_ids.contains(gid.as_str()));
                for &gid in &fold0_ids {
                    site.push(gid.to_string());
                }
            }
        }
        for &gid in &fold0_ids {
            units_pert.familiar_features[0]
                .values
                .insert(gid.to_string(), 9.5);
        }

        let cfg = EvalConfig {
            folds,
            screened_features: 24,
            ..EvalConfig::default()
        };

        for (mode_label, uf_a, uf_b) in [
            ("fallback", None, None),
            ("units", Some(&units), Some(&units_pert)),
        ] {
            let a = evaluate_split_cv(
                "syn__drug",
                "syn",
                "drug",
                "lineage",
                &sample_ids,
                &x,
                &y,
                &groups,
                &trains,
                &tested,
                &test_fold,
                None,
                None,
                None,
                3,
                &cfg,
                uf_a,
                None,
                0.05,
            )
            .unwrap();
            let b = evaluate_split_cv(
                "syn__drug",
                "syn",
                "drug",
                "lineage",
                &sample_ids,
                &x_pert,
                &y_pert,
                &groups_pert,
                &trains,
                &tested,
                &test_fold,
                None,
                None,
                None,
                3,
                &cfg,
                uf_b,
                None,
                0.05,
            )
            .unwrap();
            let f0_a = &a.folds[0];
            let f0_b = &b.folds[0];
            assert_eq!(f0_a.candidates, f0_b.candidates, "{mode_label}: candidates");
            assert_eq!(
                f0_a.familiar_count, f0_b.familiar_count,
                "{mode_label}: familiar_count"
            );
            assert_eq!(
                f0_a.block_k_rows, f0_b.block_k_rows,
                "{mode_label}: block_k_rows"
            );
            assert_eq!(
                serde_json::to_string(&f0_a.burden_scan).unwrap(),
                serde_json::to_string(&f0_b.burden_scan).unwrap(),
                "{mode_label}: burden_scan leaked fold 0 test data"
            );
            assert_eq!(
                serde_json::to_string(&f0_a.neighborhood).unwrap(),
                serde_json::to_string(&f0_b.neighborhood).unwrap(),
                "{mode_label}: neighborhood leaked fold 0 test data"
            );
            assert_eq!(f0_a.model_features, f0_b.model_features, "{mode_label}");
            assert_eq!(f0_a.family_names, f0_b.family_names, "{mode_label}");
            assert_silencing_models_bit_equal(
                &f0_a.silencing_model,
                &f0_b.silencing_model,
                mode_label,
            );
        }
    }

    /// Planted fault 1: neutral hypermutator decoy is falsely rejected by
    /// `ClusterOnly` (risk) and `TotalBurden` (protective), blocked by the
    /// `NeutralPool` guard while declaring causal units 0 and 2 and scoring
    /// held-out samples cleanly via `run_spec`.
    #[test]
    fn planted_fault_neutral_hypermutator_blocked_by_neutral_pool_guard_in_run_spec() {
        let data = hypermutator(301, 4.0);
        let n = data.y.len();
        let train_mask: Vec<bool> = (0..n).map(|i| i % 4 != 0).collect();
        let test_mask: Vec<bool> = train_mask.iter().map(|&t| !t).collect();
        let resistant: Vec<bool> = (0..n).map(|i| data.y.contains(i)).collect();
        let carriers = bit_matrix_to_carriers(&data.sites);

        let make_spec = |guard: HypermutatorGuard, max_declared: usize| BurdenSpec {
            resistant: resistant.clone(),
            clusters: data.clusters.clone(),
            train_mask: Some(train_mask.clone()),
            test_mask: Some(test_mask.clone()),
            recalibration_mask: None,
            lof: Some(LofSpec {
                n_units: Some(12),
                unit_names: (0..12).map(|u| format!("gene_{u}")).collect(),
                unit_families: Vec::new(),
                sites: BinaryMatrixSpec::Carriers {
                    carriers: carriers.clone(),
                },
                unit_of_site: data.unit_of_site.clone(),
                max_site_frequency: 0.5,
            }),
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig {
                guard,
                max_declared,
                ..BurdenScanConfig::default()
            },
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };

        let cluster_rep = run_spec(&make_spec(HypermutatorGuard::ClusterOnly, 0)).unwrap();
        let decoy_cluster = &cluster_rep.burden_scan.as_ref().unwrap().units[1];
        assert!(
            decoy_cluster.p_lof < 0.05 && decoy_cluster.z_lof > 0.0,
            "expected ClusterOnly to falsely reject decoy in risk direction: {decoy_cluster:?}"
        );

        let total_rep = run_spec(&make_spec(HypermutatorGuard::TotalBurden, 0)).unwrap();
        let decoy_total = &total_rep.burden_scan.as_ref().unwrap().units[1];
        assert!(
            decoy_total.p_lof < 0.05 && decoy_total.z_lof < 0.0,
            "expected TotalBurden to falsely reject decoy in protective direction: {decoy_total:?}"
        );

        let guarded = run_spec(&make_spec(HypermutatorGuard::NeutralPool, 16)).unwrap();
        let scan = guarded.burden_scan.as_ref().unwrap();
        assert!(
            scan.declared_units.contains(&0) && scan.declared_units.contains(&2),
            "causal units 0 and 2 must be declared: {:?}",
            scan.declared_units
        );
        assert!(
            !scan.declared_units.contains(&1),
            "neutral-pool guard must block decoy unit 1: {:?}",
            scan.declared_units
        );
        assert!(
            !guarded
                .model_features
                .iter()
                .any(|f| f.name().starts_with("gene_1")),
            "decoy unit 1 must not enter model features: {:?}",
            guarded.model_features
        );
        let held = guarded.held_out.as_ref().unwrap();
        assert_eq!(held.n, n / 4);
        let all_m = held.all_metrics.as_ref().unwrap();
        assert!(
            all_m.auroc.unwrap_or(0.0) > 0.70,
            "expected strong held-out AUROC from causal units, got {:?}",
            all_m.auroc
        );
    }

    /// Planted fault 2: rare non-overlapping LoF hits in one gene (`target_gene`)
    /// fail every single-site Bonferroni test, are rescued by `scan_units`, and
    /// produce strong held-out predictions on fresh non-overlapping test hits.
    #[test]
    fn planted_fault_rare_non_overlapping_lof_rescued_by_scan_units_and_scored_held_out() {
        let (n, k, n_units, per_unit) = (1000usize, 10usize, 8usize, 50usize);
        let mut rng = ChaCha8Rng::seed_from_u64(4401);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let train_mask: Vec<bool> = (0..n).map(|i| i % 5 != 0).collect();
        let test_mask: Vec<bool> = train_mask.iter().map(|&t| !t).collect();

        // Construct strictly non-overlapping rare LoF sites in unit 0:
        // 40 sites hit 2 distinct training isolates each (80 train carriers) and
        // 10 sites hit 2 distinct test isolates each (20 test carriers).
        let mut carriers: Vec<Vec<usize>> = Vec::with_capacity(n_units * per_unit);
        let mut unit_of_site: Vec<u32> = Vec::with_capacity(n_units * per_unit);
        let mut hit_u0 = vec![false; n];
        let train_ids: Vec<usize> = (0..n).filter(|&i| train_mask[i]).collect();
        let test_ids: Vec<usize> = (0..n).filter(|&i| test_mask[i]).collect();
        for s in 0..40 {
            let pair = vec![train_ids[s * 2], train_ids[s * 2 + 1]];
            for &i in &pair {
                hit_u0[i] = true;
            }
            carriers.push(pair);
            unit_of_site.push(0);
        }
        for s in 0..10 {
            let pair = vec![test_ids[s * 2], test_ids[s * 2 + 1]];
            for &i in &pair {
                hit_u0[i] = true;
            }
            carriers.push(pair);
            unit_of_site.push(0);
        }
        // Units 1..8: null rare sites.
        for u in 1..n_units {
            for _ in 0..per_unit {
                carriers.push(draw_carriers(&mut rng, n, |_| 0.002));
                unit_of_site.push(u as u32);
            }
        }
        let y_bits = draw_outcome(&mut rng, n, |i| {
            -2.4 + 0.05 * f64::from(clusters[i]) + if hit_u0[i] { 4.5 } else { 0.0 }
        });
        let resistant: Vec<bool> = (0..n).map(|i| y_bits.contains(i)).collect();

        // Confirm no individual site passes single-site Bonferroni on train.
        let train_bits = Bits::from_indices(n, train_ids.iter().copied());
        let sites_mat = rows_of(n, &carriers);
        let site_scores =
            cluster_conditioned_scores(&cohort(&y_bits, &clusters, &train_bits), &sites_mat, 1);
        let passing = site_scores[..per_unit]
            .iter()
            .filter(|s| s.p < 0.05 / (n_units * per_unit) as f64)
            .count();
        assert_eq!(passing, 0, "no single rare LoF site should pass Bonferroni");

        let spec = BurdenSpec {
            resistant,
            clusters,
            train_mask: Some(train_mask),
            test_mask: Some(test_mask),
            recalibration_mask: None,
            lof: Some(LofSpec {
                n_units: Some(n_units),
                unit_names: (0..n_units)
                    .map(|u| {
                        if u == 0 {
                            "target_gene".into()
                        } else {
                            format!("null_gene_{u}")
                        }
                    })
                    .collect(),
                unit_families: Vec::new(),
                sites: BinaryMatrixSpec::Carriers { carriers },
                unit_of_site,
                max_site_frequency: 0.5,
            }),
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let rep = run_spec(&spec).unwrap();
        let scan = rep.burden_scan.as_ref().unwrap();
        assert_eq!(
            scan.declared_units,
            vec![0],
            "scan_units must rescue target_gene alone"
        );
        assert!(
            rep.model_features
                .iter()
                .any(|f| f.name() == "target_gene.any_lof"),
            "model features {:?}",
            rep.model_features
        );
        let held = rep.held_out.as_ref().unwrap();
        let carrier_mean: f64 = held
            .samples
            .iter()
            .filter(|s| hit_u0[s.index])
            .map(|s| s.probability)
            .sum::<f64>()
            / 20.0;
        let non_carrier_mean: f64 = held
            .samples
            .iter()
            .filter(|s| !hit_u0[s.index])
            .map(|s| s.probability)
            .sum::<f64>()
            / (held.n - 20) as f64;
        assert!(
            carrier_mean > non_carrier_mean + 0.35,
            "held-out rare LoF carriers ({carrier_mean:.3}) must score well above non-carriers ({non_carrier_mean:.3})"
        );
        let all_m = held.all_metrics.as_ref().unwrap();
        assert!(
            all_m.auroc.unwrap_or(0.0) > 0.70,
            "expected rescued held-out AUROC > 0.70, got {:?}",
            all_m.auroc
        );
    }

    /// Planted fault 3: pairwise epistasis (`gene_B.present x porin_P.any_lof`)
    /// plus novel Block K column (`NOVEL_K`) are detected by
    /// `familiar_neighborhood_search` while clonal traps `1..=20` are blocked,
    /// and held-out double carriers receive higher resistance probabilities
    /// than single carriers.
    #[test]
    fn planted_fault_pairwise_epistasis_detected_by_familiar_neighborhood_and_scored_held_out() {
        let nb = neighborhood(801, 200, true);
        let n = nb.y.len();
        let train_mask: Vec<bool> = (0..n).map(|i| i % 5 != 0).collect();
        let test_mask: Vec<bool> = train_mask.iter().map(|&t| !t).collect();
        let resistant: Vec<bool> = (0..n).map(|i| nb.y.contains(i)).collect();

        let spec = BurdenSpec {
            resistant,
            clusters: nb.clusters.clone(),
            train_mask: Some(train_mask),
            test_mask: Some(test_mask),
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: nb.familiar.clone(),
            block_k: Some(BinaryMatrixSpec::Carriers {
                carriers: bit_matrix_to_carriers(&nb.block_k),
            }),
            familiar_indices: Vec::new(),
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let rep = run_spec(&spec).unwrap();
        assert!(
            rep.neighborhood
                .pairs
                .iter()
                .any(|p| p.a == "gene_B.present" && p.b == "porin_P.any_lof"),
            "expected epistasis pair in {:?}",
            rep.neighborhood.pairs
        );
        let k_cols: Vec<u32> = rep
            .neighborhood
            .block_k_hits
            .iter()
            .map(|h| h.column)
            .collect();
        assert_eq!(k_cols, vec![NOVEL_K], "clonal traps must not pass");
        assert!(
            rep.model_features.iter().any(|f| matches!(
                f,
                ModelFeature::FamiliarPair { name, .. }
                    if name == "gene_B.present x porin_P.any_lof"
            )),
            "model must retain epistasis term: {:?}",
            rep.model_features
        );
        assert!(
            rep.model_features
                .iter()
                .any(|f| matches!(f, ModelFeature::BlockK { column, .. } if *column == NOVEL_K)),
            "model must retain novel Block K column"
        );

        let held = rep.held_out.as_ref().unwrap();
        let all_m = held.all_metrics.as_ref().unwrap();
        assert!(
            all_m.auroc.unwrap_or(0.0) > 0.75,
            "expected strong held-out AUROC, got {:?}",
            all_m.auroc
        );
        // Compare held-out isolates carrying both gene_B and porin_P vs gene_B alone
        // (with no gene_A, gene_C, or NOVEL_K confounding).
        let b_idx = 3usize;
        let p_idx = 4usize;
        let mut both_probs = Vec::new();
        let mut b_only_probs = Vec::new();
        for s in &held.samples {
            let i = s.index;
            let clean = nb.familiar[0].values[i] == 0.0
                && nb.familiar[5].values[i] == 0.0
                && !bits::get(nb.block_k.row(NOVEL_K as usize), i);
            if !clean {
                continue;
            }
            let has_b = nb.familiar[b_idx].values[i] == 1.0;
            let has_p = nb.familiar[p_idx].values[i] == 1.0;
            if has_b && has_p {
                both_probs.push(s.probability);
            } else if has_b && !has_p {
                b_only_probs.push(s.probability);
            }
        }
        assert!(
            !both_probs.is_empty() && !b_only_probs.is_empty(),
            "expected both epistasis and single-carrier held-out isolates"
        );
        let mean_both = both_probs.iter().sum::<f64>() / both_probs.len() as f64;
        let mean_b_only = b_only_probs.iter().sum::<f64>() / b_only_probs.len() as f64;
        assert!(
            mean_both > mean_b_only + 0.15,
            "double carriers ({mean_both:.3}) must score above single carriers ({mean_b_only:.3})"
        );
    }

    /// Planted fault 4: `HierarchicalR` recovers planted silencing rate (`0.30`),
    /// flags the abstention band (`p_max < tau_hi`, zero dishonest resistant calls,
    /// positive abstention rate), computes held-out `BinaryMetrics`, and cures a
    /// target-domain silencing shift via `recalibration_mask`.
    #[test]
    fn planted_fault_hierarchical_r_recovers_silencing_flags_abstention_and_recalibrates() {
        let (rows, y) = silenced(501, 8_000, 0.30, [0.0; 4]);
        let n = y.len();
        let train_mask: Vec<bool> = (0..n).map(|i| i < 6_000).collect();
        let test_mask: Vec<bool> = (0..n).map(|i| i >= 6_000).collect();

        let direct_spec = BurdenSpec {
            resistant: y.clone(),
            clusters: vec![0u32; n],
            train_mask: Some(train_mask.clone()),
            test_mask: Some(test_mask.clone()),
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: Some(rows.clone()),
            silencing_families: Some(FAMILIES.to_vec()),
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let rep = run_spec(&direct_spec).unwrap();
        assert!(
            (0.22..=0.38).contains(&rep.silencing_model.r_global),
            "r_global {}",
            rep.silencing_model.r_global
        );
        let held = rep.held_out.as_ref().unwrap();
        assert_eq!(held.n, 2_000);
        assert!(held.p_max < 0.80 && !held.resistant_calls_reachable);
        assert_eq!(held.resistant_calls, 0);
        assert!(held.abstentions > 200 && held.abstention_rate > 0.10);
        assert!(held.all_metrics.is_some());
        assert!(held.called_metrics.is_some());
        let no_call = held.abstained_by_class.as_ref().unwrap();
        assert_eq!(no_call.resistant + no_call.susceptible, held.abstentions);

        // Also test the composite `familiar` + `silencing_families` path (no `silencing_rows`).
        let familiar: Vec<FamiliarFeature> = (0..4)
            .map(|c| FamiliarFeature {
                name: format!("fam_{c}"),
                values: rows.iter().map(|r| r[c]).collect(),
            })
            .collect();
        let composite_spec = BurdenSpec {
            familiar,
            silencing_rows: None,
            silencing_families: Some(FAMILIES.to_vec()),
            ..direct_spec
        };
        let comp_rep = run_spec(&composite_spec).unwrap();
        assert!(
            (0.22..=0.38).contains(&comp_rep.silencing_model.r_global),
            "composite r_global {}",
            comp_rep.silencing_model.r_global
        );
        let comp_held = comp_rep.held_out.as_ref().unwrap();
        assert_eq!(comp_held.resistant_calls, 0);
        assert!(comp_held.abstention_rate > 0.10);

        // Domain shift recalibration: train at r_global=0.0, recalibrate on 600
        // target isolates at r_global=0.30, evaluate on 2,000 target isolates.
        let (src_rows, src_y) = silenced(610, 6_000, 0.0, [0.0; 4]);
        let (cal_rows, cal_y) = silenced(611, 600, 0.30, [0.0; 4]);
        let (eval_rows, eval_y) = silenced(612, 2_000, 0.30, [0.0; 4]);
        let total = src_y.len() + cal_y.len() + eval_y.len();
        let mut all_rows = src_rows;
        all_rows.extend(cal_rows);
        all_rows.extend(eval_rows);
        let mut all_y = src_y;
        all_y.extend(cal_y);
        all_y.extend(eval_y);
        let tr: Vec<bool> = (0..total).map(|i| i < 6_000).collect();
        let rc: Vec<bool> = (0..total).map(|i| (6_000..6_600).contains(&i)).collect();
        let te: Vec<bool> = (0..total).map(|i| i >= 6_600).collect();

        let shift_base = BurdenSpec {
            resistant: all_y,
            clusters: vec![0u32; total],
            train_mask: Some(tr),
            test_mask: Some(te),
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: Some(all_rows),
            silencing_families: Some(FAMILIES.to_vec()),
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let uncal = run_spec(&shift_base).unwrap();
        let recal = run_spec(&BurdenSpec {
            recalibration_mask: Some(rc),
            ..shift_base
        })
        .unwrap();

        assert!(uncal.silencing_model.r_global < 0.05);
        assert!(uncal.held_out.as_ref().unwrap().resistant_calls > 100);
        let recal_model = recal.recalibrated_model.as_ref().unwrap();
        assert!(
            (0.20..=0.40).contains(&recal_model.r_global),
            "recalibrated r_global {}",
            recal_model.r_global
        );
        assert_eq!(recal_model.weights, recal.silencing_model.weights);
        let recal_held = recal.held_out.as_ref().unwrap();
        assert_eq!(recal_held.resistant_calls, 0);
        assert!(recal_held.abstention_rate > 0.10);
        assert!(
            uncal.held_out.as_ref().unwrap().log_loss.unwrap() - recal_held.log_loss.unwrap()
                > 0.04,
            "recalibration must improve held-out log-loss"
        );
    }

    /// Validates `BinaryMatrixSpec` encodings (`Dense`, `Carriers`, `SparseList`),
    /// `copy_number`, `familiar_indices`, overlap rejection,
    /// `> MAX_TOTAL_SILENCING_FAMILIES` carried-family guard (no panic), and
    /// empty-feature intercept-only fallback.
    #[test]
    fn run_spec_supports_matrix_encodings_copy_number_familiar_indices_and_validation_guards() {
        let n = 40usize;
        let resistant: Vec<bool> = (0..n).map(|i| i % 2 == 0).collect();
        let dense_row: Vec<u8> = (0..n).map(|i| u8::from(i % 2 == 0)).collect();
        let noise_row: Vec<u8> = (0..n).map(|i| u8::from(i % 3 == 0)).collect();

        // Dense Block K + familiar_indices promotion + copy_number dosage.
        let spec = BurdenSpec {
            resistant: resistant.clone(),
            clusters: vec![0u32; n],
            train_mask: Some((0..n).map(|i| i < 30).collect()),
            test_mask: None, // auto-complements train_mask
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: vec![CopyNumberSpec {
                name: "bla_amp".into(),
                copy: (0..n).map(|i| if i % 2 == 0 { 4.0 } else { 0.0 }).collect(),
                family: Some(0),
            }],
            familiar: Vec::new(),
            block_k: Some(BinaryMatrixSpec::Dense {
                dense: vec![dense_row, noise_row],
            }),
            familiar_indices: vec![0],
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig {
                min_cell: 2,
                ..NeighborhoodConfig::default()
            },
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let rep = run_spec(&spec).unwrap();
        assert_eq!(rep.train_samples, 30);
        assert_eq!(rep.test_samples, 10);
        assert_eq!(rep.copy_number_loci, vec!["bla_amp"]);
        assert!(
            rep.neighborhood
                .catalog_terms
                .iter()
                .any(|t| t == "catalog_row_0")
        );
        assert!(
            rep.neighborhood
                .catalog_terms
                .iter()
                .any(|t| t == "bla_amp.present")
        );
        assert_eq!(rep.neighborhood.block_k_tested, 1);

        // Train/test overlap must return Err.
        let mut overlap = spec.clone();
        overlap.test_mask = Some(vec![true; n]);
        assert!(run_spec(&overlap).is_err());

        // > MAX_TOTAL_SILENCING_FAMILIES carried families must return Err cleanly.
        let over_n = MAX_TOTAL_SILENCING_FAMILIES + 1;
        let over_cap = BurdenSpec {
            resistant: vec![true, false, true, false],
            clusters: vec![0; 4],
            train_mask: None,
            test_mask: None,
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: Some(vec![vec![1.0; over_n]; 4]),
            silencing_families: Some((0..over_n as u32).collect()),
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let err = run_spec(&over_cap).unwrap_err();
        let want_cap = format!("max {MAX_TOTAL_SILENCING_FAMILIES}");
        assert!(format!("{err:#}").contains(&want_cap), "{err:#}");

        // Empty-feature cohort predicts exact training prevalence with r_global = 0.
        let empty = BurdenSpec {
            resistant: vec![
                true, true, true, false, false, false, false, false, true, false,
            ],
            clusters: vec![0; 10],
            train_mask: Some(vec![true; 8].into_iter().chain([false, false]).collect()),
            test_mask: None,
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: Some(BinaryMatrixSpec::SparseList(Vec::new())),
            familiar_indices: Vec::new(),
            silencing_rows: None,
            silencing_families: None,
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig::default(),
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let empty_rep = run_spec(&empty).unwrap();
        assert_eq!(empty_rep.silencing_model.r_global, 0.0);
        let held = empty_rep.held_out.as_ref().unwrap();
        for s in &held.samples {
            assert!(
                (s.probability - 0.375).abs() < 1e-4,
                "expected exact training prevalence 3/8=0.375, got {}",
                s.probability
            );
        }
    }

    /// Small-cluster within-cluster finite-population variance (`n_c = 2` pairs
    /// and `n_c = 3` triples) matches the exact hypergeometric variance
    /// `m_c (n_c - m_c) / (n_c (n_c - 1)) * sum (g_i - gbar_c)^2`, keeps null
    /// type-I error controlled at 0.05 (no +41% / +22% z inflation), and
    /// flags `spa_fallback` whenever SPA returns `None`.
    #[test]
    fn small_cluster_null_calibration_matches_hypergeometric_variance() {
        // 1. Exact z agreement with Mantel-Haenszel / hypergeometric variance on
        //    mixed n_c = 2 pairs and n_c = 3 triples (matching staged_resid.rs).
        let clusters: [u32; 17] = [0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4, 5, 5, 5, 6, 6, 6];
        let n = clusters.len();
        let y_vec = [
            true, false, false, true, true, false, false, true, true, false, false, false, true,
            false, true, true, false,
        ];
        let g_vec = [
            1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0,
        ];
        let y = Bits::from_indices(n, (0..n).filter(|&i| y_vec[i]));
        let mask = Bits::ones(n);
        let frame = Frame::new(&cohort(&y, &clusters, &mask));
        let mut null = NullModel::fit(Design::build(n, &[frame.cluster_factor()], &[]), &frame);
        assert!(null.converged);
        let col = frame.sparse_dense(&g_vec);
        let stat = null.score(&col);

        let mut s_exact = 0.0;
        let mut v_exact = 0.0;
        for c in 0..7u32 {
            let idx: Vec<usize> = (0..n).filter(|&i| clusters[i] == c).collect();
            let nc = idx.len() as f64;
            let mc = idx.iter().filter(|&&i| y_vec[i]).count() as f64;
            let pc = mc / nc;
            let gbar = idx.iter().map(|&i| g_vec[i]).sum::<f64>() / nc;
            let sum_dg2: f64 = idx.iter().map(|&i| (g_vec[i] - gbar).powi(2)).sum();
            for &i in &idx {
                s_exact += g_vec[i] * (f64::from(u8::from(y_vec[i])) - pc);
            }
            v_exact += (mc * (nc - mc)) / (nc * (nc - 1.0)) * sum_dg2;
        }
        let z_exact = s_exact / v_exact.sqrt();
        assert!(
            (stat.z - z_exact).abs() < 1e-4,
            "z {} vs exact hypergeometric {z_exact}",
            stat.z
        );
        assert!(!stat.spa_fallback);

        // Verify `spa_fallback` flips true and falls back to normal p when SPA fails.
        let mut high_z_g = vec![0.0; n];
        for i in 0..n {
            if y_vec[i] {
                high_z_g[i] = 1.0;
            }
        }
        let high_col = frame.sparse_dense(&high_z_g);
        let clean = null.score(&high_col);
        assert!(clean.z.abs() >= SPA_Z_CUTOFF && !clean.spa_fallback);
        null.eta[0] = f64::NAN;
        let fallback = null.score(&high_col);
        let expected_norm = (2.0 * normal_sf(fallback.z.abs())).min(1.0);
        assert!(fallback.spa_fallback);
        assert!((fallback.p - expected_norm).abs() < 1e-12);

        // 2. Multi-seed null calibration for pairs (n_c = 2) and triples (n_c = 3).
        for (nc, n_clusters, seed_base) in [(2, 100, 7100u64), (3, 80, 7200)] {
            let total_n = nc * n_clusters;
            let clusters: Vec<u32> = (0..total_n).map(|i| (i / nc) as u32).collect();
            let mask = Bits::ones(total_n);
            let mut tested = 0usize;
            let mut rejected = 0usize;
            let mut sum_z2 = 0.0;
            for seed in seed_base..seed_base + 8 {
                let mut rng = ChaCha8Rng::seed_from_u64(seed);
                let mut pos_idx = Vec::with_capacity(n_clusters);
                for c in 0..n_clusters {
                    let offset = rng.random_range(0..nc);
                    pos_idx.push(c * nc + offset);
                }
                let y = Bits::from_indices(total_n, pos_idx);
                let rows: Vec<Vec<usize>> = (0..100)
                    .map(|_| draw_carriers(&mut rng, total_n, |_| 0.25))
                    .collect();
                let features = rows_of(total_n, &rows);
                let c = cohort(&y, &clusters, &mask);
                let scores = cluster_conditioned_scores(&c, &features, 5);
                for sc in scores {
                    if sc.carriers >= 5 && total_n - sc.carriers as usize >= 5 {
                        tested += 1;
                        sum_z2 += sc.z * sc.z;
                        rejected += usize::from(sc.p < 0.05);
                        assert!(!sc.spa_fallback);
                    }
                }
            }
            let mean_z2 = sum_z2 / tested as f64;
            let t1e = rejected as f64 / tested as f64;
            assert!(
                (0.75..=1.25).contains(&mean_z2),
                "n_c={nc}: mean z^2 {mean_z2:.3} out of [0.75, 1.25] (tested={tested})"
            );
            assert!(
                t1e <= 0.085,
                "n_c={nc}: null type-I error {t1e:.4} inflated ({rejected}/{tested})"
            );
        }
    }

    /// Isolates carrying more than `MAX_SILENCING_FAMILIES` (`K = 24` and
    /// `K = 50`) succeed cleanly across `fit_hierarchical_r`, `predict`,
    /// `recalibrate_global_r`, and `silencing_report` with finite probabilities
    /// and zero panic or shift overflow.
    #[test]
    fn silencing_handles_more_than_16_carried_families_without_panic() {
        for k in [24usize, 50usize] {
            let mut rng = ChaCha8Rng::seed_from_u64(8200 + k as u64);
            let families: Vec<u32> = (0..k as u32).collect();
            let mut rows = Vec::new();
            let mut y = Vec::new();
            for _ in 0..30 {
                rows.push(vec![0.0; k]);
                y.push(rng.random_bool(0.08));
            }
            for _ in 0..30 {
                rows.push(vec![1.0; k]);
                y.push(rng.random_bool(0.85));
            }
            for g in 0..k {
                for _ in 0..4 {
                    let mut row = vec![0.0; k];
                    row[g] = 1.0;
                    rows.push(row);
                    y.push(rng.random_bool(if g < 3 { 0.8 } else { 0.2 }));
                }
            }
            let cfg = SilencingConfig {
                max_iters: 120,
                ..SilencingConfig::default()
            };
            let model = fit_hierarchical_r(&rows, &y, &families, &cfg);
            assert!(model.intercept.is_finite());
            assert!(model.r_global.is_finite());
            assert!((0.0..=cfg.r_max).contains(&model.r_global));
            assert!(model.weights.iter().all(|w| w.is_finite()));
            for &r in &model.r_family {
                assert!(r.is_finite() && (0.0..=cfg.r_max).contains(&r));
            }
            let all_row = vec![1.0; k];
            let zero_row = vec![0.0; k];
            let p_all = model.predict(&all_row);
            let p_none = model.predict(&zero_row);
            assert!(p_all.is_finite() && (0.0..=1.0).contains(&p_all));
            assert!(p_none.is_finite() && (0.0..=1.0).contains(&p_none));
            assert!(
                p_all > p_none,
                "k={k}: all-carrier p {p_all:.4} should exceed baseline {p_none:.4}"
            );

            let recal = model.recalibrate_global_r(&rows, &y, &cfg);
            assert!(recal.r_global.is_finite());
            assert!((0.0..=cfg.r_max).contains(&recal.r_global));

            let report = silencing_report(&model, &rows, &y, &cfg);
            assert_eq!(report.isolates, rows.len());
            assert!(report.log_loss.is_finite() && report.ece.is_finite());
        }
    }

    /// `Cholesky::factor` succeeds without jitter on SPD matrices, flags
    /// `jittered = true` on rank-deficient PSD matrices, and returns `None`
    /// on strongly non-PSD, indefinite, or non-finite matrices instead of
    /// silently clamping pivots.
    #[test]
    fn cholesky_factor_flags_jitter_and_rejects_non_psd() {
        let spd = [4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 2.0];
        let chol = Cholesky::factor(&spd, 3).expect("SPD matrix must factor");
        assert!(!chol.jittered);
        let rhs = [1.0, -2.0, 3.0];
        let mut x = rhs;
        chol.solve(&mut x);
        for i in 0..3 {
            let ax: f64 = (0..3).map(|j| spd[i * 3 + j] * x[j]).sum();
            assert!((ax - rhs[i]).abs() < 1e-12);
        }

        // Singular rank-1 PSD matrix: strict fails, jittered fallback flags `jittered`.
        let singular_psd = [1.0, 1.0, 1.0, 1.0];
        let strict = Cholesky::factor_strict(&singular_psd, 2, 0.0);
        assert!(strict.is_none());
        let reg = Cholesky::factor(&singular_psd, 2).expect("PSD matrix recovers");
        assert!(reg.jittered);

        // Indefinite and negative-definite matrices must return `None`.
        let neg_diag = [1.0, 0.0, 0.0, -1.0];
        assert!(Cholesky::factor(&neg_diag, 2).is_none());
        let indef = [1.0, 2.0, 2.0, 1.0];
        assert!(Cholesky::factor(&indef, 2).is_none());
        let non_finite = [1.0, 0.0, 0.0, f64::NAN];
        assert!(Cholesky::factor(&non_finite, 2).is_none());
    }

    /// Stalled or non-improving Newton/IRLS line searches and non-PSD Hessians
    /// must not falsely report `converged = true`, while genuine stationary
    /// points (including balanced clusters starting at the optimum) converge.
    #[test]
    fn stalled_line_search_does_not_report_converged() {
        // 1. Flat log-likelihood with non-zero gradient: line search cannot improve.
        let (_, conv_flat) = run_newton_irls(
            2,
            10,
            |_| 0.0,
            |_, grad| {
                grad[0] = 1.0;
                grad[1] = -0.5;
                vec![2.0, 0.0, 0.0, 2.0]
            },
        );
        assert!(!conv_flat);

        // 2. Tiny backtracked gain (< 1e-10) while gradient remains large (1.0).
        let (_, conv_tiny) = run_newton_irls(
            1,
            5,
            |beta| {
                let x = beta[0];
                if x <= 0.0 {
                    0.0
                } else if x <= 1e-7 {
                    1e-12 * x
                } else {
                    -1.0
                }
            },
            |_, grad| {
                grad[0] = 1.0;
                vec![1.0]
            },
        );
        assert!(!conv_tiny);

        // 3. Non-PSD Hessian aborts without reporting convergence.
        let (_, conv_non_psd) = run_newton_irls(
            2,
            10,
            |_| 0.0,
            |_, grad| {
                grad[0] = 1.0;
                grad[1] = 1.0;
                vec![1.0, 2.0, 2.0, 1.0]
            },
        );
        assert!(!conv_non_psd);

        // 4. Strictly concave quadratic converges cleanly to the exact optimum.
        let (beta, conv_ok) = run_newton_irls(
            2,
            20,
            |b| -0.5 * ((b[0] - 2.0).powi(2) + 3.0 * (b[1] + 1.0).powi(2)),
            |b, grad| {
                grad[0] = -(b[0] - 2.0);
                grad[1] = -3.0 * (b[1] + 1.0);
                vec![1.0, 0.0, 0.0, 3.0]
            },
        );
        assert!(conv_ok);
        assert!((beta[0] - 2.0).abs() < 1e-10);
        assert!((beta[1] + 1.0).abs() < 1e-10);
    }

    /// Both `BurdenNeighborhoodModel::fit` (with `max_silencing_families = 20`)
    /// and `run_spec` (direct `silencing_rows` and composite paths) cleanly
    /// handle isolates carrying > 16 (20) distinct silencing families while
    /// rejecting configurations outside `1..=MAX_TOTAL_SILENCING_FAMILIES`.
    #[test]
    fn burden_model_and_run_spec_handle_more_than_16_silencing_families() {
        let k = 20usize;
        let n_train = 160usize;
        let n_test = 40usize;
        let n = n_train + n_test;
        let mut rng = ChaCha8Rng::seed_from_u64(8301);

        let mut rows = vec![vec![0.0; k]; n];
        let mut resistant = vec![false; n];
        // Train isolates 0..20 carry all 20 families; 20..40 carry 0 families.
        for i in 0..20 {
            rows[i].fill(1.0);
            resistant[i] = rng.random_bool(0.90);
        }
        for i in 20..40 {
            resistant[i] = rng.random_bool(0.08);
        }
        // Train isolates 40..160 give full-rank coverage of all 20 families.
        for i in 40..n_train {
            let primary = (i - 40) % k;
            rows[i][primary] = 1.0;
            for g in 0..k {
                if g != primary && rng.random_bool(0.12) {
                    rows[i][g] = 1.0;
                }
            }
            let strong: f64 = (0..5).map(|g| rows[i][g]).sum();
            let mild: f64 = (5..k).map(|g| rows[i][g]).sum();
            let logit = -2.2 + 2.4 * strong + 0.25 * mild;
            resistant[i] = rng.random::<f64>() < sigmoid(logit);
        }
        // Held-out isolates: index n_train carries all 20 families, n_train + 1 carries 0.
        rows[n_train].fill(1.0);
        resistant[n_train] = true;
        resistant[n_train + 1] = false;
        for i in n_train + 2..n {
            for g in 0..k {
                if rng.random_bool(0.20) {
                    rows[i][g] = 1.0;
                }
            }
            let strong: f64 = (0..5).map(|g| rows[i][g]).sum();
            let mild: f64 = (5..k).map(|g| rows[i][g]).sum();
            let logit = -2.2 + 2.4 * strong + 0.25 * mild;
            resistant[i] = rng.random::<f64>() < sigmoid(logit);
        }

        let clusters = vec![0u32; n];
        let y_bits = Bits::from_indices(n, (0..n).filter(|&i| resistant[i]));
        let train_bits = Bits::from_indices(n, 0..n_train);
        let test_indices: Vec<usize> = (n_train..n).collect();
        let test_truth: Vec<bool> = test_indices.iter().map(|&i| resistant[i]).collect();
        let fam: Vec<FamiliarFeature> = (0..k)
            .map(|g| FamiliarFeature {
                name: format!("fam_{g}"),
                values: rows.iter().map(|r| r[g]).collect(),
            })
            .collect();
        let bk = BitMatrix::with_cols(n);
        let train = cohort(&y_bits, &clusters, &train_bits);

        let cfg = BurdenNeighborhoodConfig {
            neighborhood: NeighborhoodConfig {
                max_pairs: 0,
                max_block_k_hits: 0,
                ..NeighborhoodConfig::default()
            },
            silencing: SilencingConfig {
                max_iters: 150,
                ..SilencingConfig::default()
            },
            max_silencing_families: k,
            max_silencing_features: k,
            ..BurdenNeighborhoodConfig::default()
        };
        let model = BurdenNeighborhoodModel::fit(&train, None, &fam, None, &bk, &cfg).unwrap();
        assert_eq!(model.features.len(), k);
        assert_eq!(model.family_names.len(), k);
        assert_eq!(model.silencing.r_family.len(), k);
        assert!(model.silencing.intercept.is_finite());
        assert!(model.silencing.r_global.is_finite());
        assert!(model.silencing.weights.iter().all(|w| w.is_finite()));
        assert!(model.silencing.r_family.iter().all(|r| r.is_finite()));

        let held = model.score_held_out(
            &test_indices,
            Some(&test_truth),
            None,
            None,
            &fam,
            &bk,
            true,
        );
        assert_eq!(held.samples.len(), n_test);
        for s in &held.samples {
            assert!(s.probability.is_finite() && (0.0..=1.0).contains(&s.probability));
        }
        assert!(
            held.samples[0].probability > held.samples[1].probability,
            "all-20 carrier ({}) should outscore zero carrier ({})",
            held.samples[0].probability,
            held.samples[1].probability
        );

        // Exceeding MAX_TOTAL_SILENCING_FAMILIES in config must still return Err.
        let mut bad_cfg = cfg;
        bad_cfg.max_silencing_families = MAX_TOTAL_SILENCING_FAMILIES + 1;
        let bad_fit = BurdenNeighborhoodModel::fit(&train, None, &fam, None, &bk, &bad_cfg);
        assert!(bad_fit.is_err());

        // `run_spec` direct `silencing_rows` path with isolates carrying 20 families.
        let train_mask: Vec<bool> = (0..n).map(|i| i < n_train).collect();
        let test_mask: Vec<bool> = (0..n).map(|i| i >= n_train).collect();
        let direct_spec = BurdenSpec {
            resistant,
            clusters,
            train_mask: Some(train_mask),
            test_mask: Some(test_mask),
            recalibration_mask: None,
            lof: None,
            aa: None,
            copy_number: Vec::new(),
            familiar: Vec::new(),
            block_k: None,
            familiar_indices: Vec::new(),
            silencing_rows: Some(rows),
            silencing_families: Some((0..k as u32).collect()),
            burden_config: BurdenScanConfig::default(),
            neighborhood_config: NeighborhoodConfig::default(),
            silencing_config: SilencingConfig {
                max_iters: 150,
                ..SilencingConfig::default()
            },
            max_silencing_families: None,
            max_silencing_features: None,
        };
        let direct_rep = run_spec(&direct_spec).unwrap();
        let sm = &direct_rep.silencing_model;
        assert_eq!(direct_rep.family_names.len(), k);
        assert_eq!(sm.r_family.len(), k);
        assert!(sm.weights.iter().all(|w| w.is_finite()));
        let direct_held = direct_rep.held_out.as_ref().unwrap();
        assert_eq!(direct_held.samples.len(), n_test);
        for s in &direct_held.samples {
            assert!(s.probability.is_finite() && (0.0..=1.0).contains(&s.probability));
        }
        assert!(
            direct_held.samples[0].probability > direct_held.samples[1].probability,
            "direct all-20 carrier ({}) should outscore zero carrier ({})",
            direct_held.samples[0].probability,
            direct_held.samples[1].probability
        );

        // `run_spec` composite path with `max_silencing_families = Some(20)`.
        let comp_spec = BurdenSpec {
            familiar: fam,
            silencing_rows: None,
            silencing_families: None,
            neighborhood_config: NeighborhoodConfig {
                max_pairs: 0,
                max_block_k_hits: 0,
                ..NeighborhoodConfig::default()
            },
            max_silencing_families: Some(k),
            max_silencing_features: Some(k),
            ..direct_spec
        };
        let comp_rep = run_spec(&comp_spec).unwrap();
        assert_eq!(comp_rep.family_names.len(), k);
        assert_eq!(comp_rep.silencing_model.r_family.len(), k);
    }

    /// Exact conditional hypergeometric SPA on skewed small clusters
    /// (`K = 30`, `n_c = 3`, `m_c = 1`, `g = [1, 0, 0]`) matches the exact
    /// two-sided `Binom(30, 1/3)` p-value within `1.5x` at both `b = 25/30`
    /// (`2.444e-8`) and `b = 29/30` (`2.963e-13`), hits the exact boundary at
    /// `b = 30/30` (`(1/3)^30`), and handles `m_c = 2` (`beta_c > 0`) cleanly.
    #[test]
    fn small_cluster_skewed_hypergeometric_spa_matches_exact_binomial() {
        let exact_binom_two_sided = |k_trials: usize, p: f64, b: usize| -> f64 {
            let mean = k_trials as f64 * p;
            let obs_dev = (b as f64 - mean).abs();
            let mut total = 0.0;
            let mut prob = (1.0 - p).powi(k_trials as i32);
            for k in 0..=k_trials {
                if (k as f64 - mean).abs() >= obs_dev - 1e-12 {
                    total += prob;
                }
                if k < k_trials {
                    prob *= (k_trials - k) as f64 / (k + 1) as f64 * (p / (1.0 - p));
                }
            }
            total
        };

        let k_clusters = 30usize;
        let nc = 3usize;
        let n = k_clusters * nc;
        let clusters: Vec<u32> = (0..n).map(|i| (i / nc) as u32).collect();
        let mask = Bits::ones(n);
        let carriers: Vec<usize> = (0..k_clusters).map(|c| c * nc).collect();
        let features = rows_of(n, &[carriers]);

        // Audit witness: K=30, n_c=3, m_c=1, g=[1,0,0] at b=25/30, b=29/30, and b=30/30.
        for b in [25usize, 29, 30] {
            let y_cases: Vec<usize> = (0..k_clusters)
                .map(|c| if c < b { c * nc } else { c * nc + 1 })
                .collect();
            let y = Bits::from_indices(n, y_cases);
            let c_obs = cohort(&y, &clusters, &mask);
            let scores = cluster_conditioned_scores(&c_obs, &features, 1);
            let sc = &scores[0];
            assert!(!sc.spa_fallback, "b={b}: unexpected SPA fallback");
            let exact = exact_binom_two_sided(k_clusters, 1.0 / 3.0, b);
            let ratio = sc.p / exact;
            assert!(
                ratio > 1.0 / 1.5 && ratio < 1.5,
                "b={b}/30: SPA p {:.4e} vs exact {exact:.4e} (ratio {ratio:.3})",
                sc.p
            );
        }

        // Skewed upper boundary with m_c = 2 (positive cluster intercept, beta_c > 0):
        // g = [1, 1, 0], Y = [1, 1, 0] in all 30 clusters -> exact p = (1/3)^30.
        let mut pair_hits = Vec::with_capacity(2 * k_clusters);
        for c in 0..k_clusters {
            pair_hits.push(c * nc);
            pair_hits.push(c * nc + 1);
        }
        let y_two = Bits::from_indices(n, pair_hits.iter().copied());
        let feats_two = rows_of(n, &[pair_hits]);
        let c_two = cohort(&y_two, &clusters, &mask);
        let scores_two = cluster_conditioned_scores(&c_two, &feats_two, 1);
        let sc_two = &scores_two[0];
        assert!(!sc_two.spa_fallback);
        let exact_bound = (1.0f64 / 3.0).powi(k_clusters as i32);
        let ratio_two = sc_two.p / exact_bound;
        assert!(
            (0.99..=1.01).contains(&ratio_two),
            "m_c=2 boundary: SPA p {:.4e} vs exact {exact_bound:.4e} (ratio {ratio_two:.4})",
            sc_two.p
        );
    }

    /// `fit_hierarchical_r` must never report `converged = true` when Cholesky
    /// factorization fails (indefinite or non-finite Hessian), even when the
    /// parameter vector does not move (`change == 0.0 < cfg.tol`).
    #[test]
    fn hierarchical_r_does_not_claim_converged_on_non_psd_hessian() {
        let rows = vec![vec![1.0], vec![0.0], vec![1.0], vec![0.0]];
        let resistant = vec![true, false, true, false];
        let families = [0u32];

        // 1. Indefinite Hessian (negative L2 penalty makes diagonal strongly negative).
        let bad_l2_cfg = SilencingConfig {
            fit_global: false,
            fit_family: false,
            l2: -10.0,
            max_iters: 5,
            ..SilencingConfig::default()
        };
        let non_psd = fit_hierarchical_r(&rows, &resistant, &families, &bad_l2_cfg);
        assert!(!non_psd.converged);
        assert_eq!(non_psd.iterations, bad_l2_cfg.max_iters);

        // 2. Overflowing feature values produce a non-finite Hessian (Cholesky returns None).
        let huge_rows = vec![vec![1e200], vec![0.0], vec![1e200], vec![0.0]];
        let huge_cfg = SilencingConfig {
            fit_global: false,
            fit_family: false,
            max_iters: 5,
            ..SilencingConfig::default()
        };
        let non_finite = fit_hierarchical_r(&huge_rows, &resistant, &families, &huge_cfg);
        assert!(!non_finite.converged);
        assert_eq!(non_finite.iterations, huge_cfg.max_iters);

        // 3. Well-conditioned positive control converges cleanly.
        let ok_cfg = SilencingConfig {
            fit_global: false,
            fit_family: false,
            max_iters: 50,
            ..SilencingConfig::default()
        };
        let ok = fit_hierarchical_r(&rows, &resistant, &families, &ok_cfg);
        assert!(ok.converged);
    }

    /// Null calibration on rare variants with skewed ~5% binary prevalence:
    /// 100 null cohorts of `n = 1,500` isolates across 10 clusters and 10 units
    /// of 60 rare sites at `alpha = 0.05` must declare a false unit in at most
    /// 10 of 100 cohorts (near nominal 5%, not ~44% from unadjusted Gaussian
    /// quadratic-form moments).
    #[test]
    fn rare_skewed_binary_null_scan_is_calibrated() {
        let (n, k, n_units, per_unit) = (1_500usize, 10usize, 10usize, 60usize);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let mask = Bits::ones(n);
        let unit_of_site: Vec<u32> = (0..n_units * per_unit)
            .map(|s| (s / per_unit) as u32)
            .collect();
        let cfg = BurdenScanConfig::default();

        let mut false_cohorts = 0usize;
        let mut tested_vc = 0usize;
        let mut vc_p05 = 0usize;
        for seed in 0xB200u64..0xB264u64 {
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            let carriers: Vec<Vec<usize>> = (0..n_units * per_unit)
                .map(|_| draw_carriers(&mut rng, n, |_| 0.0008))
                .collect();
            let sites = rows_of(n, &carriers);
            let y = Bits::from_indices(n, (0..n).filter(|_| rng.random_bool(0.05)));
            let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
            let rep = scan_units(&cohort(&y, &clusters, &mask), &sites, &units, None, &cfg);
            false_cohorts += usize::from(!rep.declared_units.is_empty());
            for u in &rep.units {
                let c = u.carriers as usize;
                if c >= cfg.min_carriers
                    && rep.informative_samples.saturating_sub(c) >= cfg.min_carriers
                    && u.tested_sites > 1
                {
                    tested_vc += 1;
                    vc_p05 += usize::from(u.p_vc_perp < 0.05);
                }
            }
        }
        assert!(
            false_cohorts <= 10,
            "rare skewed (~5%) null false-declaration rate inflated: {false_cohorts}/100 cohorts (expected <= 10)"
        );
        assert!(
            tested_vc >= 800,
            "expected >= 800 tested null units across 100 cohorts, got {tested_vc}"
        );
        let vc_rate = vc_p05 as f64 / tested_vc as f64;
        assert!(
            vc_rate <= 0.09,
            "p_vc_perp nominal p<0.05 rate inflated: {vc_rate:.4} ({vc_p05}/{tested_vc})"
        );
    }

    /// Reproduces 8 declared burden units (each with both `any_lof` and a
    /// significant AA state = 16 candidate unit features) alongside a strong
    /// familiar marker (`rpoB@S450L`) and a significant anonymous Block K hit,
    /// verifying that both the strong familiar marker and the Block K hit are
    /// retained inside the 16-feature silencing cap.
    #[test]
    fn declared_units_do_not_evict_strong_familiar_or_block_k_hits() {
        // Deterministic cohort of 1,800 isolates across 6 clusters:
        // - 8 causal burden units, each with 8 disjoint rare LoF sites (5 carriers each = 40)
        //   plus an independent AA state (40 carriers) -> all 8 units declared with both
        //   UnitAnyLof and UnitAaState (16 candidate unit features total).
        // - Strong canonical familiar marker `rpoB@S450L` (120 carriers) + 2 null bystanders.
        // - Strong anonymous Block K column 3 (100 carriers) + 9 null Block K rows.
        // Every determinant block has 90% resistance while background isolates have 5%.
        let (n, k, n_units, per_unit) = (1_800usize, 6usize, 8usize, 8usize);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let mask = Bits::ones(n);

        let mut is_resistant = vec![false; n];
        let mut cursor = 0usize;

        // 8 causal LoF units (indices 0..320: 40 disjoint carriers per unit, 36 R / 4 S).
        let mut lof_carriers: Vec<Vec<usize>> = Vec::with_capacity(n_units * per_unit);
        let mut unit_of_site: Vec<u32> = Vec::with_capacity(n_units * per_unit);
        for u in 0..n_units {
            for s in 0..per_unit {
                let mut site = Vec::with_capacity(5);
                for j in 0..5 {
                    let idx = cursor;
                    cursor += 1;
                    site.push(idx);
                    if s * 5 + j < 36 {
                        is_resistant[idx] = true;
                    }
                }
                lof_carriers.push(site);
                unit_of_site.push(u as u32);
            }
        }

        // 8 causal AA states (indices 320..640: 40 disjoint carriers per unit, 36 R / 4 S).
        let mut dna_carriers: Vec<Vec<usize>> = Vec::with_capacity(n_units * 2);
        let mut state_of_variant: Vec<u32> = Vec::with_capacity(n_units * 2);
        for u in 0..n_units {
            for v in 0..2 {
                let mut var = Vec::with_capacity(20);
                for j in 0..20 {
                    let idx = cursor;
                    cursor += 1;
                    var.push(idx);
                    if v * 20 + j < 36 {
                        is_resistant[idx] = true;
                    }
                }
                dna_carriers.push(var);
                state_of_variant.push(u as u32);
            }
        }
        let unit_of_state: Vec<u32> = (0..n_units as u32).collect();

        // Strong familiar marker `rpoB@S450L` (indices 640..760: 120 carriers, 108 R / 12 S).
        let mut rpob_s450l = vec![0.0; n];
        for j in 0..120 {
            let idx = cursor;
            cursor += 1;
            rpob_s450l[idx] = 1.0;
            if j < 108 {
                is_resistant[idx] = true;
            }
        }

        // Strong Block K column 3 (indices 760..860: 100 carriers, 90 R / 10 S).
        let mut bk3_carriers = Vec::with_capacity(100);
        for j in 0..100 {
            let idx = cursor;
            cursor += 1;
            bk3_carriers.push(idx);
            if j < 90 {
                is_resistant[idx] = true;
            }
        }

        // Background isolates (indices 860..1800): ~5.3% resistant evenly across all 6 clusters.
        for i in cursor..n {
            if (i - cursor).is_multiple_of(19) {
                is_resistant[i] = true;
            }
        }

        let y = Bits::from_indices(n, (0..n).filter(|&i| is_resistant[i]));
        let bystander_0: Vec<f64> = (0..n).map(|i| f64::from(u8::from(i % 7 == 0))).collect();
        let bystander_1: Vec<f64> = (0..n).map(|i| f64::from(u8::from(i % 11 == 0))).collect();
        let familiar = vec![
            FamiliarFeature {
                name: "rpoB@S450L".into(),
                values: rpob_s450l,
            },
            FamiliarFeature {
                name: "bystander_0".into(),
                values: bystander_0,
            },
            FamiliarFeature {
                name: "bystander_1".into(),
                values: bystander_1,
            },
        ];

        let mut bk_rows: Vec<Vec<usize>> = Vec::with_capacity(10);
        for r in 0..10usize {
            if r == 3 {
                bk_rows.push(bk3_carriers.clone());
            } else {
                // Null rows balanced across resistant and susceptible isolates.
                let stride = 13 + r;
                bk_rows.push((0..n).filter(|i| (i + r * 3) % stride == 0).collect());
            }
        }
        let block_k = rows_of(n, &bk_rows);

        let sites = rows_of(n, &lof_carriers);
        let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
        let dna = rows_of(n, &dna_carriers);
        let aa = collapse_aa_states(&dna, &state_of_variant, &unit_of_state);
        let unit_names: Vec<String> = (0..n_units).map(|u| format!("gene_{u}")).collect();
        let bi = BurdenUnitInputs {
            sites: &sites,
            units: &units,
            aa: Some(&aa),
            unit_names: Some(&unit_names),
            unit_families: None,
        };
        let cfg = BurdenNeighborhoodConfig {
            burden: BurdenScanConfig {
                guard: HypermutatorGuard::ClusterOnly,
                max_declared: 8,
                ..BurdenScanConfig::default()
            },
            ..BurdenNeighborhoodConfig::default()
        };
        let model = BurdenNeighborhoodModel::fit(
            &cohort(&y, &clusters, &mask),
            Some(&bi),
            &familiar,
            None,
            &block_k,
            &cfg,
        )
        .unwrap();

        let scan = model.burden_scan.as_ref().expect("burden scan");
        assert_eq!(
            scan.declared_units.len(),
            8,
            "expected all 8 causal units declared, got {:?}",
            scan.declared_units
        );
        assert!(
            model
                .neighborhood
                .block_k_hits
                .iter()
                .any(|h| h.column == 3),
            "expected Block K column 3 hit, got {:?}",
            model.neighborhood.block_k_hits
        );
        assert!(
            model.features.len() <= DEFAULT_MAX_SILENCING_FEATURES,
            "feature count {} exceeded cap {DEFAULT_MAX_SILENCING_FEATURES}",
            model.features.len()
        );
        assert!(
            model
                .features
                .iter()
                .any(|f| matches!(f, ModelFeature::Familiar { name, .. } if name == "rpoB@S450L")),
            "strong familiar marker rpoB@S450L was evicted: {:?}",
            model.features
        );
        assert!(
            model
                .features
                .iter()
                .any(|f| matches!(f, ModelFeature::BlockK { column: 3, .. })),
            "Block K hit column 3 was evicted: {:?}",
            model.features
        );
        assert!(
            model.features.iter().any(|f| matches!(
                f,
                ModelFeature::UnitAnyLof { .. } | ModelFeature::UnitAaState { .. }
            )),
            "declared burden units missing from model features: {:?}",
            model.features
        );
    }

    /// `scan_units` explicitly reports `declared_cap_hit`, `total_significant_units`,
    /// and a warning when `max_declared` truncates additional significant units,
    /// and clears `declared_cap_hit` when all significant units fit under the cap.
    #[test]
    fn scan_units_reports_declared_cap_hit_and_total_significant_units() {
        // Deterministic cohort of 1,000 isolates across 5 clusters:
        // 5 strongly causal units (48 disjoint carriers each, 42 R / 6 S) and
        // 3 balanced null units (48 carriers each matching the background rate).
        let (n, k, n_units, per_unit) = (1_000usize, 5usize, 8usize, 6usize);
        let clusters: Vec<u32> = (0..n).map(|i| (i % k) as u32).collect();
        let mask = Bits::ones(n);

        let mut is_resistant = vec![false; n];
        let mut carriers: Vec<Vec<usize>> = Vec::with_capacity(n_units * per_unit);
        let mut unit_of_site: Vec<u32> = Vec::with_capacity(n_units * per_unit);
        let mut cursor = 0usize;
        for u in 0..5usize {
            for s in 0..per_unit {
                let mut site = Vec::with_capacity(8);
                for j in 0..8 {
                    let idx = cursor;
                    cursor += 1;
                    site.push(idx);
                    if s * 8 + j < 42 {
                        is_resistant[idx] = true;
                    }
                }
                carriers.push(site);
                unit_of_site.push(u as u32);
            }
        }
        // Background isolates (240..1000): ~11.1% resistant evenly across all 5 clusters
        // (gcd(5, 9) == 1).
        for i in cursor..n {
            if (i - cursor).is_multiple_of(9) {
                is_resistant[i] = true;
            }
        }
        // 3 null units drawn strictly from background isolates: 5 consecutive sites
        // of 9 isolates each (= 45 carriers, exact 1/9 resistance per site and balanced
        // across all 5 clusters), yielding zero burden and zero variance-component signal.
        for u in 5..n_units {
            let base = cursor + (u - 5) * 180;
            for s in 0..5usize {
                let mut site = Vec::with_capacity(9);
                for j in 0..9 {
                    site.push(base + s * 9 + j);
                }
                carriers.push(site);
                unit_of_site.push(u as u32);
            }
        }
        let y = Bits::from_indices(n, (0..n).filter(|&i| is_resistant[i]));
        let sites = rows_of(n, &carriers);
        let units = collapse_lof_units(&sites, &unit_of_site, n_units, &mask, 0.5);
        let c = cohort(&y, &clusters, &mask);

        let capped = scan_units(
            &c,
            &sites,
            &units,
            None,
            &BurdenScanConfig {
                guard: HypermutatorGuard::ClusterOnly,
                max_declared: 3,
                ..BurdenScanConfig::default()
            },
        );
        assert_eq!(capped.declared_units.len(), 3);
        assert!(capped.declared_cap_hit);
        assert_eq!(capped.total_significant_units, 5);
        assert!(
            capped
                .warnings
                .iter()
                .any(|w| w.contains("declared unit cap")),
            "expected cap warning, got {:?}",
            capped.warnings
        );

        let uncapped = scan_units(
            &c,
            &sites,
            &units,
            None,
            &BurdenScanConfig {
                guard: HypermutatorGuard::ClusterOnly,
                max_declared: 8,
                ..BurdenScanConfig::default()
            },
        );
        assert_eq!(uncapped.declared_units.len(), 5);
        assert!(!uncapped.declared_cap_hit);
        assert_eq!(uncapped.total_significant_units, 5);
        assert!(
            uncapped
                .warnings
                .iter()
                .all(|w| !w.contains("declared unit cap")),
            "unexpected cap warning: {:?}",
            uncapped.warnings
        );
    }

    /// `familiar_neighborhood_search` guards quasi-complete separation in
    /// saturated interaction cells (preventing wild `z = -61` hits from a
    /// single discordant double carrier) and gates Tier 2A/2B when the null
    /// IRLS fails to converge (`interaction_null_unconverged = true`).
    #[test]
    fn neighborhood_search_gates_unconverged_null_and_guards_separated_pairs() {
        // Part A: Saturated double-carrier cell (rpoB@S450L x rpoB@D435V pattern).
        let n = 600usize;
        let clusters = vec![0u32; n];
        let mask = Bits::ones(n);
        let mut a = vec![0.0; n];
        let mut b = vec![0.0; n];
        let mut y_idx = Vec::new();
        for i in 0..150 {
            a[i] = 1.0;
            y_idx.push(i);
        }
        for i in 150..300 {
            b[i] = 1.0;
            y_idx.push(i);
        }
        for i in 300..312 {
            a[i] = 1.0;
            b[i] = 1.0;
            if i < 311 {
                y_idx.push(i);
            }
        }
        for i in 312..327 {
            y_idx.push(i);
        }
        let y = Bits::from_indices(n, y_idx);
        let familiar = vec![
            FamiliarFeature {
                name: "rpoB@S450L".into(),
                values: a,
            },
            FamiliarFeature {
                name: "rpoB@D435V".into(),
                values: b,
            },
        ];
        let empty_bk = BitMatrix::with_cols(n);
        let rep_sep = familiar_neighborhood_search(
            &cohort(&y, &clusters, &mask),
            &familiar,
            &empty_bk,
            &NeighborhoodConfig::default(),
        );
        assert!(!rep_sep.interaction_null_unconverged);
        assert!(
            rep_sep.pairs.is_empty(),
            "separated saturated interaction pair must be guarded, got {:?}",
            rep_sep.pairs
        );

        // Part B: Singular/unconverged Stage 1 null IRLS flags
        // `interaction_null_unconverged` and skips Tier 2A and Tier 2B.
        let n2 = 200usize;
        let clusters2: Vec<u32> = (0..n2).map(|i| (i % 2) as u32).collect();
        let mask2 = Bits::ones(n2);
        let y2 = Bits::from_indices(n2, (0..n2).filter(|i| i % 4 < 2));
        let huge_col: Vec<f64> = (0..n2)
            .map(|i| if i % 4 < 2 { 1e10 } else { 0.0 })
            .collect();
        let alt_col: Vec<f64> = (0..n2)
            .map(|i| if i % 3 == 0 { 1.0 } else { 0.0 })
            .collect();
        let bad_familiar = vec![
            FamiliarFeature {
                name: "collinear_huge_a".into(),
                values: huge_col.clone(),
            },
            FamiliarFeature {
                name: "collinear_huge_b".into(),
                values: huge_col,
            },
            FamiliarFeature {
                name: "alt_marker".into(),
                values: alt_col,
            },
        ];
        let bk2 = rows_of(n2, &[(0..n2).filter(|i| y2.contains(*i)).collect()]);
        let rep_unconv = familiar_neighborhood_search(
            &cohort(&y2, &clusters2, &mask2),
            &bad_familiar,
            &bk2,
            &NeighborhoodConfig::default(),
        );
        assert!(rep_unconv.interaction_null_unconverged);
        assert!(rep_unconv.pairs.is_empty());
        assert!(rep_unconv.block_k_hits.is_empty());
    }

    /// `fit_hierarchical_r` cleanly converges at the zero boundary
    /// (`r_global == 0.0`, `r_global_at_boundary == true`, `converged == true`)
    /// on a zero-silencing cohort, recovers an interior positive silencing rate
    /// (`r_global_at_boundary == false`, `converged == true`), and converges
    /// rapidly on correlated multi-family cohorts where plain EM previously
    /// stalled past `max_iters`.
    #[test]
    fn hierarchical_r_converges_cleanly_at_zero_boundary_and_positive_rate() {
        let build_exact = |true_r_global: f64, n_per_pat: usize| -> (Vec<Vec<f64>>, Vec<bool>) {
            let mut rows = Vec::with_capacity(8 * n_per_pat);
            let mut y = Vec::with_capacity(8 * n_per_pat);
            let baseline = sigmoid(-3.0);
            for mask in 0..8usize {
                let x: Vec<f64> = (0..3)
                    .map(|g| f64::from(u8::from((mask >> g) & 1 == 1)))
                    .collect();
                let cnt: f64 = x.iter().sum();
                let unsil = sigmoid(-3.0 + 4.2 * cnt);
                let p = if cnt == 0.0 {
                    baseline
                } else {
                    true_r_global * baseline + (1.0 - true_r_global) * unsil
                };
                let nr = (n_per_pat as f64 * p).round() as usize;
                let ns = n_per_pat - nr;
                for _ in 0..nr {
                    rows.push(x.clone());
                    y.push(true);
                }
                for _ in 0..ns {
                    rows.push(x.clone());
                    y.push(false);
                }
            }
            (rows, y)
        };

        let cfg = SilencingConfig::default();
        let fams = [0u32, 1, 2];

        // 1. Zero-silencing cohort converges at the exact boundary r_global == 0.0.
        let (rows_zero, y_zero) = build_exact(0.0, 500);
        let m_zero = fit_hierarchical_r(&rows_zero, &y_zero, &fams, &cfg);
        assert!(m_zero.converged, "zero-silencing EM must converge");
        assert_eq!(m_zero.r_global, 0.0);
        assert!(m_zero.r_global_at_boundary);
        let rep_zero = silencing_report(&m_zero, &rows_zero, &y_zero, &cfg);
        assert!(rep_zero.r_global_at_boundary);

        // 2. True positive silencing rate (0.25) converges away from boundary.
        let (rows_pos, y_pos) = build_exact(0.25, 500);
        let m_pos = fit_hierarchical_r(&rows_pos, &y_pos, &fams, &cfg);
        assert!(m_pos.converged, "positive-silencing EM must converge");
        assert!(
            (m_pos.r_global - 0.25).abs() < 0.03,
            "expected r_global near 0.25, got {:.4}",
            m_pos.r_global
        );
        assert!(!m_pos.r_global_at_boundary);
        let rep_pos = silencing_report(&m_pos, &rows_pos, &y_pos, &cfg);
        assert!(!rep_pos.r_global_at_boundary);

        // 3. Correlated multi-family cohort with weak/mixed markers converges quickly.
        let mut rng = ChaCha8Rng::seed_from_u64(0xB260);
        let n_corr = 2_000usize;
        let corr_fams = [0u32, 0, 1, 2, 3, 3];
        let mut corr_rows = Vec::with_capacity(n_corr);
        let mut corr_y = Vec::with_capacity(n_corr);
        for _ in 0..n_corr {
            let core = rng.random_bool(0.25);
            let r0 = f64::from(u8::from(core));
            let r1 = f64::from(u8::from(
                (core && rng.random_bool(0.85)) || rng.random_bool(0.02),
            ));
            let r2 = f64::from(u8::from(
                (core && rng.random_bool(0.65)) || rng.random_bool(0.10),
            ));
            let r3 = f64::from(u8::from(
                (core && rng.random_bool(0.40)) || rng.random_bool(0.05),
            ));
            let r4 = f64::from(u8::from(rng.random_bool(0.08)));
            let r5 = f64::from(u8::from(rng.random_bool(0.05)));
            let logit = -3.6 + 4.2 * r0 + 2.2 * r1 + 0.5 * r2 - 0.6 * r4;
            corr_rows.push(vec![r0, r1, r2, r3, r4, r5]);
            corr_y.push(rng.random::<f64>() < sigmoid(logit));
        }
        let m_corr = fit_hierarchical_r(&corr_rows, &corr_y, &corr_fams, &cfg);
        assert!(
            m_corr.converged,
            "correlated multi-family silencing fit must converge (iters={})",
            m_corr.iterations
        );
        assert!(
            m_corr.iterations < 1_000,
            "SQUAREM should converge rapidly, took {} iterations",
            m_corr.iterations
        );
    }
}
