"""Wave 7C/8C 4-Gate Chromosomal SNP-GRM Calibration & Convergence Sieve.

Implements a fast, self-contained (stdlib + numpy) spectral-domain FaST-LMM
residual sieve using a low-rank non-target chromosomal SNP-GRM (`K = min(250, n-1, p)`)
and the four sequential Wave 7C/8C discovery & calibration gates:

- Gate 1: Global LMM BH-FDR (`q <= fdr_alpha`) and effect-direction/floor check.
- Gate 2: Multi-clade phylogenetic convergence (`>= min_clades` polymorphic clades
  with majority positive contrasts and exact one-sided binomial sign p <= clade_alpha).
- Gate 3: Independent study consistency (`>= min_studies` polymorphic studies
  supporting the same effect direction).
- Gate 4: Within-clade permutation null calibration (`emp_fdr <= max_emp_fdr`)
  and optional neutral negative-control panel check (`0` FPs on calibrated null).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

SIEVE_SCHEMA = "grm-reg7c-snp-grm-sieve-1"
CHI2_1_MEDIAN = 0.454936423119572


def _chi2_1_sf(x: np.ndarray) -> np.ndarray:
    """Survival function P(Chi2_1 >= x) = erfc(sqrt(max(x, 0) / 2)) using math.erfc."""
    arr = np.asarray(x, dtype=np.float64)
    flat = arr.ravel()
    out = np.empty_like(flat)
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for idx, val in enumerate(flat):
        if not math.isfinite(val) or val <= 0.0:
            out[idx] = 1.0
        else:
            out[idx] = math.erfc(math.sqrt(val) * inv_sqrt2)
    return out.reshape(arr.shape)


def _exact_binomial_ge(k: int, n: int, p: float = 0.5) -> float:
    """Exact one-sided binomial tail P(X >= k | n, p)."""
    if n <= 0 or k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p == 0.5:
        total = sum(math.comb(n, r) for r in range(k, n + 1))
        return float(total) / float(1 << n)
    return float(sum(math.comb(n, r) * (p ** r) * ((1.0 - p) ** (n - r)) for r in range(k, n + 1)))


def bh_fdr(p_values: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg adjusted q-values preserving input order."""
    p = np.asarray(p_values, dtype=np.float64)
    m = p.size
    if m == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    q_sorted = np.empty(m, dtype=np.float64)
    running = 1.0
    for i in range(m - 1, -1, -1):
        val = ranked[i] * float(m) / float(i + 1)
        if val < running:
            running = val
        q_sorted[i] = min(1.0, max(0.0, running))
    q = np.empty(m, dtype=np.float64)
    q[order] = q_sorted
    return q


def genomic_inflation_lambda(stats: Sequence[float]) -> float:
    """Median chi-square(1) genomic inflation factor lambda_GC."""
    arr = np.asarray(stats, dtype=np.float64)
    finite = arr[np.isfinite(arr) & (arr >= 0.0)]
    if finite.size == 0:
        return float("nan")
    return float(np.median(finite) / CHI2_1_MEDIAN)


def build_low_rank_snp_grm(
    G_background: np.ndarray,
    *,
    max_rank: int = 250,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build low-rank spectral representation (U, s2) of a chromosomal SNP-GRM.

    Drops constant columns, standardizes each polymorphic SNP to mean 0 / unit
    variance, computes truncated SVD (`rank <= min(max_rank, n - 1, p)`), and
    normalizes `s2` so `trace(K) / n == 1.0`.
    """
    G = np.asarray(G_background, dtype=np.float64)
    if G.ndim != 2 or G.shape[0] < 3:
        raise ValueError("G_background must be a 2D array with at least 3 rows")
    n, _ = G.shape
    means = G.mean(axis=0)
    stds = G.std(axis=0)
    poly = stds > 1e-12
    if not np.any(poly):
        return np.zeros((n, 0), dtype=np.float64), np.zeros(0, dtype=np.float64)

    Z = (G[:, poly] - means[poly]) / stds[poly]
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    rank = min(int(max_rank), n - 1, s.size)
    U = U[:, :rank]
    s2 = (s[:rank] ** 2)
    # Drop numerically zero singular components.
    keep = s2 > 1e-12
    U = U[:, keep]
    s2 = s2[keep]
    if s2.size == 0:
        return np.zeros((n, 0), dtype=np.float64), np.zeros(0, dtype=np.float64)
    # Scale so mean diagonal tr(K)/n == 1.0 for direct h^2 interpretation.
    scale = float(s2.sum()) / float(n)
    s2 = s2 / scale
    return U, s2


@dataclass(frozen=True)
class LmmNullFit:
    """Spectral-domain FaST-LMM REML null model fit."""

    delta: float
    h2: float
    sigma_g2: float
    sigma_e2: float
    reml_ll: float


def _prepare_covariates(n: int, covariates: Optional[np.ndarray]) -> np.ndarray:
    intercept = np.ones((n, 1), dtype=np.float64)
    if covariates is None:
        return intercept
    C = np.asarray(covariates, dtype=np.float64)
    if C.ndim == 1:
        C = C[:, None]
    if C.shape[0] != n:
        raise ValueError(f"covariates row count {C.shape[0]} != n={n}")
    if C.shape[1] == 0:
        return intercept
    return np.hstack([intercept, C])


def fit_lmm_reml(
    y: np.ndarray,
    U: np.ndarray,
    s2: np.ndarray,
    *,
    covariates: Optional[np.ndarray] = None,
    log_delta_bounds: Tuple[float, float] = (-6.0, 6.0),
) -> LmmNullFit:
    """Fit exact low-rank spectral-domain REML for `y = X b + u + e`."""
    yv = np.asarray(y, dtype=np.float64).ravel()
    n = yv.size
    X = _prepare_covariates(n, covariates)
    c = X.shape[1]

    # Orthogonalize covariates for stable REML.
    Qx, _ = np.linalg.qr(X, mode="reduced")
    # Spectral transform: component in span(U) plus residual perpendicular to U.
    Ut_y = U.T @ yv if s2.size > 0 else np.zeros(0, dtype=np.float64)
    Ut_X = U.T @ Qx if s2.size > 0 else np.zeros((0, c), dtype=np.float64)
    y_perp = yv - (U @ Ut_y) if s2.size > 0 else yv.copy()
    X_perp = Qx - (U @ Ut_X) if s2.size > 0 else Qx.copy()
    y_perp_norm2 = float(y_perp @ y_perp)
    XtX_perp = X_perp.T @ X_perp
    Xty_perp = X_perp.T @ y_perp

    df = max(1, n - c)
    n_perp = n - s2.size

    def neg_reml_ll(log_d: float) -> Tuple[float, float]:
        delta = math.exp(log_d)
        inv_d = 1.0 / delta
        w = 1.0 / (s2 + delta)
        # X^T V^{-1} X and X^T V^{-1} y where V = U diag(s2) U^T + delta I
        XtViX = (Ut_X.T * w) @ Ut_X + inv_d * XtX_perp
        XtViy = (Ut_X.T * w) @ Ut_y + inv_d * Xty_perp
        # Ridge tiny jitter only if collinear covariates appear.
        XtViX_reg = XtViX + 1e-12 * np.eye(c)
        beta = np.linalg.solve(XtViX_reg, XtViy)
        r_u = Ut_y - Ut_X @ beta
        r_p = y_perp - X_perp @ beta
        quad = float(np.sum((r_u ** 2) * w) + inv_d * float(r_p @ r_p))
        sigma_g2 = max(quad / float(df), 1e-12)
        sign_det, logdet_xvx = np.linalg.slogdet(XtViX_reg)
        if sign_det <= 0:
            return float("inf"), sigma_g2
        logdet_V = float(np.sum(np.log(s2 + delta)) + n_perp * math.log(delta))
        nll = 0.5 * (logdet_V + logdet_xvx + float(df) * (math.log(2.0 * math.pi * sigma_g2) + 1.0))
        return nll, sigma_g2

    # Coarse grid search followed by golden-section refinement.
    grid = np.linspace(log_delta_bounds[0], log_delta_bounds[1], 49)
    vals = [neg_reml_ll(float(ld))[0] for ld in grid]
    best_idx = int(np.argmin(vals))
    lo = float(grid[max(0, best_idx - 1)])
    hi = float(grid[min(grid.size - 1, best_idx + 1)])

    phi = (math.sqrt(5.0) - 1.0) * 0.5
    c_pt = hi - phi * (hi - lo)
    d_pt = lo + phi * (hi - lo)
    fc = neg_reml_ll(c_pt)[0]
    fd = neg_reml_ll(d_pt)[0]
    for _ in range(32):
        if fc < fd:
            hi = d_pt
            d_pt = c_pt
            fd = fc
            c_pt = hi - phi * (hi - lo)
            fc = neg_reml_ll(c_pt)[0]
        else:
            lo = c_pt
            c_pt = d_pt
            fc = fd
            d_pt = lo + phi * (hi - lo)
            fd = neg_reml_ll(d_pt)[0]

    best_ld = 0.5 * (lo + hi)
    best_nll, sigma_g2 = neg_reml_ll(best_ld)
    delta = math.exp(best_ld)
    sigma_e2 = sigma_g2 * delta
    h2 = 1.0 / (1.0 + delta)
    return LmmNullFit(
        delta=delta,
        h2=h2,
        sigma_g2=sigma_g2,
        sigma_e2=sigma_e2,
        reml_ll=-best_nll,
    )


def lmm_scan(
    X_cand: np.ndarray,
    y: np.ndarray,
    U: np.ndarray,
    s2: np.ndarray,
    delta: float,
    *,
    covariates: Optional[np.ndarray] = None,
) -> Dict[str, np.ndarray]:
    """Vectorized exact spectral-domain GLS Wald chi2(1) scan over candidate columns."""
    G = np.asarray(X_cand, dtype=np.float64)
    yv = np.asarray(y, dtype=np.float64).ravel()
    n, p = G.shape
    X = _prepare_covariates(n, covariates)
    Qx, _ = np.linalg.qr(X, mode="reduced")
    c = Qx.shape[1]

    # Whiten by V^{-1/2} = U diag(1/sqrt(s2 + delta) - 1/sqrt(delta)) U^T + (1/sqrt(delta)) I
    inv_sqrt_d = 1.0 / math.sqrt(delta)
    if s2.size > 0:
        coeff = (1.0 / np.sqrt(s2 + delta)) - inv_sqrt_d

        def whiten(M: np.ndarray) -> np.ndarray:
            return inv_sqrt_d * M + U @ (coeff[:, None] * (U.T @ M))

        Xw = whiten(Qx)
        yw = (inv_sqrt_d * yv) + U @ (coeff * (U.T @ yv))
        Gw = whiten(G)
    else:
        Xw = inv_sqrt_d * Qx
        yw = inv_sqrt_d * yv
        Gw = inv_sqrt_d * G

    # Project out whitened covariates Xw using QR.
    Q_xw, _ = np.linalg.qr(Xw, mode="reduced")
    yr = yw - Q_xw @ (Q_xw.T @ yw)
    Gr = Gw - Q_xw @ (Q_xw.T @ Gw)

    yy = float(yr @ yr)
    gg = np.sum(Gr * Gr, axis=0)
    gy = Gr.T @ yr

    beta = np.zeros(p, dtype=np.float64)
    se = np.full(p, np.nan, dtype=np.float64)
    stat = np.zeros(p, dtype=np.float64)
    df_resid = max(1, n - c - 1)

    valid = gg > 1e-12
    beta[valid] = gy[valid] / gg[valid]
    rss = np.maximum(yy - (gy[valid] ** 2) / gg[valid], 1e-12)
    sigma2_hat = rss / float(df_resid)
    se[valid] = np.sqrt(sigma2_hat / gg[valid])
    stat[valid] = (beta[valid] ** 2) / np.maximum(sigma2_hat / gg[valid], 1e-18)
    p_values = _chi2_1_sf(stat)
    q_values = bh_fdr(p_values)
    return {
        "beta": beta,
        "se": se,
        "stat": stat,
        "p_value": p_values,
        "q_value": q_values,
    }


def _group_convergence(
    x_col: np.ndarray,
    resid: np.ndarray,
    groups: np.ndarray,
    *,
    positive_direction: bool = True,
) -> Tuple[int, int, float]:
    """Count polymorphic groups and groups matching expected effect direction."""
    n_poly = 0
    n_agree = 0
    for grp in np.unique(groups):
        idx = groups == grp
        vals = x_col[idx]
        c_mask = vals > 0.5
        n_c = int(c_mask.sum())
        n_nc = int(idx.sum()) - n_c
        if n_c == 0 or n_nc == 0:
            continue
        n_poly += 1
        diff = float(resid[idx][c_mask].mean() - resid[idx][~c_mask].mean())
        if (positive_direction and diff > 0.0) or ((not positive_direction) and diff < 0.0):
            n_agree += 1
    p_sign = _exact_binomial_ge(n_agree, n_poly, 0.5) if n_poly > 0 else 1.0
    return n_agree, n_poly, p_sign


def _within_clade_permute(y: np.ndarray, clades: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Permute phenotype vector strictly within each phylogenetic clade."""
    out = y.copy()
    for c in np.unique(clades):
        idx = np.flatnonzero(clades == c)
        if idx.size > 1:
            out[idx] = out[rng.permutation(idx)]
    return out


@dataclass(frozen=True)
class FourGateConfig:
    """Thresholds for the 4-gate chromosomal SNP-GRM residual sieve."""

    fdr_alpha: float = 0.05
    min_beta: float = 0.25
    min_clades: int = 3
    clade_sign_alpha: float = 0.05
    min_studies: int = 2
    min_study_agree_frac: float = 0.66
    n_permutations: int = 40
    max_emp_fdr: float = 0.05
    max_grm_rank: int = 250
    seed: int = 20261217


@dataclass
class FourGateResult:
    """Zero-ID aggregate output of `run_four_gate_sieve`."""

    schema: str = SIEVE_SCHEMA
    n_samples: int = 0
    n_candidates: int = 0
    h2: float = 0.0
    delta: float = 0.0
    lambda_gc: float = 0.0
    neg_ctrl_lambda_gc: Optional[float] = None
    neg_ctrl_gate123_fps: int = 0
    gate1_hits: List[int] = field(default_factory=list)
    gate12_hits: List[int] = field(default_factory=list)
    gate123_hits: List[int] = field(default_factory=list)
    gate1234_hits: List[int] = field(default_factory=list)
    perm_mean_fps: float = 0.0
    emp_fdr: Optional[float] = None
    gate4_passed: bool = True
    feature_stats: List[Dict[str, float]] = field(default_factory=list)


def _evaluate_gates_123(
    X_cand: np.ndarray,
    y: np.ndarray,
    clades: np.ndarray,
    studies: np.ndarray,
    U: np.ndarray,
    s2: np.ndarray,
    delta: float,
    covariates: Optional[np.ndarray],
    cfg: FourGateConfig,
) -> Tuple[Dict[str, np.ndarray], List[int], List[int], List[int], List[Dict[str, float]]]:
    scan = lmm_scan(X_cand, y, U, s2, delta, covariates=covariates)
    # Covariate-residualized y for within-clade and within-study non-parametric convergence.
    X_cov = _prepare_covariates(y.size, covariates)
    Qx, _ = np.linalg.qr(X_cov, mode="reduced")
    y_res = y - Qx @ (Qx.T @ y)

    g1: List[int] = []
    g12: List[int] = []
    g123: List[int] = []
    rows: List[Dict[str, float]] = []

    for j in range(X_cand.shape[1]):
        beta_j = float(scan["beta"][j])
        q_j = float(scan["q_value"][j])
        p_j = float(scan["p_value"][j])
        stat_j = float(scan["stat"][j])

        pass_g1 = (q_j <= cfg.fdr_alpha) and (beta_j >= cfg.min_beta)
        c_agree, c_poly, c_p = _group_convergence(X_cand[:, j], y_res, clades, positive_direction=True)
        pass_g2 = pass_g1 and (c_poly >= cfg.min_clades) and (c_p <= cfg.clade_sign_alpha)
        s_agree, s_poly, _ = _group_convergence(X_cand[:, j], y_res, studies, positive_direction=True)
        pass_g3 = (
            pass_g2
            and (s_poly >= cfg.min_studies)
            and (float(s_agree) / float(max(s_poly, 1)) >= cfg.min_study_agree_frac)
        )

        if pass_g1:
            g1.append(j)
        if pass_g2:
            g12.append(j)
        if pass_g3:
            g123.append(j)

        rows.append(
            {
                "index": float(j),
                "beta": beta_j,
                "stat": stat_j,
                "p_value": p_j,
                "q_value": q_j,
                "clades_agree": float(c_agree),
                "clades_poly": float(c_poly),
                "clade_sign_p": c_p,
                "studies_agree": float(s_agree),
                "studies_poly": float(s_poly),
                "pass_g1": float(int(pass_g1)),
                "pass_g2": float(int(pass_g2)),
                "pass_g3": float(int(pass_g3)),
            }
        )
    return scan, g1, g12, g123, rows


def run_four_gate_sieve(
    X_cand: np.ndarray,
    y: np.ndarray,
    clades: np.ndarray,
    studies: np.ndarray,
    G_background: np.ndarray,
    *,
    covariates: Optional[np.ndarray] = None,
    X_neg_ctrl: Optional[np.ndarray] = None,
    config: Optional[FourGateConfig] = None,
) -> FourGateResult:
    """Run the complete 4-gate chromosomal SNP-GRM residual calibration sieve."""
    cfg = config if config is not None else FourGateConfig()
    X_arr = np.asarray(X_cand, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64).ravel()
    cl_arr = np.asarray(clades)
    st_arr = np.asarray(studies)

    if X_arr.ndim != 2 or X_arr.shape[0] != y_arr.size:
        raise ValueError("X_cand and y row counts must match")
    if cl_arr.size != y_arr.size or st_arr.size != y_arr.size:
        raise ValueError("clades and studies lengths must match y")

    U, s2 = build_low_rank_snp_grm(G_background, max_rank=cfg.max_grm_rank)
    null_fit = fit_lmm_reml(y_arr, U, s2, covariates=covariates)

    scan, g1, g12, g123, rows = _evaluate_gates_123(
        X_arr, y_arr, cl_arr, st_arr, U, s2, null_fit.delta, covariates, cfg
    )
    lam_gc = genomic_inflation_lambda(scan["stat"])

    # Optional neutral synonymous / housekeeping negative-control panel calibration check.
    neg_lam: Optional[float] = None
    neg_fps = 0
    if X_neg_ctrl is not None and np.asarray(X_neg_ctrl).shape[1] > 0:
        X_nc = np.asarray(X_neg_ctrl, dtype=np.float64)
        nc_scan, _, _, nc_g123, _ = _evaluate_gates_123(
            X_nc, y_arr, cl_arr, st_arr, U, s2, null_fit.delta, covariates, cfg
        )
        neg_lam = genomic_inflation_lambda(nc_scan["stat"])
        neg_fps = len(nc_g123)

    # Gate 4: deterministic within-clade permutation null calibration.
    rng = np.random.default_rng(cfg.seed)
    perm_fp_total = 0
    n_perm = max(0, int(cfg.n_permutations))
    for _ in range(n_perm):
        y_perm = _within_clade_permute(y_arr, cl_arr, rng)
        _, _, _, perm_g123, _ = _evaluate_gates_123(
            X_arr, y_perm, cl_arr, st_arr, U, s2, null_fit.delta, covariates, cfg
        )
        perm_fp_total += len(perm_g123)

    perm_mean = float(perm_fp_total) / float(n_perm) if n_perm > 0 else 0.0
    if len(g123) == 0:
        emp_fdr: Optional[float] = None
        gate4_ok = neg_fps == 0
    else:
        emp_fdr = min(1.0, perm_mean / float(len(g123)))
        gate4_ok = (emp_fdr <= cfg.max_emp_fdr) and (neg_fps == 0)

    g1234 = list(g123) if gate4_ok else []
    return FourGateResult(
        n_samples=int(y_arr.size),
        n_candidates=int(X_arr.shape[1]),
        h2=null_fit.h2,
        delta=null_fit.delta,
        lambda_gc=lam_gc,
        neg_ctrl_lambda_gc=neg_lam,
        neg_ctrl_gate123_fps=neg_fps,
        gate1_hits=g1,
        gate12_hits=g12,
        gate123_hits=g123,
        gate1234_hits=g1234,
        perm_mean_fps=perm_mean,
        emp_fdr=emp_fdr,
        gate4_passed=gate4_ok,
        feature_stats=rows,
    )
