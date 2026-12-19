#!/usr/bin/env python3
"""Fold-Isolated M02 (L1 Residual Variance) + M03 (Clonal Confounding) Feature Admission Gate.

All statistics, projections, cluster variance decompositions, and keep masks
are fitted STRICTLY inside ``train_idx`` (zero outer-validation/test reads).

Components:
- :func:`compute_m02_residual_variance`: computes the fraction of candidate-block
  variance unexplained by centered linear Ridge projection onto base blocks
  (``1 - R^2``), automatically choosing primal (``p_base <= n``) or dual Gram
  (``p_base > n``) solves so giant sparse CSR/CSC matrices are NEVER densified.
- :func:`compute_m03_cluster_confounding`: computes per-feature one-way ANOVA
  cluster-explained variance ``r_j^2`` across training cluster IDs (strictly
  inside ``train_idx``) and returns both ``per_feature_r2`` and ``keep_mask``
  (``r_j^2 <= max_cluster_r2``, default ``0.85``).
- :func:`evaluate_candidate_block_gate`: combines M02 and M03 into a
  deterministic fold-isolated admission decision with full summary metrics and
  zero-ID hygiene (never emits sample or cluster identifiers).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, Optional, Sequence, Tuple, Union

import numpy as np
from scipy import linalg, sparse

GATE_SCHEMA = "grm-feature-admission-gate-v1"
MatrixLike = Union[np.ndarray, sparse.spmatrix]
_CHUNK_COLS = 512
_VAR_EPS = 1e-15
_RANK_REL_TOL = 1e-10


@dataclass(frozen=True)
class M02ResidualVarianceResult:
    """Output of :func:`compute_m02_residual_variance`."""

    residual_var_frac: float
    explained_var_frac: float
    admitted: bool
    min_residual_var: float
    ridge_alpha: float
    n_train: int
    p_base: int
    p_cand: int
    solver_mode: str
    base_numerical_rank: int
    base_effective_rank: float
    base_condition_number: float
    collinearity_flag: bool
    cand_total_ss: float
    cand_residual_ss: float
    per_feature_residual_var_frac: np.ndarray = field(repr=False)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "residual_var_frac": round(float(self.residual_var_frac), 8),
            "explained_var_frac": round(float(self.explained_var_frac), 8),
            "admitted": bool(self.admitted),
            "min_residual_var": float(self.min_residual_var),
            "ridge_alpha": float(self.ridge_alpha),
            "n_train": int(self.n_train),
            "p_base": int(self.p_base),
            "p_cand": int(self.p_cand),
            "solver_mode": self.solver_mode,
            "base_numerical_rank": int(self.base_numerical_rank),
            "base_effective_rank": round(float(self.base_effective_rank), 6),
            "base_condition_number": (
                None
                if not math.isfinite(self.base_condition_number)
                else round(float(self.base_condition_number), 6)
            ),
            "collinearity_flag": bool(self.collinearity_flag),
            "cand_total_ss": round(float(self.cand_total_ss), 8),
            "cand_residual_ss": round(float(self.cand_residual_ss), 8),
        }


@dataclass(frozen=True)
class M03ClusterConfoundingResult:
    """Output of :func:`compute_m03_cluster_confounding`."""

    per_feature_r2: np.ndarray = field(repr=False)
    keep_mask: np.ndarray = field(repr=False)
    mean_r2: float = 0.0
    max_r2: float = 0.0
    n_features: int = 0
    n_kept: int = 0
    n_dropped: int = 0
    kept_fraction: float = 0.0
    n_clusters: int = 0
    n_constant_features: int = 0
    max_cluster_r2: float = 0.85

    def to_dict(self) -> Dict[str, Any]:
        return {
            "mean_r2": round(float(self.mean_r2), 8),
            "max_r2": round(float(self.max_r2), 8),
            "n_features": int(self.n_features),
            "n_kept": int(self.n_kept),
            "n_dropped": int(self.n_dropped),
            "kept_fraction": round(float(self.kept_fraction), 8),
            "n_clusters": int(self.n_clusters),
            "n_constant_features": int(self.n_constant_features),
            "max_cluster_r2": float(self.max_cluster_r2),
        }


@dataclass(frozen=True)
class CandidateBlockGateResult:
    """Combined fold-isolated M02 + M03 candidate-block admission decision."""

    block_name: str
    admitted: bool
    m02_passed: bool
    m03_passed: bool
    m02: M02ResidualVarianceResult
    m02_raw: M02ResidualVarianceResult
    m03: M03ClusterConfoundingResult
    keep_mask: np.ndarray = field(repr=False)
    reasons: Tuple[str, ...]
    schema: str = GATE_SCHEMA

    def transform(self, X_cand_eval: MatrixLike) -> MatrixLike:
        """Apply the training-fitted M03 keep_mask to any evaluation split (zero leakage)."""
        if sparse.issparse(X_cand_eval):
            return X_cand_eval.tocsc()[:, self.keep_mask].tocsr()
        arr = np.asarray(X_cand_eval, dtype=np.float64)
        return arr[:, self.keep_mask]

    def to_dict(self) -> Dict[str, Any]:
        return {
            "schema": self.schema,
            "block_name": self.block_name,
            "admitted": bool(self.admitted),
            "m02_passed": bool(self.m02_passed),
            "m03_passed": bool(self.m03_passed),
            "m02": self.m02.to_dict(),
            "m02_raw": self.m02_raw.to_dict(),
            "m03": self.m03.to_dict(),
            "reasons": list(self.reasons),
        }


def _normalize_matrix(X: Any, name: str) -> MatrixLike:
    """Normalize a 2D array, sparse matrix, or sequence of blocks without densifying sparse inputs."""
    if isinstance(X, (list, tuple)):
        if len(X) == 0:
            raise ValueError(f"{name} block sequence must be non-empty")
        parts = [_normalize_matrix(part, name) for part in X]
        n_rows = int(parts[0].shape[0])
        for p in parts[1:]:
            if int(p.shape[0]) != n_rows:
                raise ValueError(f"{name} blocks have mismatched row counts")
        if any(sparse.issparse(p) for p in parts):
            sparse_parts = [
                p.tocsr().astype(np.float64, copy=False)
                if sparse.issparse(p)
                else sparse.csr_matrix(np.asarray(p, dtype=np.float64))
                for p in parts
            ]
            return sparse.hstack(sparse_parts, format="csr")
        return np.ascontiguousarray(np.concatenate(parts, axis=1), dtype=np.float64)

    if sparse.issparse(X):
        if X.ndim != 2:
            raise ValueError(f"{name} must be 2D, got ndim={X.ndim}")
        mat = X.astype(np.float64, copy=False)
        if mat.nnz > 0 and not np.all(np.isfinite(mat.data)):
            raise ValueError(f"{name} contains non-finite values")
        return mat

    arr = np.asarray(X, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"{name} must be 2D, got shape {arr.shape}")
    if arr.size > 0 and not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} contains non-finite values")
    return arr


def _slice_rows(X: Any, idx: np.ndarray) -> MatrixLike:
    mat = _normalize_matrix(X, "X")
    if sparse.issparse(mat):
        return mat.tocsr()[idx]
    return mat[idx]


def _col_means(X: MatrixLike) -> np.ndarray:
    n = int(X.shape[0])
    if n == 0 or X.shape[1] == 0:
        return np.zeros(int(X.shape[1]), dtype=np.float64)
    if sparse.issparse(X):
        return np.asarray(X.sum(axis=0), dtype=np.float64).ravel() / float(n)
    return np.mean(X, axis=0, dtype=np.float64)


def _col_sq_sums(X: MatrixLike) -> np.ndarray:
    if X.shape[0] == 0 or X.shape[1] == 0:
        return np.zeros(int(X.shape[1]), dtype=np.float64)
    if sparse.issparse(X):
        return np.asarray(X.multiply(X).sum(axis=0), dtype=np.float64).ravel()
    return np.einsum("ij,ij->j", X, X)


def _spectral_rank_summary(eigs: np.ndarray, ridge_alpha: float) -> Tuple[int, float, float]:
    pos = np.maximum(np.asarray(eigs, dtype=np.float64), 0.0)
    if pos.size == 0:
        return 0, 0.0, float("inf")
    max_eig = float(np.max(pos))
    if max_eig <= _VAR_EPS:
        return 0, 0.0, float("inf")
    thresh = max(max_eig * _RANK_REL_TOL, _VAR_EPS)
    nz = pos[pos > thresh]
    num_rank = int(nz.size)
    eff_rank = float(np.sum(pos / (pos + float(ridge_alpha))))
    cond = float(max_eig / float(np.min(nz))) if num_rank > 0 else float("inf")
    return num_rank, eff_rank, cond


def compute_m02_residual_variance(
    X_base_train: Union[MatrixLike, Sequence[MatrixLike]],
    X_cand_train: MatrixLike,
    ridge_alpha: float = 1.0,
    *,
    min_residual_var: float = 0.25,
) -> M02ResidualVarianceResult:
    """Compute M02 L1 candidate residual variance unexplained by Ridge projection onto base blocks.

    Operates strictly on training-fold matrices ``(X_base_train, X_cand_train)``.
    Automatically uses primal Cholesky (``p_base <= n``) or dual centered Gram
    Cholesky (``p_base > n``) with column chunking so sparse CSR/CSC inputs are
    never densified unnecessarily.
    """
    if not (math.isfinite(float(ridge_alpha)) and float(ridge_alpha) > 0.0):
        raise ValueError("ridge_alpha must be finite and > 0")
    if not (0.0 <= float(min_residual_var) <= 1.0):
        raise ValueError("min_residual_var must be in [0, 1]")

    X_base = _normalize_matrix(X_base_train, "X_base_train")
    X_cand = _normalize_matrix(X_cand_train, "X_cand_train")
    n_train = int(X_base.shape[0])
    if int(X_cand.shape[0]) != n_train:
        raise ValueError(
            f"Row count mismatch between X_base_train ({n_train}) and X_cand_train ({X_cand.shape[0]})"
        )
    p_base = int(X_base.shape[1])
    p_cand = int(X_cand.shape[1])
    alpha = float(ridge_alpha)

    if n_train <= 1 or p_cand == 0:
        return M02ResidualVarianceResult(
            residual_var_frac=0.0,
            explained_var_frac=0.0,
            admitted=False,
            min_residual_var=float(min_residual_var),
            ridge_alpha=alpha,
            n_train=n_train,
            p_base=p_base,
            p_cand=p_cand,
            solver_mode="empty",
            base_numerical_rank=0,
            base_effective_rank=0.0,
            base_condition_number=float("inf"),
            collinearity_flag=True,
            cand_total_ss=0.0,
            cand_residual_ss=0.0,
            per_feature_residual_var_frac=np.zeros(p_cand, dtype=np.float64),
        )

    # Candidate per-column centered sum of squares without densifying sparse X_cand.
    mu_cand = _col_means(X_cand)
    if sparse.issparse(X_cand):
        per_feat_sst = np.maximum(_col_sq_sums(X_cand) - float(n_train) * (mu_cand ** 2), 0.0)
    else:
        Xc_centered_tmp = X_cand - mu_cand[None, :]
        per_feat_sst = np.einsum("ij,ij->j", Xc_centered_tmp, Xc_centered_tmp)
        del Xc_centered_tmp
    total_sst = float(np.sum(per_feat_sst))

    if total_sst <= _VAR_EPS:
        return M02ResidualVarianceResult(
            residual_var_frac=0.0,
            explained_var_frac=0.0,
            admitted=False,
            min_residual_var=float(min_residual_var),
            ridge_alpha=alpha,
            n_train=n_train,
            p_base=p_base,
            p_cand=p_cand,
            solver_mode="zero_cand_var",
            base_numerical_rank=0,
            base_effective_rank=0.0,
            base_condition_number=float("inf"),
            collinearity_flag=True,
            cand_total_ss=0.0,
            cand_residual_ss=0.0,
            per_feature_residual_var_frac=np.zeros(p_cand, dtype=np.float64),
        )

    if p_base == 0:
        per_feat_res_frac = np.where(per_feat_sst > _VAR_EPS, 1.0, 0.0)
        admitted = 1.0 >= float(min_residual_var)
        return M02ResidualVarianceResult(
            residual_var_frac=1.0,
            explained_var_frac=0.0,
            admitted=admitted,
            min_residual_var=float(min_residual_var),
            ridge_alpha=alpha,
            n_train=n_train,
            p_base=0,
            p_cand=p_cand,
            solver_mode="empty_base",
            base_numerical_rank=0,
            base_effective_rank=0.0,
            base_condition_number=float("inf"),
            collinearity_flag=not admitted,
            cand_total_ss=total_sst,
            cand_residual_ss=total_sst,
            per_feature_residual_var_frac=per_feat_res_frac,
        )

    per_feat_ssr = np.zeros(p_cand, dtype=np.float64)
    X_cand_csc = X_cand.tocsc() if sparse.issparse(X_cand) else X_cand

    if p_base <= n_train:
        # Primal regime: factor (p_base x p_base) centered covariance G_B + alpha * I.
        solver_mode = "primal"
        mu_base = _col_means(X_base)
        if sparse.issparse(X_base):
            X_base_csc = X_base.tocsc()
            gram = (X_base_csc.T @ X_base_csc).toarray()
            G_B = gram - float(n_train) * np.outer(mu_base, mu_base)
            X_base_T = X_base_csc.T.tocsr()
        else:
            X_base_c = X_base - mu_base[None, :]
            G_B = X_base_c.T @ X_base_c
            X_base_T = X_base_c.T
        G_B = 0.5 * (G_B + G_B.T)
        eigs = linalg.eigvalsh(G_B)
        num_rank, eff_rank, cond = _spectral_rank_summary(eigs, alpha)

        A = G_B.copy()
        A[np.diag_indices(p_base)] += alpha
        cho = linalg.cho_factor(A, lower=True, check_finite=False)

        for j0 in range(0, p_cand, _CHUNK_COLS):
            j1 = min(j0 + _CHUNK_COLS, p_cand)
            Xc_blk = X_cand_csc[:, j0:j1]
            mu_c = mu_cand[j0:j1]
            if sparse.issparse(X_base):
                prod = X_base_T @ Xc_blk
                if sparse.issparse(prod):
                    prod = prod.toarray()
                else:
                    prod = np.asarray(prod, dtype=np.float64)
                C_bc = prod - float(n_train) * np.outer(mu_base, mu_c)
            else:
                Xc_d = Xc_blk.toarray() if sparse.issparse(Xc_blk) else Xc_blk
                C_bc = X_base_T @ (Xc_d - mu_c[None, :])
            W = linalg.cho_solve(cho, C_bc, check_finite=False)
            # Exact identity: ||X_c - X_b W||_F^2 = SST - <W, C_bc> - alpha ||W||_F^2
            sst_blk = per_feat_sst[j0:j1]
            explained = np.einsum("ij,ij->j", W, C_bc) + alpha * np.einsum("ij,ij->j", W, W)
            per_feat_ssr[j0:j1] = np.clip(sst_blk - explained, 0.0, sst_blk)
    else:
        # Dual regime: factor (n_train x n_train) centered Gram H (X_B X_B^T) H + alpha * I.
        solver_mode = "dual"
        if sparse.issparse(X_base):
            X_base_csr = X_base.tocsr()
            K_B = (X_base_csr @ X_base_csr.T).toarray()
        else:
            K_B = X_base @ X_base.T
        row_mean = np.mean(K_B, axis=1, keepdims=True)
        col_mean = np.mean(K_B, axis=0, keepdims=True)
        grand_mean = float(np.mean(K_B))
        K_B_c = K_B - row_mean - col_mean + grand_mean
        K_B_c = 0.5 * (K_B_c + K_B_c.T)
        eigs = linalg.eigvalsh(K_B_c)
        num_rank, eff_rank, cond = _spectral_rank_summary(eigs, alpha)

        A = K_B_c.copy()
        A[np.diag_indices(n_train)] += alpha
        cho = linalg.cho_factor(A, lower=True, check_finite=False)

        for j0 in range(0, p_cand, _CHUNK_COLS):
            j1 = min(j0 + _CHUNK_COLS, p_cand)
            Xc_blk = X_cand_csc[:, j0:j1]
            Xc_d = Xc_blk.toarray() if sparse.issparse(Xc_blk) else np.asarray(Xc_blk, dtype=np.float64)
            Xc_c = Xc_d - np.mean(Xc_d, axis=0, keepdims=True)
            # Residual R = alpha * (K_B_c + alpha I)^{-1} Xc_c
            R = alpha * linalg.cho_solve(cho, Xc_c, check_finite=False)
            sst_blk = per_feat_sst[j0:j1]
            per_feat_ssr[j0:j1] = np.clip(np.einsum("ij,ij->j", R, R), 0.0, sst_blk)

    total_ssr = float(np.sum(per_feat_ssr))
    res_frac = float(np.clip(total_ssr / total_sst, 0.0, 1.0))
    expl_frac = float(np.clip(1.0 - res_frac, 0.0, 1.0))
    per_feat_res_frac = np.where(
        per_feat_sst > _VAR_EPS,
        np.clip(per_feat_ssr / np.where(per_feat_sst > _VAR_EPS, per_feat_sst, 1.0), 0.0, 1.0),
        0.0,
    )
    admitted = res_frac >= float(min_residual_var)

    return M02ResidualVarianceResult(
        residual_var_frac=res_frac,
        explained_var_frac=expl_frac,
        admitted=admitted,
        min_residual_var=float(min_residual_var),
        ridge_alpha=alpha,
        n_train=n_train,
        p_base=p_base,
        p_cand=p_cand,
        solver_mode=solver_mode,
        base_numerical_rank=num_rank,
        base_effective_rank=eff_rank,
        base_condition_number=cond,
        collinearity_flag=not admitted,
        cand_total_ss=total_sst,
        cand_residual_ss=total_ssr,
        per_feature_residual_var_frac=per_feat_res_frac,
    )


def compute_m03_cluster_confounding(
    X_cand_train: MatrixLike,
    train_clusters: Union[Sequence[Any], np.ndarray],
    *,
    max_cluster_r2: float = 0.85,
) -> M03ClusterConfoundingResult:
    """Compute per-feature one-way ANOVA cluster-explained variance ``r_j^2`` on training rows.

    Strictly operates on training rows and maps cluster IDs to opaque integers
    internally so raw cluster/lineage identifiers are never leaked in outputs.
    """
    if not (0.0 <= float(max_cluster_r2) <= 1.0):
        raise ValueError("max_cluster_r2 must be in [0, 1]")

    X_cand = _normalize_matrix(X_cand_train, "X_cand_train")
    n_train, p_cand = int(X_cand.shape[0]), int(X_cand.shape[1])

    clusters_raw = list(train_clusters)
    if len(clusters_raw) != n_train:
        raise ValueError(
            f"Length mismatch between X_cand_train ({n_train}) and train_clusters ({len(clusters_raw)})"
        )

    if n_train == 0 or p_cand == 0:
        return M03ClusterConfoundingResult(
            per_feature_r2=np.zeros(p_cand, dtype=np.float64),
            keep_mask=np.zeros(p_cand, dtype=bool),
            mean_r2=0.0,
            max_r2=0.0,
            n_features=p_cand,
            n_kept=0,
            n_dropped=0,
            kept_fraction=0.0,
            n_clusters=0,
            n_constant_features=0,
            max_cluster_r2=float(max_cluster_r2),
        )

    # Map cluster IDs to opaque integer codes 0..K-1 (zero ID retention).
    cluster_to_code: Dict[Any, int] = {}
    codes = np.empty(n_train, dtype=np.int64)
    for i, c in enumerate(clusters_raw):
        code = cluster_to_code.get(c)
        if code is None:
            code = len(cluster_to_code)
            cluster_to_code[c] = code
        codes[i] = code
    n_clusters = len(cluster_to_code)

    if n_clusters <= 1 or n_train <= 1:
        r2 = np.zeros(p_cand, dtype=np.float64)
        keep = np.ones(p_cand, dtype=bool)
        return M03ClusterConfoundingResult(
            per_feature_r2=r2,
            keep_mask=keep,
            mean_r2=0.0,
            max_r2=0.0,
            n_features=p_cand,
            n_kept=p_cand,
            n_dropped=0,
            kept_fraction=1.0,
            n_clusters=n_clusters,
            n_constant_features=0,
            max_cluster_r2=float(max_cluster_r2),
        )

    counts = np.bincount(codes, minlength=n_clusters).astype(np.float64)
    inv_counts = 1.0 / np.maximum(counts, 1.0)
    C = sparse.csr_matrix(
        (np.ones(n_train, dtype=np.float64), (codes, np.arange(n_train, dtype=np.int64))),
        shape=(n_clusters, n_train),
    )

    if sparse.issparse(X_cand):
        X_csr = X_cand.tocsr()
        total_sums = np.asarray(X_csr.sum(axis=0), dtype=np.float64).ravel()
        total_sq = np.asarray(X_csr.multiply(X_csr).sum(axis=0), dtype=np.float64).ravel()
        mean_sq_term = (total_sums ** 2) / float(n_train)
        sst = np.maximum(total_sq - mean_sq_term, 0.0)

        cluster_sums = C @ X_csr  # sparse (K, p_cand)
        inv_diag = sparse.diags(inv_counts)
        ssb_raw = np.asarray(
            (inv_diag @ cluster_sums.multiply(cluster_sums)).sum(axis=0),
            dtype=np.float64,
        ).ravel()
        ssb = np.maximum(ssb_raw - mean_sq_term, 0.0)
    else:
        # Center dense array first for full floating-point stability even with large offsets.
        X_centered = X_cand - np.mean(X_cand, axis=0, keepdims=True)
        sst = np.einsum("ij,ij->j", X_centered, X_centered)
        cluster_sums_c = C @ X_centered  # dense (K, p_cand)
        ssb = np.sum((cluster_sums_c ** 2) * inv_counts[:, None], axis=0)

    non_const = sst > _VAR_EPS
    r2 = np.zeros(p_cand, dtype=np.float64)
    r2[non_const] = np.clip(ssb[non_const] / sst[non_const], 0.0, 1.0)
    keep_mask = r2 <= float(max_cluster_r2)

    n_kept = int(np.sum(keep_mask))
    n_dropped = p_cand - n_kept
    n_const = int(np.sum(~non_const))

    return M03ClusterConfoundingResult(
        per_feature_r2=r2,
        keep_mask=keep_mask,
        mean_r2=float(np.mean(r2)),
        max_r2=float(np.max(r2)),
        n_features=p_cand,
        n_kept=n_kept,
        n_dropped=n_dropped,
        kept_fraction=float(n_kept) / float(p_cand),
        n_clusters=n_clusters,
        n_constant_features=n_const,
        max_cluster_r2=float(max_cluster_r2),
    )


def evaluate_candidate_block_gate(
    X_base: Union[MatrixLike, Sequence[MatrixLike]],
    X_cand: MatrixLike,
    clusters: Union[Sequence[Any], np.ndarray],
    *,
    train_idx: Optional[Union[np.ndarray, Sequence[int]]] = None,
    ridge_alpha: float = 1.0,
    min_residual_var: float = 0.25,
    max_cluster_r2: float = 0.85,
    min_kept_features: int = 1,
    min_kept_fraction: float = 0.0,
    recompute_m02_after_m03: bool = True,
    block_name: str = "candidate",
) -> CandidateBlockGateResult:
    """Evaluate a candidate feature block through fold-isolated M03 + M02 admission gates.

    When ``train_idx`` is provided, all inputs are sliced strictly to ``train_idx``
    before computing any statistic, guaranteeing exact outer-fold invariance.
    """
    if min_kept_features < 0:
        raise ValueError("min_kept_features must be >= 0")
    if not (0.0 <= float(min_kept_fraction) <= 1.0):
        raise ValueError("min_kept_fraction must be in [0, 1]")

    if train_idx is not None:
        idx = np.asarray(train_idx)
        if idx.dtype == np.bool_:
            idx = np.flatnonzero(idx)
        else:
            idx = idx.astype(np.int64, copy=False)
        X_base_tr = _slice_rows(X_base, idx)
        X_cand_tr = _slice_rows(X_cand, idx)
        clusters_tr = [clusters[int(i)] for i in idx]
    else:
        X_base_tr = _normalize_matrix(X_base, "X_base")
        X_cand_tr = _normalize_matrix(X_cand, "X_cand")
        clusters_tr = list(clusters)

    m03 = compute_m03_cluster_confounding(
        X_cand_tr,
        clusters_tr,
        max_cluster_r2=max_cluster_r2,
    )
    m02_raw = compute_m02_residual_variance(
        X_base_tr,
        X_cand_tr,
        ridge_alpha=ridge_alpha,
        min_residual_var=min_residual_var,
    )

    if recompute_m02_after_m03:
        if m03.n_kept == m03.n_features:
            m02_eff = m02_raw
        elif m03.n_kept == 0:
            X_cand_kept = (
                sparse.csr_matrix((X_cand_tr.shape[0], 0), dtype=np.float64)
                if sparse.issparse(X_cand_tr)
                else np.zeros((X_cand_tr.shape[0], 0), dtype=np.float64)
            )
            m02_eff = compute_m02_residual_variance(
                X_base_tr,
                X_cand_kept,
                ridge_alpha=ridge_alpha,
                min_residual_var=min_residual_var,
            )
        else:
            X_cand_kept = (
                X_cand_tr.tocsc()[:, m03.keep_mask].tocsr()
                if sparse.issparse(X_cand_tr)
                else X_cand_tr[:, m03.keep_mask]
            )
            m02_eff = compute_m02_residual_variance(
                X_base_tr,
                X_cand_kept,
                ridge_alpha=ridge_alpha,
                min_residual_var=min_residual_var,
            )
    else:
        m02_eff = m02_raw

    m03_passed = (m03.n_kept >= int(min_kept_features)) and (
        m03.kept_fraction >= float(min_kept_fraction)
    )
    m02_passed = bool(m02_eff.admitted)
    admitted = bool(m02_passed and m03_passed)

    reasons = []
    if not m03_passed:
        reasons.append(
            f"M03_cluster_confounding_rejected(n_kept={m03.n_kept}, kept_frac={m03.kept_fraction:.4f})"
        )
    if not m02_passed:
        reasons.append(
            f"M02_residual_variance_rejected(res_var_frac={m02_eff.residual_var_frac:.4f} < {min_residual_var:.4f})"
        )
    if admitted:
        reasons.append("admitted")

    return CandidateBlockGateResult(
        block_name=str(block_name),
        admitted=admitted,
        m02_passed=m02_passed,
        m03_passed=m03_passed,
        m02=m02_eff,
        m02_raw=m02_raw,
        m03=m03,
        keep_mask=m03.keep_mask.copy(),
        reasons=tuple(reasons),
    )
