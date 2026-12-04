"""
Batched cross-trait LD-score-regression genetic correlation for the UKB-PPP database.

One external trait is correlated against every protein. Because every protein's z-score is
defined on the SAME shared SNP set (see protein_ldsc_context), we process K proteins at once and
run the three regressions each genetic correlation needs:

    rg = gcov(trait, protein) / sqrt(h2_trait * h2_protein)

Following the GenomicSEM convention (see genomic_sem_ldsc.run_ldsc), each DIAGONAL heritability
is estimated on that trait's own kept SNP set, and only the OFF-DIAGONAL covariance on the
pair's intersection. So h2_trait -- its point estimate, its per-block leave-one-out delete
values, and n_bar -- depends only on the trait and is computed exactly ONCE
(estimate_trait_context) and reused for every protein. Only h2_protein and gcov are per-protein.

Per-protein exclusions (missing variants, the chi-square filter, and cis variants) are encoded
as ZERO regression weights over the shared row set rather than by dropping rows, so all proteins
keep the same contiguous jackknife blocks -- exactly as in batched_ldsc_h2.

Weighting (the easy bug): the univariate h2 weight is omega = het * oc (the PRODUCT), because
estimate_h2 multiplies BOTH design and response by sqrt(het * oc). The covariance weight is
omega_cov = oc * (sqrt(het_trait) + sqrt(het_protein))^2, from estimate_cov's
weights_cov = (initial_w_trait + initial_w_protein) with initial_w = sqrt(het * oc); the
sum-to-1 normalization is a common scalar that cancels in the 2x2 slope solve. The heteroskedasticity
aggregate-h2 that shapes het is computed over the SAME set the regression runs on: own kept set
for a diagonal h2, the pair intersection for the covariance.

The rg standard error is a delete-block jackknife on the ratio: leave-one-block-out slopes for
gcov and h2_protein are combined with the once-computed h2_trait deletes at the same block index
to form per-block rg values, and rg_se is their jackknife spread. This is the classic ldsc rg SE.
The same leave-one-block-out solves also yield intercept deletes, so the h2/gcov intercepts and
the h2/gcov slopes all get delete-block jackknife standard errors.

paired_rg is the symmetric variant for comparing two studies: column j of study a is paired with
column j of study b, so both sides are (S, K) and both heritabilities are per column. Each side's
h2 goes through the same _batched_side_h2 as the protein side of batched_rg.

Dimensions: S = SNPs in the shared set, K = columns (proteins, or assay pairs for paired_rg),
B = jackknife blocks (n_blocks).
"""

from __future__ import annotations

import numpy as np
from attrs import fields as attrs_fields
from attrs import frozen
from scipy.stats import norm

from mecfs_bio.build_system.task.batched_protein_ldsc.batched_ldsc_h2 import (
    _CHI2_1DF_MEDIAN,
    DEFAULT_N_BLOCKS,
)
from mecfs_bio.build_system.task.r_tasks.genomic_sem.genomic_sem_ldsc import (
    block_bounds,
    estimate_cov,
    estimate_h2,
)

_CHISQ_FILTER_FLOOR = 80.0
_CHISQ_FILTER_N_COEF = 0.001


def _chisq_threshold(n: np.ndarray | float) -> np.ndarray:
    """Per-trait chi-square filter max(0.001 * N, 80), matching GenomicSEM. Returns an array
    for array input (subscriptable per protein) and a 0-d array for scalar input."""
    return np.asarray(
        np.maximum(
            _CHISQ_FILTER_N_COEF * np.asarray(n, dtype=float), _CHISQ_FILTER_FLOOR
        )
    )


def _solve(sums: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r"""Solve the 2x2 weighted normal equations for design [ld, 1] from the packed block sums
       (a, b, d, e, f) = (sum w*ld^2, sum w*ld, sum w, sum w*ld*y, sum w*y). Returns (slope,
       intercept), broadcasting over any leading axes.

       NOTES:

       This solves the 2x2 weighted normal equations.
       We have:

       The weighted normal equations are

       A^TWy = A^TWAb

       In our case:

       A = [L  1] \in \R^{nx2}
       A^TWY = [L^T]   W   y
               [1^T]
             = [L^TWy]
               [1^TWy]

             =:[e]     \in R^2
               [f]


       A^TWA  =  [L^T] W   [ L  1]
                 [1^T]
              =  [ L^TWL     L^TW1]
                [ 1^TWL     1^Twq]
              =: [a   b]    \in R^{2x2}
                 [c   d]



        (A^TWA)^{-1} = 1/(ad-b^2)    [d    -b]
                                     [-b    a]


        (A^TWA)^{-1}A^TWY = 1/(ad-b^2)  [de-bf]
                                        [af-be]

    Which is the solution of the normal equations
    """
    a, b, d, e, f = (sums[..., j] for j in range(5))
    det = a * d - b * b
    slope = (d * e - b * f) / det
    intercept = (a * f - b * e) / det
    return slope, intercept


@frozen(slots=True)
class BlockedWlsResult:
    """Full-data and leave-one-block-out fits of a blocked WLS over K columns. slope and
    intercept are (K,); slope_delete and intercept_delete are (n_blocks, K), where row i is the
    fit with block i left out."""

    slope: np.ndarray
    intercept: np.ndarray
    slope_delete: np.ndarray
    intercept_delete: np.ndarray

    def __attrs_post_init__(self) -> None:
        k = self.slope.shape[0]
        assert self.slope.ndim == 1 and self.intercept.shape == (k,)
        assert self.slope_delete.ndim == 2 and self.slope_delete.shape[1] == k
        assert self.intercept_delete.shape == self.slope_delete.shape


def _delete_jackknife_se(delete: np.ndarray) -> np.ndarray:
    """Delete-block jackknife standard error over axis 0 of the (n_blocks, ...) leave-one-out
    estimates d: sqrt((B - 1) / B * sum_i (d_i - mean(d))^2), with B = n_blocks. This equals the
    pseudo-value form sqrt(var(pseudo, ddof=1) / B) used by ldsc."""
    n_blocks = delete.shape[0]
    delete_mean = delete.mean(0)
    return np.asarray(
        np.sqrt(
            (n_blocks - 1) / n_blocks * ((delete - delete_mean[None, ...]) ** 2).sum(0)
        )
    )


def _blocked_wls(
    *, w: np.ndarray, y: np.ndarray, ld: np.ndarray, n_blocks: int
) -> BlockedWlsResult:
    """Weighted LD-score regression of y on [ld, 1] with a contiguous block jackknife, for a
    stack of K columns sharing the row set. w, y are (S, K); ld is (S,)."""
    s, k = w.shape
    ld_col = ld[:, None]
    ld2 = (ld * ld)[:, None]
    blk = np.empty((n_blocks, k, 5))
    for i, (lo, hi) in enumerate(block_bounds(s, n_blocks)):
        wb = w[lo:hi]
        yb = y[lo:hi]
        blk[i, :, 0] = (wb * ld2[lo:hi]).sum(0)
        blk[i, :, 1] = (wb * ld_col[lo:hi]).sum(0)
        blk[i, :, 2] = wb.sum(0)
        blk[i, :, 3] = (wb * ld_col[lo:hi] * yb).sum(0)
        blk[i, :, 4] = (wb * yb).sum(0)
    tot = blk.sum(0)
    slope_full, intercept_full = _solve(tot)
    slope_delete, intercept_delete = _solve(tot[None, :, :] - blk)
    return BlockedWlsResult(
        slope=slope_full,
        intercept=intercept_full,
        slope_delete=slope_delete,
        intercept_delete=intercept_delete,
    )


def _aggregate_h2(
    chi: np.ndarray, ld: np.ndarray, n: np.ndarray, keep: np.ndarray, m: float
) -> np.ndarray:
    """Aggregate-h2 per column over the kept SNPs (GenomicSEM tot.agg), clamped to [0, 1]. chi,
    n, keep are (S, K); ld is (S,). Uses raw ld (not clamped) for mean(ld*N), matching
    genomic_sem_ldsc._aggregate_h2.

    Note: idea is to compute a rough estimate of heritability that can be used for variant weighting
    """
    cnt = np.maximum(keep.sum(0).astype(float), 1.0)
    mean_chi = np.where(keep, chi, 0.0).sum(0) / cnt
    mean_ldn = np.where(keep, ld[:, None] * n, 0.0).sum(0) / cnt
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip(m * (mean_chi - 1.0) / mean_ldn, 0.0, 1.0)


def _sqrt_het(
    tot_agg: np.ndarray, ldm: np.ndarray, n: np.ndarray, m: float
) -> np.ndarray:
    """Per-SNP sqrt of the heteroskedasticity weight het = 1/(2*(1 + c*ldm)^2) with
    c = tot_agg*N/m, mirroring genomic_sem_ldsc._het_oc_initial_weight. tot_agg is (K,), ldm is
    (S,), n is (S, K); returns (S, K)."""
    c = tot_agg[None, :] * n / m
    het = 1.0 / (2.0 * (1.0 + c * ldm[:, None]) ** 2)
    return np.sqrt(het)


def _column_mean_over_keep(
    value: np.ndarray, keep: np.ndarray, cnt: np.ndarray
) -> np.ndarray:
    """Mean of value (S, K) over the kept SNPs per column; NaN where a column keeps nothing."""
    return np.where(
        cnt > 0, np.where(keep, value, 0.0).sum(0) / np.maximum(cnt, 1.0), np.nan
    )


@frozen(slots=True)
class _BatchedSideH2:
    """One side's per-column LDSC heritability over the shared SNP set, plus the arrays the
    covariance step reuses.

    z: (S, K) float. Signed z-score, zeroed off the finite set.
    chi: (S, K) float. Chi-square statistic, z^2.
    n: (S, K) float. Per-SNP sample size, zeroed off the finite set when it has non-finite
        entries; otherwise the caller's array, possibly a broadcast view.
    keep: (S, K) bool. Kept SNPs: finite, passing the chi-square filter, and not excluded.
    h2: (K,) float. SNP heritability.
    h2_delete: (B, K) float. Leave-one-block-out SNP heritability.
    h2_se: (K,) float. Delete-block jackknife standard error of h2.
    intercept: (K,) float. LDSC intercept.
    n_bar: (K,) float. Mean sample size over the kept SNPs.
    n_snps: (K,) int. Number of kept SNPs.
    """

    z: np.ndarray
    chi: np.ndarray
    n: np.ndarray
    keep: np.ndarray
    h2: np.ndarray
    h2_delete: np.ndarray
    h2_se: np.ndarray
    intercept: np.ndarray
    n_bar: np.ndarray
    n_snps: np.ndarray

    def __attrs_post_init__(self) -> None:
        assert self.z.ndim == 2, f"z must be 2-D (S, K), got shape {self.z.shape}"
        s, k = self.z.shape
        assert self.h2_delete.ndim == 2, (
            f"h2_delete must be 2-D (B, K), got shape {self.h2_delete.shape}"
        )
        n_blocks = self.h2_delete.shape[0]
        for name, arr, shape, kind in (
            ("z", self.z, (s, k), "f"),
            ("chi", self.chi, (s, k), "f"),
            ("n", self.n, (s, k), "f"),
            ("keep", self.keep, (s, k), "b"),
            ("h2", self.h2, (k,), "f"),
            ("h2_delete", self.h2_delete, (n_blocks, k), "f"),
            ("h2_se", self.h2_se, (k,), "f"),
            ("intercept", self.intercept, (k,), "f"),
            ("n_bar", self.n_bar, (k,), "f"),
            ("n_snps", self.n_snps, (k,), "i"),
        ):
            assert arr.shape == shape, f"{name} has shape {arr.shape}, expected {shape}"
            assert arr.dtype.kind == kind, (
                f"{name} must be {kind!r}-kind, got dtype {arr.dtype}"
            )


def _batched_side_h2(
    *,
    z: np.ndarray,
    n: np.ndarray,
    ld: np.ndarray,
    m: float,
    n_blocks: int,
    exclude: np.ndarray | None,
) -> _BatchedSideH2:
    """Per-column LDSC heritability for K columns sharing the SNP set.

    z: (S, K) float. Signed z-score, NaN where absent.
    n: (S, K) float. Per-SNP sample size, possibly a broadcast view; NaN allowed where z is NaN.
        Each column's chi-square filter uses that column's max N.
    ld: (S,) float. LD score, genome-sorted for contiguous jackknife blocks.
    exclude: (S, K) bool, optional. True drops that variant for that column.

    The weight is omega = het * oc (the univariate PRODUCT), with het from the column's own
    kept-set aggregate h2.
    """
    assert n.shape == z.shape, f"n shape {n.shape} must match z shape {z.shape}"
    ldm = np.maximum(ld, 1.0)
    oc = 1.0 / ldm
    finite = np.isfinite(z)
    z0 = np.where(finite, z, 0.0)
    chi = z0 * z0
    # Every use of n is masked by keep, but a NaN N would survive the weight's multiply-by-keep
    # as NaN, so zero N off the finite set; an all-finite N (the usual broadcast view) is used
    # as is, which avoids materializing an (S, K) copy.
    n_float = n.astype(float, copy=False)
    n0 = n_float if np.isfinite(n_float).all() else np.where(finite, n_float, 0.0)
    threshold = _chisq_threshold(np.nanmax(n, axis=0))
    keep = finite & (chi <= threshold[None, :])
    if exclude is not None:
        keep = keep & ~exclude

    tot_agg = _aggregate_h2(chi, ld, n0, keep, m)
    w = _sqrt_het(tot_agg, ldm, n0, m) ** 2 * oc[:, None] * keep
    fit = _blocked_wls(w=w, y=chi, ld=ld, n_blocks=n_blocks)
    cnt = keep.sum(0).astype(float)
    n_bar = _column_mean_over_keep(n0, keep, cnt)
    h2_delete = fit.slope_delete / n_bar[None, :] * m
    return _BatchedSideH2(
        z=z0,
        chi=chi,
        n=n0,
        keep=keep,
        h2=fit.slope / n_bar * m,
        h2_delete=h2_delete,
        h2_se=_delete_jackknife_se(h2_delete),
        intercept=fit.intercept,
        n_bar=n_bar,
        n_snps=cnt.astype(np.int64),
    )


@frozen(slots=True)
class TraitLdscContext:
    """The trait-only LDSC quantities, computed once and reused for every protein.

    z / keep / n are parallel (S,) arrays over the shared context SNP set: z is the signed
    trait z-score (index-effect-allele oriented, zeroed off the kept set), keep marks the trait's
    kept SNPs (present and passing the chi-square filter), and n is the per-SNP trait sample size.
    h2 / n_bar are the trait heritability and its N_bar; h2_delete holds the (n_blocks,) per-block
    leave-one-out h2_trait values used by the rg jackknife.

    Diagnostics: h2_se and intercept_se are delete-block jackknife SEs; intercept is the free
    LDSC intercept; mean_chi2 is the mean chi-square over kept SNPs; lambda_gc is the genomic
    control factor median(kept chi-square) / 0.4549 (the 1-df chi-square median); n_snps is the
    kept SNP count.
    """

    z: np.ndarray
    keep: np.ndarray
    n: np.ndarray
    h2: float
    n_bar: float
    h2_delete: np.ndarray
    h2_se: float
    intercept: float
    intercept_se: float
    mean_chi2: float
    lambda_gc: float
    n_snps: int

    def __attrs_post_init__(self) -> None:
        s = self.z.shape[0]
        for name, arr, kind in (
            ("z", self.z, "f"),
            ("keep", self.keep, "b"),
            ("n", self.n, "f"),
        ):
            assert arr.ndim == 1, f"{name} must be 1-D, got shape {arr.shape}"
            assert arr.shape[0] == s, f"{name} has length {arr.shape[0]}, expected {s}"
            assert arr.dtype.kind == kind, (
                f"{name} must be {kind!r}-kind, got dtype {arr.dtype}"
            )
        assert self.h2_delete.ndim == 1, "h2_delete must be 1-D"
        assert self.n_snps == int(self.keep.sum()), "n_snps must equal the kept count"


@frozen(slots=True)
class BatchedRgResult:
    """Per-protein cross-trait rg outputs; all arrays are length K (protein order preserved).
    h2_trait and n_bar_trait are trait-level scalars shared by every protein."""

    rg: np.ndarray
    rg_se: np.ndarray
    rg_z: np.ndarray
    rg_p: np.ndarray
    gcov: np.ndarray
    gcov_se: np.ndarray
    gcov_intercept: np.ndarray
    gcov_intercept_se: np.ndarray
    h2_protein: np.ndarray
    n_snps: np.ndarray  # SNPs entering the covariance (trait-protein intersection)
    n_bar_protein: np.ndarray
    h2_trait: float
    n_bar_trait: float

    def __attrs_post_init__(self) -> None:
        k = self.rg.shape[0]
        for name, arr, kind in (
            ("rg", self.rg, "f"),
            ("rg_se", self.rg_se, "f"),
            ("rg_z", self.rg_z, "f"),
            ("rg_p", self.rg_p, "f"),
            ("gcov", self.gcov, "f"),
            ("gcov_se", self.gcov_se, "f"),
            ("gcov_intercept", self.gcov_intercept, "f"),
            ("gcov_intercept_se", self.gcov_intercept_se, "f"),
            ("h2_protein", self.h2_protein, "f"),
            ("n_snps", self.n_snps, "i"),
            ("n_bar_protein", self.n_bar_protein, "f"),
        ):
            assert arr.ndim == 1, f"{name} must be 1-D, got shape {arr.shape}"
            assert arr.shape[0] == k, f"{name} has length {arr.shape[0]}, expected {k}"
            assert arr.dtype.kind == kind, (
                f"{name} must be {kind!r}-kind, got dtype {arr.dtype}"
            )


def estimate_trait_context(
    *,
    z_trait: np.ndarray,
    n_trait: np.ndarray,
    ld: np.ndarray,
    m: float,
    n_blocks: int = DEFAULT_N_BLOCKS,
) -> TraitLdscContext:
    """Estimate the trait heritability once over the shared SNP set and package the trait-only
    quantities the batched rg kernel reuses for every protein.

    z_trait: (S,) signed trait z-score aligned to the context (index) effect allele, NaN where
        the trait lacks the variant. n_trait: (S,) trait sample size (NaN where absent). ld: (S,)
        LD score, genome-sorted for contiguous blocks. m: total reference-SNP count.
    """
    finite = np.isfinite(z_trait)
    n_col = np.where(finite, n_trait, 0.0)
    chi = np.where(finite, z_trait * z_trait, 0.0)
    # The per-trait chi-square threshold uses the trait's max N (as in genomic_sem_ldsc).
    threshold = _chisq_threshold(float(np.nanmax(n_trait)))
    keep = finite & (chi <= threshold)
    z = np.where(keep, z_trait, 0.0)

    keep_col = keep[:, None]
    n_sk = n_col[:, None]
    ldm = np.maximum(ld, 1.0)
    oc = 1.0 / ldm
    tot_agg = _aggregate_h2(chi[:, None], ld, n_sk, keep_col, m)
    sqrt_het = _sqrt_het(tot_agg, ldm, n_sk, m)
    w = sqrt_het**2 * oc[:, None] * keep_col
    fit = _blocked_wls(w=w, y=chi[:, None], ld=ld, n_blocks=n_blocks)

    cnt = float(keep.sum())
    n_bar = float(np.where(keep, n_col, 0.0).sum() / max(cnt, 1.0))
    h2 = float(fit.slope[0] / n_bar * m)
    h2_delete = fit.slope_delete[:, 0] / n_bar * m
    kept_chi = chi[keep]
    return TraitLdscContext(
        z=z.astype(float),
        keep=keep,
        n=n_col.astype(float),
        h2=h2,
        n_bar=n_bar,
        h2_delete=h2_delete,
        h2_se=float(_delete_jackknife_se(h2_delete)),
        intercept=float(fit.intercept[0]),
        intercept_se=float(_delete_jackknife_se(fit.intercept_delete[:, 0])),
        mean_chi2=float(kept_chi.mean()) if kept_chi.size else float("nan"),
        lambda_gc=float(np.median(kept_chi) / _CHI2_1DF_MEDIAN)
        if kept_chi.size
        else float("nan"),
        n_snps=int(keep.sum()),
    )


def batched_rg(
    trait_ctx: TraitLdscContext,
    *,
    z_protein: np.ndarray,
    ld: np.ndarray,
    n_protein: np.ndarray,
    m: float,
    n_blocks: int = DEFAULT_N_BLOCKS,
    exclude: np.ndarray | None = None,
) -> BatchedRgResult:
    """Estimate the trait-vs-protein genetic correlation for K proteins sharing the SNP set.

    trait_ctx: the once-computed trait LDSC context (estimate_trait_context).
    z_protein: (S, K) signed protein z-score (= BETA/SE, index-effect-allele oriented), NaN where
        a protein lacks the variant.
    ld: (S,) LD score, genome-sorted. n_protein: (K,) per-protein sample size, or (S, K)
        per-SNP sample size (NaN allowed where z_protein is NaN); in the (S, K) case each
        column's chi-square filter uses that column's max N. m: total reference-SNP count. exclude: optional (S, K) boolean; True drops that variant for that
        protein (e.g. cis).
    """
    s, k = z_protein.shape
    ldm = np.maximum(ld, 1.0)
    oc = 1.0 / ldm

    if n_protein.ndim == 1:
        n_protein = np.broadcast_to(n_protein.astype(float), (s, k))
    side_p = _batched_side_h2(
        z=z_protein, n=n_protein, ld=ld, m=m, n_blocks=n_blocks, exclude=exclude
    )
    z_p = side_p.z
    chi_p = side_p.chi
    n_p = side_p.n
    keep_p = side_p.keep
    n_bar_p = side_p.n_bar
    h2_p = side_p.h2
    h2_p_del = side_p.h2_delete

    # Trait-protein covariance on the intersection: het weights use intersection aggregate-h2.
    keep_cov = trait_ctx.keep[:, None] & keep_p
    chi_t = (trait_ctx.z * trait_ctx.z)[:, None]
    n_t = trait_ctx.n[:, None]
    zz = np.where(keep_cov, trait_ctx.z[:, None] * z_p, 0.0)
    tot_agg_t_cov = _aggregate_h2(
        np.broadcast_to(chi_t, (s, k)), ld, np.broadcast_to(n_t, (s, k)), keep_cov, m
    )
    tot_agg_p_cov = _aggregate_h2(chi_p, ld, n_p, keep_cov, m)
    sqrt_het_t = _sqrt_het(tot_agg_t_cov, ldm, np.broadcast_to(n_t, (s, k)), m)
    sqrt_het_p = _sqrt_het(tot_agg_p_cov, ldm, n_p, m)
    w_cov = oc[:, None] * (sqrt_het_t + sqrt_het_p) ** 2 * keep_cov
    fit_cov = _blocked_wls(w=w_cov, y=zz, ld=ld, n_blocks=n_blocks)

    cnt_cov = keep_cov.sum(0).astype(float)
    mean_n_t = _column_mean_over_keep(np.broadcast_to(n_t, (s, k)), keep_cov, cnt_cov)
    mean_n_p = _column_mean_over_keep(n_p, keep_cov, cnt_cov)
    n_bar_cov = np.sqrt(mean_n_t * mean_n_p)
    gcov = fit_cov.slope / n_bar_cov * m
    gcov_del = fit_cov.slope_delete / n_bar_cov[None, :] * m

    rg_est = _rg_with_jackknife(
        gcov=gcov,
        gcov_delete=gcov_del,
        h2_a=np.full(k, trait_ctx.h2),
        h2_a_delete=trait_ctx.h2_delete[:, None],
        h2_b=h2_p,
        h2_b_delete=h2_p_del,
    )

    return BatchedRgResult(
        rg=rg_est.rg,
        rg_se=rg_est.rg_se,
        rg_z=rg_est.rg_z,
        rg_p=rg_est.rg_p,
        gcov=gcov,
        gcov_se=_delete_jackknife_se(gcov_del),
        gcov_intercept=fit_cov.intercept,
        gcov_intercept_se=_delete_jackknife_se(fit_cov.intercept_delete),
        h2_protein=h2_p,
        n_snps=cnt_cov.astype(np.int64),
        n_bar_protein=n_bar_p,
        h2_trait=trait_ctx.h2,
        n_bar_trait=trait_ctx.n_bar,
    )


@frozen(slots=True)
class PairedRgResult:
    """Per-pair cross-study rg outputs, in input column order.

    Column j pairs column j of study a with column j of study b. Each side's h2 is estimated on
    its own kept set and gcov on the pair's intersection. rg and rg_se are NaN where either
    h2 <= 0, but every h2 and h2_se is still reported.

    rg: (K,) float. Genetic correlation gcov / sqrt(h2_a * h2_b).
    rg_se: (K,) float. Delete-block jackknife standard error of rg.
    rg_z: (K,) float. rg / rg_se.
    rg_p: (K,) float. Two-sided normal p-value of rg_z.
    gcov: (K,) float. Genetic covariance.
    gcov_se: (K,) float. Delete-block jackknife standard error of gcov.
    gcov_intercept: (K,) float. Cross-trait LDSC intercept.
    gcov_intercept_se: (K,) float. Delete-block jackknife standard error of gcov_intercept.
    h2_a: (K,) float. Study a SNP heritability.
    h2_a_se: (K,) float. Delete-block jackknife standard error of h2_a.
    h2_a_intercept: (K,) float. Study a LDSC intercept.
    n_bar_a: (K,) float. Study a mean sample size over its kept SNPs.
    n_snps_a: (K,) int. Study a kept SNP count.
    h2_b: (K,) float. Study b SNP heritability.
    h2_b_se: (K,) float. Delete-block jackknife standard error of h2_b.
    h2_b_intercept: (K,) float. Study b LDSC intercept.
    n_bar_b: (K,) float. Study b mean sample size over its kept SNPs.
    n_snps_b: (K,) int. Study b kept SNP count.
    n_snps_cov: (K,) int. SNPs kept on both sides, over which gcov is estimated.
    """

    rg: np.ndarray
    rg_se: np.ndarray
    rg_z: np.ndarray
    rg_p: np.ndarray
    gcov: np.ndarray
    gcov_se: np.ndarray
    gcov_intercept: np.ndarray
    gcov_intercept_se: np.ndarray
    h2_a: np.ndarray
    h2_a_se: np.ndarray
    h2_a_intercept: np.ndarray
    n_bar_a: np.ndarray
    n_snps_a: np.ndarray
    h2_b: np.ndarray
    h2_b_se: np.ndarray
    h2_b_intercept: np.ndarray
    n_bar_b: np.ndarray
    n_snps_b: np.ndarray
    n_snps_cov: np.ndarray

    def __attrs_post_init__(self) -> None:
        k = self.rg.shape[0]
        int_fields = {"n_snps_a", "n_snps_b", "n_snps_cov"}
        for name in (f.name for f in attrs_fields(PairedRgResult)):
            arr = getattr(self, name)
            kind = "i" if name in int_fields else "f"
            assert arr.ndim == 1, f"{name} must be 1-D, got shape {arr.shape}"
            assert arr.shape[0] == k, f"{name} has length {arr.shape[0]}, expected {k}"
            assert arr.dtype.kind == kind, (
                f"{name} must be {kind!r}-kind, got dtype {arr.dtype}"
            )


def paired_rg(
    *,
    z_a: np.ndarray,
    n_a: np.ndarray,
    z_b: np.ndarray,
    n_b: np.ndarray,
    ld: np.ndarray,
    m: float,
    n_blocks: int = DEFAULT_N_BLOCKS,
    exclude: np.ndarray | None = None,
) -> PairedRgResult:
    """Symmetric cross-trait rg for K column pairs sharing the SNP set.

    rg_j = gcov_j / sqrt(h2_a_j * h2_b_j), with gcov the cross-trait LDSC slope (free intercept)
    and the rg SE a delete-block jackknife on the ratio, as in batched_rg.

    z_a: (S, K) float. Study a signed z-score, NaN where absent.
    n_a: (S, K) float. Study a per-SNP sample size; a broadcast view is fine.
    z_b: (S, K) float. Study b signed z-score, oriented to the same effect allele as z_a, NaN
        where absent.
    n_b: (S, K) float. Study b per-SNP sample size; a broadcast view is fine.
    ld: (S,) float. LD score, genome-sorted for contiguous jackknife blocks.
    exclude: (S, K) bool, optional. True drops that variant from BOTH sides of that pair.

    m is the total reference-SNP count.
    """
    assert z_a.shape == z_b.shape, f"z_a shape {z_a.shape} != z_b shape {z_b.shape}"
    assert z_a.ndim == 2 and z_a.shape[0] == ld.shape[0], (
        f"z must be (S, K) with S = {ld.shape[0]}, got {z_a.shape}"
    )
    side_a = _batched_side_h2(
        z=z_a, n=n_a, ld=ld, m=m, n_blocks=n_blocks, exclude=exclude
    )
    side_b = _batched_side_h2(
        z=z_b, n=n_b, ld=ld, m=m, n_blocks=n_blocks, exclude=exclude
    )
    cov = _batched_cov(side_a=side_a, side_b=side_b, ld=ld, m=m, n_blocks=n_blocks)
    rg = _rg_with_jackknife(
        gcov=cov.gcov,
        gcov_delete=cov.gcov_delete,
        h2_a=side_a.h2,
        h2_a_delete=side_a.h2_delete,
        h2_b=side_b.h2,
        h2_b_delete=side_b.h2_delete,
    )
    return PairedRgResult(
        rg=rg.rg,
        rg_se=rg.rg_se,
        rg_z=rg.rg_z,
        rg_p=rg.rg_p,
        gcov=cov.gcov,
        gcov_se=_delete_jackknife_se(cov.gcov_delete),
        gcov_intercept=cov.intercept,
        gcov_intercept_se=_delete_jackknife_se(cov.intercept_delete),
        h2_a=side_a.h2,
        h2_a_se=side_a.h2_se,
        h2_a_intercept=side_a.intercept,
        n_bar_a=side_a.n_bar,
        n_snps_a=side_a.n_snps,
        h2_b=side_b.h2,
        h2_b_se=side_b.h2_se,
        h2_b_intercept=side_b.intercept,
        n_bar_b=side_b.n_bar,
        n_snps_b=side_b.n_snps,
        n_snps_cov=cov.n_snps,
    )


@frozen(slots=True)
class _BatchedCov:
    """Cross-trait LDSC covariance per column pair.

    gcov: (K,) float. Genetic covariance.
    gcov_delete: (B, K) float. Leave-one-block-out gcov.
    intercept: (K,) float. Cross-trait LDSC intercept.
    intercept_delete: (B, K) float. Leave-one-block-out intercept.
    n_snps: (K,) int. SNPs kept on both sides.
    """

    gcov: np.ndarray
    gcov_delete: np.ndarray
    intercept: np.ndarray
    intercept_delete: np.ndarray
    n_snps: np.ndarray

    def __attrs_post_init__(self) -> None:
        assert self.gcov.ndim == 1, (
            f"gcov must be 1-D (K,), got shape {self.gcov.shape}"
        )
        (k,) = self.gcov.shape
        assert self.gcov_delete.ndim == 2, (
            f"gcov_delete must be 2-D (B, K), got shape {self.gcov_delete.shape}"
        )
        n_blocks = self.gcov_delete.shape[0]
        for name, arr, shape, kind in (
            ("gcov", self.gcov, (k,), "f"),
            ("gcov_delete", self.gcov_delete, (n_blocks, k), "f"),
            ("intercept", self.intercept, (k,), "f"),
            ("intercept_delete", self.intercept_delete, (n_blocks, k), "f"),
            ("n_snps", self.n_snps, (k,), "i"),
        ):
            assert arr.shape == shape, f"{name} has shape {arr.shape}, expected {shape}"
            assert arr.dtype.kind == kind, (
                f"{name} must be {kind!r}-kind, got dtype {arr.dtype}"
            )


def _batched_cov(
    *,
    side_a: _BatchedSideH2,
    side_b: _BatchedSideH2,
    ld: np.ndarray,
    m: float,
    n_blocks: int,
) -> _BatchedCov:
    """Covariance on the pair intersection, with weight omega_cov = oc * (sqrt(het_a) +
    sqrt(het_b))^2 and het from intersection aggregate h2, exactly as in batched_rg.
    gcov = slope * m / sqrt(mean N_a * mean N_b), the means taken over the intersection.

    ld: (S,) float. LD score, genome-sorted for contiguous jackknife blocks.

    side_a and side_b carry the per-SNP arrays; see _BatchedSideH2.
    """
    ldm = np.maximum(ld, 1.0)
    oc = 1.0 / ldm
    keep_cov = side_a.keep & side_b.keep
    zz = np.where(keep_cov, side_a.z * side_b.z, 0.0)
    tot_agg_a = _aggregate_h2(side_a.chi, ld, side_a.n, keep_cov, m)
    tot_agg_b = _aggregate_h2(side_b.chi, ld, side_b.n, keep_cov, m)
    sqrt_het_a = _sqrt_het(tot_agg_a, ldm, side_a.n, m)
    sqrt_het_b = _sqrt_het(tot_agg_b, ldm, side_b.n, m)
    w_cov = oc[:, None] * (sqrt_het_a + sqrt_het_b) ** 2 * keep_cov
    fit = _blocked_wls(w=w_cov, y=zz, ld=ld, n_blocks=n_blocks)
    cnt = keep_cov.sum(0).astype(float)
    n_bar_cov = np.sqrt(
        _column_mean_over_keep(side_a.n, keep_cov, cnt)
        * _column_mean_over_keep(side_b.n, keep_cov, cnt)
    )
    return _BatchedCov(
        gcov=fit.slope / n_bar_cov * m,
        gcov_delete=fit.slope_delete / n_bar_cov[None, :] * m,
        intercept=fit.intercept,
        intercept_delete=fit.intercept_delete,
        n_snps=cnt.astype(np.int64),
    )


@frozen(slots=True)
class _RgEstimate:
    """Genetic correlation with its jackknife inference.

    rg: (K,) float. Genetic correlation.
    rg_se: (K,) float. Delete-block jackknife standard error of rg.
    rg_z: (K,) float. rg / rg_se.
    rg_p: (K,) float. Two-sided normal p-value of rg_z.
    """

    rg: np.ndarray
    rg_se: np.ndarray
    rg_z: np.ndarray
    rg_p: np.ndarray

    def __attrs_post_init__(self) -> None:
        assert self.rg.ndim == 1, f"rg must be 1-D (K,), got shape {self.rg.shape}"
        (k,) = self.rg.shape
        for name, arr in (
            ("rg", self.rg),
            ("rg_se", self.rg_se),
            ("rg_z", self.rg_z),
            ("rg_p", self.rg_p),
        ):
            assert arr.shape == (k,), f"{name} has shape {arr.shape}, expected {(k,)}"
            assert arr.dtype.kind == "f", f"{name} must be float, got dtype {arr.dtype}"


def _rg_with_jackknife(
    *,
    gcov: np.ndarray,
    gcov_delete: np.ndarray,
    h2_a: np.ndarray,
    h2_a_delete: np.ndarray,
    h2_b: np.ndarray,
    h2_b_delete: np.ndarray,
) -> _RgEstimate:
    """rg = gcov / sqrt(h2_a * h2_b) with a delete-block jackknife SE on the ratio. NaN where
    either h2 <= 0.

    gcov: (K,) float. Genetic covariance.
    gcov_delete: (B, K) float. Leave-one-block-out gcov.
    h2_a: (K,) float. Study a SNP heritability.
    h2_a_delete: (B, K) float. Leave-one-block-out h2_a.
    h2_b: (K,) float. Study b SNP heritability.
    h2_b_delete: (B, K) float. Leave-one-block-out h2_b.
    """
    invalid = (h2_a <= 0.0) | (h2_b <= 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rg = np.where(invalid, np.nan, gcov / np.sqrt(h2_a * h2_b))
        rg_delete = gcov_delete / np.sqrt(h2_a_delete * h2_b_delete)
        rg_se = np.where(invalid, np.nan, _delete_jackknife_se(rg_delete))
        rg_z = rg / rg_se
    return _RgEstimate(rg=rg, rg_se=rg_se, rg_z=rg_z, rg_p=2.0 * norm.sf(np.abs(rg_z)))


@frozen(slots=True)
class ExactRgResult:
    rg: float
    gcov: float
    gcov_intercept: float
    h2_trait: float
    h2_protein: float


def exact_rg_single(
    z_trait: np.ndarray,
    n_trait: float,
    z_protein: np.ndarray,
    ld: np.ndarray,
    n_protein: float,
    m: float,
    *,
    n_blocks: int = DEFAULT_N_BLOCKS,
    exclude: np.ndarray | None = None,
) -> ExactRgResult:
    """Reference single-protein genetic correlation via the repo's exact GenomicSEM port: h2 on
    each trait's own kept set and gcov on the intersection (dropping, not zero-weighting, the
    filtered/cis SNPs). This is what the batched kernel's point estimates are validated against.
    z_trait/z_protein/ld are genome-sorted (S,) arrays; n_trait/n_protein are scalar."""
    keep_t = np.isfinite(z_trait) & (z_trait**2 <= _chisq_threshold(n_trait))
    keep_p = np.isfinite(z_protein) & (z_protein**2 <= _chisq_threshold(n_protein))
    if exclude is not None:
        keep_p = keep_p & ~exclude
    keep_cov = keep_t & keep_p

    est_t = estimate_h2(
        chi=z_trait[keep_t] ** 2,
        ld_raw=ld[keep_t],
        wld_raw=ld[keep_t],
        n=np.full(int(keep_t.sum()), n_trait),
        m=m,
        n_blocks=n_blocks,
    )
    est_p = estimate_h2(
        chi=z_protein[keep_p] ** 2,
        ld_raw=ld[keep_p],
        wld_raw=ld[keep_p],
        n=np.full(int(keep_p.sum()), n_protein),
        m=m,
        n_blocks=n_blocks,
    )
    est_c = estimate_cov(
        zz=z_trait[keep_cov] * z_protein[keep_cov],
        chi1=z_trait[keep_cov] ** 2,
        chi2=z_protein[keep_cov] ** 2,
        ld_raw=ld[keep_cov],
        wld_raw=ld[keep_cov],
        n_x=np.full(int(keep_cov.sum()), n_trait),
        n_y=np.full(int(keep_cov.sum()), n_protein),
        m=m,
        n_blocks=n_blocks,
    )
    rg = est_c.reg_tot / np.sqrt(est_t.reg_tot * est_p.reg_tot)
    return ExactRgResult(
        rg=float(rg),
        gcov=est_c.reg_tot,
        gcov_intercept=est_c.intercept,
        h2_trait=est_t.reg_tot,
        h2_protein=est_p.reg_tot,
    )
