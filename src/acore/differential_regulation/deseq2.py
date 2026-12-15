"""DESeq2 Wald test re-implemented with numpy and scipy.

A port of the default pyDESeq2 pipeline (``DeseqDataSet.deseq2()`` followed by
``DeseqStats.summary()``) for a single categorical factor (``~group``). Use it through
:func:`acore.differential_regulation.run_deseq2`. Only numpy, pandas and scipy are
needed.

Pipeline (same order and defaults as pyDESeq2 0.7):

1. Size factors with the median-of-ratios method.
2. Initial dispersions: min of a rough (linear model) and a method-of-moments estimate.
3. Gene-wise dispersions: NB maximum likelihood with Cox-Reid adjustment.
4. Dispersion trend ``a0 + a1 / mean``: iterative gamma GLM (fallback: trimmed mean).
5. Dispersion prior variance from the MAD of log residuals.
6. MAP dispersions: gene-wise likelihood plus log-normal prior around the trend.
7. Log fold changes: NB GLM fitted with IRLS (L-BFGS-B / grid search fallback).
8. Cook's distances; outlier counts replaced and genes refitted if a group has
   ``min_replicates`` or more samples.
9. Wald test, p-values of Cook's outliers set to NaN.
10. Independent filtering on the mean of normalized counts, then Benjamini-Hochberg.
11. Optional apeGLM shrinkage of one coefficient (``DeseqStats.lfc_shrink``): MAP fit of
    the NB GLM with a Cauchy prior on the LFC; p-values are left unchanged.

For quality control of counts the module also provides the median-of-ratios size
factors (:func:`~acore.differential_regulation.deseq2.estimate_size_factors`),
normalized counts (:func:`~acore.differential_regulation.deseq2.normalize_counts`) and
the variance stabilizing transformation
(:func:`~acore.differential_regulation.deseq2.variance_stabilizing_transformation`,
pyDESeq2's ``DeseqDataSet.vst``).

Not included: the iterative and poscounts size factors, continuous covariates and the
alternative hypotheses (``lfc_null`` / ``alt_hypothesis``).

nbinom_fn: the negative log posterior (likelihood plus both priors). nbinom_glm_shrink:
the per-gene L-BFGS-B fit, with a 2D grid-search fallback. fit_prior_var: the
empirical-Bayes estimate of s, solved with scipy.optimize.root_scalar. lfc_shrink: runs
the shrinkage over all genes. wald_test(..., shrink_coeff=...) and run_deseq2_wald(...,
shrink_lfc=True) expose it.

Method:

- Approximate posterior estimation for GLM (Generalized Linear Model) coefficients
- log2FoldChange and lfcSE are replaced by the MAP estimate. The SE comes from the
  inverse Hessian at the optimum.
- stat, pvalue and padj stay those of the unshrunken Wald test.
- So shrinkage only affects ranking, plots, and filters like ``|LFC| ≥ 1``.

What apeGLM shrinkage does

## The problem.

The ordinary maximum-likelihood log fold change (LFC) is unreliable for
genes with low counts or high dispersion. With 3 vs 3 samples, a gene with counts like 0,
1, 0 vs 4, 2, 5 gets a large LFC that is mostly noise. Ranking or filtering genes by
``|LFC|`` then favours exactly these genes. The Wald test already handles this for p-values,
through a large standard error, but the LFC itself stays inflated.

The fix: penalize low-count genes with a prior on the LFC, then a MAP fit. For each gene
the GLM is refitted, this time maximising likelihood times prior instead of the likelihood
alone:

Likelihood: the same negative binomial likelihood, with the final dispersions and size
factors. Intercept prior: Normal(0, 15), which is so wide it barely matters. LFC prior:
Cauchy(0, s). The Cauchy has a sharp peak at 0 and heavy tails: Weak evidence: if the
likelihood is flat (few counts, noisy), the peak wins and the LFC is pulled towards 0.
Strong evidence: if the likelihood is sharp (high counts, consistent replicates), the
heavy tails barely penalise a large LFC, so real large effects survive almost unchanged.

A Normal prior, as in DESeq2's old betaPrior, would shrink large true effects too. The
heavy tail is the point of apeGLM.

Choosing the prior scale s (empirical Bayes). s is estimated from the data. The code
finds the variance a for which the weighted mean of ($LFC^2$ - $SE^2$) across all genes
equals a, using the unshrunken LFCs and Wald SEs. Then s = min(√a, 1). On the course data
s ≈ 0.97 in log2 units.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, floor

import numpy as np
import pandas as pd
from scipy.linalg import lstsq, solve
from scipy.optimize import minimize, root_scalar
from scipy.special import expit, gammaln, polygamma
from scipy.stats import f as f_dist
from scipy.stats import false_discovery_control, norm, trim_mean

__all__ = [
    "DeseqFit",
    "estimate_size_factors",
    "fit_deseq2",
    "lfc_shrink",
    "normalize_counts",
    "run_deseq2_wald",
    "variance_stabilizing_transformation",
    "wald_test",
]

RIDGE = 1e-6


# ---------------------------------------------------------------------------
# Robust summary statistics
# ---------------------------------------------------------------------------


def trimmed_mean(x: np.ndarray, trim: float = 0.1, axis: int = 0) -> np.ndarray:
    """Mean after dropping ``floor(n * trim)`` values at each end along ``axis``."""
    s = np.sort(x, axis=axis)
    n = x.shape[axis]
    ntrim = floor(n * trim)
    return np.take(s, np.arange(ntrim, n - ntrim), axis).mean(axis)


def mean_absolute_deviation(x: np.ndarray) -> float:
    """Median absolute deviation, scaled to be consistent for a normal distribution."""
    center = np.median(x)
    return np.median(np.abs(x - center)) / norm.ppf(0.75)


def lowess(
    features: np.ndarray, targets: np.ndarray, frac: float = 2 / 3, iter: int = 3
):
    """Robust locally weighted linear regression (as in pyDESeq2 / R ``lowess``)."""
    n = len(features)
    r = ceil(frac * n)
    h = np.maximum(
        np.array([np.sort(np.abs(features - features[i]))[r] for i in range(n)]), 1e-12
    )
    w = np.clip(
        np.abs(np.nan_to_num((features[:, None] - features[None, :]) / h)), 0.0, 1.0
    )
    w = (1 - w**3) ** 3
    yest = np.zeros(n)
    delta = np.ones(n)
    for _ in range(iter):
        for i in range(n):
            weights = delta * w[:, i]
            b = np.array(
                [np.sum(weights * targets), np.sum(weights * targets * features)]
            )
            A = np.array(
                [
                    [np.sum(weights), np.sum(weights * features)],
                    [np.sum(weights * features), np.sum(weights * features * features)],
                ]
            )
            beta = np.linalg.lstsq(A, b, rcond=None)[0]
            yest[i] = beta[0] + beta[1] * features[i]
        residuals = targets - yest
        s = np.median(np.abs(residuals))
        if s == 0:
            delta = (np.abs(residuals) > 0).astype(float)
        else:
            delta = np.clip(residuals / (6.0 * s), -1, 1)
        delta = (1 - delta**2) ** 2
    return yest


def n_or_more_replicates(design: pd.DataFrame, min_replicates: int) -> np.ndarray:
    """Boolean per sample: does its design cell have at least ``min_replicates``?"""
    cell = design.groupby(list(design.columns)).ngroup()
    sizes = cell.map(cell.value_counts())
    return (sizes >= min_replicates).to_numpy()


# ---------------------------------------------------------------------------
# Negative binomial likelihood
# ---------------------------------------------------------------------------


def nb_nll(counts: np.ndarray, mu: np.ndarray, alpha: float) -> float:
    """Negative log-likelihood of NB(mu, alpha) with variance ``mu + alpha * mu**2``."""
    a1 = 1 / alpha
    logbinom = gammaln(counts + a1) - gammaln(counts + 1) - gammaln(a1)
    return (
        len(counts) * a1 * np.log(alpha)
        + (-logbinom + (counts + a1) * np.log(a1 + mu) - counts * np.log(mu)).sum()
    )


def dnb_nll(counts: np.ndarray, mu: np.ndarray, alpha: float) -> float:
    """Derivative of :func:`nb_nll` with respect to ``alpha``."""
    a1 = 1 / alpha
    return -(
        a1**2
        * (
            polygamma(0, a1)
            - polygamma(0, counts + a1)
            + np.log(1 + mu * alpha)
            + (counts - mu) / (mu + a1)
        ).sum()
    )


def vec_nb_nll(counts: np.ndarray, mu: np.ndarray, alpha) -> np.ndarray:
    """:func:`nb_nll` evaluated for a grid of ``alpha`` or a matrix of ``mu``."""
    n = len(counts)
    a1 = 1 / alpha
    logbinom = (
        gammaln(counts[:, None] + a1) - gammaln(counts + 1)[:, None] - gammaln(a1)
    )
    if mu.ndim == 1:
        return n * a1 * np.log(alpha) + (
            -logbinom
            + (counts[:, None] + a1) * np.log(mu[:, None] + a1)
            - (counts * np.log(mu))[:, None]
        ).sum(axis=0)
    return n * a1 * np.log(alpha) + (
        -logbinom
        + (counts[:, None] + a1) * np.log(mu + a1)
        - counts[:, None] * np.log(mu)
    ).sum(axis=0)


# ---------------------------------------------------------------------------
# Dispersion estimation
# ---------------------------------------------------------------------------


def fit_rough_dispersions(normed_counts: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Rough dispersions from the residuals of a linear model on normalized counts."""
    n, p = X.shape
    if n == p:
        raise ValueError("No residual degrees of freedom to estimate dispersions.")
    beta = lstsq(X, normed_counts)[0]
    y_hat = np.maximum(X @ beta, 1)
    alpha = (((normed_counts - y_hat) ** 2 - y_hat) / ((n - p) * y_hat**2)).sum(axis=0)
    return np.maximum(alpha, 0)


def fit_moments_dispersions(normed_counts: np.ndarray, size_factors: np.ndarray):
    """Method-of-moments dispersions."""
    normed_counts = normed_counts[:, ~(normed_counts == 0).all(axis=0)]
    s_mean_inv = (1 / size_factors).mean()
    mu = normed_counts.mean(0)
    sigma = normed_counts.var(0, ddof=1)
    return np.nan_to_num((sigma - s_mean_inv * mu) / mu**2)


def grid_fit_alpha(
    counts, X, mu, alpha_hat, min_disp, max_disp, grid_length=100, prior_disp_var=None
):
    """Two-pass 1D grid search for Cox-Reid adjusted log(alpha)."""
    grid = np.linspace(np.log(min_disp), np.log(max_disp), grid_length)

    def loss(log_alpha):
        alpha = np.exp(log_alpha)
        W = mu[:, None] / (1 + mu[:, None] * alpha)
        reg = 0.5 * np.linalg.slogdet((X.T[:, :, None] * W).transpose(2, 0, 1) @ X)[1]
        if prior_disp_var is not None:
            reg += (np.log(alpha) - np.log(alpha_hat)) ** 2 / (2 * prior_disp_var)
        return vec_nb_nll(counts, mu, alpha) + reg

    idx = np.argmin(loss(grid))
    delta = grid[1] - grid[0]
    fine = np.linspace(grid[idx] - delta, grid[idx] + delta, grid_length)
    return fine[np.argmin(loss(fine))]


def fit_alpha_mle(
    counts: np.ndarray,
    X: np.ndarray,
    mu: np.ndarray,
    alpha_hat: float,
    min_disp: float,
    max_disp: float,
    prior_disp_var: float | None = None,
) -> tuple[float, bool]:
    """Dispersion of one gene by L-BFGS-B on log(alpha).

    Cox-Reid adjusted likelihood; with ``prior_disp_var`` a log-normal prior centred on
    ``alpha_hat`` is added (MAP estimate).
    """
    log_alpha_hat = np.log(alpha_hat)

    def loss(log_alpha):
        alpha = np.exp(log_alpha)
        W = mu / (1 + mu * alpha)
        reg = 0.5 * np.linalg.slogdet((X.T * W) @ X)[1]
        if prior_disp_var is not None:
            reg += (log_alpha - log_alpha_hat) ** 2 / (2 * prior_disp_var)
        return nb_nll(counts, mu, alpha) + reg

    def dloss(log_alpha):
        alpha = np.exp(log_alpha)
        W = mu / (1 + mu * alpha)
        dW = -(W**2)
        reg_grad = (
            0.5 * (np.linalg.inv((X.T * W) @ X) * ((X.T * dW) @ X)).sum()
        ) * alpha
        if prior_disp_var is not None:
            reg_grad += (log_alpha - log_alpha_hat) / prior_disp_var
        return alpha * dnb_nll(counts, mu, alpha) + reg_grad

    res = minimize(
        lambda x: loss(x[0]),
        x0=np.asarray([log_alpha_hat]),
        jac=lambda x: np.asarray([dloss(x[0])]),
        method="L-BFGS-B",
        bounds=[(np.log(min_disp), np.log(max_disp))],
    )
    if res.success:
        return float(np.exp(res.x[0])), True
    return (
        float(
            np.exp(
                grid_fit_alpha(
                    counts,
                    X,
                    mu,
                    alpha_hat,
                    min_disp,
                    max_disp,
                    prior_disp_var=prior_disp_var,
                )
            )
        ),
        False,
    )


def fit_trend_gamma_glm(covariates: np.ndarray, targets: np.ndarray):
    """Gamma-family GLM with identity link: ``disp ~ a0 + a1 * (1 / mean)``."""
    # Built like pyDESeq2 (via pandas): the memory layout changes BLAS rounding.
    Z = pd.DataFrame({"intercept": 1, "x": covariates}).to_numpy()

    def loss(coeffs):
        mu = Z @ coeffs
        return np.nanmean(targets / mu + np.log(mu), axis=0)

    def grad(coeffs):
        mu = Z @ coeffs
        return -np.nanmean(((targets / mu - 1)[:, None] * Z) / mu[:, None], axis=0)

    res = minimize(
        loss,
        x0=np.array([1.0, 1.0]),
        jac=grad,
        method="L-BFGS-B",
        bounds=[(1e-12, np.inf)],  # broadcast to both coefficients, as in pyDESeq2
    )
    return res.x, Z @ res.x, res.success


def fit_parametric_trend(genewise: np.ndarray, normed_means: np.ndarray):
    """Iteratively fit the trend, dropping genes far from the curve. None on failure."""
    keep = np.isfinite(1 / normed_means)
    targets, covariates = genewise[keep], 1 / normed_means[keep]
    old_coeffs, coeffs = np.array([0.1, 0.1]), np.array([1.0, 1.0])
    while (coeffs > 1e-10).all() and (
        np.log(np.abs(coeffs / old_coeffs)) ** 2
    ).sum() >= 1e-6:
        old_coeffs = coeffs
        coeffs, predictions, converged = fit_trend_gamma_glm(covariates, targets)
        if not converged or (coeffs <= 1e-10).any():
            return None
        ratio = targets / predictions
        keep = ~((ratio < 1e-4) | (ratio >= 15))
        targets, covariates = targets[keep], covariates[keep]
    return coeffs


# ---------------------------------------------------------------------------
# GLM fit of log fold changes
# ---------------------------------------------------------------------------


def grid_fit_beta(
    counts, size_factors, X, disp, min_mu=0.5, grid_length=60, min_beta=-30, max_beta=30
):
    """Two-pass 2D grid search for the two GLM coefficients."""
    x_grid = np.linspace(min_beta, max_beta, grid_length)
    y_grid = np.linspace(min_beta, max_beta, grid_length)
    ll = np.zeros((grid_length, grid_length))

    def loss(beta):
        mu = np.maximum(size_factors[:, None] * np.exp(X @ beta.T), min_mu)
        return vec_nb_nll(counts, mu, disp) + 0.5 * (1e-6 * beta**2).sum(1)

    for i, x in enumerate(x_grid):
        ll[i, :] = loss(np.array([[x, y] for y in y_grid]))
    i0, j0 = np.unravel_index(np.argmin(ll), ll.shape)
    delta = x_grid[1] - x_grid[0]
    fx = np.linspace(x_grid[i0] - delta, x_grid[i0] + delta, grid_length)
    fy = np.linspace(y_grid[j0] - delta, y_grid[j0] + delta, grid_length)
    for i, x in enumerate(fx):
        ll[i, :] = loss(np.array([[x, y] for y in fy]))
    i0, j0 = np.unravel_index(np.argmin(ll), ll.shape)
    return np.array([fx[i0], fy[j0]])


def irls_solver(
    counts: np.ndarray,
    size_factors: np.ndarray,
    X: np.ndarray,
    disp: float,
    min_mu: float = 0.5,
    beta_tol: float = 1e-8,
    min_beta: float = -30,
    max_beta: float = 30,
    maxiter: int = 250,
):
    """Fit the NB GLM ``log(mu / s) = X beta`` for one gene.

    Returns (beta, unthresholded mu, hat-matrix diagonal, converged).
    """
    p = X.shape[1]
    if np.linalg.matrix_rank(X) == p:
        Q, R = np.linalg.qr(X)
        y = np.log(counts / size_factors + 0.1)
        beta_init = solve(R, Q.T @ y)
    else:
        beta_init = np.zeros(p)
        beta_init[0] = np.log(counts / size_factors).mean()
    beta = beta_init

    dev, dev_ratio = 1000.0, 1.0
    ridge = np.diag(np.repeat(RIDGE, p))
    mu = np.maximum(size_factors * np.exp(X @ beta), min_mu)
    converged = True
    i = 0
    while dev_ratio > beta_tol:
        W = mu / (1.0 + mu * disp)
        z = np.log(mu / size_factors) + (counts - mu) / mu
        H = (X.T * W) @ X + ridge
        beta_hat = solve(H, X.T @ (W * z), assume_a="pos")
        i += 1
        if (np.abs(beta_hat) > max_beta).sum() > 0 or i >= maxiter:
            # pyDESeq2 >= 0.6: no min_mu floor inside the optimizer objective, and
            # the bounds are on the log2 scale (converted to natural log)
            def f(b):
                mu_ = size_factors * np.exp(X @ b)
                return nb_nll(counts, mu_, disp) + 0.5 * (ridge @ b**2).sum()

            def df(b):
                mu_ = size_factors * np.exp(X @ b)
                return (
                    -X.T @ counts
                    + ((1 / disp + counts) * mu_ / (1 / disp + mu_)) @ X
                    + ridge @ b
                )

            res = minimize(
                f,
                beta_init,
                jac=df,
                method="L-BFGS-B",
                bounds=[(min_beta * np.log(2), max_beta * np.log(2))] * p,
            )
            beta = res.x
            mu = np.maximum(size_factors * np.exp(X @ beta), min_mu)
            converged = res.success
            if not res.success and p <= 2:
                beta = grid_fit_beta(counts, size_factors, X, disp)
                mu = np.maximum(size_factors * np.exp(X @ beta), min_mu)
            break
        beta = beta_hat
        mu = np.maximum(size_factors * np.exp(X @ beta), min_mu)
        old_dev = dev
        dev = -2 * nb_nll(counts, mu, disp)
        dev_ratio = np.abs(dev - old_dev) / (np.abs(dev) + 0.1)

    W = mu / (1.0 + mu * disp)
    H = np.einsum("ij,jk,ki->i", X, np.linalg.inv((X.T * W[None, :]) @ X + ridge), X.T)
    H = np.sqrt(W) * H * np.sqrt(W)
    mu = size_factors * np.exp(X @ beta)
    return beta, mu, H, converged


def _irls_all(counts, size_factors, X, disp, min_mu, beta_tol):
    res = [
        irls_solver(counts[:, g], size_factors, X, disp[g], min_mu, beta_tol)
        for g in range(counts.shape[1])
    ]
    beta, mu, H, conv = (np.array(r) for r in zip(*res))
    return beta, mu.T, H.T, conv


def _alpha_mle_all(counts, X, mu, alpha_hat, min_disp, max_disp, prior_disp_var=None):
    res = [
        fit_alpha_mle(
            counts[:, g], X, mu[:, g], alpha_hat[g], min_disp, max_disp, prior_disp_var
        )
        for g in range(counts.shape[1])
    ]
    disp, conv = (np.array(r) for r in zip(*res))
    return np.clip(disp, min_disp, max_disp), conv


# ---------------------------------------------------------------------------
# Cook's distances
# ---------------------------------------------------------------------------


def trimmed_cell_variance(counts: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """Max over design cells of a trimmed, rescaled within-cell variance."""
    trimratio = (1 / 3, 1 / 4, 1 / 8)

    def trimfn(x):
        return 2 if x >= 23.5 else 1 if x >= 3.5 else 0

    levels, ns = np.unique(cells, return_counts=True)
    ns = dict(zip(levels, ns))
    order = pd.unique(cells)
    sqerror = np.zeros_like(counts)
    for lvl in order:
        m = cells == lvl
        sqerror[m, :] = (
            counts[m, :]
            - trimmed_mean(counts[m, :], trim=trimratio[trimfn(ns[lvl])], axis=0)[
                None, :
            ]
        )
    sqerror **= 2
    var = np.zeros((len(order), counts.shape[1]))
    for i, lvl in enumerate(order):
        m = cells == lvl
        scale = [2.04, 1.86, 1.51][trimfn(ns[lvl])]
        var[i] = scale * trimmed_mean(
            sqerror[m, :], trim=trimratio[trimfn(ns[lvl])], axis=0
        )
    return var.max(axis=0)


def robust_method_of_moments_disp(normed_counts: np.ndarray, design: pd.DataFrame):
    """Trimmed method-of-moments dispersions, used only for Cook's distances."""
    three_or_more = n_or_more_replicates(design, 3)
    if three_or_more.any():
        sub = design.loc[three_or_more]
        cells = sub.groupby(list(sub.columns)).ngroup().to_numpy()
        v = trimmed_cell_variance(normed_counts[three_or_more, :], cells)
    else:
        rm = trimmed_mean(normed_counts, trim=0.125, axis=0)
        v = 1.51 * trimmed_mean((normed_counts - rm) ** 2, trim=0.125, axis=0)
    m = normed_counts.mean(axis=0)
    return np.maximum((v - m) / m**2, 0.04)


# ---------------------------------------------------------------------------
# Full fit
# ---------------------------------------------------------------------------


@dataclass
class DeseqFit:
    """Result of :func:`fit_deseq2`. Per-gene arrays cover all genes (NaN if all-zero)."""

    genes: pd.Index
    counts: np.ndarray  # samples x genes, original (outliers not replaced)
    design: pd.DataFrame
    size_factors: np.ndarray
    normed_means: np.ndarray
    genewise_dispersions: np.ndarray
    fitted_dispersions: np.ndarray
    dispersions: np.ndarray
    lfc: np.ndarray  # genes x coefficients, natural log
    cooks_outlier: np.ndarray
    new_all_zero: np.ndarray
    prior_disp_var: float
    trend_coeffs: np.ndarray | None
    min_mu: float = 0.5


def _dispersions_and_lfc(counts, design, sf, trend_fn, prior, opts, normed_means=None):
    """Steps 2-7 on genes that are not all zero. ``trend_fn``/``prior`` reused on refit.

    ``normed_means`` can be passed to reuse means computed on the full count matrix
    (summation order changes the last bit, which matters for flat likelihoods).
    """
    X = design.to_numpy(float)
    n, p = X.shape
    normed = counts / sf[:, None]
    alpha_hat = np.clip(
        np.minimum(
            fit_rough_dispersions(normed, X), fit_moments_dispersions(normed, sf)
        ),
        opts["min_disp"],
        opts["max_disp"],
    )
    if len(design.value_counts()) == p:
        # Solved gene by gene on purpose: for genes with a flat dispersion likelihood,
        # last-bit differences in mu_hat (batched vs per-gene LAPACK calls) can move
        # L-BFGS-B to another local optimum. This matches pyDESeq2 bit for bit.
        mu_hat = np.column_stack(
            [sf * (X @ lstsq(X, normed[:, g])[0]) for g in range(normed.shape[1])]
        )
        mu_hat = np.maximum(mu_hat, opts["min_mu"])
    else:
        _, mu_hat, _, _ = _irls_all(
            counts, sf, X, alpha_hat, opts["min_mu"], opts["beta_tol"]
        )
        # pyDESeq2 >= 0.6 floors the starting means here as well
        mu_hat = np.maximum(mu_hat, opts["min_mu"])
    genewise, _ = _alpha_mle_all(
        counts, X, mu_hat, alpha_hat, opts["min_disp"], opts["max_disp"]
    )

    if normed_means is None:
        normed_means = normed.mean(0)
    trend_coeffs = None
    if trend_fn is None:
        trend_coeffs = (
            fit_parametric_trend(genewise, normed_means)
            if opts["fit_type"] == "parametric"
            else None
        )
        if trend_coeffs is None:
            mean_disp = trim_mean(genewise[genewise > 10 * opts["min_disp"]], 0.001)
            trend_fn = lambda m: np.full_like(m, mean_disp)
        else:
            a0, a1 = trend_coeffs
            trend_fn = lambda m: a0 + a1 / m
    fitted = trend_fn(normed_means)

    if prior is None:
        if n - p <= 3:
            import warnings

            warnings.warn(
                "Residual degrees of freedom <= 3: dispersion prior is imprecise.",
                UserWarning,
                stacklevel=3,
            )
        residuals = np.log(genewise) - np.log(fitted)
        above = genewise >= 100 * opts["min_disp"]
        squared_logres = mean_absolute_deviation(residuals[above]) ** 2
        prior_var = max(squared_logres - polygamma(1, (n - p) / 2), 0.25)
        prior = (squared_logres, prior_var)
    squared_logres, prior_var = prior

    dispersions, _ = _alpha_mle_all(
        counts, X, mu_hat, fitted, opts["min_disp"], opts["max_disp"], prior_var
    )
    outlier = np.log(genewise) > np.log(fitted) + 2 * np.sqrt(squared_logres)
    dispersions[outlier] = genewise[outlier]

    lfc, mu, hat, _ = _irls_all(
        counts, sf, X, dispersions, opts["min_mu"], opts["beta_tol"]
    )
    return {
        "normed_means": normed_means,
        "genewise": genewise,
        "fitted": fitted,
        "dispersions": dispersions,
        "lfc": lfc,
        "mu": mu,
        "hat": hat,
        "trend_fn": trend_fn,
        "trend_coeffs": trend_coeffs,
        "prior": prior,
    }


def _median_of_ratios(Y: np.ndarray) -> np.ndarray:
    """Median-of-ratios size factors of a samples x genes count array."""
    with np.errstate(divide="ignore"):
        log_counts = np.log(Y)
    logmeans = log_counts.mean(axis=0)
    usable = np.isfinite(logmeans)
    if not usable.any():
        raise ValueError("Every gene has a zero count: median-of-ratios is undefined.")
    return np.exp(np.median(log_counts[:, usable] - logmeans[usable], axis=1))


def estimate_size_factors(counts: pd.DataFrame) -> pd.Series:
    """Size factors of the samples with the median-of-ratios method of DESeq2.

    Each sample's size factor is the median, over the genes without a zero count in
    any sample, of the ratio of its count to the gene's geometric mean across samples.
    Same as ``estimateSizeFactors`` in DESeq2 and ``DeseqDataSet.fit_size_factors`` in
    pyDESeq2.

    :param pd.DataFrame counts: samples x genes raw counts (non-negative integers).
    :return: size factor per sample (index of ``counts``), named ``'size_factor'``.

    Example::

        size_factors = estimate_size_factors(counts)
        normalized = counts.div(size_factors, axis=0)
    """
    sf = _median_of_ratios(counts.to_numpy().astype(int))
    return pd.Series(sf, index=counts.index, name="size_factor")


def normalize_counts(counts: pd.DataFrame) -> pd.DataFrame:
    """Counts divided by the median-of-ratios size factors of their sample.

    Same as ``counts(dds, normalized=TRUE)`` in DESeq2 and the ``normed_counts`` layer
    of pyDESeq2. The result is not log-transformed.

    :param pd.DataFrame counts: samples x genes raw counts (non-negative integers).
    :return: samples x genes normalized counts.
    """
    return counts.div(estimate_size_factors(counts), axis=0)


def variance_stabilizing_transformation(
    counts: pd.DataFrame,
    group: pd.Series | None = None,
    fit_type: str = "parametric",
) -> pd.DataFrame:
    """Variance stabilizing transformation (VST) of raw counts as in DESeq2.

    Normalized counts are transformed with the dispersion-mean trend
    ``a0 + a1 / mean`` so that their variance no longer depends on the mean. The values
    are on a log2-like scale and are meant for distances, PCA, clustering and heatmaps,
    not for differential testing. Same as ``varianceStabilizingTransformation`` in
    DESeq2 and ``DeseqDataSet.vst`` in pyDESeq2.

    :param pd.DataFrame counts: samples x genes raw counts (non-negative integers).
    :param pd.Series group: group per sample (index of ``counts``) to fit the
        dispersions with the design ``~group``. If ``None`` (default, ``blind=TRUE`` in
        DESeq2) an intercept-only design is used, so the transformation does not know
        the groups.
    :param str fit_type: ``'parametric'`` (default) or ``'mean'`` dispersion trend.
        If the parametric trend cannot be fitted the mean is used, as in
        :func:`fit_deseq2`.
    :return: samples x genes VST values; NaN for genes with only zero counts if the
        mean trend is used.
    """
    if group is None:
        design = pd.DataFrame({"Intercept": 1.0}, index=counts.index)
    else:
        group = group.loc[counts.index].astype(str)
        levels = sorted(group.unique())
        design = pd.DataFrame({"Intercept": 1.0}, index=counts.index)
        for lv in levels[1:]:
            design[f"group[T.{lv}]"] = (group == lv).astype(float)
    fit = fit_deseq2(counts, design, fit_type=fit_type, refit_cooks=False)
    normed = counts.to_numpy(float) / fit.size_factors[:, None]
    if fit.trend_coeffs is not None:
        a0, a1 = fit.trend_coeffs
        vst = np.log2(
            (
                1
                + a1
                + 2 * a0 * normed
                + 2 * np.sqrt(a0 * normed * (1 + a1 + a0 * normed))
            )
            / (4 * a0)
        )
    else:
        genewise = fit.genewise_dispersions
        genewise = genewise[np.isfinite(genewise)]
        mean_disp = trim_mean(genewise[genewise > 10 * 1e-8], 0.001)
        vst = (
            2 * np.arcsinh(np.sqrt(mean_disp * normed)) - np.log(mean_disp) - np.log(4)
        ) / np.log(2)
    return pd.DataFrame(vst, index=counts.index, columns=counts.columns)


def fit_deseq2(
    counts: pd.DataFrame,
    design: pd.DataFrame,
    *,
    fit_type: str = "parametric",
    min_mu: float = 0.5,
    min_disp: float = 1e-8,
    max_disp: float = 10.0,
    refit_cooks: bool = True,
    min_replicates: int = 7,
    beta_tol: float = 1e-8,
) -> DeseqFit:
    """Fit size factors, dispersions and LFCs (pyDESeq2 ``DeseqDataSet.deseq2()``).

    :param counts: samples x genes raw counts (non-negative integers).
    :param design: samples x coefficients design matrix incl. intercept, same index.
    """
    if not counts.index.equals(design.index):
        raise ValueError("counts and design must have the same sample index.")
    genes = counts.columns
    Y = counts.to_numpy().astype(int)
    X = design.to_numpy(float)
    n, p = X.shape
    opts = {
        "fit_type": fit_type,
        "min_mu": min_mu,
        "min_disp": min_disp,
        "max_disp": max(max_disp, n),
        "beta_tol": beta_tol,
    }

    # 1. size factors (median of ratios)
    sf = _median_of_ratios(Y)

    # 2.-7. on non-zero genes
    nz = ~(Y == 0).all(axis=0)
    normed_means = (Y / sf[:, None]).mean(0)
    fit = _dispersions_and_lfc(Y[:, nz], design, sf, None, None, opts, normed_means[nz])

    G = Y.shape[1]

    def full(values, fill=np.nan):
        out = np.full((G,) + values.shape[1:], fill, dtype=float)
        out[nz] = values
        return out

    genewise = full(fit["genewise"])
    fitted = full(fit["fitted"])
    dispersions = full(fit["dispersions"])
    lfc = full(fit["lfc"])

    # 8. Cook's distances
    rob_disp = robust_method_of_moments_disp((Y / sf[:, None])[:, nz], design)
    mu = fit["mu"]
    cooks_nz = (Y[:, nz] - mu) ** 2 / (mu + rob_disp[None, :] * mu**2) / p
    cooks_nz *= fit["hat"] / (1 - fit["hat"]) ** 2
    cooks = np.full((n, G), np.nan)
    cooks[:, nz] = cooks_nz
    cutoff = f_dist.ppf(0.99, p, n - p)

    new_all_zero = np.zeros(G, dtype=bool)
    refitted = np.zeros(G, dtype=bool)
    replace_cooks = None
    if refit_cooks:
        replaceable = n_or_more_replicates(design, min_replicates)
        if replaceable.any():
            with np.errstate(invalid="ignore"):
                idx = cooks > cutoff
            replaced = idx.any(axis=0)
            if replaced.any():
                Y_ref = Y[:, replaced].copy()
                tbm = trimmed_mean(Y_ref / sf[:, None], trim=0.2, axis=0)
                replacement = (tbm[None, :] * sf[:, None]).astype(int)
                mask = replaceable[:, None] & idx[:, replaced]
                Y_ref[mask] = replacement[mask]

                all_zero = (Y_ref == 0).all(axis=0)
                new_all_zero[np.where(replaced)[0][all_zero]] = True
                refitted = replaced & ~new_all_zero
                normed_means[new_all_zero] = 0
                lfc[new_all_zero] = 0
                if refitted.any():
                    sub = _dispersions_and_lfc(
                        Y_ref[:, ~all_zero],
                        design,
                        sf,
                        fit["trend_fn"],
                        fit["prior"],
                        opts,
                    )
                    normed_means[refitted] = sub["normed_means"]
                    lfc[refitted] = sub["lfc"]
                    genewise[refitted] = sub["genewise"]
                    fitted[refitted] = sub["fitted"]
                    dispersions[refitted] = sub["dispersions"]
                    replace_cooks = cooks.copy()
                    replace_cooks[np.ix_(replaceable, refitted)] = 0.0

    # Cook's outlier flag used to filter p-values
    use_for_max = n_or_more_replicates(design, 3)
    layer = replace_cooks if replace_cooks is not None else cooks
    with np.errstate(invalid="ignore"):
        outlier = (layer[use_for_max, :] > cutoff).any(axis=0)
    if design.shape[1] == 2 and len(design.value_counts()) == 2:
        # two-level design only (pyDESeq2 >= 0.6): drop the flag if the max-Cook's
        # sample is not among the 3 largest counts
        pos = cooks[:, outlier].argmax(0)
        Yo = Y[:, outlier]
        outlier[outlier] = (Yo > Yo[pos, np.arange(len(pos))]).sum(axis=0) < 3

    return DeseqFit(
        genes=genes,
        counts=Y,
        design=design,
        size_factors=sf,
        normed_means=normed_means,
        genewise_dispersions=genewise,
        fitted_dispersions=fitted,
        dispersions=dispersions,
        lfc=lfc,
        cooks_outlier=outlier,
        new_all_zero=new_all_zero,
        prior_disp_var=float(fit["prior"][1]),
        trend_coeffs=fit["trend_coeffs"],
        min_mu=min_mu,
    )


# ---------------------------------------------------------------------------
# Wald test and p-value adjustment
# ---------------------------------------------------------------------------


def independent_filtering(pvalues: np.ndarray, base_mean: np.ndarray, alpha: float):
    """BH-adjusted p-values after filtering on base mean (DESeq2 independent filtering)."""
    lower = np.mean(base_mean == 0)
    upper = 0.95 if lower < 0.95 else 1
    theta = np.linspace(lower, upper, 50)
    cutoffs = np.quantile(base_mean, theta)
    result = np.full((len(pvalues), len(theta)), np.nan)
    for i, cutoff in enumerate(cutoffs):
        use = (base_mean >= cutoff) & ~np.isnan(pvalues)
        if use.any():
            result[use, i] = false_discovery_control(pvalues[use], method="bh")
    num_rej = (result < alpha).sum(axis=0).astype(int)
    lowess_res = lowess(theta, num_rej, frac=1 / 5)
    j = 0
    if num_rej.max() > 10:
        residual = num_rej[num_rej > 0] - lowess_res[num_rej > 0]
        thresh = lowess_res.max() - np.sqrt(np.mean(residual**2))
        if np.any(num_rej > thresh):
            j = int(np.where(num_rej > thresh)[0][0])
    return result[:, j]


def wald_test(
    fit: DeseqFit,
    contrast: np.ndarray,
    *,
    alpha: float = 0.05,
    cooks_filter: bool = True,
    independent_filter: bool = True,
    shrink_coeff: int | None = None,
    adapt: bool = True,
) -> pd.DataFrame:
    """Two-sided Wald test of ``contrast @ beta == 0`` (pyDESeq2 ``DeseqStats.summary``).

    With ``shrink_coeff`` (column index in the design), log2FoldChange and lfcSE are then
    replaced by the apeGLM-shrunken coefficient and its SE (``DeseqStats.lfc_shrink``);
    stat, pvalue and padj stay those of the unshrunken Wald test. As in pyDESeq2 the
    shrunken coefficient is reported as is, so the contrast should equal that
    coefficient's indicator vector.

    Returns columns baseMean, log2FoldChange, lfcSE, stat, pvalue, padj (log2 scale).
    """
    X = fit.design.to_numpy(float)
    c = np.asarray(contrast, dtype=float)
    p = X.shape[1]
    G = len(fit.genes)
    se = np.full(G, np.nan)
    stat = np.full(G, np.nan)

    ok = np.isfinite(fit.lfc).all(axis=1) & np.isfinite(fit.dispersions)
    lfc = fit.lfc[ok]
    # floored at min_mu like pyDESeq2 >= 0.6
    mu = np.maximum(
        np.exp(X @ lfc.T) * fit.size_factors[:, None], fit.min_mu
    )  # samples x genes
    W = mu / (1 + mu * fit.dispersions[ok][None, :])
    M = np.einsum("ni,ng,nj->gij", X, W, X)
    H = np.linalg.inv(M + np.diag(np.repeat(RIDGE, p))[None])
    Hc = H @ c
    se_ok = np.sqrt(np.einsum("gi,gij,gj->g", Hc, M, Hc))
    se[ok] = se_ok
    stat[ok] = (lfc @ c) / se_ok
    pvalue = 2 * norm.sf(np.abs(stat))

    se[fit.new_all_zero] = 0.0
    stat[fit.new_all_zero] = 0.0
    pvalue[fit.new_all_zero] = 1.0

    if cooks_filter:
        pvalue[fit.cooks_outlier] = np.nan
    if independent_filter:
        padj = independent_filtering(pvalue, fit.normed_means, alpha)
    else:
        padj = np.full(G, np.nan)
        keep = ~np.isnan(pvalue)
        padj[keep] = false_discovery_control(pvalue[keep], method="bh")

    log2fc = fit.lfc @ c / np.log(2)
    if shrink_coeff is not None:
        shrunk, shrunk_se, _ = lfc_shrink(fit, shrink_coeff, se, adapt=adapt)
        log2fc = shrunk / np.log(2)
        se = shrunk_se

    return pd.DataFrame(
        {
            "baseMean": fit.normed_means,
            "log2FoldChange": log2fc,
            "lfcSE": se / np.log(2),
            "stat": stat,
            "pvalue": pvalue,
            "padj": padj,
        },
        index=fit.genes,
    )


# --------------------------------------------------------------------------------
# approximate posterior estimation for General Linear Model (apeGLM) LFC shrinkage
# --------------------------------------------------------------------------------


def nbinom_fn(
    beta, X, counts, size, offset, prior_no_shrink_scale, prior_scale, shrink_index=1
):
    """Negative log posterior: NB likelihood + Normal(0, 15) on unshrunken coefficients
    + Cauchy(0, ``prior_scale``) on the shrunken one (up to constants)."""
    shrink_mask = np.zeros(X.shape[-1])
    shrink_mask[shrink_index] = 1
    no_shrink_mask = 1 - shrink_mask
    xbeta = X @ beta
    prior = (
        (beta * no_shrink_mask) ** 2 / (2 * prior_no_shrink_scale**2)
    ).sum() + np.log1p((beta[shrink_index] / prior_scale) ** 2)
    nll = (
        counts * xbeta
        - (counts + size) * np.logaddexp(0, xbeta + offset - np.log(size))
    ).sum(axis=0)
    return prior - nll


def grid_fit_shrink_beta(
    counts,
    offset,
    X,
    size,
    prior_no_shrink_scale,
    prior_scale,
    scale_cnst,
    grid_length=60,
    min_beta=-30,
    max_beta=30,
):
    """Two-pass 2D grid search of :func:`nbinom_fn` (fallback, two coefficients only)."""
    x_grid = np.linspace(min_beta, max_beta, grid_length)
    y_grid = np.linspace(min_beta, max_beta, grid_length)
    ll = np.zeros((grid_length, grid_length))

    def loss(beta):
        return (
            nbinom_fn(beta, X, counts, size, offset, prior_no_shrink_scale, prior_scale)
            / scale_cnst
        )

    for i, x in enumerate(x_grid):
        for j, y in enumerate(y_grid):
            ll[i, j] = loss(np.array([x, y]))
    i0, j0 = np.unravel_index(np.argmin(ll), ll.shape)
    delta = x_grid[1] - x_grid[0]
    fx = np.linspace(x_grid[i0] - delta, x_grid[i0] + delta, grid_length)
    fy = np.linspace(y_grid[j0] - delta, y_grid[j0] + delta, grid_length)
    for i, x in enumerate(fx):
        for j, y in enumerate(fy):
            ll[i, j] = loss(np.array([x, y]))
    i0, j0 = np.unravel_index(np.argmin(ll), ll.shape)
    return np.array([fx[i0], fy[j0]])


def nbinom_glm_shrink(
    X, counts, size, offset, prior_no_shrink_scale, prior_scale, shrink_index=1
):
    """MAP coefficients of one gene under the apeGLM prior.

    Returns (beta, inverse Hessian at beta, converged).
    """
    p = X.shape[-1]
    shrink_mask = np.zeros(p)
    shrink_mask[shrink_index] = 1
    no_shrink_mask = 1 - shrink_mask
    beta_init = np.ones(p) * 0.1 * (-1) ** np.arange(p)

    # Rescale the objective by its value at 0 to help the optimizer
    scale_cnst = max(
        nbinom_fn(
            np.zeros(p),
            X,
            counts,
            size,
            offset,
            prior_no_shrink_scale,
            prior_scale,
            shrink_index,
        ),
        1,
    )

    def f(beta, cnst=scale_cnst):
        return (
            nbinom_fn(
                beta,
                X,
                counts,
                size,
                offset,
                prior_no_shrink_scale,
                prior_scale,
                shrink_index,
            )
            / cnst
        )

    def df(beta, cnst=scale_cnst):
        xbeta = X @ beta
        d_neg_prior = (
            beta * no_shrink_mask / prior_no_shrink_scale** 2
            + 2 * beta * shrink_mask / (prior_scale**2 + beta[shrink_index] ** 2)
        )
        d_nll = (counts - (counts + size) * expit(xbeta + offset - np.log(size))) @ X
        return (d_neg_prior - d_nll) / cnst

    def ddf(beta, cnst=scale_cnst):
        xbeta = X @ beta
        prob = expit(xbeta + offset - np.log(size))
        frac = (counts + size) * prob * (1 - prob)
        h11 = 1 / prior_no_shrink_scale**2
        h22 = (
            2
            * (prior_scale**2 - beta[shrink_index] ** 2)
            / (prior_scale**2 + beta[shrink_index] ** 2) ** 2
        )
        # prior curvature on the diagonal only (pyDESeq2 >= 0.6; 0.5.x broadcast it
        # over the rows, which changed the reported SE)
        h = np.diag(no_shrink_mask * h11 + shrink_mask * h22)
        return 1 / cnst * ((X.T * frac) @ X + h)

    res = minimize(
        f, beta_init, jac=df, method="L-BFGS-B", options={"ftol": 1e-12, "gtol": 1e-8}
    )
    beta, converged = res.x, res.success
    if not converged and p == 2:
        beta = grid_fit_shrink_beta(
            counts, offset, X, size, prior_no_shrink_scale, prior_scale, scale_cnst
        )
    return beta, np.linalg.inv(ddf(beta, 1)), converged


def fit_prior_var(
    lfc: np.ndarray, se: np.ndarray, min_var=1e-6, max_var=400.0
) -> float:
    """Empirical-Bayes variance of the LFC prior from MLE LFCs and their Wald SEs.

    Solves ``sum w (S - D) / sum w = a`` with ``S = lfc**2``, ``D = se**2`` and
    ``w = 1 / (2 (a + D)**2)`` for ``a``.
    """
    keep = ~np.isnan(lfc)
    S, D = lfc[keep] ** 2, se[keep] ** 2

    def objective(a):
        coeff = 1 / (2 * (a + D) ** 2)
        return ((S - D) * coeff).sum() / coeff.sum() - a

    if objective(min_var) < 0:
        return min_var
    return root_scalar(objective, bracket=(min_var, max_var)).root


def lfc_shrink(fit: DeseqFit, coeff_idx: int, se: np.ndarray, adapt: bool = True):
    """apeGLM shrinkage of design coefficient ``coeff_idx`` (natural log scale).

    :param se: Wald standard errors of that coefficient (natural log), from the
        unshrunken fit; used to estimate the prior scale when ``adapt``.
    :return: (shrunken LFC, its SE, converged) for all genes. Genes where the fit gives
        non-finite values keep their MLE LFC and Wald SE.
    """
    X = fit.design.to_numpy(float)
    nz = ~(fit.counts == 0).all(axis=0)
    size = 1.0 / fit.dispersions[nz]
    offset = np.log(fit.size_factors)
    prior_scale = 1.0
    if adapt:
        prior_scale = min(np.sqrt(fit_prior_var(fit.lfc[:, coeff_idx], se)), 1)

    res = [
        nbinom_glm_shrink(
            X, fit.counts[:, g], size[i], offset, 15, prior_scale, coeff_idx
        )
        for i, g in enumerate(np.where(nz)[0])
    ]
    beta, inv_hess, conv = zip(*res)
    new_lfc = np.array(beta)[:, coeff_idx]
    new_se = np.sqrt(np.abs(np.array(inv_hess)[:, coeff_idx, coeff_idx]))
    valid = np.isfinite(new_lfc) & np.isfinite(new_se)
    if not valid.all():
        import warnings

        warnings.warn(
            f"{(~valid).sum()} gene(s) had non-finite values during LFC "
            "shrinkage; their LFCs and SEs were not updated.",
            UserWarning,
            stacklevel=2,
        )

    lfc_out = fit.lfc[:, coeff_idx].copy()
    se_out = np.asarray(se, dtype=float).copy()
    idx = np.where(nz)[0][valid]
    lfc_out[idx] = new_lfc[valid]
    se_out[idx] = new_se[valid]
    converged = np.full(len(fit.genes), np.nan)
    converged[nz] = conv
    return lfc_out, se_out, converged


# ---------------------------------------------------------------------------
# acore-style interface
# ---------------------------------------------------------------------------


def run_deseq2_wald(
    df: pd.DataFrame,
    condition1: str,
    condition2: str,
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    group: str = "group",
    cooks_filter: bool = True,
    independent_filter: bool = True,
    shrink_lfc: bool = False,
    reference: str | None = None,
    **fit_kwargs,
) -> pd.DataFrame:
    """DESeq2 Wald test of ``condition1`` vs ``condition2`` for every gene.

    Mirrors :func:`acore.differential_regulation.run_ttest`: ``df`` has samples as rows,
    gene identifiers as columns of raw counts plus a ``group`` column. All groups in
    ``df`` are used to fit dispersions (``~group``); the reported log2 fold change is
    ``condition1`` over ``condition2``.

    :param shrink_lfc: report apeGLM-shrunken log2FC and lfcSE (p-values unchanged).
        Shrinkage acts on a design coefficient, so ``condition2`` must be the reference
        level; it becomes the reference automatically when ``reference`` is None.
    :param reference: reference level of the design. Default: ``condition2`` when
        ``shrink_lfc``, otherwise the first level in sort order (pyDESeq2's default).

    :param fit_kwargs: passed to :func:`fit_deseq2` (``refit_cooks``, ``min_replicates``, ...).
    :return: one row per gene with 'identifier', 'group1', 'group2', 'baseMean',
        'log2FC', 'lfcSE', 'stat', 'pvalue', 'padj', 'rejected', 'FC',
        '-log10 pvalue', 'correction' and 'Method'. A ``pvalue`` of 0 (underflow) gives
        a finite '-log10 pvalue' of about 307.65.
    """
    drop_cols = drop_cols or []
    df = df.drop(columns=drop_cols)
    groups = df[group].astype(str)
    levels = list(pd.unique(groups))
    for cond in (condition1, condition2):
        if cond not in levels:
            raise ValueError(f"{cond!r} not found in column {group!r}.")
    # Treatment coding. The contrast selects condition1 - condition2, so without
    # shrinkage the fit does not depend on which pair is compared.
    if reference is None:
        reference = condition2 if shrink_lfc else min(levels)
    if reference not in levels:
        raise ValueError(f"reference {reference!r} not found in column {group!r}.")
    if shrink_lfc and reference != condition2:
        raise ValueError("shrink_lfc needs condition2 as reference level.")
    levels = [reference] + sorted(lv for lv in levels if lv != reference)
    design = pd.DataFrame({"Intercept": 1.0}, index=df.index)
    for lv in levels[1:]:
        design[f"{group}[T.{lv}]"] = (groups == lv).astype(float)

    def indicator(level):
        e = np.zeros(design.shape[1])
        if level != levels[0]:
            e[levels.index(level)] = 1.0
        return e

    contrast = indicator(condition1) - indicator(condition2)

    counts = df.drop(columns=[group])
    fit = fit_deseq2(counts, design, **fit_kwargs)
    res = wald_test(
        fit,
        contrast,
        alpha=alpha,
        cooks_filter=cooks_filter,
        independent_filter=independent_filter,
        shrink_coeff=levels.index(condition1) if shrink_lfc else None,
    )

    res = res.rename(columns={"log2FoldChange": "log2FC"})
    res.index.name = "identifier"
    res = res.reset_index()
    res.insert(1, "group1", condition1)
    res.insert(2, "group2", condition2)
    res["rejected"] = (res["padj"] < alpha).fillna(False).astype(bool)
    res["FC"] = np.power(2, res["log2FC"])
    # p-values below the smallest positive double underflow to 0: cap -log10 pvalue
    # (at about 307.65) so that it stays finite for plots
    res["-log10 pvalue"] = -np.log10(res["pvalue"].clip(lower=np.finfo(float).tiny))
    res["correction"] = (
        "independent filtering + FDR BH" if independent_filter else "FDR correction BH"
    )
    res["Method"] = "DESeq2 Wald test" + (
        " (apeGLM-shrunken LFC)" if shrink_lfc else ""
    )
    return res
