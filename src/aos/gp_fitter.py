import functools
import os
import sys
import time
from dataclasses import dataclass
from datetime import timedelta

import numpy as np
import pandas as pd
from joblib import Parallel, delayed, parallel_config
from scipy.linalg import null_space
from scipy.optimize import minimize
from scipy.special import digamma, polygamma, softmax
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

_SEED = 1337
_LENGTHSCALES = np.logspace(np.log10(0.05), np.log10(2.0), 8)  # time on [0, 1]
_RATIOS = np.concatenate([[0.0], np.logspace(-2, 3, 21)])  # signal-to-noise, 0 = no GP
_WEIGHTS = (0.0, 0.3, 1.0, 3.0)  # group terms relative to the time curve
_D0_MAX = 1e6  # prior degrees of freedom, "infinite" = noise fixed at the trend
_EPS = 1e-12
_LR_TOL = 1e-8


@dataclass
class _Grid:
    Q: np.ndarray  # orthonormal basis orthogonal to the fixed effects
    shapes: list  # (lengthscale, spacing, a, b)
    A: tuple  # (time, group, mask) per sample


def _logger(label, logfile):
    start = time.monotonic()

    def log(msg):
        elapsed = timedelta(seconds=round(time.monotonic() - start))
        line = f"{label}: {msg} (elapsed {elapsed})"
        print(line, file=sys.stderr, flush=True)
        with open(logfile, "a") as f:
            print(line, file=f)

    return log


def _make_grid(Q, spacing, A, a_weights=(0.0,), b_weights=(0.0,)):
    shapes = [(ls, spacing, a, b) for ls in _LENGTHSCALES for a in a_weights for b in b_weights]
    return _Grid(Q, shapes, A)


def _pos(t, spacing):
    """Time on [0, 1]: as is (continuous), or ordinal levels placed by spacing."""
    if spacing is None:
        return t
    return np.concatenate([[0.0], np.cumsum(spacing)])[t.astype(int)]


def _kernel(shape, A, B):
    """Time RBF + a * group offset + b * group-specific time curve.
    A, B: (time, group, mask) per sample; group terms are masked out at a common baseline."""
    ls, spacing, a, b = shape
    (ta, ga, ma), (tb, gb, mb) = A, B
    Kt = np.exp(-0.5 * np.subtract.outer(_pos(ta, spacing), _pos(tb, spacing)) ** 2 / ls**2)
    if ga is None:
        return Kt
    Kg = np.equal.outer(ga, gb) * np.outer(ma, mb)
    return Kt + a * Kg + b * Kt * Kg


def _trigamma_inverse(x):
    """limma's Newton iteration for the inverse of the trigamma function."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = polygamma(1, y)
        dif = tri * (1 - tri / x) / polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return y


def _trend(x, y, at, bins=20):
    """y smoothed over x: bin means over quantile bins of x, interpolated at at."""
    edges = np.quantile(x, np.linspace(0, 1, bins + 1))
    idx = np.clip(np.searchsorted(edges, x, side="right") - 1, 0, bins - 1)
    return np.interp(at, pd.Series(x).groupby(idx).median(), pd.Series(y).groupby(idx).mean())


def _residual_design(samplesheet, time_col, interaction=None):
    """Linear model for the noise variance: time as a factor (per interaction level) + the other covariates."""
    cells = samplesheet[time_col].astype(str)
    if interaction is not None:
        cells = cells + "_" + samplesheet[interaction].astype(str)
    other = samplesheet.drop(columns=[c for c in (time_col, interaction) if c is not None])
    return np.hstack([pd.get_dummies(cells).to_numpy(dtype=float), _fixed_effects(other)[:, 1:]])


def _noise_prior(Y, X, moderate=True):
    """Prior (d0, s0^2 per peak) on the noise variance, as limma's fitFDist on the residual
    variances of the linear model X, with s0^2 trended over mean accessibility. d0 = 0 is no moderation."""
    if not moderate:
        return 0.0, np.ones(len(Y))
    df = len(X) - np.linalg.matrix_rank(X)
    if df == 0:
        raise ValueError("No residual degrees of freedom for the noise variances: replicates per timepoint are needed.")
    R = Y - (Y @ X) @ np.linalg.pinv(X)
    s2 = (R**2).sum(axis=1) / df
    # (near) zero variance rows removal
    keep = s2 > _EPS
    e = np.log(s2[keep]) - digamma(df / 2) + np.log(df / 2)
    mean = Y.mean(axis=1)
    trend = _trend(mean[keep], e, mean)
    evar = np.mean((e - trend[keep]) ** 2) - polygamma(1, df / 2)
    if evar <= 0:
        return _D0_MAX, np.exp(trend)
    d0 = min(2 * _trigamma_inverse(evar), _D0_MAX)
    return d0, np.exp(trend + digamma(d0 / 2) - np.log(d0 / 2))


def _score(quad, m, prior):
    """Log likelihood in the noise variance part, s2 integrated out (up to a per-row constant).
    quad: rows x ratios, z' (rK + I)^-1 z."""
    d0, s0 = prior
    if d0 == 0:
        return -0.5 * m * np.log(quad / m + _EPS)
    return -0.5 * (m + d0) * np.log1p(quad / (d0 * s0[:, None]))


def _lml0(Z, prior):
    """Log likelihood without GP."""
    return _score((Z**2).sum(axis=1)[:, None], Z.shape[1], prior)[:, 0]


def _lml(Q, K, Z, prior, ratios):
    """Log likelihood of the rows of Z (projected data) under kernel K, per signal-to-noise ratio."""
    lam, U = np.linalg.eigh(Q.T @ K @ Q)
    lam_r = np.outer(np.clip(lam, 0, None), ratios)
    quad = ((Z @ U) ** 2) @ (1 / (1 + lam_r))
    return _score(quad, Q.shape[1], prior) - 0.5 * np.log1p(lam_r).sum(axis=0)


def _scan(grid, Z, prior, models=None):
    """Fit the rows of Z (projected data) over grid.shapes x _RATIOS, per model (a boolean mask over shapes).
    Returns per model: best log likelihood, best shape and ratio index."""
    models = models if models is not None else [np.ones(len(grid.shapes), bool)]
    fits = [
        (np.full(len(Z), -np.inf), np.zeros(len(Z), int), np.zeros(len(Z), int)) for _ in models
    ]
    for i, shape in enumerate(grid.shapes):
        lml = _lml(grid.Q, _kernel(shape, grid.A, grid.A), Z, prior, _RATIOS)
        r = lml.argmax(axis=1)
        v = lml[np.arange(len(Z)), r]
        for (b_lml, b_shape, b_ratio), on in zip(fits, models):
            if on[i]:
                up = v > b_lml
                b_lml[up], b_shape[up], b_ratio[up] = v[up], i, r[up]
    return fits


def _lr(lml_full, lml_null):
    lr = 2 * (lml_full - lml_null)
    return np.where(lr < _LR_TOL, 0.0, lr)

def _predict(Y, F, F_ref, grid, best_shape, best_ratio, B, prior):
    """Plug-in GLS posterior mean and std of the rows of Y at samples B, with fixed effects F_ref."""
    d0, s0 = prior
    m = grid.Q.shape[1]
    mean = np.empty((len(Y), len(B[0])))
    std = np.empty_like(mean)
    keys = best_shape * len(_RATIOS) + best_ratio
    for key in np.unique(keys):
        rows = np.flatnonzero(keys == key)
        shape, s = grid.shapes[key // len(_RATIOS)], _RATIOS[key % len(_RATIOS)]
        K, Kx = _kernel(shape, grid.A, grid.A), _kernel(shape, B, grid.A)
        Vi = np.linalg.inv(s * K + np.eye(len(K)))
        FV_inv = np.linalg.pinv(F.T @ Vi @ F)
        beta = FV_inv @ F.T @ Vi @ Y[rows].T
        R = Y[rows].T - F @ beta
        w = Vi @ R
        mean[rows] = (F_ref @ beta + s * Kx @ w).T
        G = F_ref - s * Kx @ Vi @ F
        var = (
            s * np.diag(_kernel(shape, B, B))
            - s**2 * np.sum((Kx @ Vi) * Kx, axis=1)
            + np.einsum("ij,jk,ik->i", G, FV_inv, G)
        )
        sigma2 = ((R * w).sum(axis=0) + d0 * s0[rows]) / (m + d0)
        std[rows] = np.sqrt(np.clip(np.outer(sigma2, var), 0, None))
    return mean, std

def _freedman_lane(Y, fitted, Q, prior, perms, rng):
    """perms permuted peaks, projected: a random peak's null fit plus its permuted residuals, and the peaks drawn.
    Moderated LRs depend on the residual scale, which permutation does not keep null-like (a permuted
    differential peak is far noisier than its s0^2): its sum of squares is drawn as s0^2 * m * F(m, d0)."""
    rows = rng.integers(len(Y), size=perms)
    cols = rng.permuted(np.tile(np.arange(Y.shape[1]), (perms, 1)), axis=1)
    R = (Y - fitted)[rows[:, None], cols] @ Q
    d0, s0 = prior
    if d0 > 0:
        m = Q.shape[1]
        ss = np.maximum((R**2).sum(axis=1), _EPS)
        R *= np.sqrt(s0[rows] * m * rng.f(m, d0, size=perms) / ss)[:, None]
    return fitted[rows] @ Q + R, rows


def _pooled_p(lr_obs, lr_null):
    null = np.sort(lr_null)
    return (len(null) - np.searchsorted(null, lr_obs, side="left") + 1) / (len(null) + 1)


def _lr_test(Y, F, grid, prior, null_fit, full_fit, null_mask, perms, rng):
    """Observed LR and its pooled Freedman-Lane p-value, both models refitted on every permutation.
    null_mask None: the null is the fixed effects only."""
    lr_obs = _lr(full_fit[0], null_fit[0])
    fitted, _ = _predict(Y, F, F, grid, *null_fit[1:3], grid.A, prior)
    Zp, rows = _freedman_lane(Y, fitted, grid.Q, prior, perms, rng)
    # Every permuted peak keeps the prior of the peak it was drawn from.
    prior_p = (prior[0], prior[1][rows])
    if null_mask is None:
        (full_p,) = _scan(grid, Zp, prior_p)
        null_p = _lml0(Zp, prior_p)
    else:
        null_p, full_p = _scan(grid, Zp, prior_p, [null_mask, np.ones(len(grid.shapes), bool)])
        null_p = null_p[0]
    return lr_obs, _pooled_p(lr_obs, _lr(full_p[0], null_p))


def read_counts(path):
    """Count matrix (peakset/counts.tsv) as peaks (chr|start|end) x samples."""
    counts = pd.read_csv(path, sep="\t", dtype={"#chr": str})
    counts.index = counts[["#chr", "start", "end"]].astype(str).agg("|".join, axis=1)
    return counts.drop(columns=["#chr", "start", "end"])


def read_size_factors(path):
    """Size factors from peakset/scalefactors.txt, which holds their reciprocals (for deepTools)."""
    return 1 / pd.read_csv(path, sep=" ", header=None, index_col=0).iloc[:, 0]


def filter_peaks(count_matrix, min_cpm=1.0, min_frac=0.5, groups=None):
    """Peaks with CPM >= min_cpm in at least min_frac of the samples.
    groups (samples x covariates): in at least min_frac of the samples of at least one level of a covariate,
    so that peaks accessible in a single level (e.g. one tissue) are kept."""
    accessible = count_matrix / count_matrix.sum(axis=0) * 1e6 >= min_cpm
    if groups is None or groups.shape[1] == 0:
        return count_matrix[accessible.mean(axis=1) >= min_frac]
    keep = np.zeros(len(count_matrix), bool)
    for col in groups:
        levels = groups.loc[count_matrix.columns, col].to_numpy()
        for level in np.unique(levels):
            keep |= (accessible.loc[:, levels == level].mean(axis=1) >= min_frac).to_numpy()
    return count_matrix[keep]


def log_cpm(count_matrix, size_factors=None):
    """log1p CPM, the GP input. size_factors: TMM norm factor * library size / 1e6 per sample (scalefactors.R)."""
    if size_factors is None:
        size_factors = count_matrix.sum(axis=0) / 1e6
    return np.log1p(count_matrix.div(size_factors[count_matrix.columns], axis=1))


def _fixed_effects(covars):
    """Intercept + dummy-encoded covariates."""
    if covars.shape[1] == 0:
        return np.ones((len(covars), 1))
    dummies = pd.get_dummies(covars, drop_first=True).to_numpy(dtype=float)
    return np.hstack([np.ones((len(covars), 1)), dummies])


def _samples(samplesheet, comparison, interaction=None, log=print):
    """Samples of a comparison and its ordinal levels (level in order -> time value, None for continuous time).
    Ordinal: only samples at the levels, for an interaction only levels observed for every interaction level.
    Common baseline: the baseline samples are moved to the first level of every interaction covariate."""
    time_col = comparison["time"]
    common_baseline = comparison.get("common_baseline", False)
    levels = None
    if comparison["time_type"] == "ordinal":
        # Levels cast to the dtype of the time column (e.g. "0" for integer time).
        levels = {lvl: samplesheet[time_col].dtype.type(lvl) for lvl in comparison["order"]}
        samplesheet = samplesheet[samplesheet[time_col].isin(list(levels.values()))]
    first = next(iter(levels.values())) if levels else samplesheet[time_col].min()
    if common_baseline:
        baseline = samplesheet[time_col] == first
        samplesheet = samplesheet.copy()
        interactions = comparison["interaction"]
        for col in [interactions] if isinstance(interactions, str) else interactions:
            samplesheet.loc[baseline, col] = samplesheet.loc[~baseline, col].min()
    if levels and interaction:
        complete = samplesheet.groupby(time_col)[interaction].nunique() == samplesheet[interaction].nunique()
        complete[first] |= common_baseline
        dropped = [lvl for lvl, value in levels.items() if not complete[value]]
        if dropped:
            msg = f"Interaction {interaction}: dropping timepoints {dropped}, not observed for every {interaction} level."
            if not complete[first]:
                msg += (
                    f" If {dropped[0]} is a baseline shared by all {interaction} levels (e.g. untreated),"
                    " set 'common_baseline: true' in the comparison."
                )
            log(msg)
            levels = {lvl: value for lvl, value in levels.items() if lvl not in dropped}
            samplesheet = samplesheet[samplesheet[time_col].isin(list(levels.values()))]
        if len(levels) < 2:
            raise ValueError(
                f"Interaction {interaction}: fewer than 2 timepoints are observed for every {interaction} level "
                f"({list(levels)}); cannot test the interaction."
            )
    return samplesheet, levels


def _time(samplesheet, comparison, gp_timesteps, levels):
    """Sample times and prediction grid (continuous: scaled to [0, 1], ordinal: level index), and its column names."""
    time = samplesheet[comparison["time"]]
    if levels:
        index = {value: i for i, value in enumerate(levels.values())}
        return time.map(index).to_numpy(dtype=float), np.arange(len(levels), dtype=float), list(levels)
    t = time.to_numpy(dtype=float)
    lo, hi = t.min(), t.max()
    colnames = np.linspace(lo, hi, gp_timesteps)
    return (t - lo) / (hi - lo), (colnames - lo) / (hi - lo), colnames


def _spacing_nll(x, n, Q, A, z, prior, a, b, alpha):
    """Negative log posterior of one peak. x: spacing logits, log lengthscale, log ratio.
    Symmetric Dirichlet(alpha) prior on the spacing, alpha = 1 is flat."""
    spacing = softmax(x[:n])
    K = _kernel((np.exp(x[n]), spacing, a, b), A, A)
    return -_lml(Q, K, z[None], prior, np.exp(x[n + 1 :]))[0, 0] - (alpha - 1) * np.log(spacing).sum()


def _fit_spacing(x0, z, s0, a, b, Q, A, d0, alpha):
    n = len(x0) - 2
    bounds = [(-10, 10)] * n + [tuple(np.log(_LENGTHSCALES[[0, -1]])), tuple(np.log(_RATIOS[[1, -1]]))]
    args = (n, Q, A, z, (d0, np.array([s0])), a, b, alpha)
    return softmax(minimize(_spacing_nll, x0, args, method="L-BFGS-B", bounds=bounds).x[:n])


def _equal_spacing(levels):
    return np.full(len(levels) - 1, 1 / (len(levels) - 1)) if levels else None


def _distances(Z, grid, best_shape, best_ratio, prior, levels, index, alpha, threads):
    """Pseudodistances per peak: the spacing between subsequent levels (summing to 1) with the highest
    posterior, jointly with lengthscale and ratio, from the grid fit (equal spacing) on. Descriptive, no test.
    Peaks without time signal (ratio 0) keep equal spacing."""
    if not levels:
        return pd.DataFrame(index=index)
    out = np.tile(_equal_spacing(levels), (len(Z), 1))
    n = out.shape[1]
    d0, s0 = prior
    rows = np.flatnonzero(best_ratio > 0)
    shapes = [grid.shapes[best_shape[i]] for i in rows]
    x0 = [np.r_[np.zeros(n), np.log([s[0], _RATIOS[best_ratio[i]]])] for s, i in zip(shapes, rows)]
    args = (x0, Z[rows], s0[rows], [s[2] for s in shapes], [s[3] for s in shapes])
    fit = delayed(functools.partial(_fit_spacing, Q=grid.Q, A=grid.A, d0=d0, alpha=alpha))
    # One single-threaded fit per process.
    with parallel_config(backend="loky", inner_max_num_threads=1):
        fits = Parallel(n_jobs=threads)(fit(*a) for a in zip(*args))
    if len(rows):
        out[rows] = fits
    cols = [f"{lo}-{hi}" for lo, hi in zip(levels, list(levels)[1:])]
    return pd.DataFrame(out, index=index, columns=cols)


def run_gp(
    count_matrix,
    samplesheet,
    comparison,
    perms,
    gp_timesteps,
    size_factors=None,
    moderate=True,
    spacing_alpha=2.0,
    threads=1,
    label="GP",
    logfile=os.devnull,
):
    """GP time test per peak. count_matrix: peaks x samples, samplesheet: samples x covariates.
    perms: number of permuted peaks in the pooled null.
    moderate: empirical Bayes moderation of the noise variances.
    spacing_alpha: Dirichlet prior on the ordinal spacing, > 1 shrinks towards equal spacing, 1 = no shrinkage.
    threads: BLAS threads and processes for the pseudodistances.
    Returns results, predictions, prediction std, ordinal distances and the normalised counts."""
    log = _logger(label, logfile)
    samplesheet, levels = _samples(samplesheet, comparison, log=log)
    t, t_grid, colnames = _time(samplesheet, comparison, gp_timesteps, levels)
    norm = log_cpm(count_matrix[samplesheet.index], size_factors)
    Y = norm.to_numpy(dtype=float)
    F = _fixed_effects(samplesheet.drop(columns=[comparison["time"]]))
    grid = _make_grid(null_space(F.T), _equal_spacing(levels), (t, None, None))
    with threadpool_limits(threads):
        prior = _noise_prior(Y, _residual_design(samplesheet, comparison["time"]), moderate)
        rng = np.random.default_rng(_SEED)
        log(f"fitting {len(Y)} peaks over {len(grid.shapes) * len(_RATIOS)} grid points, prior df {prior[0]:.1f}")

        Z = Y @ grid.Q
        (full_fit,) = _scan(grid, Z, prior)
        null_fit = (_lml0(Z, prior), np.zeros(len(Y), int), np.zeros(len(Y), int))
        log(f"fitted, refitting {perms} permuted peaks")
        lr_obs, p_value = _lr_test(Y, F, grid, prior, null_fit, full_fit, None, perms, rng)
        log("permutations done")

        F_ref = np.tile(F.mean(axis=0), (len(t_grid), 1))
        y_pred, y_std = _predict(Y, F, F_ref, grid, *full_fit[1:3], (t_grid, None, None), prior)
        distances = _distances(Z, grid, *full_fit[1:3], prior, levels, norm.index, spacing_alpha, threads)
    y_pred = pd.DataFrame(y_pred, index=norm.index, columns=colnames)
    y_std = pd.DataFrame(y_std, index=norm.index, columns=colnames)
    results = pd.DataFrame({"lr_obs": lr_obs, "p_value": p_value}, index=norm.index)
    results["FDR"] = multipletests(results["p_value"], method="fdr_bh")[1]
    return results, y_pred, y_std, distances, norm


def run_gp_interaction(
    count_matrix,
    samplesheet,
    comparison,
    interaction,
    perms,
    gp_timesteps,
    size_factors=None,
    moderate=True,
    spacing_alpha=2.0,
    threads=1,
    label="GP interaction",
    logfile=os.devnull,
):
    """GP interaction test per peak. count_matrix: peaks x samples, samplesheet: samples x covariates.
    perms: number of permuted peaks in each pooled null. moderate, spacing_alpha, threads: as in run_gp.
    Returns results, predictions, prediction std (per interaction level) and ordinal distances."""
    log = _logger(label, logfile)
    time_col = comparison["time"]
    samplesheet, levels = _samples(samplesheet, comparison, interaction, log)
    t, t_grid, colnames = _time(samplesheet, comparison, gp_timesteps, levels)
    norm = log_cpm(count_matrix[samplesheet.index], size_factors)
    Y = norm.to_numpy(dtype=float)
    # Nuisance covariates as fixed effects, the interaction covariate enters the GP.
    F = _fixed_effects(samplesheet.drop(columns=[time_col, interaction]))
    int_labels = sorted(samplesheet[interaction].unique())
    g = pd.Categorical(samplesheet[interaction], categories=int_labels).codes
    # Group terms are masked at a common baseline (time 0, for continuous and ordinal time).
    common_baseline = comparison.get("common_baseline", False)
    mask = (t != 0) if common_baseline else np.ones(len(t))
    grid_mask = (t_grid != 0) if common_baseline else np.ones(len(t_grid))

    # Main test, full vs shared:
    #   shared: one time curve for all levels (a = b = 0)
    #   full:   shared + a constant (a) and a time-varying (b) offset per level
    spacing = _equal_spacing(levels)
    A = (t, g, mask)
    grid = _make_grid(null_space(F.T), spacing, A, _WEIGHTS, _WEIGHTS)
    shared = np.array([s[2] == 0 and s[3] == 0 for s in grid.shapes])
    # Shape test: the constant offset per level is a fixed effect (masked at a common baseline),
    # projected out, so a has no effect and only time-varying offsets (b) are tested.
    F_shape = np.hstack([F, np.eye(len(int_labels))[g][:, 1:] * mask[:, None]])
    grid_shape = _make_grid(null_space(F_shape.T), spacing, A, (0.0,), _WEIGHTS)
    shared_shape = np.array([s[3] == 0 for s in grid_shape.shapes])
    with threadpool_limits(threads):
        prior = _noise_prior(Y, _residual_design(samplesheet, time_col, interaction), moderate)
        rng = np.random.default_rng(_SEED)
        log(f"fitting {len(Y)} peaks over {len(grid.shapes) * len(_RATIOS)} grid points, prior df {prior[0]:.1f}")

        Z = Y @ grid.Q
        shared_fit, full_fit = _scan(grid, Z, prior, [shared, np.ones(len(grid.shapes), bool)])
        shape_fits = _scan(grid_shape, Y @ grid_shape.Q, prior, [shared_shape, np.ones(len(grid_shape.shapes), bool)])
        log(f"fitted, refitting 2 x {perms} permuted peaks")
        lr_obs, p_value = _lr_test(Y, F, grid, prior, shared_fit, full_fit, shared, perms, rng)
        lr_shape, p_shape = _lr_test(Y, F_shape, grid_shape, prior, *shape_fits, shared_shape, perms, rng)
        log("permutations done")

        F_ref = np.tile(F.mean(axis=0), (len(t_grid), 1))
        preds = [
            _predict(Y, F, F_ref, grid, *full_fit[1:3], (t_grid, np.full(len(t_grid), code), grid_mask), prior)
            for code in range(len(int_labels))
        ]
        distances = _distances(Z, grid, *full_fit[1:3], prior, levels, norm.index, spacing_alpha, threads)
    # Rows: per peak, one row per interaction level.
    midx = pd.MultiIndex.from_product([norm.index, int_labels], names=["peak", "interaction"])
    y_pred = pd.DataFrame(np.stack([p[0] for p in preds], axis=1).reshape(-1, len(t_grid)), index=midx, columns=colnames)
    y_std = pd.DataFrame(np.stack([p[1] for p in preds], axis=1).reshape(-1, len(t_grid)), index=midx, columns=colnames)
    # lr_obs/p_value/FDR: any difference between levels (offset and/or time-varying).
    # *_shape: time-varying differences only, adjusted stage-wise in rules/scripts/gp.py.
    results = pd.DataFrame(
        {"lr_obs": lr_obs, "p_value": p_value, "lr_shape": lr_shape, "p_shape": p_shape}, index=norm.index
    )
    results["FDR"] = multipletests(results["p_value"], method="fdr_bh")[1]
    return results, y_pred, y_std, distances
