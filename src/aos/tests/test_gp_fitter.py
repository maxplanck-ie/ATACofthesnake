import numpy as np
import pandas as pd
from scipy.linalg import null_space

from aos import gp_fitter

# 12 samples: 4 timepoints x 3 replicates.
TIME = np.repeat([0.0, 1.0, 2.0, 3.0], 3)
COV = np.tile(["a", "b"], 6)
GROUP = np.tile(["x", "y", "z"], 4)
SAMPLES = [f"s{i}" for i in range(12)]
COUNTS = pd.DataFrame(
    np.random.default_rng(0).poisson(50, size=(30, 12)),
    index=[f"peak{i}" for i in range(30)],
    columns=SAMPLES,
)


def test_filter_peaks():
    samples = [f"s{i}" for i in range(8)]
    # The last peak holds nearly all reads: a count of 10 is ~10 CPM, 0 is not accessible.
    counts = pd.DataFrame(
        [[10] * 8, [10, 10] + [0] * 6, [10, 0, 0, 0, 10, 0, 0, 0], [1_000_000] * 8],
        index=["everywhere", "one tissue", "scattered", "background"],
        columns=samples,
    )
    groups = pd.DataFrame({"tissue": list("aabbbccc")}, index=samples)
    assert list(gp_fitter.filter_peaks(counts).index) == ["everywhere", "background"]
    assert list(gp_fitter.filter_peaks(counts, groups=groups[[]]).index) == ["everywhere", "background"]
    # "scattered" passes in half of the samples of tissue a. Groups are matched by sample name, not by order.
    by_tissue = gp_fitter.filter_peaks(counts, groups=groups[::-1])
    assert list(by_tissue.index) == ["everywhere", "one tissue", "scattered", "background"]
    # Any covariate counts, a covariate with a single level is the rule without groups.
    groups["batch"] = "x"
    assert list(gp_fitter.filter_peaks(counts, groups=groups).index) == list(by_tissue.index)
    assert list(gp_fitter.filter_peaks(counts, groups=groups[["batch"]]).index) == ["everywhere", "background"]


def test_scan_matches_direct_lml():
    F = np.column_stack([np.ones(12), COV == "b"]).astype(float)
    Q = null_space(F.T)
    Z = np.random.default_rng(1).normal(size=(5, 12)) @ Q
    A = (TIME / 3, None, None)
    grid = gp_fitter._make_grid(Q, None, A)
    grid.shapes = grid.shapes[:1]
    m = Q.shape[1]
    K = Q.T @ gp_fitter._kernel(grid.shapes[0], A, A) @ Q
    # Without and with a prior on the noise variance.
    for d0, s0 in ((0.0, np.ones(5)), (4.0, np.full(5, 0.5))):
        (lml, _, _), = gp_fitter._scan(grid, Z, (d0, s0))
        direct = []
        for r in gp_fitter._RATIOS:
            V = r * K + np.eye(m)
            quad = np.einsum("ij,jk,ik->i", Z, np.linalg.inv(V), Z)
            if d0 == 0:
                fit = -0.5 * m * np.log(quad / m)
            else:
                fit = -0.5 * (m + d0) * np.log(1 + quad / (d0 * s0))
            direct.append(fit - 0.5 * np.linalg.slogdet(V)[1])
        np.testing.assert_allclose(lml, np.max(direct, axis=0), rtol=1e-8)


def test_noise_prior():
    # Equal noise for every peak: strong moderation towards the true variance.
    Y = np.random.default_rng(2).normal(5, 0.3, size=(2000, 12))
    X = gp_fitter._residual_design(pd.DataFrame({"time": TIME}), "time")
    d0, s0 = gp_fitter._noise_prior(Y, X)
    assert d0 > 20
    np.testing.assert_allclose(np.median(s0), 0.09, rtol=0.1)
    assert gp_fitter._noise_prior(Y, X, moderate=False)[0] == 0

    # Batch = replicate: no two samples share all covariates, the noise is still moderated.
    batch = np.tile(["b0", "b1", "b2"], 4)
    X = gp_fitter._residual_design(pd.DataFrame({"time": TIME, "batch": batch}), "time")
    assert X.shape[1] == 6 and gp_fitter._noise_prior(Y, X)[0] > 20

    # Rows without any variance (e.g. no counts) do not change the prior.
    d0, _ = gp_fitter._noise_prior(Y, X)
    d0_zero, s0_zero = gp_fitter._noise_prior(np.vstack([Y, np.zeros((50, 12))]), X)
    np.testing.assert_allclose(d0_zero, d0)
    assert len(s0_zero) == 2050


def test_freedman_lane_intercept_permutes_y():
    # With an intercept only, the null fit is the peak mean: permuted residuals = permuted y.
    Y = COUNTS.to_numpy(dtype=float)
    fitted = np.repeat(Y.mean(axis=1, keepdims=True), 12, axis=1)
    Yp, rows = gp_fitter._freedman_lane(
        Y, fitted, np.eye(12), (0.0, np.ones(len(Y))), 20, np.random.default_rng(0)
    )
    np.testing.assert_array_equal(np.sort(Yp, axis=1), np.sort(Y[rows], axis=1))


def test_run_gp():
    samplesheet = pd.DataFrame({"time": TIME, "cov": COV}, index=SAMPLES)
    for comparison in (
        {"time": "time", "time_type": "continuous"},
        {"time": "time", "time_type": "ordinal", "order": ["0.0", "1.0", "2.0", "3.0"]},
    ):
        results, y_pred, y_std, distances, _ = gp_fitter.run_gp(
            COUNTS, samplesheet, comparison, perms=50, gp_timesteps=5
        )
        assert (results["lr_obs"] >= 0).all()
        assert results["p_value"].between(0, 1, inclusive="right").all()
        assert y_pred.shape == y_std.shape == (30, 5 if comparison["time_type"] == "continuous" else 4)
        assert distances.shape[1] == (3 if comparison["time_type"] == "ordinal" else 0)

    np.testing.assert_allclose(distances.sum(axis=1), 1)
    results = gp_fitter.run_gp(COUNTS, samplesheet, comparison, perms=0, gp_timesteps=5)[0]
    assert (results["p_value"] == 1).all()


def test_distances():
    # A jump between the first two levels: the first gap is the largest.
    # A peak without any time signal keeps equal spacing.
    samplesheet = pd.DataFrame({"time": TIME}, index=SAMPLES)
    comparison = {"time": "time", "time_type": "ordinal", "order": ["0.0", "1.0", "2.0", "3.0"]}
    counts = COUNTS.copy()
    counts.iloc[0] = np.random.default_rng(3).poisson(np.where(TIME == 0, 20, 200))
    counts.iloc[1] = 50

    def distances(**kwargs):
        return gp_fitter.run_gp(
            counts, samplesheet, comparison, perms=10, gp_timesteps=5,
            size_factors=pd.Series(1.0, index=SAMPLES), **kwargs,
        )[3]

    flat = distances(spacing_alpha=1)
    assert flat.iloc[0].idxmax() == "0.0-1.0"
    np.testing.assert_allclose(flat.iloc[1], 1 / 3)
    # Same fit in parallel.
    np.testing.assert_allclose(distances(spacing_alpha=1, threads=2), flat)
    # A strong prior pulls the spacing towards equal.
    shrunk = distances(spacing_alpha=50)
    assert 1 / 3 < shrunk.iloc[0, 0] < flat.iloc[0, 0]


def test_ordinal_order_types():
    # Order as numbers or strings, time column as integers or floats.
    for time, order in ((TIME.astype(int), [0, 1, 2, 3]), (TIME, ["0", "1", "2", "3"])):
        samplesheet = pd.DataFrame({"time": time}, index=SAMPLES)
        comparison = {"time": "time", "time_type": "ordinal", "order": order}
        results = gp_fitter.run_gp(COUNTS, samplesheet, comparison, perms=10, gp_timesteps=5)[0]
        assert len(results) == 30


def test_run_gp_interaction_common_baseline():
    # Baseline (time 0) labelled with one level, or with its own label.
    ordinal = {"time": "time", "time_type": "ordinal", "order": ["0.0", "1.0", "2.0", "3.0"]}
    continuous = {"time": "time", "time_type": "continuous"}
    for label, comparison in (("x", continuous), ("untreated", continuous), ("untreated", ordinal)):
        group = GROUP.astype(object)
        group[:3] = label
        samplesheet = pd.DataFrame({"time": TIME, "group": group}, index=SAMPLES)
        comparison = {**comparison, "interaction": "group", "common_baseline": True}
        results, y_pred, y_std, _ = gp_fitter.run_gp_interaction(
            COUNTS, samplesheet, comparison, "group", perms=50, gp_timesteps=5
        )
        assert (results[["lr_obs", "lr_shape"]] >= 0).all().all()
        assert results[["p_value", "p_shape"]].stack().between(0, 1, inclusive="right").all()
        assert set(y_pred.index.get_level_values("interaction")) == {"x", "y", "z"}
        # All levels share the baseline.
        first = y_pred.loc["peak0"].iloc[:, 0]
        np.testing.assert_allclose(first, first.iloc[0])
        np.testing.assert_allclose(y_std.loc["peak0"].iloc[:, 0], y_std.loc["peak0"].iloc[0, 0])


def test_shape_test_ignores_offset():
    # A constant offset between levels is found by the main test, but is no time-varying difference.
    group = np.tile(["x", "y"], 6)
    samplesheet = pd.DataFrame({"time": TIME, "group": group}, index=SAMPLES)
    counts = COUNTS.copy()
    counts.iloc[0] = np.where(group == "y", 400, 50)
    comparison = {"time": "time", "time_type": "continuous"}
    results = gp_fitter.run_gp_interaction(
        counts, samplesheet, comparison, "group", perms=50, gp_timesteps=5,
        size_factors=pd.Series(1.0, index=SAMPLES),
    )[0]
    assert results.loc["peak0", "lr_obs"] > 0
    assert results.loc["peak0", "lr_shape"] == 0
