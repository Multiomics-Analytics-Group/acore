"""Tests for acore.network_analysis.snfpy: the SNF port is checked against snf from PyPI.

Tests compare every ported function with snfpy. snfpy is patched inside the tests so it
runs on current scikit-learn, and its clusterings use a fixed seed. They cover:

several seeds, distance metrics, K/µ values, 2-3 data layers, t and alpha; missing values
in make_affinity and affinity_matrix; the number of clusters on clearly grouped, weakly
grouped and pure-noise data; silhouette with text labels and a single-sample cluster; the
feature scores, plus the input errors and the existing run_snf checks.
"""

import inspect

import numpy as np
import pandas as pd
import pytest
from sklearn import cluster
from sklearn.metrics import adjusted_rand_score

pytest.importorskip("networkx")
pytest.importorskip("community")

from acore.network_analysis import snfpy
from acore.types.network_analysis import (
    SNFClustersSchema,
    SNFFeatureScoresSchema,
    SNFFusedNetworkSchema,
    SNFResult,
)

N_PER_GROUP = 10
K = 5


def make_views(
    seed: int, n_views: int = 2, n_per_group: int = N_PER_GROUP, separation: float = 2.0
):
    """Views of the same samples in 3 groups: a few informative features plus noise."""
    rng = np.random.default_rng(seed)
    groups = np.repeat([0, 1, 2], n_per_group)
    views = []
    for v in range(n_views):
        n_informative, n_noise = 4 - v % 2, 4 + v
        informative = groups[:, None] * separation + rng.normal(
            size=(groups.size, n_informative)
        )
        noise = rng.normal(size=(groups.size, n_noise))
        views.append(np.hstack([informative, noise]))
    return views, groups


# --- reference implementation: snfpy, patched to run on current scikit-learn -----


@pytest.fixture
def snf_ref(monkeypatch):
    """
    snfpy 0.2.2 made to run on current scikit-learn: it passes ``force_all_finite``
    to ``check_array`` (removed in scikit-learn 1.8) and ``n_clusters`` positionally
    to ``spectral_clustering``. Its spectral clusterings use ``random_state=0``.
    """
    snf = pytest.importorskip("snf")
    from sklearn.utils.validation import check_array

    if "force_all_finite" not in inspect.signature(check_array).parameters:

        def check_array_compat(*args, force_all_finite=None, **kwargs):
            if force_all_finite is not None:
                kwargs.setdefault("ensure_all_finite", force_all_finite)
            return check_array(*args, **kwargs)

        monkeypatch.setattr(snf.compute, "check_array", check_array_compat)

    def spectral_clustering(W, n_clusters):
        return cluster.spectral_clustering(W, n_clusters=n_clusters, random_state=0)

    monkeypatch.setattr(snf.metrics, "spectral_clustering", spectral_clustering)
    return snf


# --- equality with snfpy --------------------------------------------------------


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("metric", ["sqeuclidean", "euclidean", "cityblock"])
@pytest.mark.parametrize("k, mu", [(5, 0.5), (10, 0.3), (20, 0.8)])
def test_make_affinity_matches_snfpy(snf_ref, seed, metric, k, mu):
    data = make_views(seed)[0][0]
    np.testing.assert_allclose(
        snfpy.make_affinity(data, metric=metric, K=k, mu=mu),
        snf_ref.make_affinity(data, metric=metric, K=k, mu=mu),
    )


def test_make_affinity_without_normalization_matches_snfpy(snf_ref):
    data = make_views(0)[0][0] * 10 + 3
    np.testing.assert_allclose(
        snfpy.make_affinity(data, K=K, normalize=False),
        snf_ref.make_affinity(data, K=K, normalize=False),
    )


def test_make_affinity_with_missing_values_matches_snfpy(snf_ref):
    data = make_views(0)[0][0]
    data[3] = np.nan  # sample not measured at all
    data[5, 1] = np.nan  # single missing value
    expected = snf_ref.make_affinity(data, K=K)
    got = snfpy.make_affinity(data, K=K)
    np.testing.assert_allclose(got, expected)
    assert np.isnan(got[3]).all()


def test_affinity_matrix_with_missing_distances_matches_snfpy(snf_ref):
    from scipy.spatial.distance import cdist

    data = make_views(1)[0][0]
    dist = cdist(data, data)
    dist[2, 7] = dist[7, 2] = np.nan
    np.testing.assert_allclose(
        snfpy.affinity_matrix(dist, K=K, mu=0.4),
        snf_ref.compute.affinity_matrix(dist, K=K, mu=0.4),
    )


@pytest.mark.parametrize("seed", [0, 1, 2])
@pytest.mark.parametrize("n_views", [2, 3])
@pytest.mark.parametrize("k, t, alpha", [(5, 20, 1.0), (10, 5, 1.0), (8, 30, 0.5)])
def test_snf_matches_snfpy(snf_ref, seed, n_views, k, t, alpha):
    views = make_views(seed, n_views=n_views)[0]
    affinities = [snfpy.make_affinity(v, K=k) for v in views]
    np.testing.assert_allclose(
        snfpy.snf(affinities, K=k, t=t, alpha=alpha),
        snf_ref.snf(affinities, K=k, t=t, alpha=alpha),
    )


@pytest.mark.parametrize("seed", range(5))
@pytest.mark.parametrize("separation", [0.0, 0.7, 2.0])
@pytest.mark.parametrize("n_clusters", [range(2, 6), [2, 3, 4, 5, 6, 7], [1, 3, 5]])
def test_get_n_clusters_matches_snfpy(snf_ref, seed, separation, n_clusters):
    views = make_views(seed, separation=separation)[0]
    fused = snfpy.snf([snfpy.make_affinity(v, K=K) for v in views], K=K)
    expected = tuple(int(n) for n in snf_ref.get_n_clusters(fused, n_clusters))
    assert snfpy.get_n_clusters(fused, n_clusters) == expected


@pytest.mark.parametrize(
    "labels",
    [
        np.repeat([1, 2, 3], N_PER_GROUP),
        np.tile(["a", "b", "c"], N_PER_GROUP),
        np.r_[np.repeat([0, 1], [20, 9]), 2],  # a singleton cluster
    ],
)
def test_silhouette_score_matches_snfpy(snf_ref, labels):
    views = make_views(0)[0]
    fused = snfpy.snf([snfpy.make_affinity(v, K=K) for v in views], K=K)
    assert snfpy.silhouette_score(fused, labels) == pytest.approx(
        snf_ref.metrics.silhouette_score(fused, labels)
    )


@pytest.mark.parametrize("n_clusters", [3, None])
def test_rank_feature_by_nmi_matches_snfpy(snf_ref, n_clusters):
    views = make_views(0)[0]
    inputs = [(v, "sqeuclidean") for v in views]
    fused = snfpy.snf([snfpy.make_affinity(v, K=K) for v in views], K=K)
    got = snfpy.rank_feature_by_nmi(
        inputs, fused, K=K, n_clusters=n_clusters, random_state=0
    )
    expected = snf_ref.metrics.rank_feature_by_nmi(
        inputs, fused, K=K, n_clusters=n_clusters
    )
    assert len(got) == len(expected)
    for g, e in zip(got, expected, strict=True):
        np.testing.assert_allclose(g, e)


# --- input checks ---------------------------------------------------------------


def test_snf_rejects_invalid_input():
    aff = snfpy.make_affinity(make_views(0)[0][0], K=K)
    with pytest.raises(ValueError, match="at least two"):
        snfpy.snf([aff], K=K)
    with pytest.raises(ValueError, match="same shape"):
        snfpy.snf([aff, aff[:-1, :-1]], K=K)
    with_nan = aff.copy()
    with_nan[0, 1] = with_nan[1, 0] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        snfpy.snf([aff, with_nan], K=K)


def test_silhouette_score_rejects_a_single_cluster():
    aff = snfpy.make_affinity(make_views(0)[0][0], K=K)
    with pytest.raises(ValueError, match="Number of labels is 1"):
        snfpy.silhouette_score(aff, np.zeros(len(aff)))


# --- acore wrappers -------------------------------------------------------------


@pytest.fixture
def two_views():
    """Two views of 3 sample groups. The second view has its samples in another
    order plus one extra sample, so run_snf has to align them."""
    (a, b), groups = make_views(0, separation=5.0)
    samples = [f"S{i:02d}" for i in range(groups.size)]
    n_signal_a, n_signal_b = 4, 3
    view_a = pd.DataFrame(
        a,
        index=samples,
        columns=[f"a_signal{i}" for i in range(n_signal_a)]
        + [f"a_noise{i}" for i in range(a.shape[1] - n_signal_a)],
    )
    view_b = pd.DataFrame(
        b,
        index=samples,
        columns=[f"b_signal{i}" for i in range(n_signal_b)]
        + [f"b_noise{i}" for i in range(b.shape[1] - n_signal_b)],
    )
    view_b.loc["extra"] = np.random.default_rng(1).normal(size=view_b.shape[1])
    view_b = view_b.sample(frac=1, random_state=1)

    df_dict = {
        "view_a": view_a.rename_axis("sample").reset_index(),
        "view_b": view_b.rename_axis("sample").reset_index(),
    }
    return df_dict, pd.Series(groups, index=samples), view_a, view_b


def test_run_snf(two_views, snf_ref):
    df_dict, groups, view_a, view_b = two_views

    feature_df, fused_aff, labels, silhouette = snfpy.run_snf(
        df_dict, index="sample", num_clusters=3, k_affinity=K, random_state=0
    )

    # common samples, in the order of the first dataset
    assert labels.index.tolist() == groups.index.tolist()
    assert labels.columns.tolist() == ["cluster"]
    assert sorted(labels["cluster"].unique()) == [1, 2, 3]
    assert adjusted_rand_score(groups, labels["cluster"]) == 1.0

    # per-view and fused networks equal snfpy run on the aligned views
    aligned = [view_a.values, view_b.loc[view_a.index].values]
    expected_affinities = snf_ref.make_affinity(
        aligned, metric="euclidean", K=K, mu=0.5
    )
    per_view = snfpy.get_snf_affinities([(v, "euclidean") for v in aligned], k=K)
    for got, want in zip(per_view, expected_affinities, strict=True):
        np.testing.assert_allclose(got, want)
    np.testing.assert_allclose(fused_aff, snf_ref.snf(expected_affinities, K=K))
    assert silhouette == pytest.approx(
        snf_ref.metrics.silhouette_score(fused_aff, labels["cluster"])
    )

    # one score per feature, sorted, informative features ranked above noise
    assert feature_df.shape[0] == view_a.shape[1] + view_b.shape[1]
    assert feature_df.columns.tolist() == ["MIscore", "dataset"]
    assert feature_df["MIscore"].is_monotonic_decreasing
    assert set(feature_df["dataset"]) == {"view_a", "view_b"}
    is_signal = feature_df.index.str.contains("signal")
    assert feature_df.loc[is_signal, "MIscore"].min() > (
        feature_df.loc[~is_signal, "MIscore"].max()
    )


def test_run_snf_estimates_number_of_clusters(two_views):
    df_dict, *_ = two_views
    _, _, labels, _ = snfpy.run_snf(
        df_dict, index="sample", k_affinity=K, random_state=0
    )
    assert labels["cluster"].nunique() == 3


def test_wrappers_are_exported_from_network_analysis():
    from acore import network_analysis

    for name in ["get_snf_affinities", "get_snf_clusters", "run_snf"]:
        assert getattr(network_analysis, name) is getattr(snfpy, name)


def test_run_snf_returns_validated_named_result(two_views):
    df_dict, groups, *_ = two_views
    result = snfpy.run_snf(df_dict, index="sample", num_clusters=3, k_affinity=K)

    assert isinstance(result, SNFResult)
    feature_scores, fused_network, clusters, silhouette = result  # still a tuple
    assert result.feature_scores is feature_scores
    assert result.clusters is clusters
    assert result.silhouette == silhouette

    # fused network is labelled with the common samples, in the order of the clusters
    assert fused_network.index.tolist() == groups.index.tolist()
    assert fused_network.columns.tolist() == groups.index.tolist()
    assert clusters.index.equals(fused_network.index)

    SNFFeatureScoresSchema.validate(feature_scores)
    SNFFusedNetworkSchema.validate(fused_network)
    SNFClustersSchema.validate(clusters)


@pytest.mark.parametrize(
    "schema, df",
    [
        (SNFFeatureScoresSchema, pd.DataFrame({"MIscore": [1.2], "dataset": ["a"]})),
        (SNFFeatureScoresSchema, pd.DataFrame({"MIscore": [0.5]})),
        (SNFClustersSchema, pd.DataFrame({"cluster": [0, 1]})),
        (SNFClustersSchema, pd.DataFrame({"cluster": [1.5, 2.0]})),
        (  # not symmetric
            SNFFusedNetworkSchema,
            pd.DataFrame(
                [[1.0, 0.2], [0.3, 1.0]], index=["a", "b"], columns=["a", "b"]
            ),
        ),
        (  # labels differ between index and columns
            SNFFusedNetworkSchema,
            pd.DataFrame(
                [[1.0, 0.2], [0.2, 1.0]], index=["a", "b"], columns=["b", "a"]
            ),
        ),
        (  # negative affinity
            SNFFusedNetworkSchema,
            pd.DataFrame(
                [[1.0, -0.2], [-0.2, 1.0]], index=["a", "b"], columns=["a", "b"]
            ),
        ),
    ],
)
def test_snf_schemas_reject_invalid_results(schema, df):
    import pandera.errors

    with pytest.raises(pandera.errors.SchemaError):
        schema.validate(df)
