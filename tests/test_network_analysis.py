import numpy as np
import pandas as pd
import pytest

snf = pytest.importorskip("snf")
pytest.importorskip("networkx")
pytest.importorskip("community")

from sklearn.metrics import adjusted_rand_score

from acore.network_analysis.snfpy import (
    _snfpy_sklearn_compat,
    get_snf_affinities,
    run_snf,
)

N_PER_GROUP = 10
K = 5


@pytest.fixture
def two_views():
    """Two views of 3 sample groups. The second view has its samples in another
    order plus one extra sample, so run_snf has to align them."""
    rng = np.random.default_rng(0)
    groups = np.repeat([0, 1, 2], N_PER_GROUP)
    samples = [f"S{i:02d}" for i in range(groups.size)]

    def view(n_informative, n_noise, prefix):
        informative = groups[:, None] * 3.0 + rng.normal(
            size=(groups.size, n_informative)
        )
        noise = rng.normal(size=(groups.size, n_noise))
        columns = [f"{prefix}_signal{i}" for i in range(n_informative)] + [
            f"{prefix}_noise{i}" for i in range(n_noise)
        ]
        return pd.DataFrame(
            np.hstack([informative, noise]), index=samples, columns=columns
        )

    view_a = view(4, 4, "a")
    view_b = view(3, 3, "b")
    view_b.loc["extra"] = rng.normal(size=view_b.shape[1])
    view_b = view_b.sample(frac=1, random_state=1)

    df_dict = {
        "view_a": view_a.rename_axis("sample").reset_index(),
        "view_b": view_b.rename_axis("sample").reset_index(),
    }
    return df_dict, pd.Series(groups, index=samples), view_a, view_b


def test_run_snf(two_views):
    df_dict, groups, view_a, view_b = two_views
    original_check_array = snf.compute.check_array

    feature_df, fused_aff, labels, silhouette = run_snf(
        df_dict, index="sample", num_clusters=3, k_affinity=K, random_state=0
    )

    # common samples, in the order of the first dataset
    assert labels.index.tolist() == groups.index.tolist()
    assert labels.columns.tolist() == ["cluster"]
    assert sorted(labels["cluster"].unique()) == [1, 2, 3]
    assert adjusted_rand_score(groups, labels["cluster"]) == 1.0

    # fused network equals snfpy run directly on the aligned views
    aligned = [view_a.values, view_b.loc[view_a.index].values]
    with _snfpy_sklearn_compat():
        affinities = snf.make_affinity(aligned, metric="euclidean", K=K, mu=0.5)
        expected = snf.snf(affinities, K=K)
    np.testing.assert_allclose(fused_aff, expected)

    # the per-view networks used for the fusion
    per_view = get_snf_affinities([(v, "euclidean") for v in aligned], k=K)
    assert len(per_view) == 2
    for got, want in zip(per_view, affinities, strict=True):
        np.testing.assert_allclose(got, want)
    assert np.isfinite(silhouette)

    # one score per feature, sorted, informative features ranked above noise
    assert feature_df.shape[0] == view_a.shape[1] + view_b.shape[1]
    assert feature_df.columns.tolist() == ["MIscore", "dataset"]
    assert feature_df["MIscore"].is_monotonic_decreasing
    assert set(feature_df["dataset"]) == {"view_a", "view_b"}
    is_signal = feature_df.index.str.contains("signal")
    assert feature_df.loc[is_signal, "MIscore"].min() > (
        feature_df.loc[~is_signal, "MIscore"].max()
    )

    # the scikit-learn compatibility shim does not leak out of run_snf
    assert snf.compute.check_array is original_check_array


def test_run_snf_estimates_number_of_clusters(two_views):
    df_dict, *_ = two_views
    _, _, labels, _ = run_snf(df_dict, index="sample", k_affinity=K, random_state=0)
    assert labels["cluster"].nunique() == 3
