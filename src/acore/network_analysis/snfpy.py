"""
Similarity Network Fusion (SNF) (Wang et al., Nat Methods 2014,
https://www.nature.com/articles/nmeth.2810), using the reference Python implementation
snfpy (https://github.com/rmarkello/snfpy).
"""

import inspect
from collections.abc import Callable, Hashable, Iterable, Mapping
from contextlib import contextmanager

try:
    import snf
except ImportError as e:
    raise ImportError(
        "Error importing snfpy (import snf) for Similarity Network Fusion. "
        "Install it with: pip install 'acore[all]'"
        f"\n\nError: {e}"
    ) from e

import numpy as np
import pandas as pd
from numpy.random import RandomState
from sklearn import cluster
from sklearn.metrics import v_measure_score

_DistanceMetric = str | Callable[[np.ndarray, np.ndarray], float]
_IndexKey = Hashable | pd.Index | pd.Series | np.ndarray


@contextmanager
def _snfpy_sklearn_compat():
    """
    Let snfpy (0.2.2) run on scikit-learn >= 1.8.

    snfpy passes ``force_all_finite`` to ``sklearn.utils.validation.check_array``,
    which scikit-learn renamed to ``ensure_all_finite`` and removed in 1.8. Within
    this context, ``snf.compute.check_array`` translates the old keyword; the original
    function is restored on exit. Nothing is patched when ``check_array`` still
    accepts ``force_all_finite``.
    """
    original = snf.compute.check_array
    if "force_all_finite" in inspect.signature(original).parameters:
        yield
        return

    def check_array(*args, force_all_finite=None, **kwargs):
        if force_all_finite is not None:
            kwargs.setdefault("ensure_all_finite", force_all_finite)
        return original(*args, **kwargs)

    snf.compute.check_array = check_array
    try:
        yield
    finally:
        snf.compute.check_array = original


def get_snf_affinities(
    data_tuples: Iterable[tuple[np.ndarray | pd.DataFrame, _DistanceMetric]],
    k: int = 5,
    mu: float = 0.5,
) -> list[np.ndarray]:
    """
    Build the sample-by-sample affinity (similarity) network of each dataset, the
    networks that Similarity Network Fusion (SNF) fuses in :func:`get_snf_clusters`.

    :param data_tuples: Pairs of sample-by-feature datasets and their distance metrics.
        All datasets must have the same samples in the same order.
    :param k: number of neighbors used to measure local affinity (KNN)
    :param mu: normalization factor to scale similarity kernel when constructing affinity
        matrix
    :return: One sample-by-sample affinity matrix per dataset.
    """
    with _snfpy_sklearn_compat():
        return [snf.make_affinity(d, metric=m, K=k, mu=mu) for d, m in data_tuples]


def get_snf_clusters(
    data_tuples: Iterable[tuple[np.ndarray | pd.DataFrame, _DistanceMetric]],
    num_clusters: int | None = None,
    metric: _DistanceMetric = "euclidean",
    k: int = 5,
    mu: float = 0.5,
    *,
    random_state: int | RandomState | None = None,
):
    """
    Cluster samples based on Similarity Network Fusion (SNF) (ref:
    https://www.ncbi.nlm.nih.gov/pubmed/24464287)

    :param data_tuples: Pairs of sample-by-feature datasets and their distance metrics.
    :param num_clusters: number of clusters to be identified, if None, the algorithm
        finds the best number based on SNF algorithm (recommended)
    :param metric: Retained for compatibility. Each dataset supplies its own metric
        in ``data_tuples``.
    :param k: number of neighbors used to measure local affinity (KNN)
    :param mu: normalization factor to scale similarity kernel when constructing affinity
        matrix
    :param random_state: Seed or NumPy RandomState for the spectral clustering of the
        fused network.
    :return tuple: 1) fused_aff: affinity clustered samples, 2) fused_labels: cluster
           labels, starting at 1, 3) num_clusters: number of clusters, 4) silhouette:
           average silhouette score
    """
    affinities = get_snf_affinities(data_tuples, k=k, mu=mu)
    with _snfpy_sklearn_compat():
        fused_aff = snf.snf(affinities, K=k)
        if num_clusters is None:
            num_clusters, _second = snf.get_n_clusters(fused_aff)
    fused_labels = cluster.spectral_clustering(
        fused_aff, n_clusters=num_clusters, random_state=random_state
    )
    fused_labels = [i + 1 for i in fused_labels]
    silhouette = snf.metrics.silhouette_score(fused_aff, fused_labels)

    return (fused_aff, fused_labels, num_clusters, silhouette)


def _rank_feature_by_nmi(
    data_tuples: Iterable[tuple[np.ndarray, _DistanceMetric]],
    fused_aff: np.ndarray,
    n_clusters: int,
    k: int,
    mu: float,
    random_state: int | RandomState | None = None,
) -> list[np.ndarray]:
    """
    Score each feature by the normalized mutual information (NMI) between the
    clustering of the fused network and the clustering of that feature alone.

    Same computation as ``snf.metrics.rank_feature_by_nmi`` (snfpy 0.2.2), which
    passes ``n_clusters`` positionally to ``sklearn.cluster.spectral_clustering`` and
    therefore fails on current scikit-learn.

    :return: One array of NMI scores per dataset, one score per feature.
    """
    fused_labels = cluster.spectral_clustering(
        fused_aff, n_clusters=n_clusters, random_state=random_state
    )
    nmi = []
    with _snfpy_sklearn_compat():
        for data, metric in data_tuples:
            scores = np.empty(np.asarray(data).shape[-1])
            for i, feature in enumerate(np.asarray(data).T):
                aff = snf.make_affinity(np.vstack(feature), K=k, mu=mu, metric=metric)
                feature_labels = cluster.spectral_clustering(
                    aff, n_clusters=n_clusters, random_state=random_state
                )
                scores[i] = v_measure_score(fused_labels, feature_labels)
            nmi.append(scores)
    return nmi


def run_snf(
    df_dict: Mapping[str, pd.DataFrame],
    index: _IndexKey | list[_IndexKey],
    num_clusters: int | None = None,
    distance_metric: _DistanceMetric = "euclidean",
    k_affinity: int = 5,
    mu_affinity: float = 0.5,
    *,
    random_state: int | RandomState | None = None,
):
    """
    Runs Similarity Network Fusion: integration of multiple omics datasets to identify
    similar samples (clusters) (ref: https://www.ncbi.nlm.nih.gov/pubmed/24464287). We
    make use of the pyton version SNFpy (https://github.com/rmarkello/snfpy)

    Only samples present in all datasets are used, in the order of the first dataset.

    :param df_dict: dictionary of datasets to be used (i.e {'rnaseq': rnaseq_data,
        'proteomics': proteomics_data})
    :param index: Sample identifiers for ``pandas.DataFrame.set_index``. Use column
        labels or arrays of sample IDs that fit each dataset.
    :param num_clusters: number of clusters to be identified, if None, the algorithm
        finds the best number based on SNF algorithm (recommended)
    :param distance_metric: distance metric used to calculate the sample similarity
        network
    :param k_affinity: number of neighbors used to measure local affinity (KNN)
    :param mu_affinity: normalization factor to scale similarity kernel when constructing
        affinity matrix
    :param random_state: Seed or NumPy RandomState for the spectral clusterings.
    :return tuple: 1) feature_df: SNF features and mutual information score (MIscore), 2)
           fused_aff: adjacent similarity matrix, 3)fused_labels: cluster labels
           (column ``cluster``, starting at 1) indexed by sample, 4) silhouette:
           silhouette score
    """
    dataset_labels = list(df_dict)
    datasets = [df.set_index(index) for df in df_dict.values()]

    common_samples = datasets[0].index
    for df in datasets[1:]:
        common_samples = common_samples.intersection(df.index, sort=False)

    data_tuples = [(d.loc[common_samples].values, distance_metric) for d in datasets]

    fused_aff, fused_labels, num_clusters, silhouette_score = get_snf_clusters(
        data_tuples,
        num_clusters,
        metric=distance_metric,
        k=k_affinity,
        mu=mu_affinity,
        random_state=random_state,
    )

    fused_labels = pd.DataFrame(fused_labels, index=common_samples, columns=["cluster"])

    snf_features = _rank_feature_by_nmi(
        data_tuples,
        fused_aff,
        n_clusters=num_clusters,
        k=k_affinity,
        mu=mu_affinity,
        random_state=random_state,
    )

    feature_df = pd.concat(
        [
            pd.DataFrame({"MIscore": scores, "dataset": label}, index=df.columns)
            for scores, label, df in zip(
                snf_features, dataset_labels, datasets, strict=True
            )
        ]
    )
    feature_df = feature_df.sort_values(by="MIscore", ascending=False)

    return feature_df, fused_aff, fused_labels, silhouette_score
