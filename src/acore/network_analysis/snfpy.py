"""
Similarity Network Fusion (SNF) (Wang et al., Nat Methods 2014,
https://www.nature.com/articles/nmeth.2810).

The core functions (:func:`make_affinity`, :func:`affinity_matrix`, :func:`snf`,
:func:`get_n_clusters`, :func:`silhouette_score` and :func:`rank_feature_by_nmi`) are
ported from snfpy 0.2.2 (https://github.com/rmarkello/snfpy, Ross Markello, LGPL-3.0),
the reference Python implementation, which is no longer compatible with current
scikit-learn. They keep snfpy's names, defaults and results; acore's tests check
them against snfpy. Differences: :func:`make_affinity` takes one array at a time,
:func:`get_n_clusters` uses a symmetric eigensolver and returns plain ints, and
:func:`rank_feature_by_nmi` accepts a ``random_state``.

- make_affinity and affinity_matrix build each layer's similarity network.
- snf fuses the networks.
- get_n_clusters estimates the number of clusters.
- silhouette_score scores the clustering on the fused network.
- rank_feature_by_nmi gives the per-feature scores.

Differences from snfpy from PyPI (0.2.2):

- make_affinity takes one array at a time instead of several.
- get_n_clusters uses the eigenvalue solver for symmetric matrices and returns plain
  integers. The chosen numbers are the same as in PyPI snfpy.
- snf in this module raises a clear error for missing values. snfpy from PyPI also rejects
  them, through scikit-learn's input check.
- rank_feature_by_nmi accepts a random_state.
"""

from collections.abc import Callable, Hashable, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from numpy.random import RandomState
from scipy import stats
from scipy.spatial.distance import cdist
from sklearn import cluster
from sklearn.metrics import v_measure_score
from sklearn.utils.validation import check_symmetric

from acore.types.network_analysis import (
    SNFClustersSchema,
    SNFFeatureScoresSchema,
    SNFFusedNetworkSchema,
    SNFResult,
)
from acore.utils import columns_to_drop, metadata_column, resolve_metadata

_DistanceMetric = str | Callable[[np.ndarray, np.ndarray], float]
_IndexKey = Hashable | pd.Index | pd.Series | np.ndarray

_EPS = np.spacing(1)


def make_affinity(
    data: np.ndarray | pd.DataFrame,
    metric: _DistanceMetric = "sqeuclidean",
    K: int = 20,
    mu: float = 0.5,
    normalize: bool = True,
) -> np.ndarray:
    """
    Construct the sample-by-sample affinity (similarity) matrix of one dataset.

    Z-scores each feature (optional), computes the pairwise distances between samples
    and turns them into affinities with :func:`affinity_matrix`. Port of
    ``snf.compute.make_affinity`` for a single array.

    :param data: Samples x features array. Samples (rows) that are entirely missing
        get missing affinities.
    :param metric: Distance metric accepted by :func:`scipy.spatial.distance.cdist`.
    :param K: Number of nearest neighbours used to scale the similarity kernel.
    :param mu: Scaling factor of the similarity kernel, in (0, 1).
    :param normalize: Z-score each feature (column) before computing distances.
        Missing values in a partly measured feature set that feature to 0.
    :return: Samples x samples affinity matrix.
    """
    data = np.asarray(data, dtype=float)
    if data.ndim != 2:
        raise ValueError(f"Expected a 2D samples x features array, got {data.ndim}D.")
    if normalize:
        missing = np.isnan(data).all(axis=1)
        zdata = np.zeros_like(data)
        zdata[missing] = np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            zdata[~missing] = np.nan_to_num(stats.zscore(data[~missing], ddof=1))
    else:
        zdata = data
    distance = cdist(zdata, zdata, metric=metric)
    return affinity_matrix(distance, K=K, mu=mu)


def affinity_matrix(dist: np.ndarray, *, K: int = 20, mu: float = 0.5) -> np.ndarray:
    r"""
    Turn a distance matrix into an affinity matrix with a scaled exponential
    (Gaussian) similarity kernel. Port of ``snf.compute.affinity_matrix``.

    .. math::
       W(i, j) = \frac{1}{\sqrt{2\pi}\,\mu\sigma_{ij}}
                 \exp\left(-\frac{\rho^2(x_i, x_j)}{2\mu^2\sigma_{ij}^2}\right),
       \qquad
       \sigma_{ij} = \frac{\bar\rho(x_i, N_i) + \bar\rho(x_j, N_j)
                       + \rho(x_i, x_j)}{3}

    where :math:`\bar\rho(x_i, N_i)` is the mean distance of sample :math:`i` to its
    ``K`` nearest neighbours.

    :param dist: Samples x samples distance matrix. Missing distances stay missing.
    :param K: Number of nearest neighbours used to scale the kernel.
    :param mu: Scaling factor of the kernel, in (0, 1).
    :return: Samples x samples affinity matrix.
    """
    dist = check_symmetric(np.array(dist, dtype=float), raise_warning=False)
    missing = np.isnan(dist)
    dist[np.diag_indices_from(dist)] = 0

    # mean distance of each sample to its K nearest neighbours (excluding itself)
    knn_mean = np.sort(dist, axis=1)[:, 1 : K + 1].mean(axis=1, keepdims=True) + _EPS
    sigma = (knn_mean + knn_mean.T + dist) / 3
    with np.errstate(invalid="ignore"):
        sigma = sigma * (sigma > _EPS) + _EPS

    scale = mu * np.nan_to_num(sigma) + missing
    W = stats.norm.pdf(np.nan_to_num(dist), loc=0, scale=scale)
    W[missing] = np.nan
    return check_symmetric(W, raise_warning=False)


def _find_dominate_set(W: np.ndarray, K: int = 20) -> np.ndarray:
    """
    Keep each sample's ``K`` strongest edges and normalise each row to sum to 1.
    Port of ``snf.compute._find_dominate_set``.
    """
    Wk = W.copy()
    cutoff = 100 - (100 * (K / len(W)))
    Wk[Wk < np.percentile(Wk, cutoff, axis=1, keepdims=True)] = 0
    return Wk / np.nansum(Wk, axis=1, keepdims=True)


def _B0_normalized(W: np.ndarray, alpha: float = 1.0) -> np.ndarray:
    """
    Add ``alpha`` to the diagonal of ``W`` and symmetrise it. Port of
    ``snf.compute._B0_normalized``.
    """
    W = W + (alpha * np.eye(len(W)))
    return check_symmetric(W, raise_warning=False)


def snf(
    affinities: Sequence[np.ndarray],
    K: int = 20,
    t: int = 20,
    alpha: float = 1.0,
) -> np.ndarray:
    """
    Fuse affinity matrices with Similarity Network Fusion. Port of
    ``snf.compute.snf``.

    Each network is normalised and sparsified to its ``K`` strongest edges per
    sample, then all networks are updated ``t`` times by propagating the other
    networks' similarities through their local (K nearest neighbour) structure.

    :param affinities: Two or more samples x samples affinity matrices (e.g. from
        :func:`make_affinity`) for the same samples in the same order. Missing values
        are not allowed.
    :param K: Number of neighbours kept in each network's local structure.
    :param t: Number of fusion iterations.
    :param alpha: Value added to the diagonal after each iteration (self-similarity).
    :return: Fused samples x samples affinity matrix.
    """
    aff = []
    for a in affinities:
        a = np.array(a, dtype=float)
        if a.ndim != 2 or a.shape[0] != a.shape[1]:
            raise ValueError("Affinity matrices must be square.")
        if not np.isfinite(a).all():
            raise ValueError("Affinity matrices must not contain NaN or infinity.")
        aff.append(check_symmetric(a, raise_warning=False))
    if len({a.shape for a in aff}) != 1:
        raise ValueError("Affinity matrices must all have the same shape.")
    if len(aff) < 2:
        raise ValueError("SNF needs at least two affinity matrices.")

    Wk = [None] * len(aff)
    for n, mat in enumerate(aff):
        mat = mat / np.nansum(mat, axis=1, keepdims=True)
        aff[n] = check_symmetric(mat, raise_warning=False)
        Wk[n] = _find_dominate_set(aff[n], int(K))

    Wsum = np.nansum(aff, axis=0)
    for _ in range(t):
        for n, mat in enumerate(aff):
            nzW = np.nan_to_num(Wk[n])
            aw = np.nan_to_num(mat)
            aff0 = nzW @ (Wsum - aw) @ nzW.T / (len(aff) - 1)
            aff[n] = _B0_normalized(aff0, alpha=alpha)
        Wsum = np.nansum(aff, axis=0)

    W = Wsum / len(aff)
    W = W / np.nansum(W, axis=1, keepdims=True)
    return (W + W.T + np.eye(len(W))) / 2


def get_n_clusters(
    arr: np.ndarray, n_clusters: Iterable[int] = range(2, 6)
) -> tuple[int, int]:
    """
    Estimate the number of clusters in an affinity matrix with the eigengap
    heuristic. Port of ``snf.compute.get_n_clusters``.

    :param arr: Samples x samples affinity matrix (e.g. from :func:`snf`).
    :param n_clusters: Candidate numbers of clusters; values below 2 are ignored.
    :return: The best and the second best number of clusters.
    """
    n_clusters = np.asarray(list(n_clusters))
    n_clusters = n_clusters[n_clusters > 1]

    graph = (arr + arr.T) / 2
    graph[np.diag_indices_from(graph)] = 0
    degree = graph.sum(axis=1)
    degree[np.isclose(degree, 0)] += _EPS
    di = np.diag(1 / np.sqrt(degree))
    laplacian = di @ (np.diag(degree) - graph) @ di

    eigs = np.sort(np.linalg.eigvalsh(laplacian))
    eigengap = np.abs(np.diff(eigs))
    eigengap = eigengap * (1 - eigs[:-1]) / (1 - eigs[1:])
    best = eigengap[n_clusters - 1].argsort()[::-1]
    first, second = n_clusters[best[:2]]
    return int(first), int(second)


def _silhouette_samples(arr: np.ndarray, labels: Sequence[Hashable]) -> np.ndarray:
    """
    Silhouette value of each sample computed from affinities instead of distances.
    Port of ``snf.metrics._silhouette_samples``.
    """
    arr = np.array(arr, dtype=float)
    unique_labels, labels = np.unique(np.asarray(labels), return_inverse=True)
    if arr.shape[0] != labels.size:
        raise ValueError("arr and labels must have the same number of samples.")
    if not 1 < len(unique_labels) < arr.shape[0]:
        raise ValueError(
            f"Number of labels is {len(unique_labels)}. Valid values are 2 to "
            "n_samples - 1 (inclusive)"
        )
    arr[np.diag_indices_from(arr)] = 0
    n_per_label = np.bincount(labels, minlength=len(unique_labels))

    # mean affinity to the own cluster (a) and to the most similar other cluster (b)
    intra = np.zeros(arr.shape[0])
    inter = np.zeros(arr.shape[0])
    for label in range(len(unique_labels)):
        mask = labels == label
        rows = arr[mask]
        if n_per_label[label] > 1:
            intra[mask] = rows[:, mask].sum(axis=1) / (n_per_label[label] - 1)
        for other in range(len(unique_labels)):
            if other != label:
                other_mean = rows[:, labels == other].mean(axis=1)
                inter[mask] = np.maximum(inter[mask], other_mean)

    sil = (intra - inter) / np.maximum(intra, inter)
    sil[n_per_label[labels] == 1] = 0  # singletons score 0
    return sil


def silhouette_score(arr: np.ndarray, labels: Sequence[Hashable]) -> float:
    """
    Mean silhouette value computed from an affinity matrix: for each sample,
    ``(a - b) / max(a, b)`` with ``a`` the mean affinity to its own cluster and ``b``
    the highest mean affinity to another cluster. Port of
    ``snf.metrics.silhouette_score``.

    :param arr: Samples x samples affinity matrix.
    :param labels: Cluster label of each sample.
    :return: Mean silhouette value, between -1 and 1.
    """
    return float(np.mean(_silhouette_samples(arr, labels)))


def rank_feature_by_nmi(
    inputs: Iterable[tuple[np.ndarray, _DistanceMetric]],
    W: np.ndarray,
    *,
    K: int = 20,
    mu: float = 0.5,
    n_clusters: int | None = None,
    random_state: int | RandomState | None = None,
) -> list[np.ndarray]:
    """
    Score each feature by the normalized mutual information (NMI) between the
    spectral clustering of the fused network ``W`` and the spectral clustering of the
    affinity matrix of that feature alone. Port of
    ``snf.metrics.rank_feature_by_nmi``.

    :param inputs: Pairs of samples x features datasets and their distance metrics.
    :param W: Fused affinity matrix (e.g. from :func:`snf`).
    :param K: Number of nearest neighbours for the per-feature affinity matrices.
    :param mu: Scaling factor of the similarity kernel.
    :param n_clusters: Number of clusters; estimated with :func:`get_n_clusters` if
        None.
    :param random_state: Seed or NumPy RandomState for the spectral clusterings.
    :return: One array of NMI scores per dataset, one score per feature.
    """
    if n_clusters is None:
        n_clusters = get_n_clusters(W)[0]
    fused_labels = cluster.spectral_clustering(
        W, n_clusters=n_clusters, random_state=random_state
    )
    nmi = []
    for data, metric in inputs:
        data = np.asarray(data)
        scores = np.empty(data.shape[-1])
        for i, feature in enumerate(data.T):
            aff = make_affinity(np.vstack(feature), metric=metric, K=K, mu=mu)
            feature_labels = cluster.spectral_clustering(
                aff, n_clusters=n_clusters, random_state=random_state
            )
            scores[i] = v_measure_score(fused_labels, feature_labels)
        nmi.append(scores)
    return nmi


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
    return [make_affinity(d, metric=m, K=k, mu=mu) for d, m in data_tuples]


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
    fused_aff = snf(affinities, K=k)
    if num_clusters is None:
        num_clusters, _second = get_n_clusters(fused_aff)
    fused_labels = cluster.spectral_clustering(
        fused_aff, n_clusters=num_clusters, random_state=random_state
    )
    fused_labels = [i + 1 for i in fused_labels]
    silhouette = silhouette_score(fused_aff, fused_labels)

    return (fused_aff, fused_labels, num_clusters, silhouette)


def run_snf(
    df_dict: Mapping[str, pd.DataFrame],
    index: _IndexKey | list[_IndexKey] | None = None,
    num_clusters: int | None = None,
    distance_metric: _DistanceMetric = "euclidean",
    k_affinity: int = 5,
    mu_affinity: float = 0.5,
    *,
    random_state: int | RandomState | None = None,
    drop_cols: Iterable[str] | Mapping[str, Iterable[str]] | None = None,
) -> SNFResult:
    """
    Runs Similarity Network Fusion: integration of multiple omics datasets to identify
    similar samples (clusters) (ref: https://www.ncbi.nlm.nih.gov/pubmed/24464287),
    using the functions ported from snfpy (https://github.com/rmarkello/snfpy)

    Only samples present in all datasets are used, in the order of the first dataset.

    :param df_dict: dictionary of datasets to be used (i.e {'rnaseq': rnaseq_data,
        'proteomics': proteomics_data})
    :param index: Sample identifiers for ``pandas.DataFrame.set_index``. Use column
        labels, Series indexed by the rows of each dataset, or arrays of sample IDs.
        Use None to keep the existing indices.
    :param drop_cols: metadata columns to exclude from every dataset, or a mapping
        from dataset name to its excluded columns.
    :param num_clusters: number of clusters to be identified, if None, the algorithm
        finds the best number based on SNF algorithm (recommended)
    :param distance_metric: distance metric used to calculate the sample similarity
        network
    :param k_affinity: number of neighbors used to measure local affinity (KNN)
    :param mu_affinity: normalization factor to scale similarity kernel when constructing
        affinity matrix
    :param random_state: Seed or NumPy RandomState for the spectral clusterings.
    :return: :class:`~acore.types.network_analysis.SNFResult`, a named tuple of

        1. ``feature_scores``: one row per feature with the normalized mutual information
           with the SNF clusters (``MIscore``) and its ``dataset``, sorted by ``MIscore``
           (:class:`~acore.types.network_analysis.SNFFeatureScoresSchema`),
        2. ``fused_network``: fused samples x samples affinity network with the sample
           identifiers as index and columns
           (:class:`~acore.types.network_analysis.SNFFusedNetworkSchema`),
        3. ``clusters``: cluster label of each sample (column ``cluster``, starting at 1)
           (:class:`~acore.types.network_analysis.SNFClustersSchema`),
        4. ``silhouette``: silhouette score of the clusters.
    """
    dataset_labels = list(df_dict)
    datasets = []
    shared_cols = None
    if isinstance(drop_cols, str):
        shared_cols = [drop_cols]
    elif drop_cols is not None and not isinstance(drop_cols, Mapping):
        shared_cols = list(drop_cols)
    for label, df in df_dict.items():
        excluded = (
            drop_cols.get(label) if isinstance(drop_cols, Mapping) else shared_cols
        )
        excluded = columns_to_drop(df, excluded, "drop_cols")
        if index is not None:
            keys = index if isinstance(index, list) else [index]
            index_keys = []
            for key in keys:
                if isinstance(key, pd.Series):
                    key = resolve_metadata(df, key, "index")
                    column = metadata_column(df, key)
                    if column is not None:
                        key = column
                index_keys.append(key)
            df = df.set_index(index_keys)
        datasets.append(df.drop(columns=[col for col in excluded if col in df.columns]))

    common_samples = datasets[0].index
    for df in datasets[1:]:
        common_samples = common_samples.intersection(df.index, sort=False)

    data_tuples = [(d.loc[common_samples].values, distance_metric) for d in datasets]

    fused_aff, fused_labels, num_clusters, silhouette = get_snf_clusters(
        data_tuples,
        num_clusters,
        metric=distance_metric,
        k=k_affinity,
        mu=mu_affinity,
        random_state=random_state,
    )

    fused_labels = pd.DataFrame(
        {"cluster": np.asarray(fused_labels, dtype=int)}, index=common_samples
    )

    snf_features = rank_feature_by_nmi(
        data_tuples,
        fused_aff,
        K=k_affinity,
        mu=mu_affinity,
        n_clusters=num_clusters,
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

    fused_network = pd.DataFrame(
        fused_aff, index=common_samples, columns=common_samples
    )

    return SNFResult(
        feature_scores=SNFFeatureScoresSchema.validate(feature_df),
        fused_network=SNFFusedNetworkSchema.validate(fused_network),
        clusters=SNFClustersSchema.validate(fused_labels),
        silhouette=silhouette,
    )
