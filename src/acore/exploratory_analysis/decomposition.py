import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE

from acore.utils import columns_to_drop, metadata_column, resolve_metadata


def _get_annotations(data, annotation_cols):
    """Select annotation columns (or index levels) with a positional index and
    return the columns which should not be used as features."""
    index_names = [name for name in data.index.names if name is not None]
    missing_annotation_cols = [
        col
        for col in annotation_cols
        if col not in data.columns and col not in index_names
    ]
    if missing_annotation_cols:
        warnings.warn(
            f"Annotation columns not found in data columns or index: "
            f"{missing_annotation_cols}. They are ignored."
        )
    annotation_cols = [
        col for col in annotation_cols if col not in missing_annotation_cols
    ]
    # positional index, as the group labels used as index are not unique
    annotations = pd.DataFrame(
        {
            col: (
                data[col].to_numpy()
                if col in data.columns
                else data.index.get_level_values(col)
            )
            for col in annotation_cols
        },
        index=pd.RangeIndex(len(data)),
    )
    # annotation columns are not used as features
    non_feature_cols = set(annotation_cols).intersection(data.columns)
    return annotations, non_feature_cols


def _prepare_embedding(data, group, drop_cols, annotation_cols, dropna):
    groups = (
        resolve_metadata(data, group, "group")
        if group is not None
        else pd.Series(index=data.index, dtype=object)
    )
    annotations, non_feature_cols = _get_annotations(data, annotation_cols or [])
    non_feature_cols.update(columns_to_drop(data, drop_cols, "drop_cols"))
    group_column = metadata_column(data, groups) if group is not None else None
    if group_column is not None:
        non_feature_cols.add(group_column)
    features = data.drop(columns=list(non_feature_cols)).select_dtypes("number")
    if dropna:
        features = features.dropna(axis=1)
    return features, groups, annotations


def _check_components(components: int) -> None:
    """Embeddings need at least two components (columns "x" and "y")."""
    if components < 2:
        raise ValueError(f"At least two components are required, got {components}.")


def run_pca(
    data: pd.DataFrame,
    drop_cols: list[str] | None = None,
    group: str | pd.Series | None = "group",
    annotation_cols: list[str] | None = None,
    components: int = 2,
    dropna: bool = True,
) -> tuple[tuple[pd.DataFrame, pd.DataFrame, np.ndarray | list[float]], dict[str, str]]:
    """
    Performs principal component analysis and returns the values of each component for each sample
    and each protein, and the loadings for each protein.

    For information visit
    https://scikit-learn.org/stable/modules/generated/sklearn.decomposition.PCA.html.

    :param data: pandas dataframe with samples as rows and protein identifiers as columns
                 (with additional columns 'group', 'sample' and 'subject').
    :param list drop_cols: column labels to be dropped from the dataframe.
                           Default is [] if None.
    :param group: group column or Series indexed by samples. Use None for unlabelled samples.
    :param list annotation_cols: list of columns to be added in the scatter plot annotation.
                                 Default is [] if None. Can be columns or index
                                 level names; missing ones are ignored with a warning.
    :param int components: number of components to keep.
    :param bool dropna: if True removes all columns with any missing values.
    :return: Tuple of (1) three pandas dataframes: components, loadings and variance, and
        (2) readable names of the embedding columns ("x", "y" and "z" if
        more than two components), e.g. for axis titles.

    Example::

        result = run_pca(data, drop_cols=['sample', 'subject'], group='group',
                         components=2, dropna=True)
    """

    _check_components(components)
    np.random.seed(112736)
    if data.empty:
        raise ValueError("Dataframe is empty.")

    df, groups, annotations = _prepare_embedding(
        data, group, drop_cols, annotation_cols, dropna
    )
    X = df.values

    if min(X.shape) < components:
        raise ValueError(f"PCA needs at least {components} samples and features.")
    pca = PCA(n_components=components)
    X = pca.fit_transform(X)
    var_exp = pca.explained_variance_ratio_
    loadings = pd.DataFrame(pca.components_.transpose())
    loadings.index = df.columns
    # ? apply calculation before transposition on columns (for performance)
    values = {
        index: np.sqrt(np.power(row, 2).sum()) for index, row in loadings.iterrows()
    }
    loadings["value"] = loadings.index.map(values.get)
    loadings = loadings.sort_values(by="value", ascending=False)
    args = {
        "x": "PC1" + f" ({var_exp[0]:.2f})",
        "y": "PC2" + f" ({var_exp[1]:.2f})",
        "value": "feature_communality",
        "group": "group",
    }
    if components == 2:
        pca_cols = ["x", "y"]
        loadings.columns = ["x", "y", "value"]
    if components > 2:
        args.update({"z": "PC3" + f" ({var_exp[2]:.2f})"})
        pca_cols = ["x", "y", "z"] + [str(i) for i in range(3, components)]
        loading_cols = [str(i) for i in loadings.columns[3:]]
        loadings.columns = ["x", "y", "z"] + loading_cols
    resultDf = pd.DataFrame(X, columns=pca_cols)
    resultDf.insert(0, "group", groups.to_numpy())
    resultDf = pd.concat(
        [resultDf, annotations.drop(columns="group", errors="ignore")], axis=1
    )

    return (resultDf, loadings, var_exp), args


def run_tsne(
    data: pd.DataFrame,
    drop_cols: list[str] | None = None,
    group: str | pd.Series | None = "group",
    annotation_cols: list[str] | None = None,
    components: int = 2,
    perplexity: int = 40,
    max_iter: int = 1000,
    init: str = "pca",
    dropna: bool = True,
    method: str = "barnes_hut",
    random_state: int | None = None,
) -> tuple[dict[str, pd.DataFrame], dict[str, str]]:
    """
    Performs t-distributed Stochastic Neighbor Embedding analysis.

    For more information visit
    https://scikit-learn.org/stable/modules/generated/sklearn.manifold.TSNE.html.

    :param data: pandas dataframe with samples as rows and protein identifiers as columns
                 (with additional columns 'group', 'sample' and 'subject').
    :param list drop_cols: column labels to be dropped from the dataframe.
                           Default is [] if None.
    :param group: group column or Series indexed by samples. Use None for unlabelled samples.
    :param int components: dimension of the embedded space.
    :param list annotation_cols: list of columns to be added in the scatter plot annotation.
                                 Default is [] if None. Can be columns or index
                                 level names; missing ones are ignored with a warning.
    :param int perplexity: related to the number of nearest neighbors that is used
                           in other manifold learning algorithms.
                           Consider selecting a value between 5 and 50.
    :param int max_iter: maximum number of iterations for the optimization (at least 250).
    :param str init: initialization of embedding ('random', 'pca' or
                     numpy array of shape n_samples x n_components).
    :param bool dropna: if True removes all columns with any missing values.
    :param str method: gradient calculation algorithm ('barnes_hut' or 'exact').
                       'barnes_hut' is an approximation computed in float32 whose
                       results can differ between CPU architectures (e.g. arm64
                       vs x64) for small or ill-conditioned data. 'exact' is
                       slower (quadratic) but reproducible across platforms.
    :param int random_state: seed for reproducible results (used with
                             init='random' and the optimization).
    :return: Tuple of (1) dictionary with the pandas dataframe of embedding vectors and
        (2) readable names of the embedding columns ("x", "y" and "z" if
        more than two components), e.g. for axis titles.

    Example::

        result = run_tsne(data,
                          drop_cols=['sample', 'subject'],
                          group='group',
                          components=2,
                          perplexity=40,
                          max_iter=1000,
                          init='pca',
                          dropna=True
                        )
    """

    _check_components(components)
    result = {}
    args = {}
    df, groups, annotations = _prepare_embedding(
        data, group, drop_cols, annotation_cols, dropna
    )
    X = df.values
    if X.size > 0:
        tsne = TSNE(
            n_components=components,
            verbose=0,
            perplexity=perplexity,
            max_iter=max_iter,
            init=init,
            method=method,
            random_state=random_state,
        )
        X = tsne.fit_transform(X)
        args = {"x": "t-SNE1", "y": "t-SNE2"}
        embedding_cols = ["x", "y"]
        if components > 2:
            args.update({"z": "t-SNE3"})
            embedding_cols = ["x", "y", "z"] + [str(i) for i in range(3, components)]
        resultDf = pd.DataFrame(X, columns=embedding_cols)
        resultDf.insert(0, "group", groups.to_numpy())
        resultDf = pd.concat(
            [resultDf, annotations.drop(columns="group", errors="ignore")], axis=1
        )
        result["tsne"] = resultDf
    return result, args


def run_umap(
    data: pd.DataFrame,
    drop_cols: list[str] | None = None,
    group: str | pd.Series | None = "group",
    annotation_cols: list[str] | None = None,
    n_neighbors: int = 10,
    min_dist: float = 0.3,
    metric: str = "cosine",
    dropna: bool = True,
    components: int = 2,
) -> tuple[dict[str, pd.DataFrame], dict[str, str]]:
    """
    Performs Uniform Manifold Approximation and Projection.

    For more information vist https://umap-learn.readthedocs.io.

    :param data: pandas dataframe with samples as rows and protein identifiers as columns
                 (with additional columns 'group', 'sample' and 'subject').
    :param list drop_cols: column labels to be dropped from the dataframe.
                           Default is [] if None.
    :param group: group column or Series indexed by samples. Use None for unlabelled samples.
    :param list annotation_cols: list of columns to be added in the scatter plot annotation.
                                 Default is [] if None. Can be columns or index
                                 level names; missing ones are ignored with a warning.
    :param int n_neighbors: number of neighboring points used
                            in local approximations of manifold structure.
    :param float min_dist: controls how tightly the embedding is allowed compress points together.
    :param str metric: metric used to measure distance in the input space.
    :param bool dropna: if True removes all columns with any missing values.
    :param int components: dimension of the embedded space. The columns are named
                           "x", "y", "z", "3", "4", ... as for PCA and t-SNE.
    :return: Tuple of (1) dictionary with the pandas dataframe of the embedding of the
        training data in low-dimensional space and (2) readable names of the embedding
        columns ("x", "y" and "z" if more than two components), e.g. for axis titles.

    Example::

        result = run_umap(data,
                          drop_cols=['sample', 'subject'],
                          group='group',
                          n_neighbors=10,
                          min_dist=0.3,
                          metric='cosine',
                          dropna=True
                        )
    """
    _check_components(components)
    np.random.seed(1145536)
    result = {}
    args = {}
    df, groups, annotations = _prepare_embedding(
        data, group, drop_cols, annotation_cols, dropna
    )
    X = df.values

    if not X.size:
        return result, args

    import umap  # slow import (numba compilation), so only import when needed

    X = umap.UMAP(
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        metric=metric,
        n_components=components,
    ).fit_transform(X)
    args = {"x": "UMAP1", "y": "UMAP2"}
    embedding_cols = ["x", "y"]
    if components > 2:
        args.update({"z": "UMAP3"})
        embedding_cols = ["x", "y", "z"] + [str(i) for i in range(3, components)]
    resultDf = pd.DataFrame(X, columns=embedding_cols)
    resultDf.insert(0, "group", groups.to_numpy())
    resultDf = pd.concat(
        [resultDf, annotations.drop(columns="group", errors="ignore")], axis=1
    )
    result["umap"] = resultDf

    return result, args
