try:
    import kmapper as km
except ImportError as e:
    raise ImportError(
        "Error importing kmapper module. Make sure kmapper is installed. "
        "Install it with: pip install 'acore[all]'"
        f"\n\nError: {e}"
    ) from e
from typing import Any, NamedTuple

import numpy as np
import pandas as pd
from sklearn import cluster, ensemble

from acore.utils import columns_to_drop


class MapperResult(NamedTuple):
    simplicial_complex: dict[str, Any]
    metadata: dict[str, dict[int, Any]]


def run_mapper(
    data: pd.DataFrame,
    lenses: list[str] | None = None,
    # n_cubes: int = 15,
    # overlap: float = 0.5,
    n_clusters: int = 3,
    linkage: str = "complete",
    affinity: str = "correlation",
    *,
    drop_cols: list[str] | None = None,
) -> MapperResult:
    """

    :param data:
    :param lenses:
    :param n_clusters:
    :param linkage:
    :param affinity:
    :param drop_cols: metadata columns to exclude before fitting.
    :return: Named tuple with the fields ``simplicial_complex``, the KeplerMapper
        graph (nodes, links and meta data), and ``metadata``, a dictionary with
        ``"labels"`` mapping the row position of each sample to its index label.

    """

    if lenses is None:
        lenses = ["l2norm"]
    X = data.drop(columns=columns_to_drop(data, drop_cols, "drop_cols"))
    X = X._get_numeric_data()
    labels = {i: data.index[i] for i in range(len(data.index))}

    model = ensemble.IsolationForest(random_state=1729)
    model.fit(X)
    lens1 = model.decision_function(X).reshape((X.shape[0], 1))

    # Create another 1-D lens with L2-norm
    mapper = km.KeplerMapper(verbose=0)
    lens2 = mapper.fit_transform(X, projection=lenses[0])

    # Combine both lenses to get a 2-D [Isolation Forest, L^2-Norm] lens
    lens = np.c_[lens1, lens2]

    # Define the simplicial complex
    simplicial_complex = mapper.map(
        lens,
        X,
        clusterer=cluster.AgglomerativeClustering(
            n_clusters=n_clusters, linkage=linkage, metric=affinity
        ),
    )

    return MapperResult(
        simplicial_complex=simplicial_complex, metadata={"labels": labels}
    )
