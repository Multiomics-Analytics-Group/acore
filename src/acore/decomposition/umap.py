"""Run UMAP on a sample-by-feature DataFrame."""

import pandas as pd

from acore.utils import columns_to_drop, metadata_column, resolve_metadata


def run_umap(
    X_scaled: pd.DataFrame,
    random_state: int = 42,
    *,
    group: str | pd.Series | None = None,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """Embed samples into two dimensions with UMAP and append optional group labels.

    UMAP is fitted with its defaults (``n_components=2``, ``n_neighbors=15``,
    ``min_dist=0.1``) on all remaining columns of ``X_scaled``, which therefore have to
    be numeric and should already be scaled. ``random_state`` is passed to UMAP, which
    then runs single-threaded (``n_jobs=1``) so that the embedding is reproducible.

    :param X_scaled: DataFrame with samples as rows and (scaled) features as columns.
        It may contain metadata columns, which have to be excluded via ``group`` or
        ``drop_cols``.
    :param random_state: seed for UMAP.
    :param group: optional sample labels, either a column label in ``X_scaled`` or a
        Series indexed by its samples. A column of ``X_scaled`` (or a Series equal to
        one) is excluded from the features. The labels are not used for fitting.
    :param drop_cols: metadata columns to exclude before fitting. Columns not in
        ``X_scaled`` are ignored with a warning.
    :return: DataFrame indexed like ``X_scaled`` with the columns ``"UMAP 1"`` and
        ``"UMAP 2"``. If ``group`` is given, a categorical column with the labels is
        appended, named after the group column or Series (``"group"`` for an unnamed
        Series).

    Example::

        embedding = run_umap(data, group="group", drop_cols=["sample"])
    """
    import umap  # slow import (numba compilation), so only import when needed

    excluded = columns_to_drop(X_scaled, drop_cols, "drop_cols")
    labels = None
    if group is not None:
        labels = resolve_metadata(X_scaled, group, "group")
        if labels.name is None:
            labels = labels.rename("group")
        group_column = metadata_column(X_scaled, labels)
        if group_column is not None:
            excluded.append(group_column)
    features = X_scaled.drop(columns=excluded)
    reducer = umap.UMAP(random_state=random_state, n_jobs=1)
    embedding = pd.DataFrame(
        reducer.fit_transform(features),
        index=features.index,
        columns=["UMAP 1", "UMAP 2"],
    )
    if labels is not None:
        embedding.insert(
            len(embedding.columns), labels.name, labels.astype("category").array
        )
    return embedding
