"""Module normalization for analysis. This module provides functions to normalize data for analysis.

The higher-level convience functions are `normalize_data` and `normalize_data_by_group`.
Combat normalization was added using the inmoose package.

The actual normalization functions are in strategies.py.
"""

from __future__ import annotations

import pandas as pd

from acore.utils import columns_to_drop, metadata_column, resolve_metadata

from .strategies import (
    linear_normalization,
    median_normalization,
    median_polish_normalization,
    median_zero_normalization,
    quantile_normalization,
    zscore_normalization,
)

__all__ = ["combat_batch_correction", "normalize_data", "normalize_data_per_group"]


def normalize_data_per_group(
    data: pd.DataFrame,
    group: str | int | list[str | int] | pd.Series,
    method: str = "median",
    normalize: str | None = None,
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    This function normalizes the data by group using the selected method

    :param data: DataFrame with the data to be normalized (samples x features)
    :param group: group column, list of group columns, or Series indexed by samples.
    :param drop_cols: metadata columns to exclude from normalization and output.
    :param str method: normalization method to choose among: median_polish, median,
                        quantile, linear
    :param str normalize: whether the normalization should be done by 'features' (columns) or 'samples' (rows) (default None)
    :return: pandas.DataFrame.

    Example::

        result = normalize_data_per_group(data, group='group', method='median')
    """
    excluded = columns_to_drop(data, drop_cols, "drop_cols")
    if isinstance(group, pd.Series):
        group = resolve_metadata(data, group, "group")
        group_column = metadata_column(data, group)
        group_cols = [group_column] if group_column is not None else []
    else:
        keys = group if isinstance(group, list) else [group]
        group_cols = [key for key in keys if key in data.columns]

    normalized = []
    for _, group_data in data.groupby(group, observed=True):
        features = group_data.drop(columns=[*excluded, *group_cols])
        result = normalize_data(features, method=method, normalize=normalize)
        for column in group_cols:
            if column not in excluded:
                result[column] = group_data[column].array
        normalized.append(result)
    if normalized:
        return pd.concat(normalized)
    return data.drop(columns=excluded).iloc[:0]


def normalize_data(
    data: pd.DataFrame,
    method: str = "median",
    normalize: str | None = None,
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    This function normalizes the data using the selected method. Normalizes only nummeric
    data, but keeps the non-numeric columns in the output DataFrame.

    :param data: DataFrame with the data to be normalized (samples x features).
        Text columns such as 'sample' or 'group' can stay in the table, they are kept
        unchanged in the result, and there is no ``drop_cols`` parameter.
    :param str method: normalization method to choose among: median (default),
                       median_polish, median_zero, quantile, linear, zscore
    :param str normalize: whether the normalization should be done by 'features' (columns)
                          or 'samples' (rows) (default None)
    :param drop_cols: metadata columns to exclude from normalization and output.
    :return: pandas.DataFrame.

    Example::

        result = normalize_data(data, method='median_polish')
    """
    data = data.drop(columns=columns_to_drop(data, drop_cols, "drop_cols"))
    numeric_cols = data.select_dtypes(
        include=["int64", "float64"]
    )  # ! too restrictive?
    non_numeric_cols = data.select_dtypes(
        exclude=["int64", "float64"]
    )  # ! too restrictive?
    if numeric_cols.empty:
        raise ValueError("No numeric columns found in data.")

    if method == "median_polish":
        norm_data = median_polish_normalization(numeric_cols, max_iter=250)
    elif method == "median_zero":
        norm_data = median_zero_normalization(numeric_cols, normalize)
    elif method == "median":
        norm_data = median_normalization(numeric_cols, normalize)
    elif method == "quantile":
        norm_data = quantile_normalization(numeric_cols)
    elif method == "linear":
        norm_data = linear_normalization(numeric_cols, method="l1", normalize=normalize)
    elif method == "zscore":
        norm_data = zscore_normalization(numeric_cols, normalize)
    else:
        raise ValueError(
            "Invalid normalization method. Should be one of:"
            " 'median', 'median_polish', 'median_zero', 'quantile', 'linear', 'zscore'"
        )

    if non_numeric_cols is not None and not non_numeric_cols.empty:
        norm_data = norm_data.join(non_numeric_cols)

    return norm_data
