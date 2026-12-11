import pandas as pd

from acore.utils import (
    columns_to_drop,
    metadata_column,
    resolve_metadata,
    use_sample_ids_as_index,
)


def _missingness_input(data, group, drop_cols, sample_id_col):
    data = use_sample_ids_as_index(data, sample_id_col)
    # the sample ID column is now the index, so there is nothing to drop for it
    if drop_cols is not None:
        drop_cols = [column for column in drop_cols if column != sample_id_col]
    labels = resolve_metadata(data, group, "group") if group is not None else None
    cols = columns_to_drop(
        data, ["sample"] if drop_cols is None else drop_cols, "drop_cols"
    )
    group_column = metadata_column(data, labels) if labels is not None else None
    if group_column is not None:
        cols.append(group_column)
    return data.drop(columns=cols), labels


def extract_number_missing(
    data: pd.DataFrame,
    min_valid: int,
    drop_cols: list[str] | None = None,
    group: str | pd.Series | None = "group",
    sample_id_col: str | None = None,
) -> list[str]:
    """
    Counts how many valid values exist in each column and filters column labels with more
    valid values than the minimum threshold defined.

    :param data: pandas DataFrame with group as rows and protein identifier as column.
    :param group: group column or Series indexed by samples.
                      If None, number of valid values is counted across all samples,
                      otherwise is counted per unique group identifier.
    :param int min_valid: required, there is no default, so pass it in every call, for
                          example ``min_valid=3``. A column is kept when it has at least
                          this many valid values in at least one group (in all samples
                          if ``group`` is None).
    :param list drop_cols: column labels to be dropped, such as the column holding the
                           sample IDs of a table read from a file. Default is
                           ['sample'] if None.
    :param str sample_id_col: name of the column that holds the sample IDs, for a table
                              read from a file, such as a CSV, whose sample IDs are a
                              column rather than the index. It is never counted as a
                              feature. Default None: the sample IDs are the index.
    :return: List of column labels above the threshold.

    Example::

        result = extract_number_missing(data, min_valid=3, drop_cols=['sample'], group='group')
    """
    features, labels = _missingness_input(data, group, drop_cols, sample_id_col)
    if labels is None:
        groups = features.loc[:, features.notna().sum() >= min_valid]
    else:
        groups = features.notna().groupby(labels, observed=True).sum()
        groups = groups[groups >= min_valid]

    groups = groups.dropna(how="all", axis=1)
    return groups.columns.unique().tolist()


def extract_percentage_missing(
    data: pd.DataFrame,
    missing_max: float,
    drop_cols: list[str] | None = None,
    group: str | pd.Series | None = "group",
    how: str = "all",
    sample_id_col: str | None = None,
) -> list[str]:
    """
    Extracts ratio of missing/valid values in each column and filters column labels with
    lower ratio than the minimum threshold defined.

    :param data: pandas dataframe with group as rows and protein identifier as column.
    :param float missing_max: maximum ratio of missing/valid values to be filtered.
    :param list drop_cols: column labels to be dropped from the dataframe.
                           Default is ['sample'] if None.
    :param group: group column or Series indexed by samples.
                      If None, ratio is calculated across all samples,
                      otherwise is calculated per unique group identifier.
    :param str how: define if labels with a higher percentage of missing values than the threshold
                    in any group ('any') or in all groups ('all') should be filtered
    :param str sample_id_col: name of the column that holds the sample IDs, for a table
                              read from a file, such as a CSV, whose sample IDs are a
                              column rather than the index. It is never counted as a
                              feature. Default None: the sample IDs are the index.
    :return: List of column labels below the threshold.

    Example::
        result = extract_percentage_missing(data, missing_max=0.3,
                                            drop_cols=['sample'], group='group')
    """
    features, labels = _missingness_input(data, group, drop_cols, sample_id_col)
    if labels is None:
        groups = features.loc[:, features.isna().mean() <= missing_max].columns
    else:
        groups = features.isna().groupby(labels, observed=True).mean()
        groups = groups[groups <= missing_max]
        if how == "all":
            groups = groups.dropna(how="all", axis=1).columns.unique().tolist()
        elif how == "any":
            groups = groups.dropna(how="any", axis=1).columns.unique().tolist()
        else:
            if how in groups.index:
                groups = groups.loc[how, :].dropna().index.unique().tolist()

    return groups
