import warnings
from collections.abc import Hashable, Iterable
from typing import Any

import numpy as np
import pandas as pd


def convertToEdgeList(data: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    """
    This function converts a pandas dataframe to an edge list where index becomes the source nodes and columns the target nodes.

    :param data: pandas dataframe.
    :param list cols: names for dataframe columns.
    :return: Pandas dataframe with columns cols.
    """
    data.index.name = None
    edge_list = data.stack().reset_index()
    edge_list.columns = cols

    return edge_list


MAX_LISTED_COLUMNS = 20


def check_columns_in_data(data: pd.DataFrame, **parameters: Any) -> None:
    """
    Raise a ValueError naming every requested column that is not in the data.

    Pandas reports a wrong column name as a bare ``KeyError`` that names neither
    the argument at fault nor the columns that could have been used instead.

    :param data: DataFrame the columns are looked up in.
    :param parameters: argument name and the column label, or list of column
                       labels, passed for it. Arguments set to None are skipped.
    :raises ValueError: if any requested column is not in ``data.columns``.

    Example::

        check_columns_in_data(data, group="group", drop_cols=["sample"])

    """
    for parameter, requested in parameters.items():
        if requested is None:
            continue

        # a tuple that is itself a column label (MultiIndex columns) is one column
        is_column_label = isinstance(requested, tuple) and requested in data.columns
        requested_is_list = pd.api.types.is_list_like(requested) and not is_column_label
        requested_columns = list(requested) if requested_is_list else [requested]
        missing_columns = [
            column for column in requested_columns if column not in data.columns
        ]
        if not missing_columns:
            continue

        # a list argument is reported as a list, a single column as one label
        missing = missing_columns if requested_is_list else missing_columns[0]
        listed_columns = list(data.columns[:MAX_LISTED_COLUMNS])
        hidden_count = len(data.columns) - len(listed_columns)
        hidden_message = f" and {hidden_count} more" if hidden_count > 0 else ""
        raise ValueError(
            f"{parameter}={missing!r} is not in the data columns. "
            f"Available columns: {listed_columns}{hidden_message}"
        )


def use_sample_ids_as_index(
    data: pd.DataFrame, sample_id_col: Hashable | None
) -> pd.DataFrame:
    """
    Return the table with the sample IDs as its row index.

    A table read from a file, such as a CSV, has its sample IDs in a column, while
    the analysis functions look samples up by the row index and treat every other
    column as a feature. Naming that column moves it into the index.

    :param data: DataFrame with samples as rows.
    :param sample_id_col: name of the column that holds the sample IDs, or None when
                          the sample IDs already are the index.
    :return: ``data`` itself if ``sample_id_col`` is None, otherwise a copy indexed
             by that column.
    :raises ValueError: if ``sample_id_col`` is not a column of ``data``.
    """
    if sample_id_col is None:
        return data
    check_columns_in_data(data, sample_id_col=sample_id_col)
    return data.set_index(sample_id_col)


def restore_sample_id_column(
    result: pd.DataFrame, data: pd.DataFrame, sample_id_col: Hashable | None
) -> pd.DataFrame:
    """
    Give a table filtered by :func:`use_sample_ids_as_index` the layout of ``data``.

    The sample ID column goes back to where it was in ``data``, among the columns
    that are kept, and the rows get the index of ``data`` again.

    :param result: table indexed by the sample IDs, with the rows of ``data`` in
                   the same order and a subset of its other columns.
    :param data: the table as it was passed in.
    :param sample_id_col: name of the sample ID column, or None when the sample IDs
                          were the index all along.
    :return: ``result`` itself if ``sample_id_col`` is None, otherwise ``result``
             with the sample ID column restored.
    """
    if sample_id_col is None:
        return result
    restored = result.reset_index()
    kept_columns = set(restored.columns)
    restored = restored[[column for column in data.columns if column in kept_columns]]
    restored.index = data.index
    return restored


def columns_to_drop(
    data: pd.DataFrame,
    columns: Iterable | None,
    parameter: str,
    required: dict[str, str | list[str] | None] | None = None,
) -> list[Hashable]:
    """
    Return the columns to drop that are in the data, warning about the others.

    A column that is already missing leaves the data as the caller wants it, so
    for an argument that only lists columns to drop it is not an error. A column
    the function needs, such as its subject column, is not dropped: listing it
    as "not a measurement" would only make the call fail later on its absence.

    :param data: DataFrame the columns are dropped from.
    :param columns: column labels passed to drop, or None.
    :param parameter: argument name, used in the warning.
    :param required: argument name and the column, or list of columns, the function
                     uses for it, for the columns that must stay. They are kept and
                     warned about.
    :return: list of the labels that are columns of ``data``, in the order given,
             without the required columns.

    Example::

        drop_cols = columns_to_drop(data, drop_cols, "drop_cols")

    """
    if columns is None:
        return []
    # an iterator can be read only once, and the caller reads the result again
    columns = [columns] if isinstance(columns, str) else list(columns)

    missing_columns = [column for column in columns if column not in data.columns]
    if missing_columns:
        warnings.warn(
            f"{parameter}={missing_columns!r} is not in the data columns, "
            "so there is nothing to drop there.",
            UserWarning,
            stacklevel=3,
        )
    present_columns = [column for column in columns if column in data.columns]

    required_by_column = {}
    for argument, needed in (required or {}).items():
        if needed is None:
            continue
        for column in [needed] if isinstance(needed, str) else needed:
            required_by_column[column] = argument
    for column in present_columns:
        if column in required_by_column:
            warnings.warn(
                f"{parameter} lists {column!r}, which is the column of "
                f"'{required_by_column[column]}'; it is kept, as it is needed.",
                UserWarning,
                stacklevel=3,
            )
    return [column for column in present_columns if column not in required_by_column]


def resolve_metadata(data: pd.DataFrame, column, parameter: str) -> pd.Series:
    """Resolve a column label or align an external Series to the sample index."""
    if not isinstance(column, pd.Series):
        check_columns_in_data(data, **{parameter: column})
        return data[column]
    if column.index.equals(data.index):
        return column
    if (
        column.index.nlevels != data.index.nlevels
        or not column.index.is_unique
        or not data.index.isin(column.index).all()
    ):
        raise ValueError(f"{parameter} must be a Series indexed by the rows of data.")
    return column.reindex(data.index)


def metadata_column(data: pd.DataFrame, values: pd.Series) -> str | None:
    """Return the input column supplying the aligned metadata, if present."""
    name = values.name
    if isinstance(name, str) and name in data.columns and data[name].equals(values):
        return name
    return None


def bind_metadata(data: pd.DataFrame, **columns) -> tuple[pd.DataFrame, dict]:
    """Make external Series available as columns for routines that need labels.

    parameters are provided e.g. as group="group" or group=group_series, and the returned
    columns dict has the column labels that can be used in the data. If a Series is
    already present in the data, its name is used; otherwise a new column is created with
    a unique name.
    """
    named_columns = {column for column in columns.values() if isinstance(column, str)}
    for parameter, column in columns.items():
        if isinstance(column, pd.Series):
            values = resolve_metadata(data, column, parameter)
            existing = metadata_column(data, values)
            if existing is not None:
                columns[parameter] = existing
                continue
            name = column.name
            if not isinstance(name, str) or not name.isidentifier():
                name = parameter
            while (
                name in data.columns
                or name in data.index.names
                or name in named_columns
            ):
                name = f"_{name}"
            data = data.assign(**{name: values})
            columns[parameter] = name
    return data, columns


# TODO move to dsp_pandas
def check_is_paired(df: pd.DataFrame, subject: str | None, group: str) -> bool:
    """
    Check if samples are paired, i.e. every subject is measured in more than one group.

    Subjects that only appear in a single group (even with several measurements) are
    nested in that group and do not make the data paired: Paired data are e.g. repeated
    measurements of the same subjects in different timepoints or conditions.

    :param df: pandas dataframe with samples as rows and features as columns
        (with additional columns 'group', 'sample' and 'subject').
    :param str subject: column with subject identifiers
    :param str group: column with group identifiers
    :return: True if paired samples.
    :rtype: bool Wheather all subjects are measured in more than one group
                (timepoint or condition).
    """
    is_pair = False
    if subject is not None:
        count_subject_groups = df.groupby(subject)[group].nunique()
        is_pair = (count_subject_groups > 1).all()

    return is_pair


def transform_into_wide_format(
    data: pd.DataFrame | None,
    index: str | list[str] | None,
    columns: str,
    values: str,
    extra: list[str] | None = None,
) -> pd.DataFrame:
    """
    This function converts a Pandas DataFrame from long to wide format using
    pandas pivot_table() function.

    :param data: long-format Pandas DataFrame
    :param list index: columns that will be converted into the index
    :param str columns: column name whose unique values will become the new column names
    :param str values: column to aggregate
    :param list extra: additional columns to be kept as columns
    :return: Wide-format pandas DataFrame

    Example::

        result = transform_into_wide_format(df, index='index', columns='x', values='y', extra='group')

    """
    if extra is None:
        extra = []
    df = pd.DataFrame()
    extra_cols = None
    if data is not None:
        df = data.copy()
        if not df.empty:
            if index is None:
                df = df.reset_index()
                index = "index"
            cols = []
            append_to_list(cols, columns)
            append_to_list(cols, values)
            append_to_list(cols, index)
            if len(extra) > 0:
                append_to_list(extra, index)
                extra_cols = df[extra].set_index(index)
            df = df[cols]
            df = df.drop_duplicates()
            if isinstance(index, list):
                df = df.pivot_table(
                    index=index, columns=columns, values=values, aggfunc="first"
                )
            else:
                df = df.pivot(index=index, columns=columns, values=values)
            if extra_cols is not None:
                df = df.join(extra_cols)

            df = df.drop_duplicates()
            df = df.reset_index()

    return df


def transform_into_long_format(
    data: pd.DataFrame | None,
    drop_columns: list[str],
    group: str | list[str],
    columns: list[str] | None = None,
) -> pd.DataFrame:
    """
    Converts a Pandas DataDrame from wide to long format using pd.melt()
    function.

    :param data: wide-format Pandas DataFrame
    :param list drop_columns: columns to be deleted
    :param group: column(s) to use as identifier variables
    :type group: str or list
    :param list columns: names to use for the 1)variable column, and for the 2)value column
    :return: Long-format Pandas DataFrame.

    Example::

        result = transform_into_long_format(df, drop_columns=['sample', 'subject'], group='group', columns=['name','y'])
    """
    if columns is None:
        columns = ["name", "y"]
    long_data = pd.DataFrame()
    if data is not None:
        data = data.drop(drop_columns, axis=1)

        long_data = pd.melt(
            data, id_vars=group, var_name=columns[0], value_name=columns[1]
        )
        long_data = long_data.set_index(group)
        long_data.columns = columns

    return long_data


def remove_group(data: pd.DataFrame) -> pd.DataFrame:
    """
    Removes column with label 'group'.

    :param data: pandas dataframe with one column labelled 'group'
    :return: Pandas dataframe

    Example::

        result = remove_group(data)
    """
    data.drop(["group"], axis=1)
    return data


def calculate_fold_change(df: pd.DataFrame, condition1: str, condition2: str) -> float:
    """
    Calculates fold-changes between two groups for all proteins in a dataframe.

    :param df: pandas dataframe with samples as rows and protein identifiers as columns.
    :param str condition1: identifier of first group.
    :param str condition2: identifier of second group.
    :return: Numpy array.

    Example::

        result = calculate_fold_change(data, 'group1', 'group2')
    """
    group1 = df[condition1]
    group2 = df[condition2]

    if isinstance(group1, np.float64):
        group1 = np.array(group1)
    else:
        group1 = group1.values
    if isinstance(group2, np.float64):
        group2 = np.array(group2)
    else:
        group2 = group2.values

    if np.isnan(group1).all() or np.isnan(group2).all():
        fold_change = np.nan
    else:
        fold_change = np.nanmedian(group1) - np.nanmedian(group2)

    return fold_change


def pooled_standard_deviation(
    sample1: np.ndarray, sample2: np.ndarray, ddof: int
) -> float:
    """
    Calculates the pooled standard deviation.
    For more information visit https://www.hackdeploy.com/learn-what-is-statistical-power-with-python/.

    :param array sample1: numpy array with values for first group
    :param array sample2: numpy array with values for second group
    :param int ddof: degrees of freedom
    """
    # calculate the sample size
    n1, n2 = len(sample1), len(sample2)
    # calculate the variances
    var1, var2 = np.var(sample1, ddof=1), np.var(sample2, ddof=ddof)
    # calculate the pooled standard deviation
    numerator = ((n1 - 1) * var1) + ((n2 - 1) * var2)
    denominator = n1 + n2 - 2
    return np.sqrt(numerator / denominator)


def cohens_d(sample1: np.ndarray, sample2: np.ndarray, ddof: int) -> float:
    """
    Calculates Cohen's d effect size based on the distance between two means, measured in standard deviations.
    For more information visit https://www.hackdeploy.com/learn-what-is-statistical-power-with-python/.

    :param array sample1: numpy array with values for first group
    :param array sample2: numpy array with values for second group
    :param int ddof: degrees of freedom
    """
    u1, u2 = np.mean(sample1), np.mean(sample2)
    s_pooled = pooled_standard_deviation(sample1, sample2, ddof)

    return (u1 - u2) / s_pooled


def hedges_g(
    df: pd.DataFrame, condition1: str, condition2: str, ddof: int = 0
) -> float:
    """
    Calculates Hedges’ g effect size (more accurate for sample sizes below 20 than Cohen's d).
    For more information visit https://docs.scipy.org/doc/numpy/reference/generated/numpy.nanstd.html.

    :param df: pandas dataframe with samples as rows and protein identifiers as columns.
    :param str condition1: identifier of first group.
    :param str condition2: identifier of second group.
    :param int ddof: means Delta Degrees of Freedom.
    :return: Numpy array.

    Example::

        result = hedges_g(data, 'group1', 'group2', ddof=0)
    """
    group1 = df[condition1]
    group2 = df[condition2]

    if isinstance(group1, np.float64):
        group1 = np.array(group1)
    else:
        group1 = group1.values
    if isinstance(group2, np.float64):
        group2 = np.array(group2)
    else:
        group2 = group2.values

    ng1 = group1.size
    ng2 = group2.size
    # dof = ng1 + ng2 - 2
    if np.isnan(group1).all() or np.isnan(group2).all():
        g = np.nan
    else:
        meang1 = np.nanmean(group1)
        meang2 = np.nanmean(group2)
        sdpooled = np.nanstd(np.concatenate([group1, group2]), ddof=ddof)

        # Correct bias small sample size
        if ng1 + ng2 < 50:
            g = (
                ((meang1 - meang2) / sdpooled)
                * ((ng1 + ng2 - 3) / (ng1 + ng2 - 2.25))
                * np.sqrt((ng1 + ng2 - 2) / (ng1 + ng2))
            )
        else:
            g = (meang1 - meang2) / sdpooled

    return g


def unit_vector(vector: np.ndarray) -> np.ndarray:
    """
    Returns the unit vector of the vector.
    :param tuple vector: vector
    :return tuple unit_vector: unit vector
    """
    return vector / np.linalg.norm(vector)


def flatten(t: Iterable, my_list: list | None = None) -> list:
    """
    Code from: https://gist.github.com/shaxbee/0ada767debf9eefbdb6e
    Acknowledgements: Zbigniew Mandziejewicz (shaxbee)
    Generator flattening the structure

    >>> list(flatten([2, [2, (4, 5, [7], [2, [6, 2, 6, [6], 4]], 6)]]))
    [2, 2, 4, 5, 7, 2, 6, 2, 6, 6, 4, 6]
    """

    if my_list is None:
        my_list = []
    for x in t:
        if not isinstance(x, Iterable) or isinstance(x, str):
            my_list.append(x)
        else:
            flatten(x, my_list)

    return my_list


def angle_between(v1: np.ndarray, v2: np.ndarray) -> float:
    """
    Returns the angle in radians between vectors 'v1' and 'v2'

    :param tuple v1: vector 1
    :param tuple v2: vector 2
    :return float angle: angle between two vectors in radians

    Example::
        angle = angle_between((1, 0, 0), (0, 1, 0))
    """
    v1_u = unit_vector(v1)
    v2_u = unit_vector(v2)
    return np.arccos(np.clip(np.dot(v1_u, v2_u), -1.0, 1.0))


def append_to_list(mylist: list, myappend: Any) -> None:
    if isinstance(myappend, list):
        mylist.extend(myappend)
    else:
        mylist.append(myappend)


def generator_to_dict(genvar: Iterable[Iterable[Hashable]]) -> dict[Hashable, int]:
    dictvar = {}
    for i, gen in enumerate(genvar):
        dictvar.update({n: i for n in gen})

    return dictvar
