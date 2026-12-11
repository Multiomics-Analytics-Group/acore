import numpy as np
import pandas as pd
import scipy.stats

from acore.utils import (
    columns_to_drop,
    metadata_column,
    resolve_metadata,
    use_sample_ids_as_index,
)


def get_histogram_series(s: pd.Series, bins: np.ndarray) -> pd.Series:
    """
    Count the values of a Series in each bin of a histogram.

    The counts come from :func:`numpy.histogram`, so the last bin includes its right
    edge and the other bins do not. Use it to tabulate the histograms of several
    features with the same bins, e.g. by concatenating the Series of each column.

    Parameters
    ----------
    s : pandas.Series
        Values of one feature. Missing values are not counted in any bin.
    bins : numpy.ndarray
        Bin edges, in increasing order; ``n`` edges give ``n - 1`` bins. An int is
        also accepted and gives that many equal-width bins over the range of ``s``;
        it fails with ``ValueError`` if ``s`` has missing values.

    Returns
    -------
    pandas.Series
        Number of values in each bin, with a three-level MultiIndex. Note that the
        level names are shifted against their values: the level ``bin_number`` holds
        the left bin edges, ``bin_start`` the right bin edges and ``bin_end`` the bin
        number, counted from 0.

    Examples
    --------
    >>> import numpy as np
    >>> import pandas as pd
    >>> s = pd.Series([1.0, 2.0, 2.5, 4.0])
    >>> get_histogram_series(s, bins=np.array([0.0, 2.0, 4.0])).tolist()
    [1, 3]
    """
    hist_data, bin_edges = np.histogram(s, bins=bins)
    ret = pd.Series(
        hist_data,
        index=pd.MultiIndex.from_arrays(
            [bin_edges[:-1], bin_edges[1:], range(len(hist_data))],
            names=["bin_number", "bin_start", "bin_end"],
        ),
    )
    return ret


def calculate_coefficient_variation(df: pd.DataFrame) -> pd.Series:
    """
    Compute the coefficient of variation (CV) for each column in a DataFrame.

    The coefficient of variation is defined as the ratio of the standard deviation
    to the mean, expressed as a percentage. This function uses the biased standard
    deviation (normalization by N) as implemented in `scipy.stats.variation`.

    Parameters
    ----------
    df : pandas.DataFrame
        Input DataFrame containing numeric values (e.g., log2-transformed data).
        Each column will be processed independently.

    Returns
    -------
    pandas.Series
        Series containing the coefficient of variation (in percent) for each column.
        The index corresponds to the columns of the input DataFrame.

    See Also
    --------
    scipy.stats.variation : Function used to compute the coefficient of variation.

    Examples
    --------
    >>> import pandas as pd
    >>> import numpy as np
    >>> df = pd.DataFrame({'A': [1, 2, 3], 'B': [4, 5, 6]})
    >>> calculate_coefficient_variation(df)
    A   40.825
    B   16.330
    Name: coef_of_var, dtype: float64
    """
    cv = scipy.stats.variation(df, axis=0) * 100
    cv = pd.Series(cv, index=df.columns).rename("coef_of_var")
    return cv


def calculate_coef_of_var_and_mean(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate coefficient of variation and mean for each column in the dataframe,
    the mean calculated on both log2 and linear scale.

    Parameters
    ----------
    df : pd.DataFrame
        The input dataframe containing the linear values (non-log transformed).

    Returns
    -------
    pd.DataFrame
        A dataframe with columns 'mean_log2', 'mean' and 'coef_of_var' for each column
        in the input dataframe.
    """
    cv = calculate_coefficient_variation(df)
    means = df.mean().rename("mean")
    means_logs = np.log2(df).mean().rename("mean_log2")

    return pd.concat(
        [
            means_logs,
            means,
            cv,
        ],
        axis=1,
    ).rename_axis("name")


def get_coefficient_variation(
    data: pd.DataFrame,
    drop_columns: list[str] | None = None,
    group: str | pd.Series | None = None,
    sample_id_col: str | None = None,
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    Extracts the coefficients of variation, across all samples or in each group.

    :param data: pandas.DataFrame with samples as rows and protein identifiers as columns
                 (with optional metadata columns such as 'group', 'sample' and
                 'subject'). The values should be the original intensities for
                 massspectrometry-based measurements.
    :param list drop_columns: column labels to be dropped from the dataframe
    :param drop_cols: metadata columns to exclude, in addition to drop_columns.
    :param group: group column or Series indexed by samples. If None (default), the
                  coefficients of variation are computed across all samples.
    :param str sample_id_col: name of the column that holds the sample IDs, for a table
                              read from a file, such as a CSV, whose sample IDs are a
                              column rather than the index. It is never treated as a
                              feature. Default None: the sample IDs are the index.
    :return: Pandas dataframe with columns 'name' (protein identifier), 'mean_log2',
             'mean' and 'coef_of_var', plus the group column if ``group`` is given.

    Example::

        result = get_coefficient_variation(data, drop_columns=['sample', 'subject'], group='group')
        result = get_coefficient_variation(data, drop_columns=['sample', 'subject'])
    """
    data = use_sample_ids_as_index(data, sample_id_col)
    # the sample ID column is now the index, so there is nothing to drop for it
    drop_columns = [column for column in drop_columns or [] if column != sample_id_col]
    drop_cols = [column for column in drop_cols or [] if column != sample_id_col]
    columns = columns_to_drop(data, drop_columns, "drop_columns")
    columns.extend(columns_to_drop(data, drop_cols, "drop_cols"))
    result_columns = ["name", "mean_log2", "mean", "coef_of_var"]
    if group is None:
        features = data.drop(columns=columns)
        return calculate_coef_of_var_and_mean(features).reset_index()[result_columns]
    labels = resolve_metadata(data, group, "group")
    group_column = metadata_column(data, labels)
    if group_column is not None:
        columns.append(group_column)
    labels = labels.rename(labels.name if labels.name is not None else "group")
    features = data.drop(columns=columns)
    cvs = features.groupby(labels).apply(func=calculate_coef_of_var_and_mean)
    return cvs.reset_index()[[*result_columns, labels.name]]
