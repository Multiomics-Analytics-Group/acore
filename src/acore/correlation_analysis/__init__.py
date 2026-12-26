import itertools
from typing import Any, NamedTuple

import numpy as np
import pandas as pd
import pingouin as pg
from scipy import stats
from scipy.special import betainc

from acore import utils
from acore.multiple_testing import apply_pvalue_correction


class CorrelationCoefficient(NamedTuple):
    coefficient: float
    pvalue: float

    def __str__(self):
        return (
            f"CorrelationCoefficient(coefficient={self.coefficient:.4f},"
            f" pvalue={self.pvalue:.4f})"
        )


def corr_lower_triangle(
    df: pd.DataFrame, *, drop_cols: list[str] | None = None, **kwargs: Any
) -> pd.DataFrame:
    """Compute the correlation matrix, returning only unique values (lower triangle).
    Passes kwargs to [pandas.DataFrame.corr](pandas.DataFrame.corr) method.
    """
    df = df.drop(columns=utils.columns_to_drop(df, drop_cols, "drop_cols"))
    corr_df = df.corr(**kwargs)
    lower_triangle = pd.DataFrame(np.tril(np.ones(corr_df.shape), -1)).astype(bool)
    lower_triangle.index, lower_triangle.columns = corr_df.index, corr_df.columns
    return corr_df.where(lower_triangle)


def calculate_correlations(
    x: np.ndarray, y: np.ndarray, method: str = "pearson"
) -> CorrelationCoefficient:
    """
    Calculates a Spearman (nonparametric)
    or a Pearson (parametric) correlation coefficient
    and p-value to test for non-correlation.

    :param numpy.ndarray x: array 1
    :param numpy.ndarray y: array 2
    :param str method: chooses which kind of correlation method to run
    :return: Tuple with two floats, correlation coefficient and two-tailed p-value.

    Example::

        result = calculate_correlations(x, y, method='pearson')
    """
    if method == "pearson":
        coefficient, pvalue = stats.pearsonr(x, y)
    elif method == "spearman":
        coefficient, pvalue = stats.spearmanr(x, y)
    else:
        raise ValueError(
            f"Unknown correlation method '{method}'. Use 'pearson' or 'spearman'."
        )

    return CorrelationCoefficient(coefficient, pvalue)


def run_correlation(
    df: pd.DataFrame,
    alpha: float = 0.05,
    subject: str | pd.Series | None = None,
    group: str | pd.Series | None = None,
    method: str = "pearson",
    correction: str = "fdr_bh",
    numeric_only: bool = True,
    dropna: bool = True,
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    Correlates every pair of numeric columns and returns an edge list of the results.

    This function calculates pairwise correlations for columns in dataframe,
    and returns it in the shape of a edge list with 'weight' as correlation score,
    and the ajusted p-values. It takes no ``x`` or ``y``: to read off one pair, pick the
    row of the result whose 'node1' and 'node2' are the two columns.

    :param df: pandas dataframe with samples as rows and features as columns.
    :param subject: subject column or Series indexed by samples. Keep it ``None``
        (the default) unless you want a repeated measures correlation, used when every
        subject appears in more than one row. With ``None``, non-numeric columns such
        as 'sample' or 'subject' are skipped by ``numeric_only`` with a warning; list
        them, and any numeric non-measurement column, in ``drop_cols``. Note: with fewer than 200
        columns and more than two subjects, the repeated measures route fails with
        ``KeyError: None of [Index([1.0, 0.0, ...])] are in the [columns]`` (the 1.0
        and 0.0 are the 'rejected' flags of the result).
    :param group: group column or Series indexed by samples. It is only used together
        with ``subject``, to check whether the samples are paired, and is required
        when ``subject`` is set.
    :param str method: method to use for correlation calculation: 'pearson' or 'spearman'
        only. Any other name, such as 'kendall', fails with ``cannot access local
        variable 'p'``.
    :param float alpha: error rate. Values velow alpha are considered significant.
    :param str correction: type of correction see apply_pvalue_correction for methods
    :param drop_cols: metadata columns to exclude from correlation.
    :param bool numeric_only: if True, only numeric columns are considered
                for correlation calculation, and a warning names the others.
    :param bool dropna: if True, columns with NaN values are dropped before
                correlation calculation.
    :return: Pandas dataframe with columns: 'node1', 'node2', 'weight',
            'padj' and 'rejected'.

    Example::

        result = run_correlation(df, alpha=0.05, method='pearson', correction='fdr_bh')
    """
    excluded = utils.columns_to_drop(df, drop_cols, "drop_cols")
    df, metadata = utils.bind_metadata(df, subject=subject, group=group)
    subject, group = metadata["subject"], metadata["group"]
    if group in df.columns:
        excluded.append(group)
    if subject is not None:
        if group is None:
            raise ValueError(
                "subject is set, so group is needed to check whether the samples"
                " are paired: pass group."
            )
        utils.check_columns_in_data(df, subject=subject, group=group)
        if utils.check_is_paired(df, subject, group):
            features = df.drop(columns=[col for col in excluded if col != subject])
            # Repeated measures correlation is expensive on large tables.
            if df[subject].nunique(dropna=False) > 2 and len(features.columns) < 200:
                return run_rm_correlation(
                    features, alpha=alpha, subject=subject, correction=correction
                )
            return pd.DataFrame()
        excluded.append(subject)
    df = df.drop(columns=excluded)
    if dropna:
        df = df.dropna(axis=1, how="any")
    if numeric_only:
        df = utils.numeric_features(df)
    if df.empty:
        raise ValueError("Input dataframe has no data.")

    r, p = run_efficient_correlation(df, method=method)
    rdf = pd.DataFrame(r, index=df.columns, columns=df.columns)
    pdf = pd.DataFrame(p, index=df.columns, columns=df.columns)
    correlation = utils.convertToEdgeList(rdf, ["node1", "node2", "weight"])
    pvalues = utils.convertToEdgeList(pdf, ["node1", "node2", "pvalue"])
    correlation = pd.merge(correlation, pvalues, on=["node1", "node2"])

    rejected, padj = apply_pvalue_correction(
        correlation["pvalue"].tolist(), alpha=alpha, method=correction
    )
    correlation["padj"] = padj
    correlation["rejected"] = rejected
    correlation["rejected"] = correlation["rejected"].astype(bool)

    return correlation


def run_multi_correlation(
    df_dict: dict[str, pd.DataFrame],
    on: str | list[str],
    alpha: float = 0.05,
    subject: str | pd.Series | None = None,
    group: str | pd.Series | None = None,
    method: str = "pearson",
    correction: str = "fdr_bh",
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame | None:
    """
    This function merges all input dataframes and calculates pairwise correlations for
    all columns.

    :param dict df_dict: dictionary of pandas dataframes with samples as rows and
        features as columns.
    :param on: column name or list of columns to join dataframes on and exclude from the
        feature matrix, for example ['subject', 'biological_sample'].
    :param float alpha: error rate. Values velow alpha are considered significant.
    :param subject: subject column or Series indexed by the join keys in ``on``. ``None``
        (the default) for a plain correlation, see :func:`run_correlation`.
    :param group: group column or Series indexed by the join keys in ``on``. Required
        when ``subject`` is set.
    :param str method: method to use for correlation calculation ('pearson', 'spearman').
    :param str correction: type of correction see apply_pvalue_correction for methods
    :param drop_cols: columns of the merged table to exclude from correlation.
    :return: Pandas dataframe with columns: 'node1', 'node2', 'weight', 'padj' and
        'rejected'.

    Example::

        result = run_multi_correlation(df_dict,
            on=['subject', 'biological_sample'], alpha=0.05, subject='subject',
            group='group', method='pearson', correction='fdr_bh')
    """
    multidf = pd.DataFrame()
    correlation = None
    for dtype_df in df_dict.values():
        if multidf.empty:
            if isinstance(dtype_df, pd.DataFrame):
                multidf = dtype_df
        else:
            if isinstance(dtype_df, pd.DataFrame):
                multidf = pd.merge(multidf, dtype_df, how="inner", on=on)
    if not multidf.empty:
        excluded = utils.columns_to_drop(multidf, drop_cols, "drop_cols")
        join_cols = [on] if isinstance(on, str) else on
        excluded.extend(col for col in join_cols if col in multidf.columns)
        if isinstance(group, pd.Series) or isinstance(subject, pd.Series):
            index = multidf.set_index(on).index
            multidf = multidf.set_axis(index.set_names([None] * index.nlevels))
        correlation = run_correlation(
            multidf,
            alpha=alpha,
            subject=subject,
            group=group,
            method=method,
            correction=correction,
            drop_cols=excluded,
        )

    return correlation


class RepeatedMeasuresCorrelation(NamedTuple):
    feature_a: str
    feature_b: str
    correlation: float
    pvalue: float
    dof: float


def calculate_rm_correlation(
    df: pd.DataFrame, x: str, y: str, subject: str
) -> RepeatedMeasuresCorrelation:
    """
    Computes correlation and p-values between two columns a and b in df with
    repeated measures (rm).

    :param df: pandas dataframe with subjects as rows and two features and columns.
    :param str x: feature a name.
    :param str y: feature b name.
    :param subject: column name containing the covariate variable.
    :return: Named tuple with the fields ``feature_a``, ``feature_b``,
        ``correlation``, ``pvalue`` and ``dof`` (degrees of freedom).

    Example::

        result = calculate_rm_correlation(df, x='feature a', y='feature b', subject='subject')
    """
    result = pg.rm_corr(data=df, x=x, y=y, subject=subject)

    return RepeatedMeasuresCorrelation(
        feature_a=x,
        feature_b=y,
        correlation=result["r"].values[0],
        pvalue=result["pval"].values[0],
        dof=result["dof"].values[0],
    )


def run_rm_correlation(
    df: pd.DataFrame,
    subject: str | pd.Series,
    alpha: float = 0.05,
    correction: str = "fdr_bh",
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    Computes pairwise repeated measurements correlations for all columns in dataframe,
    and returns results as an edge list with 'weight' as correlation score,
    p-values, degrees of freedom and ajusted p-values.

    :param df: pandas dataframe with samples as rows and features as columns.
    :param subject: subject column or Series indexed by samples.
    :param drop_cols: metadata columns to exclude from correlation.
    :param float alpha: error rate. Values velow alpha are considered significant.
    :param str correction: type of correction type see apply_pvalue_correction for methods
    :return: Pandas dataframe with columns: 'node1', 'node2',
            'weight', 'pvalue', 'dof', 'padj' and 'rejected'.

    Example::

        result = run_rm_correlation(df, alpha=0.05, subject='subject', correction='fdr_bh')
    """
    rows = []
    if df.empty:
        raise ValueError("Input dataframe is empty.")
    excluded = utils.columns_to_drop(df, drop_cols, "drop_cols")
    df, metadata = utils.bind_metadata(df, subject=subject)
    subject = metadata["subject"]
    utils.check_columns_in_data(df, subject=subject)
    df = df.set_index(subject).drop(columns=[col for col in excluded if col != subject])
    df = df._get_numeric_data().dropna(axis=1)
    df.columns = df.columns.astype(str)
    combinations = itertools.combinations(df.columns, 2)
    df = df.reset_index()
    for x, y in combinations:
        row = [x, y]
        subset = df[[x, y, subject]]
        row.extend(pg.rm_corr(subset, x, y, subject).values.tolist()[0])
        rows.append(row)

    correlation = pd.DataFrame(
        rows,
        columns=["node1", "node2", "weight", "dof", "pvalue", "CI95%", "power"],
    )
    rejected, padj = apply_pvalue_correction(
        correlation["pvalue"].tolist(), alpha=alpha, method=correction
    )
    correlation["padj"] = padj
    correlation["rejected"] = rejected
    correlation = correlation[correlation.rejected]
    correlation["padj"] = correlation["padj"].apply(lambda x: str(round(x, 5)))

    return correlation


def calculate_pvalue_correlation_old(r: pd.DataFrame, n_obs: int) -> pd.DataFrame:
    """Calculate p-values for Pearson correlation using a all values from the
    correlation matrix.

    Parameters
    ----------
    r : pd.DataFrame
        Correlation matrix.
    n_obs : int
        Number of observations used to calculate the correlation matrix (assumes no
        missing values).

    Returns
    -------
    pd.DataFrame
        p-value matrix assuming fixed number of observations.
    """
    upper_idx = np.triu_indices(r.shape[0], 1)
    rf = r[upper_idx]
    df = n_obs - 2
    ts = rf * rf * (df / (1 - rf * rf))
    pf = betainc(0.5 * df, 0.5, df / (df + ts))
    p = np.zeros(shape=r.shape)
    p[np.triu_indices(p.shape[0], 1)] = pf
    p[np.tril_indices(p.shape[0], -1)] = pf
    p[np.diag_indices(p.shape[0])] = np.zeros(p.shape[0])
    return p


def calculate_pvalue_correlation(r: np.ndarray, n_obs: int) -> np.ndarray:
    """Calculate p-values for Pearson correlation using a all values from the
    correlation matrix.

    Tested against Pearson correlation using a all values from the correlation
    matrix, see
    https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.pearsonr.html

    Parameters
    ----------
    r : np.ndarray
        Correlation matrix.
    n_obs : int
        Number of observations used to calculate the correlation matrix (assumes no
        missing values).

    Returns
    -------
    np.ndarray
        p-value matrix assuming fixed number of observations.
    """
    upper_idx = np.triu_indices_from(r, k=1)

    if n_obs < 3:
        msg = "Need at least three observations to compute correlation p-values."
        raise ValueError(msg)
    df = n_obs - 2

    rf = r[upper_idx]
    denom = np.clip(1 - np.square(rf), np.finfo(float).eps, None)
    ts = np.square(rf) * (df / denom)
    pf = betainc(0.5 * df, 0.5, df / (df + ts))

    # Initialize with ones so that diagonal p-values are 1 (non-significant)
    p = np.ones_like(r)
    p[upper_idx] = pf
    p[(upper_idx[1], upper_idx[0])] = pf
    return p


def run_efficient_correlation(
    data: pd.DataFrame, method: str = "pearson", *, drop_cols: list[str] | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """
    Calculates pairwise correlations and returns lower triangle of the matrix with
    correlation values and p-values. For pearson correlation, p-values are calculated
    assuming a fixed number of observations.

    :param data: pandas dataframe with samples as index and features as columns (numeric data only).
    :param str method: method to use for correlation calculation ('pearson', 'spearman').
    :param drop_cols: metadata columns to exclude from correlation, such as a column
                      holding the sample IDs of a table read from a file.
    :return: Two numpy arrays: correlation and p-values.

    Example::

        result = run_efficient_correlation(data, method='pearson')
    """
    matrix = data
    if drop_cols is not None:
        matrix = data.drop(columns=utils.columns_to_drop(data, drop_cols, "drop_cols"))
    if matrix.shape[1] < 2:
        raise ValueError("At least two feature columns are required for correlation.")
    if method == "pearson":
        r = np.corrcoef(matrix, rowvar=False)
        p = None
    elif method == "spearman":
        r, p = stats.spearmanr(matrix, axis=0)
        if matrix.shape[1] == 2:
            r = np.array([[1.0, r], [r, 1.0]])
            p = np.array([[1.0, p], [p, 1.0]])
    else:
        raise ValueError(
            f"Unknown correlation method '{method}'. Use 'pearson' or 'spearman'."
        )

    if p is None:
        p = calculate_pvalue_correlation(r, n_obs=matrix.shape[0])

    diagonal = np.triu_indices(r.shape[0], 1)
    r[diagonal] = np.nan
    p[diagonal] = np.nan

    return r, p
