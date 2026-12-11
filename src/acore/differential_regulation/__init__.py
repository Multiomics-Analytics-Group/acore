"""Differential regulation module."""

import warnings
from collections.abc import Iterable

import numpy as np
import pandas as pd
import statsmodels.api as sm
from pandera.typing.pandas import DataFrame
from statsmodels.formula.api import ols

import acore.utils
from acore.multiple_testing import (
    apply_pvalue_correction,
    apply_pvalue_permutation_fdrcorrection,
    correct_pairwise_ttest,
    get_max_permutations,
)
from acore.types.differential_analysis import (
    AncovaSchema,
    AnovaSchema,
    AnovaSchemaMultiGroup,
    TtestSchema,
)

from . import effect_sizes, format_test_table, tests

__all__ = [
    "run_ancova",
    "run_anova",
    "run_mixed_anova",
    "run_repeated_measurements_anova",
    "run_ttest",
    "run_two_way_anova",
]

# njab.stats.groups_comparision.py


FIRST_COLUMN = "first_column"
"""Default ``subject``: the named index, else the first column if it holds text."""


def _resolve_subject(
    df: pd.DataFrame, subject: str | None, group: str | list[str]
) -> tuple[pd.DataFrame, str | None]:
    """Return the table and subject column to use for ``FIRST_COLUMN``.

    Any other ``subject`` is returned as given. For ``FIRST_COLUMN`` a named index is
    the subject: it is moved into a column of that name. Without one, the first column
    is used when it is not numeric and not a group column, which is how a table read
    from a file lays out its sample or subject IDs. Otherwise the data has no subject,
    as for ``subject=None``.
    """
    if subject != FIRST_COLUMN or FIRST_COLUMN in df.columns or df.empty:
        return df, subject
    if df.index.name is not None and df.index.name not in df.columns:
        return df.reset_index(), df.index.name
    first_column = df.columns[0]
    group_columns = [group] if isinstance(group, str) else list(group)
    if first_column in group_columns or pd.api.types.is_numeric_dtype(df[first_column]):
        return df, None
    return df, first_column


def _is_paired(df: pd.DataFrame, subject: str | None, group: str | list[str]) -> bool:
    """Whether every subject is measured in more than one group.

    ``group`` can be one column or several columns, which are then combined into
    one group per unique combination. Returns ``False`` if ``subject`` is ``None``.
    """
    if subject is None:
        return False
    if subject not in df.columns:
        raise ValueError(
            f"Subject column '{subject}' not found in DataFrame. Pass subject=None "
            "if there are no subject identifiers."
        )
    if not isinstance(group, str):
        cols = list(group)
        df = df.assign(_group=df[cols].astype(str).agg("~~".join, axis=1))
        group = "_group"
    return bool(acore.utils.check_is_paired(df, subject, group))


def run_diff_analysis(
    df: pd.DataFrame,
    boolean_array: pd.Series,
    event_names: tuple[str, str] = ("1", "0"),
    ttest_vars: tuple[str, ...] = ("alternative", "p-val", "cohen-d"),
) -> pd.DataFrame:
    """Differential analysis procedure between two groups. Calculaes
    mean per group and t-test for each variable in `vars` between two groups.

    .. deprecated::
        Use :func:`run_ttest` instead, which supports paired and non-parametric
        tests, multiple testing correction and returns a schema-validated table.
    """
    warnings.warn(
        "run_diff_analysis is deprecated and will be removed in a future release. "
        "Use run_ttest instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    ret = tests.calc_means_between_groups(
        df, boolean_array=boolean_array, event_names=event_names
    )
    ttests = tests.calc_ttest(df, boolean_array=boolean_array, variables=ret.index)
    ret = ret.join(ttests.loc[:, pd.IndexSlice[:, ttest_vars]])
    return ret


# ckg based:
def run_anova(
    df: pd.DataFrame,
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    group: str = "group",
    permutations: int = 0,
    correction: str = "fdr_bh",
    is_logged: bool = True,
    non_par: bool = False,
    sample_id_col: str | None = None,
) -> DataFrame[AnovaSchema] | DataFrame[AnovaSchemaMultiGroup]:
    """
    Compares two or more groups for each protein (t-test for two, one-way ANOVA for more).

    Checks what type of data is the input (paired, unpaired or repeated measurements) and
    performs posthoc tests for multiclass data (i.e., when there are more than two groups,
    pairwise t-tests are used as posthoc tests to determine which specific groups differ
    after finding a significant overall effect). Multiple hypothesis correction uses
    permutation-based if permutations>0 and Benjamini/Hochberg if permutations=0.

    The data is paired if every subject is measured in more than one group (e.g. the
    same patients at several time points). Subjects that only occur in a single group,
    even with several measurements, are nested in that group and the data is unpaired.

    With exactly two groups, :func:`run_ttest` is used (paired or unpaired). With more
    than two groups, a repeated measures ANOVA (:func:`run_repeated_measurements_anova`)
    is used for paired data, otherwise a one-way ANOVA is used. ``non_par`` is only
    supported for exactly two groups.

    ``permutations`` is only supported for unpaired data. For paired data (paired
    t-test or repeated measures ANOVA) a warning is raised and ``correction`` is used
    instead.

    :param pd.DataFrame df: pandas dataframe with samples as rows and protein identifiers
               as columns (with additional columns 'group', 'sample' and 'subject').
    :param float alpha: error rate for multiple hypothesis correction
    :param list drop_cols: column labels to be dropped from the dataframe. Pass ``None``
                           or ``[]`` to drop no columns.
                           List every column that is
                           not a measurement, except ``group``: a text column such as
                           'sample', 'subject' or 'arm' left in the table fails with
                           ``ufunc 'divide' not supported``, and a numeric one such as
                           'age' would be tested like a protein. There is one column per
                           protein, so no 'protein' or 'protein_id' column exists to drop.
                           For example ``drop_cols=['sample', 'subject']``.
    :param str subject: column with subject identifiers which is used to determine
        whether the data is paired or unpaired. If ``None``, the data is treated as
        unpaired.
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param str group: name of the column that holds the group labels, as written in the
                      table header. The default is 'group'; pass another name when the
                      labels are in a differently named column, for example 'strain' or
                      'arm'.
    :param int permutations: number of permutations used to estimate false discovery
        rates. Only supported for unpaired data, see above.
    :param str correction: method of pvalue correction see apply_pvalue_correction for
                            methods, use methods available in acore.multiple_testing
    :param bool is_logged: whether data is log-transformed. Only affects how fold changes
        (``FC``, ``log2FC``) are computed and reported; test statistics and p-values are
        always computed on the data as given and the data is never transformed
    :param bool non_par: if True, normality and variance equality assumptions are checked
                         and non-parametric test Mann Whitney U test if not passed. Only
                         used for two groups; ignored (with a warning) for more than two
                         groups.
    :param str sample_id_col: name of the column that holds the sample IDs, for a table
                              read from a file, such as a CSV, whose sample IDs are a
                              column rather than the index. It is never tested as a
                              protein and need not be listed in ``drop_cols``. Default
                              None: the sample IDs are the index.
    :return: DataFrame adhering to AnovaSchema or AnovaSchemaMultiGroup. For more than
             two groups, ``posthoc comparison`` labels each pair as ``group1~~group2``.
    :rtype: DataFrame[AnovaSchema] | DataFrame[AnovaSchemaMultiGroup]

    Example::

        result = run_anova(df,
                           alpha=0.05,
                           drop_cols=["sample",'subject'],
                           subject='subject',
                           group='group',
                           permutations=0
                )

        # columns: sample, subject, group, arm, age and the proteins; compare the arms
        result = run_anova(df,
                           group='arm',
                           drop_cols=['sample', 'subject', 'group', 'age']
                )
    """
    df = acore.utils.use_sample_ids_as_index(df, sample_id_col)
    # the sample ID column is now the index, so there is nothing to drop for it
    drop_cols = [column for column in drop_cols or [] if column != sample_id_col]
    df, subject = _resolve_subject(df, subject, group)
    acore.utils.check_columns_in_data(df, group=group, subject=subject)
    drop_cols = acore.utils.columns_to_drop(df, drop_cols, "drop_cols")
    res = pd.DataFrame()
    paired = _is_paired(df, subject, group)

    if len(df[group].unique()) == 2:
        groups = df[group].unique()
        # subject must not be in drop_cols when passed to run_ttest because run_ttest
        # handles subject separately (drops it only when not paired)
        ttest_drop_cols = [d for d in drop_cols if d != subject]
        res = run_ttest(
            df,
            groups[0],
            groups[1],
            alpha=alpha,
            drop_cols=ttest_drop_cols,
            subject=subject,
            group=group,
            correction=correction,
            permutations=permutations,
            is_logged=is_logged,
            non_par=non_par,
        )
        res = AnovaSchema.validate(res)
    elif len(df[group].unique()) > 2:
        if non_par:
            warnings.warn(
                "non_par is only supported for two groups and is ignored for more "
                "than two groups.",
                UserWarning,
                stacklevel=2,
            )
        if paired:
            if permutations > 0:
                # the permutation null is a between-group one-way ANOVA, which is not
                # valid for repeated measures
                warnings.warn(
                    "Permutation-based FDR is not supported for repeated measures; "
                    f"using '{correction}' correction instead.",
                    UserWarning,
                    stacklevel=2,
                )
            # subject must not be in drop_cols because run_repeated_measurements_anova
            # needs the subject column in the DataFrame
            rm_drop_cols = [d for d in drop_cols if d != subject]
            res = run_repeated_measurements_anova(
                df,
                alpha=alpha,
                drop_cols=rm_drop_cols,
                subject=subject,
                within=group,
                correction=correction,
                is_logged=is_logged,
            )
        else:
            # subjects are nested in groups here, so the subject column is not a feature
            df = df.drop(
                list(dict.fromkeys(drop_cols + ([subject] if subject else []))),
                axis=1,
                errors="ignore",
            )
            aov_results = []
            pairwise_results = []
            for col in df.columns.drop(group).tolist():
                aov = tests.calculate_anova(df[[group, col]], column=col, group=group)
                aov_results.append(aov)
                pairwise_result = tests.calculate_pairwise_ttest(
                    df[[group, col]],
                    column=col,
                    subject=subject,
                    group=group,
                    is_logged=is_logged,
                )
                pairwise_cols = pairwise_result.columns
                pairwise_results.extend(pairwise_result.values.tolist())
            df = df.set_index([group])
            res = format_test_table.format_anova_table(
                df,
                aov_results,
                pairwise_results,
                pairwise_cols,
                group,
                permutations,
                alpha,
                correction,
            )
            res["Method"] = "One-way anova"
            # ? does this use the correct column `padj` for multiple testing correction?
            res = correct_pairwise_ttest(res, alpha, correction)
            res = AnovaSchemaMultiGroup.validate(res)
    else:
        raise ValueError("Number of groups must be greater than 1")
    return res


def run_ancova(
    df: pd.DataFrame,
    covariates: list[str],
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    group: str = "group",
    correction: str = "fdr_bh",
    is_logged: bool = True,
    non_par: bool = False,
) -> DataFrame[AncovaSchema]:
    """
    Compares groups for each protein with a one-way ANCOVA, adjusting for covariates.

    Performs a one-way ANCOVA for each protein in a dataset and pairwise posthoc tests
    adjusted for the covariates. Multiple hypothesis correction uses ``correction``
    (permutation-based FDR is not supported, as the permutations would need to account
    for the covariates).

    This is a one-way ANCOVA: a single grouping variable (``group``) is tested while
    adjusting for the ``covariates``. Paired data is not supported: if ``subject`` is
    given and every subject is measured in more than one group, a ``ValueError`` is
    raised. Subjects nested in a single group are allowed and samples are treated as
    independent. Unlike
    :func:`run_anova`, there is no special handling for two groups and no
    non-parametric alternative (``non_par`` is ignored with a warning).

    :param pd.DataFrame df: Pandas DataFrame with samples as rows and protein identifiers
               and covariates as columns (with additional columns 'group', 'sample' and
               'subject').
    :param list covariates: list of covariates to include in the model (column in df).
                            Always a list of column names, also for one covariate:
                            ``covariates=['age']``, not ``'age'``. The parameter is
                            called ``covariates``, not ``covariate``. A covariate is a
                            column of the table, so do not also list it in ``drop_cols``.
    :param float alpha: error rate for multiple hypothesis correction
    :param list drop_cols: column labels to be dropped from the DataFrame. Pass ``None`` or ``[]``
                           to drop no columns.
                           List every column that is
                           not a measurement, except ``group`` and the covariates: a text
                           column such as 'sample', 'subject' or another label column
                           left in the table fails with ``endog has evaluated to an array
                           with multiple columns``, and a numeric one that is not a
                           covariate would be tested like a protein. For example
                           ``drop_cols=['sample', 'subject']``.
    :param str subject: column with subject identifiers, only used to check that the
        data is not paired. It is not used as a feature.
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param str group: name of the column that holds the group labels, as written in the
                      table header. The default is 'group'; pass another name when the
                      labels are in a differently named column, for example 'strain' or
                      'arm'.
    :param str correction: method of pvalue correction see apply_pvalue_correction for methods,
                           use methods available in acore.multiple_testing
    :param bool is_logged: whether data is log-transformed. Only affects how fold changes
        (``FC``, ``log2FC``) are computed and reported; test statistics and p-values are
        always computed on the data as given and the data is never transformed
    :param bool non_par: not supported, ignored (a warning is raised if True)
    :return: DataFrame adhering to AncovaSchema
    :rtype: DataFrame[AncovaSchema]

    :raises ValueError: if the data is paired.

    Example::

        result = run_ancova(df,
                            covariates=['age'],
                            alpha=0.05,
                            drop_cols=["sample",'subject'],
                            subject='subject',
                            group='group'
                )

        # columns: sample, subject, group, arm, age and the proteins; compare the arms
        result = run_ancova(df,
                            covariates=['age'],
                            group='arm',
                            drop_cols=['sample', 'subject', 'group']
                )
    """
    df, subject = _resolve_subject(df, subject, group)
    acore.utils.check_columns_in_data(df, group=group, covariates=covariates)
    if non_par:
        warnings.warn(
            "non_par is not supported for ANCOVA and is ignored.",
            UserWarning,
            stacklevel=2,
        )
    if _is_paired(df, subject, group):
        raise ValueError(
            "Paired data (subjects measured in more than one group) is not supported "
            "by run_ancova. Use run_repeated_measurements_anova or run_mixed_anova."
        )
    drop_cols = drop_cols or []
    drop_cols = acore.utils.columns_to_drop(df, drop_cols, "drop_cols")
    df = df.drop(
        list(dict.fromkeys(drop_cols + ([subject] if subject else []))),
        axis=1,
        errors="ignore",
    )
    for cova in covariates:
        # only a text or categorical covariate is coded; a numeric one stays a number
        if not pd.api.types.is_numeric_dtype(df[cova]):
            df[cova] = pd.Categorical(df[cova])
            df[cova] = df[cova].cat.codes

    pairwise_results = []
    ancova_result = []
    for col in df.columns.tolist():
        if col not in covariates and col != group:
            ancova = tests.calculate_ancova(
                df[[group, col] + covariates], col, group=group, covariates=covariates
            )
            ancova_result.append(ancova)
            pairwise_result = tests.pairwise_ttest_with_covariates(
                df, column=col, group=group, covariates=covariates, is_logged=is_logged
            )
            pairwise_cols = pairwise_result.columns
            pairwise_results.extend(pairwise_result.values.tolist())
    df = df.set_index([group])
    res = format_test_table.format_anova_table(
        df,
        ancova_result,
        pairwise_results,
        pairwise_cols,
        group,
        0,  # no permutation-based FDR
        alpha,
        correction,
    )
    res["Method"] = "One-way ancova"
    res = correct_pairwise_ttest(res, alpha, correction)
    res = AncovaSchema.validate(res)

    return res


def run_repeated_measurements_anova(
    df: pd.DataFrame,
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    within: str = "group",
    correction: str = "fdr_bh",
    is_logged: bool = True,
) -> pd.DataFrame:
    """
    Performs repeated measurements anova and pairwise posthoc tests for each protein in
    dataframe. Multiple hypothesis correction uses ``correction`` (permutation-based FDR
    is not supported for repeated measures).

    The data must be paired, i.e. every subject is measured in more than one group of
    ``within``, otherwise a ``ValueError`` is raised (use :func:`run_anova`).

    :param pd.DataFrame df: Pandas DataFrame with samples as rows and protein identifiers
               as columns (with additional columns 'group', 'sample' and 'subject').
    :param float alpha: error rate for multiple hypothesis correction
    :param list drop_cols: column labels to be dropped from the DataFrame. Pass ``None`` or ``[]``
                           to drop no columns. The ``subject`` column must not be included here as
                           it is required for the analysis.
                           List every other column
                           that is not a measurement, except ``within``: a text column
                           such as 'sample' or 'arm' left in the table fails with
                           ``DV must be numeric``, and a numeric one such as 'age' would
                           be tested like a protein. For example
                           ``drop_cols=['sample', 'arm', 'age']``.
    :param str subject: column with subject identifiers, as written in the table header
                        (for example 'subject', not 'subject_id' unless the table has it).
                        Every subject has several rows, one per level of ``within``.
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param str within: name of the column that holds the repeated conditions, such as
                       the visits or time points T0, T1, T2. It must be a column of the
                       table.
    :param str correction: method of pvalue correction see apply_pvalue_correction for
                           methods, use methods available in acore.multiple_testing
    :param bool is_logged: whether data is log-transformed. Only affects how fold changes
        (``FC``, ``log2FC``) are computed and reported; test statistics and p-values are
        always computed on the data as given and the data is never transformed
    :return: Pandas DataFrame

    Example::

        # columns: sample, subject, group (T0, T1, T2), arm, age and the proteins
        result = run_repeated_measurements_anova(df,
                                                 alpha=0.05,
                                                 drop_cols=['sample', 'arm', 'age'],
                                                 subject='subject',
                                                 within='group'
                )
    """
    df, subject = _resolve_subject(df, subject, within)
    acore.utils.check_columns_in_data(df, subject=subject, within=within)
    if not _is_paired(df, subject, within):
        raise ValueError(
            "run_repeated_measurements_anova needs paired data, i.e. every subject "
            f"measured in more than one group of '{within}'. Use run_anova instead."
        )
    drop_cols = drop_cols or []
    drop_cols = acore.utils.columns_to_drop(
        df, drop_cols, "drop_cols", required={"subject": subject, "within": within}
    )
    # Missing values are left to pingouin, which drops the subjects that lack a
    # measurement for a feature; dropping columns would drop every such feature.
    df = df.drop(drop_cols, axis=1)
    aov_results = []
    pairwise_results = []
    index = [within, subject]
    for col in df.columns.drop(index).tolist():
        cols = index + [col]
        aov = tests.calculate_repeated_measures_anova(
            df[cols], column=col, subject=subject, within=within
        )
        aov_results.append(aov)
        pairwise_result = tests.calculate_pairwise_ttest(
            df[[within, subject, col]],
            subject=subject,
            column=col,
            group=within,
            is_logged=is_logged,
            paired=True,
        )
        pairwise_cols = pairwise_result.columns
        pairwise_results.extend(pairwise_result.values.tolist())

    df = df.set_index([subject, within])
    res = format_test_table.format_anova_table(
        df,
        aov_results,
        pairwise_results,
        pairwise_cols,
        within,
        0,  # no permutation-based FDR
        alpha,
        correction,
    )
    res["Method"] = "Repeated measurements anova"
    res = correct_pairwise_ttest(res, alpha, correction=correction)

    return res


def run_mixed_anova(
    df: pd.DataFrame,
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    within: str = "group",
    between: str = "group2",
    correction: str = "fdr_bh",
) -> pd.DataFrame:
    """
    In statistics, a mixed-design analysis of variance model, also known as a split-plot
    ANOVA, is used to test for differences between two or more independent groups whilst
    subjecting participants to repeated measures. Thus, in a mixed-design ANOVA model,
    one factor (a fixed effects factor) is a between-subjects variable and the other (a
    random effects factor) is a within-subjects variable. Thus, overall, the model is a
    type of mixed-effects model (source_)

    .. _source: https://en.wikipedia.org/wiki/Mixed-design_analysis_of_variance

    Use `run_mixed_anova` when the same subjects are measured under several conditions of
    one factor, for example timepoints, and also differ on a between-subject factor such
    as treatment. Use `run_two_way_anova` when every sample is an independent observation
    and you want main effects and the interaction.

    The data must be paired on ``within``, i.e. every subject is measured in more than
    one group of ``within``, otherwise a ``ValueError`` is raised.

    :param pd.DataFrame df: Pandas DataFrame with samples as rows and protein identifiers
               as columns (with additional columns 'group', 'sample' and 'subject').
    :param float alpha: error rate for multiple hypothesis correction
    :param list drop_cols: column labels to be dropped from the DataFrame. Pass ``None``
                           or ``[]`` to drop no columns.
    :param str subject: column with subject identifiers
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param str within: column with within factor identifiers
    :param str between: column with between factor identifiers
    :param str correction: method of pvalue correction see apply_pvalue_correction for
                           methods, use methods available in acore.multiple_testing
    :return: Pandas DataFrame
    :rtype: pd.DataFrame

    Example::

        result = run_mixed_anova(df,
                                 alpha=0.05, drop_cols=['sample'], subject='subject',
                                 within='group', between='group2',
                )
    """
    df, subject = _resolve_subject(df, subject, within)
    acore.utils.check_columns_in_data(
        df, subject=subject, within=within, between=between
    )
    if not _is_paired(df, subject, within):
        raise ValueError(
            "run_mixed_anova needs data paired on the within factor, i.e. every "
            f"subject measured in more than one group of '{within}'. Use "
            "run_two_way_anova instead."
        )
    drop_cols = drop_cols or []
    drop_cols = acore.utils.columns_to_drop(
        df,
        drop_cols,
        "drop_cols",
        required={"subject": subject, "within": within, "between": between},
    )
    df = df.drop(drop_cols, axis=1).dropna(axis=1)
    aov_results = []
    index = [within, subject, between]
    for col in df.columns.drop(index).tolist():
        cols = index + [col]
        aov = tests.calculate_mixed_anova(
            df[cols], column=col, subject=subject, within=within, between=between
        )
        aov_results.append(aov)

    res = pd.concat(aov_results)
    res = res[res["Source"] == "Interaction"]
    res = res[["identifier", "DF1", "DF2", "F", "p-unc"]]
    res.columns = ["identifier", "dfk", "dfn", "F-statistics", "pvalue"]
    _, padj = apply_pvalue_correction(
        res["pvalue"].tolist(), alpha=alpha, method=correction
    )
    res["correction"] = correction
    res["padj"] = padj
    res["rejected"] = res["padj"] < alpha
    res["testing"] = "Interaction"
    res["within"] = ",".join(df[within].unique().tolist())
    res["between"] = ",".join(df[between].unique().tolist())

    return res


def run_ttest(
    df: pd.DataFrame,
    condition1: str | None = None,
    condition2: str | None = None,
    alpha: float = 0.05,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    group: str = "group",
    correction: str = "fdr_bh",
    permutations: int = 0,
    is_logged: bool = True,
    non_par: bool = False,
) -> DataFrame[TtestSchema]:
    """
    Runs a t-test between exactly two groups for each protein in the dataset and
    performs permutation-based (if permutations>0) or Benjamini/Hochberg (if
    permutations=0) multiple hypothesis correction.

    A paired t-test is used if ``subject`` is given and every subject is measured in
    both conditions, otherwise an unpaired t-test.

    This compares exactly two groups of one factor, two values from the ``group``
    column. Give them as ``condition1`` and ``condition2``, or give neither and the two
    groups are inferred from the ``group`` column. ``log2FC`` is the mean of
    ``condition1`` minus the mean of ``condition2`` for logged data, so it is positive
    where ``condition1`` is higher: to read it as the change in a knockout relative to
    the wild type, pass the knockout as ``condition1`` and the wild type as
    ``condition2``. To compare each of several groups with a reference, call it once per
    group, for example
    ``run_ttest(df, condition1='zwf', condition2='WT', group='strain',
    drop_cols=['sample'])`` for a table without a ``subject`` column, and again with
    ``condition1='sucA'``. Use ``run_anova`` to compare three or more groups at once,
    and ``run_two_way_anova`` for a design with two factors.

    :param pd.DataFrame df: Pandas DataFrame with samples as rows and feature identifiers
               as columns (with additional columns 'group', 'sample' and 'subject').
    :param str condition1: first of two conditions of the independent variable, copied
        exactly as it is written in the ``group`` column (for example 'WT', not 'wild
        type'). If ``None`` (together with ``condition2``), the two groups are inferred
        from the ``group`` column. The order defines the direction of the comparison
        (``condition1`` vs. ``condition2``): ``log2FC`` is ``mean(condition1) -
        mean(condition2)`` for logged data, so a positive ``log2FC`` means
        ``condition1`` is higher than ``condition2``.
    :param str condition2: second of two conditions of the independent variable
        (the reference in the comparison), copied exactly as it is written in the
        ``group`` column.
    :param float alpha: error rate for multiple hypothesis correction
    :param list drop_cols: column labels to be dropped from the DataFrame. Pass ``None``
                           or ``[]`` to drop no columns. The ``subject`` column should
                           not be included here as it is handled separately.
                           List every other column
                           that is not a measurement, except ``group``: a text column such
                           as 'sample' or 'treatment' left in the table fails with
                           ``ufunc 'divide' not supported``, and a numeric one such as
                           'age' would be tested like a protein. There is one column per
                           protein, so no 'protein' or 'protein_id' column exists to drop.
                           For example ``drop_cols=['sample']``.
    :param str subject: column with subject identifiers, used to determine whether the
        samples are paired. If ``None``, the samples are treated as unpaired.
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param str group: name of the column that holds the group labels (independent
                      variable), as written in the table header. The default is 'group';
                      pass another name when the labels are in a differently named
                      column, for example 'strain' or 'genotype'. ``condition1`` and
                      ``condition2`` are values in this column.
    :param str correction: method of pvalue correction see apply_pvalue_correction for
        methods
    :param int permutations: number of permutations used to estimate false discovery
        rates. Only supported for unpaired samples: for paired samples and ``> 0`` a
        warning is raised and ``correction`` is used instead.
    :param bool is_logged: whether data is log-transformed. Only affects how fold changes
        (``FC``, ``log2FC``) are computed and reported; test statistics and p-values are
        always computed on the data as given and the data is never transformed
    :param bool non_par: if True, normality and variance equality assumptions are checked
                         and non-parametric test Mann Whitney U test if not passed

    :raises ValueError: if conditions are not given and the ``group`` column does not
        contain exactly two unique groups, or if only one condition is given.

    :return: Pandas DataFrame with columns 'identifier', 'group1', 'group2',
        'mean(group1)', 'mean(group2)', 'std(group1)', 'std(group2)', 'Log2FC', 'FC',
        'rejected', 'T-statistics', 'p-value', 'correction', '-log10 p-value', and
        'method'.

    Example::

        # columns: sample, subject, group ('sepsis' or 'healthy') and the proteins
        result = run_ttest(df,
                           condition1='sepsis',
                           condition2='healthy',
                           alpha = 0.05,
                           drop_cols=['sample'],
                           subject='subject',
                           group='group',
                           correction='fdr_bh',
                           permutations=0
                )

        # columns: sample, strain ('WT', 'zwf', ...) and the metabolites; no subject;
        # log2FC is zwf minus WT
        result = run_ttest(df,
                           condition1='zwf',
                           condition2='WT',
                           group='strain',
                           drop_cols=['sample']
                )
    """
    df, subject = _resolve_subject(df, subject, group)
    acore.utils.check_columns_in_data(df, group=group, subject=subject)

    if (condition1 is None) != (condition2 is None):
        raise ValueError(
            "Provide both condition1 and condition2, or neither to infer them from "
            f"column '{group}'."
        )
    if condition1 is None:
        available = [str(c) for c in df[group].dropna().unique().sort_values()]
        if len(available) != 2:
            raise ValueError(
                f"Found {len(available)} groups in column '{group}': {available}. "
                "A t-test needs exactly two: please choose two using "
                "'condition1' and 'condition2'."
            )
        condition1, condition2 = available
    in_conditions = df[group].astype(str).isin([str(condition1), str(condition2)])
    df = df.loc[in_conditions]
    paired = _is_paired(df, subject, group)
    if paired and permutations > 0:
        # the permutation null is a between-group one-way ANOVA, which ignores the
        # pairing
        warnings.warn(
            "Permutation-based FDR is not supported for paired samples; using "
            f"'{correction}' correction instead.",
            UserWarning,
            stacklevel=2,
        )
        permutations = 0
    drop_cols = drop_cols or []
    drop_cols = acore.utils.columns_to_drop(df, drop_cols, "drop_cols")
    columns = [
        "T-Statistics",
        "pvalue",
        "mean(group1)",
        "mean(group2)",
        "std(group1)",
        "std(group2)",
        "log2FC",
        "test",
    ]
    df = df.set_index(group)
    df = df.drop(drop_cols, axis=1)
    method = "Unpaired t-test"
    if non_par:
        method = "Unpaired t-Test and Mann-Whitney U test"

    if paired:
        df = df.reset_index().set_index([group, subject])
        method = "Paired t-test"
    else:
        if subject is not None:
            df = df.drop([subject], axis=1, errors="ignore")
        # An unpaired test has no use for identifier columns such as a text
        # subject; keeping them would fail when the means are computed.
        df = df.select_dtypes(include="number")

    scores = df.T.apply(
        func=tests.calculate_ttest,
        axis=1,
        result_type="expand",
        args=(condition1, condition2, paired, is_logged, non_par),
    )
    scores.columns = columns
    scores = scores.dropna(how="all")

    corrected = False
    # FDR correction
    if permutations > 0:
        max_perm = get_max_permutations(df, group=group)
        if max_perm >= 10:
            permutations = min(permutations, max_perm)
            observed_pvalues = scores.pvalue
            count = apply_pvalue_permutation_fdrcorrection(
                df,
                observed_pvalues,
                group=group,
                alpha=alpha,
                permutations=permutations,
            )
            scores = scores.join(count)
            scores["correction"] = f"permutation FDR ({permutations} perm)"
            corrected = True

    if not corrected:
        rejected, padj = apply_pvalue_correction(
            scores["pvalue"].tolist(), alpha=alpha, method=correction
        )
        scores["correction"] = correction
        scores["padj"] = padj
        scores["rejected"] = rejected.astype(bool)
        corrected = True

    scores["group1"] = (
        condition1.astype(str) if not isinstance(condition1, str) else condition1
    )
    scores["group2"] = (
        condition2.astype(str) if not isinstance(condition2, str) else condition2
    )
    if is_logged:
        scores["FC"] = np.power(2, scores["log2FC"])
    else:
        scores = scores.rename(columns={"log2FC": "FC"})
        scores["log2FC"] = np.log2(scores["FC"].where(scores["FC"] > 0))

    scores["-log10 pvalue"] = -np.log10(
        scores["pvalue"].where(scores["pvalue"] != 0, alpha)
    )
    scores["Method"] = method
    scores.index.name = "identifier"
    scores = scores.reset_index()

    return TtestSchema.validate(scores)


def run_two_way_anova(
    df: pd.DataFrame,
    drop_cols: list[str] | None = None,
    subject: str | None = FIRST_COLUMN,
    group: Iterable[str] = ("group", "secondary_group"),
) -> tuple[pd.DataFrame, dict[str, pd.Series]]:
    """
    Run a 2-way ANOVA when df['secondary_group'] is not empty.

    Use `run_mixed_anova` when the same subjects are measured under several conditions of
    one factor, for example timepoints, and also differ on a between-subject factor such
    as treatment. Use `run_two_way_anova` when every sample is an independent observation
    and you want main effects and the interaction.

    Paired data is not supported: if every subject is measured in more than one
    combination of the two groups, a ``ValueError`` is raised.

    :param pd.DataFrame df: processed pandas DataFrame with samples as rows, and proteins
               and groups as columns.
    :param list drop_cols: column names to drop from DataFrame. Pass ``None`` or ``[]``
                           to drop no columns.
                           List every column that
                           is not a measurement, except ``subject`` and the two ``group``
                           columns: a text column such as 'sample' left in the table
                           fails, and a numeric one such as 'age' would be tested like a
                           protein. For example ``drop_cols=['sample']``.
    :param str subject: column name containing subject identifiers. It must be a column
                        of the table, because the function uses it as an index.
        Default ``'first_column'``: the named index of the table if it has one, else its
        first column if that is not numeric and not a group column, else no subject.
        Pass ``None`` for no subject.
    :param list group: names of the two columns that hold the labels of the two factors
                       (independent variables), for example ['genotype', 'treatment'].
                       Defaults to ('group', 'secondary_group'), so name them when
                       the table calls these columns anything else. Both must be columns
                       of the table.
    :return: Two DataFrames, anova results and residuals.

    Example::

        # columns: sample, subject, genotype, treatment and the metabolites
        result = run_two_way_anova(data,
                                   drop_cols=['sample'],
                                   subject='subject',
                                   group=['genotype', 'treatment']
                )
    """
    group = list(group)
    if len(group) != 2:
        raise ValueError(
            f"Expected two group columns, got {len(group)}: {group}. Please provide "
            "exactly two group columns."
        )

    df, subject = _resolve_subject(df, subject, group)
    acore.utils.check_columns_in_data(df, subject=subject, group=group)
    if _is_paired(df, subject, group):
        raise ValueError(
            "Paired data (subjects measured in more than one group) is not supported "
            "by run_two_way_anova. Use run_mixed_anova instead."
        )
    drop_cols = drop_cols or []
    drop_cols = acore.utils.columns_to_drop(
        df, drop_cols, "drop_cols", required={"subject": subject, "group": group}
    )
    df = df.copy()
    factor_a, factor_b = group
    df = df.set_index([subject] + group)
    df = df.drop(drop_cols, axis=1)
    df.columns = df.columns.str.replace(r"-", "_")

    aov_result = []
    residuals = {}
    for col in df.columns:
        model = ols(
            f"{col} ~ C({factor_a})*C({factor_b})",
            df[col].reset_index().sort_values(group, ascending=[True, False]),
        ).fit()
        aov_table = sm.stats.anova_lm(model, typ=2)
        effect_sizes.eta_squared(aov_table)
        effect_sizes.omega_squared(aov_table)
        for i in aov_table.index:
            if i != "Residual":
                t, p, eta, omega = aov_table.loc[
                    i, ["F", "PR(>F)", "eta_sq", "omega_sq"]
                ]
                protein = col.replace("_", "-")
                aov_result.append((protein, i, t, p, eta, omega))
        residuals[col] = model.resid

    anova_df = pd.DataFrame(
        aov_result,
        columns=[
            "identifier",
            "source",
            "F-statistics",
            "pvalue",
            "eta_sq",
            "omega_sq",
        ],
    )
    anova_df = anova_df.set_index("identifier")
    anova_df = anova_df.dropna(how="all")

    return anova_df, residuals
