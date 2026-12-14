"""Module for filtering metabolomics feature table."""

import logging

import pandas as pd

from acore.utils import (
    columns_to_drop,
    resolve_metadata,
    restore_sample_id_column,
    use_sample_ids_as_index,
)

logger = logging.getLogger(__name__)

__all__ = ["filter_blanks", "filter_by_missingness", "filter_cv"]


def _feature_table(
    data: pd.DataFrame, drop_cols: list[str] | None, sample_id_col: str | None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the features to filter and the full table, both indexed by sample IDs."""
    indexed = use_sample_ids_as_index(data, sample_id_col)
    excluded = columns_to_drop(
        data, drop_cols, "drop_cols", required={"sample_id_col": sample_id_col}
    )
    return indexed.drop(columns=excluded), indexed


def filter_by_missingness(
    data: pd.DataFrame,
    percent: int = 80,
    method: str = "classic",
    samples: list | None = None,
    groups: dict | str | pd.Series | None = None,
    *,
    drop_cols: list[str] | None = None,
    sample_id_col: str | None = None,
) -> pd.DataFrame:
    """
    Implementation of the 80%-rule.

    If there are more than 20% of values (intensities) missing for one feature,
    this feature will get removed.

    :param data: pandas data frame with samples as rows and features as columns.
    :param percent: percentage chosen for filtering. The default is 80%, meaning that
        at least 80% of the values of every feature need to be present in order for this
        feature to be retained.
    :param method: str that is either "classic" or "modified".
        If "classic", all samples are considered for each feature. Samples are taken from the
        "samples" parameter and should not include controls or QCs.
        If "modified", conditions are separated when calculating the percentage of
        missingness. A feature is retained if at least ``percent`` percent of its values are
        present in ANY one condition. This allows condition-specific features (e.g.
        present in treatment but missing in control) to be retained.
    :param samples: list of row index labels (from data.index) identifying the biological
        sample rows, e.g. ["S1", "S2", "S3"]. Required when method="classic". Should not
        include control or QC samples.
    :param drop_cols: metadata columns to exclude from filtering and output.
    :param groups: required when method="modified", ignored otherwise. Can be either:

        - A dict mapping condition name to a list of row index labels belonging to that
          condition, e.g. ``{"treatment": ["S1", "S2", "S3"], "control": ["S4", "S5"]}``.
          QCs and blanks are excluded by simply not including them in the dict.
        - A str naming a column in ``data`` whose values define the condition for each row,
          e.g. ``"sample collection"`` if rows carry values like ``"Berlin"``, ``"Copenhagen"``, ``"London"``.
          Every unique value in that column becomes a condition group containing all rows
          with that value.
        - A Series indexed by samples, assigning one condition to each row.
    :param sample_id_col: name of the column that holds the sample IDs, for a table read
        from a file, such as a CSV, whose sample IDs are a column rather than the index.
        ``samples`` and ``groups`` then name values of that column. The column is kept in
        the result, in its place. Default None: the sample IDs are the index.
    """
    if not 0 < percent < 100:
        raise ValueError(
            f"The percentage value must be between 0 and 100. User input: {percent}"
        )

    df, indexed = _feature_table(data, drop_cols, sample_id_col)

    threshold = percent / 100

    if method == "classic":
        if samples is None:
            raise ValueError("sample names must be provided when method='classic'")
        keep = df.loc[samples].notna().mean() >= threshold
    elif method == "modified":
        if groups is None:
            raise ValueError("groups must be provided when method='modified'")
        if isinstance(groups, (str, pd.Series)):
            labels = resolve_metadata(indexed, groups, "groups")
            proportions = df.notna().groupby(labels, observed=True).mean()
            keep = proportions.ge(threshold).any(axis=0)
        else:
            keep = pd.Series(False, index=df.columns)
            for condition_samples in groups.values():
                group_data = df.loc[condition_samples]
                keep |= group_data.notna().mean() >= threshold
    else:
        raise ValueError(f"method must be 'classic' or 'modified', got '{method}'")

    return restore_sample_id_column(df.loc[:, keep], data, sample_id_col)


def filter_cv(
    data: pd.DataFrame,
    samples: list,
    qcs: list,
    *,
    drop_cols: list[str] | None = None,
    sample_id_col: str | None = None,
) -> pd.DataFrame:
    """
    Implementation of coefficient of variation (CV)-based filtering.

    Features are removed when their CV across biological samples is smaller than their CV
    across QC samples, meaning analytical noise exceeds biological variability.

    :param drop_cols: metadata columns to exclude from filtering and output.
    :param data: pandas data frame with samples as rows and features as columns.
    :param samples: list of row index labels (from data.index) identifying the
        biological sample rows, e.g. ["S1", "S2", "S3"].
    :param qcs: list of row index labels identifying the quality control rows,
        e.g. ["QC1", "QC2", "QC3"].
    :param sample_id_col: name of the column that holds the sample IDs, for a table read
        from a file, such as a CSV, whose sample IDs are a column rather than the index.
        ``samples`` and ``qcs`` then name values of that column. The column is kept in
        the result, in its place. Default None: the sample IDs are the index.
    """

    def cv(df):
        # scipy.stats.variation(df, ddof=1)
        return df.std() / df.mean()

    if len(qcs) < 2:
        raise ValueError(
            f"You need more than 1 QC sample to apply this filtering method. Got {len(qcs)}."
        )

    df, _ = _feature_table(data, drop_cols, sample_id_col)
    cv_qcs = cv(df.loc[qcs])

    undefined = cv_qcs.isna() | cv_qcs.isin([float("inf"), float("-inf")])
    if undefined.any():
        logger.warning(
            "CV is undefined for %d feature(s) in QC samples (zero or near-zero mean): "
            "%s. These features will be dropped. Consider running filter_by_missingness first.",
            undefined.sum(),
            list(df.columns[undefined]),
        )

    cv_samples = cv(df.loc[samples])
    keep = (cv_samples >= cv_qcs) & ~undefined

    return restore_sample_id_column(df.loc[:, keep], data, sample_id_col)


def filter_blanks(
    data: pd.DataFrame,
    blanks: list,
    samples: list,
    threshold: float = 0.5,
    *,
    drop_cols: list[str] | None = None,
    sample_id_col: str | None = None,
) -> pd.DataFrame:
    """
    Filtering out features that show up in the blanks control.

    The mean intensity scores are calculated per-feature within the
    blanks and the samples. If the ratio of a feature's mean intensity in the blanks
    to its mean intensity in the samples is more than half (per default), the feature
    gets removed. It is assumed to have potentially contaminated the instrument, so
    the measurements in the samples cannot be trusted to be biologically relevant.

    :param drop_cols: metadata columns to exclude from filtering and output.
    :param data: pandas DataFrame containing data with samples as rows and features as columns
    :param blanks: list of row index labels (from data.index) identifying the blanks
        measurement rows, e.g. ["Blank1", "Blank2"]
    :param samples: list of row index labels (from data.index) identifying the biological
        sample rows, e.g. ["S1", "S2", "S3"]
    :param threshold: optional ratio used as a threshold to determine whether the detected
        intensities in blanks are too high in comparison with sample intensities.
        Defaults to 0.5, but can be adjusted based on data and stringency.
    :param sample_id_col: name of the column that holds the sample IDs, for a table read
        from a file, such as a CSV, whose sample IDs are a column rather than the index.
        ``blanks`` and ``samples`` then name values of that column. The column is kept in
        the result, in its place. Default None: the sample IDs are the index.
    """
    df, _ = _feature_table(data, drop_cols, sample_id_col)

    mean_blank = df.loc[blanks].mean(axis=0)
    mean_sample = df.loc[samples].mean(axis=0)

    epsilon = 1e-9
    ratio = (mean_blank + epsilon) / (mean_sample + epsilon)

    features_to_remove = df.columns[ratio > threshold]

    filtered = df.drop(columns=features_to_remove)
    return restore_sample_id_column(filtered, data, sample_id_col)
