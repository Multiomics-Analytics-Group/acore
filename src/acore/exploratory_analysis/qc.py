"""Sample- and feature-level quality control tables."""

import numpy as np
import pandas as pd
from pandera.typing.pandas import DataFrame

from acore.exploratory_analysis.variation import calculate_coefficient_variation
from acore.filter_metabolomics import filter_blanks
from acore.types.exploratory_analysis import FeatureQCSchema, SampleQCSchema
from acore.utils import (
    columns_to_drop,
    metadata_column,
    numeric_features,
    resolve_metadata,
)


def _split_group(
    data: pd.DataFrame, group: str | pd.Series, drop_cols: list[str] | None
) -> tuple[pd.DataFrame, pd.Series]:
    """Return the numeric features and group per sample, without metadata columns."""
    groups = resolve_metadata(data, group, "group")
    columns = columns_to_drop(data, drop_cols, "drop_cols")
    group_column = metadata_column(data, groups)
    if group_column is not None:
        columns.append(group_column)
    features = numeric_features(data.drop(columns=columns), stacklevel=4)
    return features, groups.rename("group")


def sample_qc(
    data: pd.DataFrame,
    group: str | pd.Series,
    method: str = "pearson",
    min_shared: float = 0.8,
    *,
    drop_cols: list[str] | None = None,
) -> DataFrame[SampleQCSchema]:
    """Summarize missingness and within-group profile similarity per sample.

    For each sample, report the percentage of missing features and the median correlation
    with the other samples of its group. A pair of samples only contributes if both share
    at least ``min_shared`` of the features. Correlations are computed on ``data`` as
    given.

    :param data: wide DataFrame with samples as rows and features as columns. May contain
        the group column named by ``group``.
    :param group: column label in ``data`` holding the group of each sample, or a Series
        with the group per sample, indexed like ``data``.
    :param method: correlation method passed to :meth:`pandas.DataFrame.corr`.
    :param min_shared: minimum fraction of features two samples must both have measured
        for their correlation to be used.
    :param drop_cols: columns of ``data`` that are not features, such as the sample id,
        subject, batch or a covariate like age. The ``group`` column is excluded without
        being listed. Every other column is treated as a feature: a leftover non-numeric
        column is not used, with a warning, and a leftover numeric one is used as a
        feature.
    :return: DataFrame indexed by sample with columns ``group``, ``missing_pct``,
        ``median_peer_r`` and ``peers_compared``. ``median_peer_r`` is NaN for samples
        without any valid peer.
    :rtype: DataFrame[SampleQCSchema]

    Example::

        qc_table = sample_qc(np.log2(intensities), group=groups)
    """
    data, groups = _split_group(data, group, drop_cols)

    min_periods = int(np.ceil(min_shared * data.shape[1]))
    corr = data.T.corr(method=method, min_periods=min_periods)
    same_group = np.equal.outer(groups.to_numpy(), groups.to_numpy())
    np.fill_diagonal(same_group, False)
    peer_r = corr.where(same_group)

    result = pd.DataFrame(
        {
            "group": groups,
            "missing_pct": data.isna().mean(axis=1).mul(100),
            "median_peer_r": peer_r.median(axis=1),
            "peers_compared": peer_r.count(axis=1),
        }
    )
    return SampleQCSchema.validate(result)


def feature_qc(
    data: pd.DataFrame,
    group: str | pd.Series,
    qc: str | None = "QC",
    blank: str | None = "Blank",
    missing_max: float = 0.2,
    blank_threshold: float = 0.5,
    *,
    drop_cols: list[str] | None = None,
) -> DataFrame[FeatureQCSchema]:
    """Summarize missingness, QC repeatability and blank signal per feature.

    Samples are split by their group label into pooled QC samples (``qc``), blanks
    (``blank``) and study samples (all other groups). For each feature, report

    - the percentage of missing values in each study group (``missing_pct_<group>``) and
      the worst of these (``worst_group_missing_pct``). ``coverage_flag`` is True if any
      study group has more than ``missing_max`` of its values missing.
    - the percentage of missing values in the QC samples and the coefficient of variation
      (in %, see
      :func:`~acore.exploratory_analysis.variation.calculate_coefficient_variation`) for
      features observed in every QC sample.
    - the number of blanks with a value and the ratio of mean blank to mean study signal.
      ``blank_flag`` is True for features removed by
      :func:`~acore.filter_metabolomics.filter_blanks` with
      ``threshold=blank_threshold``.

    All features are kept; the flags only mark features to review. Pass linear (not
    log-transformed) intensities, as CVs and blank ratios assume a linear scale.

    :param data: wide DataFrame with samples as rows and features as columns. May contain
        the group column named by ``group``.
    :param group: column label in ``data`` holding the group of each sample, or a Series
        with the group per sample, indexed like ``data``.
    :param qc: group label of the pooled QC samples. If None or absent, the QC columns
        are NaN.
    :param blank: group label of the blanks. If None or absent, no feature is flagged for
        blank signal.
    :param missing_max: maximum fraction of missing values allowed in each study group.
    :param blank_threshold: maximum ratio of mean blank to mean study signal.
    :param drop_cols: columns of ``data`` that are not features, such as the sample id,
        subject, batch or a covariate like age. The ``group`` column is excluded without
        being listed. Every other column is treated as a feature: a leftover non-numeric
        column is not used, with a warning, and a leftover numeric one is used as a
        feature.
    :return: DataFrame indexed by feature with columns ``missing_pct_<group>`` per study
        group, ``worst_group_missing_pct``, ``coverage_flag``, ``qc_missing_pct``,
        ``qc_cv_pct``, ``blanks_observed``, ``blank_to_study`` and ``blank_flag``.
    :rtype: DataFrame[FeatureQCSchema]

    Example::

        feature_table = feature_qc(intensities, group=groups, qc="QC", blank="Blank")
    """
    data, groups = _split_group(data, group, drop_cols)
    is_qc = groups.eq(qc) if qc is not None else pd.Series(False, index=data.index)
    is_blank = (
        groups.eq(blank) if blank is not None else pd.Series(False, index=data.index)
    )
    is_study = ~(is_qc | is_blank) & groups.notna()
    study = data.loc[is_study]
    qc_samples = data.loc[is_qc]
    blanks = data.loc[is_blank]

    missing_frac = study.isna().groupby(groups.loc[is_study]).mean().T
    worst_missing_frac = missing_frac.max(axis=1)
    result = (
        missing_frac.mul(100)
        .add_prefix("missing_pct_")
        .rename_axis(columns=None)
        .reindex(data.columns)
    )
    result["worst_group_missing_pct"] = worst_missing_frac.mul(100)
    result["coverage_flag"] = worst_missing_frac.gt(missing_max)
    result["qc_missing_pct"] = qc_samples.isna().mean().mul(100)
    qc_complete = qc_samples.dropna(axis=1)
    result["qc_cv_pct"] = (
        calculate_coefficient_variation(qc_complete).reindex(data.columns)
        if not qc_complete.empty
        else np.nan
    )
    result["blanks_observed"] = blanks.count()
    result["blank_to_study"] = blanks.mean().div(study.mean())
    if blanks.empty:
        result["blank_flag"] = False
    else:
        passing_blanks = filter_blanks(
            data,
            blanks=blanks.index.tolist(),
            samples=study.index.tolist(),
            threshold=blank_threshold,
        ).columns
        result["blank_flag"] = ~result.index.isin(passing_blanks)
    return FeatureQCSchema.validate(result)
