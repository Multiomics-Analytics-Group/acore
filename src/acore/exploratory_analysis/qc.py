"""Sample-level quality control tables."""

import numpy as np
import pandas as pd
from pandera.typing.pandas import DataFrame

from acore.types.exploratory_analysis import SampleQCSchema


def sample_qc(
    data: pd.DataFrame,
    group: str | pd.Series = "group",
    method: str = "pearson",
    min_shared: float = 0.8,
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
    :return: DataFrame indexed by sample with columns ``group``, ``missing_pct``,
        ``median_peer_r`` and ``peers_compared``. ``median_peer_r`` is NaN for samples
        without any valid peer.
    :rtype: DataFrame[SampleQCSchema]

    Example::

        qc_table = sample_qc(np.log2(intensities), group=groups)
    """
    if isinstance(group, str):
        groups = data[group]
        data = data.drop(columns=group)
    else:
        groups = group.reindex(data.index)
    groups = groups.rename("group")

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
