import itertools

import numpy as np
import pandas as pd
from statsmodels.stats.power import FTestAnovaPower

from acore import utils


def power_analysis(
    data: pd.DataFrame,
    group: str | pd.Series,
    groups: list | None = None,
    alpha: float = 0.05,
    power: float = 0.8,
    # dep_var: str = "nobs",
    # figure: bool = False,
    *,
    drop_cols: list[str] | None = None,
) -> tuple[float, pd.DataFrame]:
    """Estimate ANOVA power using a group column or sample-indexed Series.

    :param group: group column or Series indexed by samples.

    :param drop_cols: metadata columns to exclude from effect size calculations.
    """
    labels = utils.resolve_metadata(data, group, "group")
    columns = utils.columns_to_drop(data, drop_cols, "drop_cols")
    group_column = utils.metadata_column(data, labels)
    if group_column is not None:
        columns.append(group_column)
    features = data.drop(columns=columns)
    quantiles = ["25% qtl es", "mean es", "50% qtl es", "75% qtl es"]
    if groups is None:
        groups = labels.unique().tolist()
    k_groups = len(groups)
    effect_sizes = set()
    for col in features.columns:
        for g1, g2 in itertools.combinations(groups, 2):
            sample1 = features.loc[labels == g1, col].values
            sample2 = features.loc[labels == g2, col].values
            eff_size = np.abs(utils.cohens_d(sample1, sample2, ddof=1))
            effect_sizes.add(eff_size)

    summary_eff = []
    if len(effect_sizes):
        effect_sizes = list(effect_sizes)
        summary_eff = [
            np.percentile(effect_sizes, 25),
            np.mean(effect_sizes),
            np.percentile(effect_sizes, 50),
            np.percentile(effect_sizes, 75),
        ]

    analysis = FTestAnovaPower()
    sample_sizes = np.array(range(3, 150))
    power_list = []
    labels = []
    samples = []
    for ii, es in enumerate(summary_eff):
        p = analysis.power(es, sample_sizes, alpha, k_groups)
        labels.extend([f"{quantiles[ii]} = {es:4.2F}"] * len(p))
        power_list.extend(p)
        samples.extend(sample_sizes)

    power_df = pd.DataFrame(
        data=list(zip(power_list, samples, labels)),
        columns=["power", "#samples", "labels"],
    )
    sample_size = analysis.solve_power(
        summary_eff[1], power=power, alpha=alpha, k_groups=k_groups
    )

    return (sample_size, power_df)
