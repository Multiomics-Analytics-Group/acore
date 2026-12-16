"""Run fisher's exact test on two groups using `scipy.stats.fisher_exact`_."""

from __future__ import annotations

from scipy import stats


def run_fisher(
    group1: list[int],
    group2: list[int],
    alternative: str = "two-sided",
) -> tuple[float, float]:
    """Run fisher's exact test on two groups using `scipy.stats.fisher_exact`_.

    :param group1: counts of the first group in each category.
    :param group2: counts of the second group in the same categories.
    :param alternative: 'two-sided', 'less' or 'greater'. Only a 2x2 table, two
                        categories, can be tested one-sided; a larger table is tested
                        two-sided, and another alternative fails with ``ValueError``.
    :return: for a 2x2 table, the odds ratio and the p-value; for a larger table,
             scipy's statistic, the probability of the observed table under the null
             hypothesis, and the p-value, which scipy estimates by random
             sampling, so it varies slightly between calls.

    .. _scipy.stats.fisher_exact: https://docs.scipy.org/doc/scipy/reference/generated/\
scipy.stats.fisher_exact.html

    Example::

        # annotated   not-annotated
        # group1      a               b
        # group2      c               d


        odds, pvalue = stats.fisher_exact(group1=[a, b],
                                          group2 =[c, d]
                        )
    """

    table = [group1, group2]
    is_two_by_two = len(group1) == 2 and len(group2) == 2
    if is_two_by_two:
        odds, pvalue = stats.fisher_exact(table, alternative)
    elif alternative == "two-sided":
        # scipy refuses any alternative, even the default one, for a larger table
        odds, pvalue = stats.fisher_exact(table)
    else:
        raise ValueError(
            f"alternative={alternative!r} needs a 2x2 table, but the table is"
            f" 2x{len(group1)}: a larger table can only be tested two-sided."
        )

    return (odds, pvalue)
