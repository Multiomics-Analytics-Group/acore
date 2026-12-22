# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: all
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
# ---

# %% [markdown]
# # Differential regulation with repeated-measures ANOVA
#
# Use a one-way repeated-measures ANOVA when the same subjects are measured under several
# conditions. The test asks whether the mean response differs across conditions while
# accounting for the repeated measurements on each subject.
#
# In Pingouin's `rm_anova` dataset, participants rate their desire to kill an insect
# under combinations of high or low disgust and fright. ACore takes a single
# within-subject factor, so we use the four observed combinations as the levels of
# `Condition`. The omnibus test addresses differences among the four condition means.

# %%
import pingouin as pg

import acore.differential_regulation as ad

df = pg.read_dataset("rm_anova")
df.head()

# %% [markdown]
# ## Prepare one row per subject and condition
#
# ACore expects a subject ID column, a condition column, and one numeric column per
# outcome. Pivoting makes it possible to keep only subjects with a score in every
# condition. Reshape the complete cases back to one row per subject and condition before
# calling ACore.

# %%
subject = "Subject"
within = "Condition"
outcome = "DesireToKill"

conditions = df.assign(
    Condition=df["Disgustingness"] + " disgust / " + df["Frighteningness"] + " fright"
)
scores = conditions.pivot(index=subject, columns=within, values=outcome)
complete_scores = scores.dropna()
measurements = complete_scores.reset_index().melt(
    id_vars=subject, var_name=within, value_name=outcome
)

print(f"Complete subjects: {len(complete_scores)} of {len(scores)}")
complete_scores.agg(["mean", "std"]).round(2)

# %% [markdown]
# ## Run the omnibus test in ACore
#
# Set `is_logged=False` because the ratings are on their original scale. It only effects
# how the log fold changes are reported, but not the test statistics. Benjamini-Hochberg
# adjusts omnibus p-values across outcome columns. With a single
# outcome, `padj` equals `pvalue`.
#
# ACore repeats the omnibus statistics on each comparison row. Keep one row per outcome
# to read the F statistic and the overall p-value.

# %%
results = ad.run_repeated_measurements_anova(
    measurements,
    subject=subject,
    within=within,
    correction="fdr_bh",
    is_logged=False,
)

omnibus = results.drop_duplicates(subset="identifier").set_index("identifier")
omnibus[["F-statistics", "pvalue", "padj", "rejected"]].style.format(
    {"pvalue": "{:.3g}", "padj": "{:.3g}"}, precision=3
)

# %% [markdown]
# `ad.run_anova` also selects the repeated-measures test for these data
# when called with `subject="Subject"` and `group="Condition"`.

# %%
result_anova = ad.run_anova(
    measurements,
    group=within,
    subject=subject,
    correction="fdr_bh",
    is_logged=False,
).set_index("identifier")
result_anova[
    ["F-statistics", "pvalue", "padj", "rejected"]
].drop_duplicates().style.format({"pvalue": "{:.3g}", "padj": "{:.3g}"}, precision=3)


# %% [markdown]
# And also check the omnibus results.

# %%
omnibus.equals(
    result_anova.drop_duplicates(subset=["F-statistics", "pvalue", "padj", "rejected"])
)

# %% [markdown]
# The post-hoc results are different

# %%
result_anova.filter(like="posthoc")

# %% [markdown]
# ## Check sphericity
#
# The usual F test assumes equal variances for the differences between every pair of
# condition scores. ACore reports the uncorrected ANOVA p-value in `pvalue`. Use Pingouin
# to inspect Mauchly's sphericity test (`p-spher`) and the Greenhouse-Geisser corrected
# p-value (`p-GG-corr`). The Greenhouse-Geisser correction addresses the ANOVA
# assumption, while Benjamini-Hochberg adjusts for testing multiple outcomes. [Pingouin
# ANOVA reference](https://pingouin-stats.org/generated/pingouin.rm_anova.html)

# %%
sphericity = pg.rm_anova(
    data=measurements, dv=outcome, subject=subject, within=within, correction=True
)
sphericity[["eps", "p-spher", "p-unc", "p-GG-corr"]].style.format(
    {"p-spher": "{:.3g}", "p-unc": "{:.3g}", "p-GG-corr": "{:.3g}"}, precision=3
)

# %% [markdown]
# Mauchly's test gives p ≈ 0.0058, so use the Greenhouse-Geisser corrected
# p-value (≈ 8.3 × 10⁻¹¹). The corrected test still provides evidence that mean ratings
# differ across the four conditions.


# %% [markdown]
# ## Compare conditions with paired tests
#
# ACore's current post-hoc helper treats the conditions as independent groups. For these
# repeated ratings, pass `within` and `subject` to Pingouin so each comparison pairs
# scores from the same participant. Holm adjustment covers all six comparisons for this
# outcome. [Pingouin pairwise tests
# reference](https://pingouin-stats.org/generated/pingouin.pairwise_tests.html)

# %%
paired = pg.pairwise_tests(
    data=measurements, dv=outcome, subject=subject, within=within, padjust="holm"
)
paired.sort_values("p-corr")[["A", "B", "Paired", "T", "p-unc", "p-corr"]].style.format(
    {"p-unc": "{:.3g}", "p-corr": "{:.3g}"}, precision=3
)

# %% [markdown]
# Four comparisons have Holm-adjusted p-values below 0.05. The low-disgust,
# low-fright condition has a lower mean rating than each of the other three conditions.
