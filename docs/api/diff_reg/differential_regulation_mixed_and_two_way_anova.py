# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: all
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
# ---

# %% [markdown]
# # Two factors: mixed ANOVA and two-way ANOVA
#
# Both tests handle two categorical factors. They differ in how the samples relate to
# each other:
#
# | | `run_mixed_anova` | `run_two_way_anova` |
# | --- | --- | --- |
# | Design | one **within**-subject factor (e.g. time) and one **between**-subject factor (e.g. treatment) | two **between**-subject factors (e.g. blend and crop) |
# | Observations | the same subject is measured several times | every sample is an independent observation |
# | Needs `subject` column | yes, subjects must be repeated across the `within` levels | only as identifier, subjects must **not** be repeated |
# | Reported effects | **interaction** only | both main effects and the interaction |
# | Returns | one DataFrame | a DataFrame and the model residuals per variable |
#
# In short: if the same subject appears in more than one row, use the mixed ANOVA, which
# accounts for the correlation between repeated measurements. If every row is a different
# sample, use the two-way ANOVA. ACore checks this and raises a `ValueError` if the data
# does not match the function.

# %%
import pingouin as pg

import acore.differential_regulation as ad

# %% [markdown]
# ## Mixed ANOVA: repeated measurements and groups
#
# Pingouin's `mixed_anova` dataset holds scores of 60 subjects, measured in August,
# January and June (`Time`, within-subject). Half of the subjects practiced meditation
# and half are controls (`Group`, between-subject). Each subject belongs to one group
# only, but has three rows, one per time point.

# %%
mixed = pg.read_dataset("mixed_anova")
mixed = mixed.rename(columns={"Scores": "score"})
print(mixed.groupby("Subject").size().value_counts().to_dict(), "(rows per subject)")
mixed.head()

# %% [markdown]
# ACore expects one row per subject and `within` level, the subject column, the two
# factor columns and one numeric column per variable (here only `score`).
#
# `run_mixed_anova` tests the **interaction**: does the change over time differ between the
# groups? Main effects are not reported. P-values are corrected across variables (here a
# single one, so `padj` equals `pvalue`).

# %%
res_mixed = ad.run_mixed_anova(
    mixed, subject="Subject", within="Time", between="Group", correction="fdr_bh"
)
res_mixed.set_index("identifier")

# %% [markdown]
# The interaction is not significant at the 5% level. To also see the main effects of
# `Group` and `Time`, call Pingouin directly (the interaction row is the same).

# %%
pg.mixed_anova(
    data=mixed, dv="score", within="Time", between="Group", subject="Subject"
).round(3)

# %% [markdown]
# ## Two-way ANOVA: two independent factors
#
# Pingouin's `anova2` dataset has the yield of 24 independent plots for two blends of
# fertilizer (`Blend`) and three crops (`Crop`). Each plot (`Ss`) is a separate
# observation, there are no repeated measurements.

# %%
two_way = pg.read_dataset("anova2")
two_way.head()

# %% [markdown]
# `run_two_way_anova` returns the results of the main effects of both factors and their
# interaction (one row each, `source`), including effect sizes, plus the residuals of each
# fitted model, which can be used to check the assumptions of the test. P-values are not
# corrected for multiple testing.
#
# Note that `-` in variable names is replaced by `_` for fitting the model and restored
# afterwards.

# %%
res_two_way, residuals = ad.run_two_way_anova(
    two_way, subject="Ss", group=["Blend", "Crop"]
)
res_two_way

# %%
residuals["Yield"].describe().round(2)

# %% [markdown]
# Neither the factors nor their interaction are significant at the 5% level. Compare
# with Pingouin for the same data (note that Pingouin reports partial eta squared).

# %%
pg.anova(data=two_way, dv="Yield", between=["Blend", "Crop"]).round(3)

# %% [markdown]
# ## Using the wrong function
#
# The repeated measurements in the first dataset violate the independence assumption of
# the two-way ANOVA. ACore raises an error and points to the mixed ANOVA.

# %%
try:
    ad.run_two_way_anova(mixed, subject="Subject", group=["Time", "Group"])
except ValueError as e:
    print(e)

# %% [markdown]
# Conversely, `run_mixed_anova` needs subjects measured in more than one `within` level.
# In the independent plots, every `Ss` occurs once, so the function raises an error.

# %%
try:
    ad.run_mixed_anova(two_way, subject="Ss", within="Crop", between="Blend")
except ValueError as e:
    print(e)
