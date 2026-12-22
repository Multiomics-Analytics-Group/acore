# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: all
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
#   kernelspec:
#     display_name: acore_py14
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Differential regulation: T-test for two groups
#
# This API example shows the functionality in the [`acore.differential_regulation`](acore.differential_regulation) module:
#
# - ANOVA (for two groups) using `run_anova` is equivalent to a t-test between two groups
# using `run_ttest`. It's best to use `run_anova` for two groups, as it will
# automatically call `run_ttest` and return the same results.
#
# Then we can do the same for examples with three
# and more groups, where a omnibus analysis across groups
# is combined with posthoc anlysis for separate groups.
#
# The functions are the same for both cases. The `group1` and
# `group2` columns give the posthoc comparison.
#

# %% tags=["hide-output"]
# %pip install acore vuecore

# %% tags=["hide-input"]
from pathlib import Path

import dsp_pandas
import pandas as pd
import vuecore.interactive

import acore.differential_regulation as ad

dsp_pandas.format.set_pandas_options(
    max_columns=9,
    max_colwidth=20,
)

# %% tags=["parameters"]
# acore repository on GitHub: fallback outside a clone of the repository (e.g. Colab)
github_url: str = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/refs/heads/main"
)
# folder in the repository, searched from the working directory upwards
data_dir: str = "example_data/alzheimer_proteomics"
# data is already preprocessed: log2, filtered
fname: str = "alzheimer_example_omics_and_clinic.csv"  # combined omics and meta data
covariates: list[str] = ["age", "male"]
group: str = "AD"
subject_col: str = "Sample ID"
drop_cols: list[str] = ["collection_site"]
factor_and_covars: list[str] = [group, *covariates]

# %% [markdown]
# Alternatively you can use the metabolomics dataset MTBLS13411,
# which is also preprocessed and combined.

# %% tags=["hide-input"]
# data_dir: str = "example_data/MTBLS13411"
# fname: str = "MTBLS13411_omics_and_meta.csv"  # combined omics and meta data
# covariates: list[str] = []
# group: str = "Factor Value[Strain type]"
# drop_cols: list[str] = ["group"]
# subject_col: str | int = 0
# factor_and_covars: list[str] = [group, *covariates]

# %% [markdown]
# ## ANOVA analysis for two groups
# Use combined dataset for ANOVA analysis.
# Keep metadata with the measurements and pass the exclusions as `drop_cols`.
#
# Inside a clone of the acore repository the data is read from the repository (faster,
# works offline), otherwise (e.g. on Google Colab) it is downloaded from GitHub.

# %% tags=["hide-input"]
local_paths = [
    parent / data_dir
    for parent in (Path.cwd(), *Path.cwd().parents)
    if (parent / data_dir).is_dir()
]
base_path = local_paths[0] if local_paths else f"{github_url}/{data_dir}"
print(f"Loading data from: {base_path}")

# %% tags=["hide-input"]
omics_and_meta = (
    pd.read_csv(f"{base_path}/{fname}", index_col=subject_col)
    .convert_dtypes()
    .dropna(subset=factor_and_covars)
)
omics_and_meta

# %% [markdown]
# Check data types of the columns. Metadata can be numeric, but also strings.

# %% tags=["hide-input"]
omics_and_meta.dtypes.value_counts()

# %% tags=["hide-input"]
omics_and_meta[[group, *covariates]]


# %% [markdown]
# ## ANOVA analysis for two groups
# - is not controlling for covariates
# - is equivalent to a t-test between two groups

# %%
if not isinstance(subject_col, str):
    subject_col = omics_and_meta.index.name or "index"
    omics_and_meta.rename_axis(subject_col, axis=0, inplace=True)
anova = (
    ad.run_anova(
        omics_and_meta,
        subject=None,
        drop_cols=[*covariates, *drop_cols],
        group=group,
    )
    .set_index("identifier")
    .sort_values(by="padj")
)
anova

# %% [markdown]
# See summary statistics for numeric values in ANOVA results, such as for
# - pvalue (unadjusted)
# - padj (adjusted p-value, FDR corrected)
# - fold change (FC) of the mean of group1 vs group2 (group1/group2)

# %% tags=["hide-input"]
anova.describe().T


# %% [markdown]
# ## Inspect ANOVA results
# - summary statistics for each group
# - test results
# - t-test statistic, FDR correction method, etc.

# %% [markdown]
# ### View averages per protein group

# %% tags=["hide-input"]
view = anova.filter(regex="group")
viewed_cols = view.columns.to_list()
view

# %% [markdown]
# ### Test results

# %% tags=["hide-input"]
regex_filter = "pval|padj|reject|stat|FC"
view = anova.filter(regex=regex_filter)
viewed_cols.extend(view.columns)
view

# %% [markdown]
# ### Other information
# on test statistic and FDR correction method.

# %% tags=["hide-input"]
anova.drop(columns=viewed_cols)

# %% [markdown]
# ## T-test for two groups
# `run_anova` calls `run_ttest` for two groups. You can also call
# [`run_ttest`](acore.differential_regulation.run_ttest) directly, which
# requires the two conditions to compare. The result adheres to the
# `TtestSchema` and contains one row per feature.
#
# - pass `subject` to run a paired t-test if every subject is measured in both conditions
# - use `non_par=True` for a Mann-Whitney U test instead of a t-test

# %%
group_labels = omics_and_meta[group]
condition1, condition2 = group_labels.unique()[:2]
ttest = (
    ad.run_ttest(
        omics_and_meta,
        condition1=condition1,
        condition2=condition2,
        subject=None,
        drop_cols=[*covariates, *drop_cols],
        group=group_labels,
    )
    .set_index("identifier")
    .sort_values(by="padj")
)
ttest

# %% [markdown]
# The t-test results are the same as for the ANOVA with two groups.

# %%
pd.testing.assert_series_equal(
    ttest["pvalue"], anova["pvalue"].loc[ttest.index], check_names=False
)

# %% tags=["hide-input"]
ttest.filter(regex="pvalue|padj|FC|rejected").head()

# %% [markdown]
# ## View Volcano plot for the ANOVA results
# - p-value (unadjusted) using the -log10 transformation on the y-axis, using
#    `-log10 pvalue`
# - fold change (FC) in the log2 space on the x-axis (2 means a fold
#   change of 4, 1 a doubeling and -1 means a fold change of 0.5 and -2 of 0.25),
#   using `log2FC`
# - significant features are colored in red using the `reject` column,
#   which is True for significant features and False for non-significant features, and
#   is calculated based on the `padj` column and a significance threshold (default 0.05)


# %%
vuecore.interactive.get_differential_regulation_plot(
    data=anova.reset_index(),
)
# %% [markdown]
# Done.
