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
# # Differential regulation: DESeq2 for two groups of RNA-seq counts
#
# This API example shows
# [`run_deseq2`](acore.differential_regulation.run_deseq2) in the
# [`acore.differential_regulation`](acore.differential_regulation) module. It runs the
# DESeq2 Wald test on **raw counts**, as produced by RNA-seq pipelines such as
# [nf-core/rnaseq](https://nf-co.re/rnaseq). It is a numpy/scipy port of
# [pyDESeq2](https://github.com/owkin/PyDESeq2) for a design with one categorical factor
# (`~group`) and gives the same results (see the tests in the acore repository).
#
# Use `run_deseq2` instead of `run_ttest` or `run_anova` for count data: the t-test
# needs log-transformed, normalized intensities, whereas DESeq2 models the raw counts
# with a negative binomial distribution, estimates the library size of each sample
# (size factors) and shares information on the variance (dispersion) between genes,
# which matters with few replicates.
#
# The example data are saccharin-treated _Escherichia coli_ K-12 MG1655 vs. controls,
# three replicates each ([PRJNA1158806](../../example_data/PRJNA1158806.md); de Dios et
# al., 2025, [doi:10.1038/s44321-025-00219-1](https://doi.org/10.1038/s44321-025-00219-1)).

# %% tags=["hide-output"]
# %pip install acore vuecore

# %% tags=["hide-input"]
from pathlib import Path

import dsp_pandas
import numpy as np
import pandas as pd
import plotly.express as px

import acore.differential_regulation as ad

dsp_pandas.format.set_pandas_options(
    max_columns=15,
    max_colwidth=30,
)

# %% tags=["parameters"]
# acore repository on GitHub: fallback outside a clone of the repository (e.g. Colab)
github_url: str = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/refs/heads/main"
)
# folder in the repository, searched from the working directory upwards
data_dir: str = "example_data/PRJNA1158806"
fname_counts: str = "salmon.merged.gene_counts.tsv"  # genes x samples (nf-core/rnaseq)
fname_meta: str = "metadata.tsv"
group: str = "group"
condition1: str = "treatment"
condition2: str = "control"  # reference
alpha: float = 0.05

# %% [markdown]
# ## Load the data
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

# %% [markdown]
# The salmon gene count table of nf-core/rnaseq has one row per gene and one column per
# sample, plus the `gene_id` (here a locus tag) and the `gene_name`.

# %%
counts = pd.read_csv(f"{base_path}/{fname_counts}", sep="\t", index_col="gene_id")
counts

# %%
metadata = pd.read_csv(f"{base_path}/{fname_meta}", sep="\t", index_col="sample")
metadata

# %% [markdown]
# ## Prepare the input
# acore functions expect samples as rows and features as columns, with the metadata in
# additional columns. Salmon reports *estimated* counts, which are not integers. DESeq2
# needs integer counts, so they are rounded (as done by `tximport` and in the
# pyDESeq2 tutorials). Normalized, logged or otherwise transformed data must not be
# used.

# %% tags=["hide-input"]
counts_and_meta = (
    counts.drop(columns="gene_name")
    .round()
    .astype(int)
    .T.join(metadata[group])
    .rename_axis("sample")
)
counts_and_meta

# %% [markdown]
# `run_deseq2` checks this and raises an error for counts that are not
# non-negative integers, or for non-count columns that were not passed in `drop_cols`:

# %%
try:
    ad.run_deseq2(counts.drop(columns="gene_name").T.join(metadata[group]), group=group)
except ValueError as e:
    print(e)

# %% [markdown]
# ## Run DESeq2
# Compare `condition1` against `condition2`, the reference: a positive `log2FC` means
# higher expression in `condition1`. If the `group` column contains exactly two groups,
# the conditions can be omitted and are then taken in sort order.
#
# With `refit_cooks=True` (default) genes with outlier counts (Cook's distance) are
# refitted for groups with at least `min_replicates` (default 7) samples; with three
# replicates the p-values of such genes are set to NaN instead (`cooks_filter`).

# %%
deseq2 = (
    ad.run_deseq2(
        counts_and_meta,
        condition1=condition1,
        condition2=condition2,
        group=group,
        alpha=alpha,
    )
    .set_index("identifier")
    .sort_values("padj")
)
deseq2

# %% [markdown]
# The result has one row per gene and follows the
# [`Deseq2Schema`](acore.types.differential_analysis.Deseq2Schema). Next to the
# columns shared with `run_ttest` (`group1`, `group2`, `log2FC`, `FC`, `pvalue`,
# `padj`, `rejected`, `-log10 pvalue`, `correction`, `Method`) it reports
#
# - `baseMean`: mean of the normalized counts over all samples
# - `lfcSE`: standard error of the log2 fold change
# - `stat`: Wald statistic, `log2FC / lfcSE`

# %% tags=["hide-input"]
deseq2.describe().T

# %% [markdown]
# ### Missing p-values
# The statistics are missing (NaN) for
#
# - genes with zero counts in all samples (no `log2FC`),
# - genes with an outlier count (Cook's distance, no `pvalue` and `padj`),
# - genes with a low mean count which are removed by **independent filtering** before
#   the Benjamini-Hochberg correction (only `padj` is missing). The threshold on
#   `baseMean` is chosen to maximize the number of rejected genes at `alpha`.
#   Use `independent_filter=False` to correct all p-values.

# %% tags=["hide-input"]
pd.Series(
    {
        "all genes": len(deseq2),
        "all-zero genes (no log2FC)": deseq2["log2FC"].isna().sum(),
        "Cook's outliers (no pvalue)": (
            deseq2["pvalue"].isna() & deseq2["log2FC"].notna()
        ).sum(),
        "filtered by mean count (no padj)": (
            deseq2["padj"].isna() & deseq2["pvalue"].notna()
        ).sum(),
        f"rejected at padj < {alpha}": deseq2["rejected"].sum(),
    },
    name="number of genes",
).to_frame()

# %% [markdown]
# ## Shrinkage of the log2 fold changes
# Genes with low counts can have large, noisy log2 fold changes. With
# `shrink_lfc=True` the log2 fold changes and their standard errors are replaced by
# apeGLM estimates (a Cauchy prior centered at zero), as `lfcShrink(type="apeglm")` in
# DESeq2 and `DeseqStats.lfc_shrink` in pyDESeq2. Use them to rank genes, for plots and
# for cutoffs on the fold change. The test statistic and p-values do not change.

# %%
deseq2_shrunk = (
    ad.run_deseq2(
        counts_and_meta,
        condition1=condition1,
        condition2=condition2,
        group=group,
        alpha=alpha,
        shrink_lfc=True,
    )
    .set_index("identifier")
    .loc[deseq2.index]
)
lfc = pd.DataFrame(
    {
        "baseMean": deseq2["baseMean"],
        "log2FC": deseq2["log2FC"],
        "log2FC shrunken": deseq2_shrunk["log2FC"],
        "padj": deseq2["padj"],
        "padj (shrunken run)": deseq2_shrunk["padj"],
    }
)
lfc.sort_values("baseMean").dropna().head(10)

# %% [markdown]
# Genes with the lowest counts are shrunken most, genes with a high count barely:

# %% tags=["hide-input"]
_ = (
    lfc.dropna()
    .assign(**{"log10 baseMean": lambda d: np.log10(d["baseMean"])})
    .plot.scatter(
        x="log2FC",
        y="log2FC shrunken",
        c="log10 baseMean",
        colormap="viridis",
        s=5,
        title="log2 fold change before and after apeGLM shrinkage",
    )
)

# %% [markdown]
# Shrinkage acts on a coefficient of the design, so `condition2` must be the reference
# level: it is set automatically, and passing another `reference` raises an error.

# %% [markdown]
# ## More than two groups
# If the input contains more than two groups, `condition1` and `condition2` are required
# (otherwise a `ValueError` lists the groups). We already do this for good practice
# above. All groups are still used to estimate size factors and dispersions (`~group`);
# only the reported contrast is `condition1` vs. `condition2`. To fit the model on the
# two conditions only, filter the rows first, e.g. `df[df[group].isin([condition1,
# condition2])]`.

# %% [markdown]
# ## Volcano plot
# The `-log10 pvalue` on the y-axis against the (shrunken) `log2FC` on the x-axis;
# significant genes (`rejected`) are colored by the group in which they are higher.
# Genes without a p-value (all-zero genes and Cook's outliers) are not shown.

# %% tags=["hide-input"]
volcano = deseq2_shrunk.dropna(subset=["pvalue"]).assign(
    regulation=lambda d: d["rejected"].map({True: "regulated", False: "not regulated"})
)
volcano.loc[volcano["rejected"] & (volcano["log2FC"] > 0), "regulation"] = (
    f"up in {condition1}"
)
volcano.loc[volcano["rejected"] & (volcano["log2FC"] < 0), "regulation"] = (
    f"up in {condition2}"
)
px.scatter(
    volcano.reset_index(),
    x="log2FC",
    y="-log10 pvalue",
    color="regulation",
    color_discrete_map={
        f"up in {condition1}": "#d7191c",
        f"up in {condition2}": "#2c7bb6",
        "not regulated": "lightgrey",
    },
    hover_data=["identifier", "baseMean", "lfcSE", "padj"],
    title=f"{condition1} vs. {condition2} (apeGLM-shrunken log2FC)",
    template="plotly_white",
    width=790,
    height=600,
)

# %% [markdown]
# For a complete RNA-seq analysis with quality control and enrichment, see the
# [transcriptomics analysis](../../analyses/PRJNA1158806_transcriptomics.ipynb).
