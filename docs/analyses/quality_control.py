# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
# ---

# %% [markdown]
# # Exploratory analysis as quality control for a metabolomics example
#
# Start with the measured intensities, before imputation or normalization, to see where
# values are missing. Then compare sample profiles, visualize their structure with PCA,
# and rank features by missingness, QC variability, and signal in blanks. The rankings
# and example cutoffs identify measurements to investigate before making exclusion
# decisions.
#
# This example uses the HILIC positive-mode dataset from the [drift correction
# example](../api/preprocessing/drift_correction.ipynb). We use the supplied peak-filled
# table, which still contains missing values. The run includes 410 `AAA` and 18 `P`
# study injections, plus two types of controls.
#
# - **Pooled QC.** There are 45 QC injections (`QC_00` through `QC_44`). The first
#   eight precede the study samples, and the rest are spread through the run. The
#   notebook uses the QC replicates to assess repeatability and inspect signal over
#   injection order.
# - **Blanks.** `Bi_1` and `Bi_2` open the run, and `Bf_1` and `Bf_2` close it.
#   The notebook uses all four blanks to screen features for background signal or
#   possible carryover.


# %% tags=["hide-output"]
# %pip install acore "vuecore @ git+https://github.com/Multiomics-Analytics-Group/vuecore.git@add_qc_plots"

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from vuecore.interactive import get_embedding_plot, get_sample_qc_plot

from acore.exploratory_analysis import decomposition, qc
from acore.normalization import normalize_data

data_dir = Path("example_data/DidacMauricio_hilic")
github_url = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/"
    "main/example_data/DidacMauricio_hilic"
)
base = next(
    (
        parent / data_dir
        for parent in (Path.cwd(), *Path.cwd().parents)
        if (parent / data_dir).is_dir()
    ),
    github_url,
)

injections = pd.read_csv(
    f"{base}/DidacMauricio_hilic_pos_injectionorder.csv", index_col="SampleName"
).sort_values("injectionOrder")
feature_table = pd.read_csv(
    f"{base}/DM_FIS2018_Hilic_pos_results2023_filled.csv", index_col="Qidx"
)
intensities = feature_table.loc[:, injections.index].T.rename_axis("sample")
intensities.columns.name = "feature"
intensities.columns = "feat_" + intensities.columns.astype(str)
group = (
    intensities.index.to_series()
    .str.extract(r"^(AAA|P|QC|Bi|Bf)", expand=False)
    .replace({"Bi": "Blank", "Bf": "Blank"})
    .rename("group")
)
# masks for groups
study_samples = group.isin(["AAA", "P"])
qc_samples = group.eq("QC")
blank_samples = group.eq("Blank")
# count injections per group
group.value_counts().rename("injections").to_frame()

# %% [markdown]
# ## Find samples with missing values or unusual profiles
#
# Compute missingness from the original intensity matrix. For profile similarity, use the
# median Pearson correlation of a sample with **other samples in its own group**, based
# on log2 intensities. A pair must share at least 80% of the feature panel to contribute.
# Blanks are expected to have little signal, so they are shown for missingness and
# omitted from profile comparisons.
#
# The review table shows the two lowest correlations per group and the four study samples
# with the most missing values. Use injection order to see whether unusual samples are
# isolated or occur together in the run.
#
# The final blanks have more detected features and higher summed feature intensities
# than the initial blanks.

# %%
sample_qc = qc.sample_qc(np.log2(intensities), group=group, min_shared=0.8)
sample_qc.insert(1, "injection_order", injections["injectionOrder"])

# %% [markdown]
# Find the sample with losest correlation to their own group, and with most missing
# values.

# %%
lowest_r = sample_qc.dropna(subset="median_peer_r").sort_values("median_peer_r")
idx_lowest_r = lowest_r.groupby("group", sort=False).head(2).index
idx_most_missing = sample_qc.loc[study_samples].nlargest(4, "missing_pct").index
sample_review = sample_qc.loc[idx_lowest_r.union(idx_most_missing, sort=False)]
sample_review

# %% [markdown]
# View missingness and median correlation in injection sequence. The x-axis shows
# row positions after sorting by injection order. Hover over a point to see its
# sample ID. Zooming along the x-axis updates both panels.

# %%
colors = {"AAA": "#3565A3", "P": "#D17624", "QC": "#25816F", "Blank": "#777777"}
fig = get_sample_qc_plot(sample_qc.sort_values("injection_order"), colors=colors)
fig.show()

# %% [markdown]
# ## Check the sample structure with PCA
#
# Use features observed in every study and QC sample for this PCA view. Standardize each
# nonconstant log2 feature so that features with larger variances do not dominate the
# analysis. Keep sample IDs as annotations and color samples by group. Label the
# lowest-correlation sample from each group for comparison with the run-order plot. A
# cluster or isolated point can reflect biology or acquisition effects, so review the
# metadata before deciding how to handle it.

# %%
complete = np.log2(intensities.loc[~blank_samples]).dropna(axis=1)
complete = complete.loc[:, complete.nunique().gt(1)]
scaled = normalize_data(complete, method="zscore", normalize="features")
res, annotations = decomposition.run_pca(
    scaled.join(group), group="group", annotation_cols=["sample"], dropna=False
)
print(f"PCA uses {scaled.shape[1]:,} of {intensities.shape[1]:,} features.")

# pass only the scores: the PCA loadings of thousands of features are not drawn
fig = get_embedding_plot(
    res,
    annotation=annotations,
    title="PCA of study and QC samples",
    width=800,
    height=600,
)
fig.update_traces(marker_size=7, selector={"showlegend": False})
scores_by_sample = res[0].set_index("sample")
for sample in lowest_r.groupby("group", sort=False).head(1).index:
    point = scores_by_sample.loc[sample]
    fig.add_annotation(
        x=point["x"], y=point["y"], text=sample, showarrow=True, arrowhead=0, ax=30
    )
fig.show()

# %% [markdown]
# `AAA9522307` has the lowest median correlation in its group (0.797,
# compared with the group median of 0.904). `AAA9523375` ties for the highest
# study-sample missingness (9.94%) and has a median correlation of 0.906. The two checks
# surface different samples. `QC_00`, the first QC injection, also has the lowest
# correlation among QC injections and is worth checking in the run log.
#
# The QC sample cluster evolves into the center of AAA samples and the P samples are
# scattered around the AAA samples. Overall the most extreme samples acoording to the
# previous analysis are on the periphery of the first two principal components, but not
#  extreme enough to be outliers.


# %% [markdown]
# ## Find features to review
#
# - **Missingness**. Flag features above 20% missingness in either study group
#   (`missing_max=0.20`). `worst_group_missing_pct` holds the highest group value.
# - **Repeatability**. Compute the coefficient of variation on linear intensities for
#   features observed in all 45 QC injections. Inspect QC coverage for the remaining
#   features, which have no CV in this table.
# - **Background signal**. Flag features with mean blank signal greater than half the
#   mean study-sample signal. Check how many blanks contributed to each mean. A
#   blank-to-study ratio requires measured signal in both sets of samples.
#
# `qc.feature_qc` runs all three checks on the linear intensities. Samples labeled `QC`
# and `Blank` are the controls; all other groups are study groups. All features remain in
# `feature_qc`, including those flagged by several checks.

# %%
feature_qc = qc.feature_qc(
    intensities,
    group=group,
    qc="QC",
    blank="Blank",
    missing_max=0.20,
    blank_threshold=0.5,
)
feature_qc

# %% [markdown]
# You can for example calculate how many features were flagged using the specified cutoff
# for the missingness across the study group samples, how many features were flagged for
# a too strong signal in the blanks.

# %%
feature_qc[["coverage_flag", "blank_flag"]].sum().rename("features flagged").to_frame()

# %% [markdown]
# Let's buidl a table of some bad examples, adding a high Coefficient of
# Variation (CV) in the QC samples. The table shows three features for each.

# %%
coverage_examples = feature_qc.nlargest(3, "worst_group_missing_pct")
cv_examples = feature_qc.nlargest(3, "qc_cv_pct")
blank_examples = feature_qc.loc[feature_qc["blank_flag"]].nlargest(3, "blank_to_study")
feature_review = pd.concat(
    [coverage_examples, cv_examples, blank_examples],
    keys=["Missingness", "QC variability", "Blank signal"],
    names=["Review reason", "Qidx"],
)
feature_review.drop(columns="worst_group_missing_pct")

# %% [markdown]
# Look at the log2 transformed QC measurements of the two features with the highest CV,
# which was calculated on the linear intensities. Plot them in injection order to
# distinguish a few extreme injections from a signal that changes through the run.

# %%
fig, axes = plt.subplots(1, 2, figsize=(9, 3.2), sharex=True, sharey=True)
for ax, feature in zip(axes, cv_examples.index[:2]):
    ax.scatter(
        sample_qc.loc[qc_samples, "injection_order"],
        np.log2(intensities.loc[qc_samples, feature]),
        color=colors["QC"],
        s=18,
    )
    # ax.set_yscale("log", base=2)

    ax.set(title=f"Feature {feature}", xlabel="Injection order")
axes[0].set_ylabel("QC intensity (log2 value)")
fig.suptitle("QC injections for features with highest CV")
fig.tight_layout()
plt.show()

# %% [markdown]
# Feature `924` is missing from every study sample. Feature `74` was
# detected in every study and QC injection, but one QC injection (`QC_41`) dominates its
# CV. Feature `59` has large spikes in `QC_07` and `QC_21`. Feature `1811` has high
# signal in blanks relative to the study samples where it was detected. These patterns
# point to different follow-up checks in the acquisition logs and chromatograms,
# especially if they become relevant in downstream analysis.
#
# See the individual examples for [missing values](../api/exploratory_analysis/missing.ipynb),
# [variation](../api/exploratory_analysis/variation.ipynb),
# [correlation](../api/exploratory_analysis/correlation.ipynb), and
# [decomposition](../api/exploratory_analysis/decomposition.ipynb). If QC traces show a
# gradual change through the run, see the
# [drift correction example](../api/preprocessing/drift_correction.ipynb).
