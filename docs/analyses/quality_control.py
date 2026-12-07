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

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from plotly.subplots import make_subplots
from vuecore.plots.basic.scatter import create_scatter_plot

from acore import filter_metabolomics
from acore.exploratory_analysis import decomposition, missing, qc, variation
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
# View missingness and median correlation by injection order. Hover over a point to
# identify the sample. Zooming along injection order updates both panels.

# %%
colors = {"AAA": "#3565A3", "P": "#D17624", "QC": "#25816F", "Blank": "#777777"}
qc_points = sample_qc.reset_index()
fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.08)
for row, (points, metric, y_title) in enumerate(
    [
        (qc_points, "missing_pct", "Missing features (%)"),
        (
            qc_points.loc[qc_points["group"].ne("Blank")],
            "median_peer_r",
            "Median within-group r",
        ),
    ],
    start=1,
):
    scatter = create_scatter_plot(
        data=points,
        x="injection_order",
        y=metric,
        color="group",
        color_discrete_map=colors,
        hover_name="sample",
        labels={
            "injection_order": "Injection order",
            metric: y_title,
            "group": "Group",
        },
        opacity=0.75,
        marker_line_width=0,
    )
    fig.add_traces(scatter.data, rows=row, cols=1)
    fig.update_yaxes(title_text=y_title, row=row, col=1)

fig.update_traces(showlegend=False, row=2, col=1)
fig.update_xaxes(title_text="Injection order", row=2, col=1)
fig.update_layout(
    template="plotly_white",
    height=500,
    legend=dict(orientation="h", yanchor="bottom", y=1.02),
)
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
(scores, _, variance), _ = decomposition.run_pca(
    scaled.join(group), group="group", annotation_cols=["sample"], dropna=False
)
print(f"PCA uses {scaled.shape[1]:,} of {intensities.shape[1]:,} features.")

fig, ax = plt.subplots(figsize=(8, 5))
for label, samples in scores.groupby("group", sort=False):
    ax.scatter(
        samples["x"], samples["y"], color=colors[label], label=label, s=18, alpha=0.75
    )
scores_by_sample = scores.set_index("sample")
for sample in lowest_r.groupby("group", sort=False).head(1).index:
    point = scores_by_sample.loc[sample]
    ax.annotate(
        sample,
        (point["x"], point["y"]),
        xytext=(5, 5),
        textcoords="offset points",
        fontsize=9,
    )
ax.set(xlabel=f"PC1 ({variance[0]:.1%})", ylabel=f"PC2 ({variance[1]:.1%})")
ax.legend(frameon=False)
fig.tight_layout()
plt.show()

# %% [markdown]
# `AAA9522307` has the lowest median correlation in its group (0.797,
# compared with the group median of 0.904). `AAA9523375` ties for the highest
# study-sample missingness (9.94%) and has a median correlation of 0.906. The two checks
# surface different samples. `QC_00`, the first QC injection, also has the lowest
# correlation among QC injections and is worth checking in the run log.


# %% [markdown]
# ## Find features to review
#
# - **Missingness**. Flag features above 20% missingness in either study group.
#   `how="any"` keeps a feature only if every group meets the cutoff.
# - **Repeatability**. Compute the coefficient of variation on linear intensities for
#   features observed in all 45 QC injections. Inspect QC coverage for the remaining
#   features, which have no CV in this table.
# - **Background signal**. Flag features with mean blank signal greater than half the
#   mean study-sample signal. Check how many blanks contributed to each mean. A
#   blank-to-study ratio requires measured signal in both sets of samples.
#
# All features remain in `feature_qc`, including those flagged by several checks.

# %%
study = intensities.loc[study_samples]
qc = intensities.loc[qc_samples]
blanks = intensities.loc[blank_samples]
groups = group.loc[study.index]
passing_coverage = missing.extract_percentage_missing(
    study.join(groups), missing_max=0.20, drop_cols=[], group="group", how="any"
)
passing_blanks = filter_metabolomics.filter_blanks(
    intensities,
    blanks=blanks.index.tolist(),
    samples=study.index.tolist(),
    threshold=0.5,
).columns
feature_qc = (
    study.isna()
    .groupby(groups)
    .mean()
    .T.mul(100)
    .add_prefix("missing_pct_")
    .rename_axis(columns=None)
    .assign(
        worst_group_missing_pct=lambda table: table.max(axis=1),
        coverage_flag=lambda table: ~table.index.isin(passing_coverage),
        qc_missing_pct=qc.isna().mean().mul(100),
        qc_cv_pct=variation.calculate_coefficient_variation(qc.dropna(axis=1)),
        blanks_observed=blanks.count(),
        blank_to_study=blanks.mean().div(study.mean()),
        blank_flag=lambda table: ~table.index.isin(passing_blanks),
    )
)
feature_qc[["coverage_flag", "blank_flag"]].sum().rename("features flagged").to_frame()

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
# Look at the original QC measurements of the two features with the highest
# CV. Plot them in injection order to distinguish a few extreme injections from a signal
# that changes through the run. The two panels have separate y-axis scales.

# %%
fig, axes = plt.subplots(1, 2, figsize=(9, 3.2), sharex=True)
for ax, feature in zip(axes, cv_examples.index[:2]):
    ax.scatter(
        sample_qc.loc[qc.index, "injection_order"],
        qc[feature],
        color=colors["QC"],
        s=18,
    )
    ax.set(title=f"Feature {feature}", xlabel="Injection order")
axes[0].set_ylabel("QC intensity (linear)")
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
