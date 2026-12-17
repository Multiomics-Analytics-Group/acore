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
# # Arabidopsis seedling lipids: from quality control to lipid class enrichment
#
# A lipidomics analysis of _Arabidopsis thaliana_ seedlings from [Kehelpannala et al.
# (2021)](https://doi.org/10.1111/tpj.15278). The table holds 337 annotated lipid
# species, measured in three seedling sample groups labelled `Sd1` (6 replicates),
# `Sd2` and `Sd3` (9 replicates each), and in six pooled biological QC samples
# (`PBQC_Sd_1` to `PBQC_Sd_6`). There are no blanks.
#
# The analysis chains the metabolomics functionality of acore:
#
# 1. **Quality control**: missing values and profile similarity of samples, QC
#    variability of features (`acore.exploratory_analysis.qc`).
# 2. **Filtering**: remove features with too many missing values
#    (`acore.filter_metabolomics`).
# 3. **Drift correction**: QC-based LOESS correction along the injection order
#    (`acore.drift_correction`), and how to check whether it is justified.
# 4. **CV filter**: remove features that vary more in the QCs than in the samples.
# 5. **PCA** of the log2 transformed lipids, with and without median normalization of
#    the samples.
# 6. **Differential analysis**: one-way ANOVA with pairwise posthoc tests between the
#    three groups (`acore.differential_regulation`).
# 7. **Lipid class enrichment**: are lipids of one class over-represented among the
#    up- or downregulated ones (`acore.enrichment_analysis`)?
#
# ```{note}
# The source table does not contain the injection order. The file
# `seedling_art_sample_order.csv` holds an **artificial** order, with the six QCs spread
# evenly through the run, to demonstrate the drift correction. Its results show how the
# method works and how to check it, not a drift that happened in the original
# measurement.
# ```
#
# The single functions are documented in the API guide under [filtering of metabolomics
# data](../api/preprocessing/filter_metabolomics.ipynb), [drift
# correction](../api/preprocessing/drift_correction.ipynb) and [differential
# regulation](../api/diff_reg/differential_regulation_two_groups.ipynb).

# %% tags=["hide-output"]
# %pip install acore vuecore openpyxl

# %%
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import vuecore.interactive

import acore.differential_regulation as ad
import acore.drift_correction as dc
import acore.enrichment_analysis as ae
import acore.filter_metabolomics as fm
import acore.normalization as an
from acore.exploratory_analysis import decomposition, qc

# %% [markdown]
# Parameters of this notebook

# %%
# directory upwards
local_dir: str = "example_data/aradopsis_seedling_lipids"
# fallback outside the repository (e.g. Google Colab): download from the main branch
github_url: str = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/"
    "refs/heads/main/example_data/aradopsis_seedling_lipids"
)
qc_group: str = "QC"  # pooled biological QC samples
missing_percent: int = 80  # min. % of values present in at least one group
alpha: float = 0.05  # FDR threshold
lfc_cutoff: float = 1.0  # min. absolute log2 fold change for the enrichment analysis

# %% [markdown]
# ## Load data
# The Excel sheet has one row per lipid species, with its adduct, m/z, retention time
# and characteristic fragments, followed by one column per sample. We keep the sample
# columns and transpose them into acore's wide format: samples as rows, lipids as
# columns. The values are reported on a linear scale. Six values are exactly zero, which
# we treat as not detected (missing).
#
# Inside a clone of the acore repository the files are read from the repository.
# Otherwise, e.g. on Google Colab, they are downloaded from GitHub.

# %%
local_paths = [
    parent / local_dir
    for parent in (Path.cwd(), *Path.cwd().parents)
    if (parent / local_dir).is_dir()
]
base_path = local_paths[0] if local_paths else github_url
print(f"Loading data from: {base_path}")

table = pd.read_excel(f"{base_path}/kehelpannala_AnArabidopsisLipid_seedling.xlsx")
table.columns = table.columns.str.strip()
table["Lipid species"] = table["Lipid species"].str.strip()
lipids = table.set_index("Lipid species")
sample_order = pd.read_csv(f"{base_path}/seedling_art_sample_order.csv", index_col=0)
sample_order.sort_values("Sample ID")

# %% [markdown]
# Wide format of the intensities and the group of each sample:

# %%
intensities = (
    lipids[sample_order["File Name"]].T.replace(0, np.nan).rename_axis("sample")
)
intensities.columns.name = "lipid"
group = (
    intensities.index.to_series()
    .str.extract(r"^(Sd\d|PBQC)", expand=False)
    .replace({"PBQC": qc_group})
    .rename("group")
)
injection_order = sample_order.set_index("File Name")["Sample ID"].rename(
    "injection_order"
)
samples = group.index[group != qc_group].to_list()
qcs = group.index[group == qc_group].to_list()
print(f"{intensities.shape[1]} lipids, {intensities.isna().sum().sum()} missing values")
group.value_counts().to_frame("samples")

# %% [markdown]
# The lipid class is the first word of the species name, e.g. `PC` in `PC 34:2`.
# Triacylglycerols (`TG`) are the largest class.

# %%
lipid_class = intensities.columns.to_series().str.split(" ").str[0].rename("class")
lipid_class.value_counts().to_frame("lipids").T

# %% [markdown]
# ## Quality control
# ### Samples
# For each sample, `qc.sample_qc` reports the percentage of missing lipids and the
# median Pearson correlation of its log2 profile with the other samples of its group.
# All samples correlate at 0.96 or higher with their peers, so no sample stands out.

# %%
sample_qc = qc.sample_qc(np.log2(intensities), group=group)
sample_qc.insert(1, "injection_order", injection_order)
sample_qc.sort_values("median_peer_r").head()

# %% [markdown]
# ### Features
# `qc.feature_qc` computes the missingness per group and the coefficient of variation
# (CV) of each lipid across the six QC samples on the linear scale. There are no blanks,
# so `blank=None`. The CV of the QCs measures the analytical variability. The source
# table reports it as `PBQC_CV`, which is larger by a factor of $\sqrt{6/5} \approx 1.095$:
# it uses the sample standard deviation (dividing by $n-1$), acore the population
# standard deviation (dividing by $n$).

# %%
feature_qc = qc.feature_qc(intensities, group=group, qc=qc_group, blank=None)
feature_qc = feature_qc.join(lipids["PBQC_CV"])
feature_qc[["qc_cv_pct", "PBQC_CV"]].describe().T

# %% [markdown]
# Only one lipid has more than 20% missing values in any group:

# %%
feature_qc.loc[feature_qc["coverage_flag"]].filter(regex="missing")

# %% [markdown]
# ## Filter by missingness
# With the modified 80% rule, a lipid is kept if at least 80% of its values are present
# in at least one sample group. This keeps lipids that are only detected in one
# condition. The QC samples are excluded from the rule by passing only the study
# samples. Here all lipids pass.

# %%
filtered = fm.filter_by_missingness(
    intensities.loc[samples].join(group),
    percent=missing_percent,
    method="modified",
    groups="group",
    drop_cols=["group"],
)
filtered = intensities[filtered.columns]  # keep the QC samples for the next steps
print(f"Kept {filtered.shape[1]} of {intensities.shape[1]} lipids.")

# %% [markdown]
# ## Drift correction
# Intensities can drift during a run, e.g. as the instrument gets dirtier. Pooled QC
# samples are injected repeatedly through the run and should have the same intensity
# each time, so a trend in the QCs can be fitted and removed from all samples.
# `run_loess_drift_correction` fits a LOESS curve to the QC intensities of each lipid
# along the injection order, divides all samples by it and rescales to the QC median.
#
# With only six QCs, the smoothing span cannot be chosen reliably by cross validation,
# so the default span of 0.75 is used (`always_use_default=True`). Warnings about
# features with high QC variability are silenced here, as they are reported in the CV
# filter below.

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    corrected, correction_info = dc.run_loess_drift_correction(
        filtered,
        qc_rows=qcs,
        sample_rows=samples,
        sample_order=sample_order.copy(),
        always_use_default=True,
    )
pd.Series({k: v["status"] for k, v in correction_info.items()}).value_counts()

# %% [markdown]
# The two lipids with the highest QC CV before correction, along the (artificial)
# injection order. The line is the fitted drift curve; the QCs are the points it is
# fitted to.

# %% tags=["hide-input"]
colors = {"Sd1": "#3565A3", "Sd2": "#D17624", "Sd3": "#8E4E9E", qc_group: "#25816F"}
order = injection_order.loc[intensities.index]
fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
for col, lipid in enumerate(feature_qc["qc_cv_pct"].nlargest(2).index):
    info = correction_info[lipid]
    for row, (values, label) in enumerate(
        [(filtered[lipid], "before"), (corrected[lipid], "after")]
    ):
        ax = axes[row, col]
        for name, color in colors.items():
            mask = group == name
            ax.scatter(order[mask], values[mask], color=color, s=18, label=name)
        if label == "before":
            # the drift curve is evaluated for the rows in samples + qcs
            curve = pd.Series(info["drift_curve"], index=order[samples + qcs])
            curve = curve.sort_index()
            ax.plot(curve.index, curve.values, color=colors[qc_group], lw=1)
        ax.set(title=f"{lipid} ({label})", ylabel="intensity")
    axes[1, col].set_xlabel("injection order")
axes[0, 0].legend(fontsize=8)
fig.tight_layout()
plt.show()

# %% [markdown]
# For `PI 34:3`, the QC intensities decrease along the run, but the study samples do not
# follow this trend. Dividing by the drift curve therefore creates a trend in the
# samples that was not there before: after the correction, the `Sd1` values are low and
# the `Sd3` values high. For `CL 70:10; 34:5_36:5`, the QC intensities scatter without a
# clear trend, and the correction changes little.
#
# The median QC CV still drops markedly after the correction. This reduction is expected
# by construction: the LOESS curve is fitted to the QCs themselves, and with six QCs it
# follows them closely. A lower QC CV is therefore no proof that a real drift was
# removed.

# %%
qc_cv = pd.DataFrame(
    {
        "before": feature_qc["qc_cv_pct"],
        "after": qc.feature_qc(corrected, group=group, qc=qc_group, blank=None)[
            "qc_cv_pct"
        ],
    }
)
qc_cv.describe().T

# %% [markdown]
# A drift correction is only justified if the study samples follow the trend of the
# QCs. Here they do not, and the injection order is artificial. In addition, the order
# runs the groups in blocks (all `Sd1`, then all `Sd2`, then all `Sd3`), so any trend
# along the run is confounded with the group, and correcting it would change the group
# differences. **We therefore continue with the uncorrected values.** In a real
# experiment, randomize the injection order of the samples, and check the QC and sample
# traces of several features before applying a correction.

# %% [markdown]
# ## Filter by coefficient of variation
# Finally, lipids are removed if they vary more in the QCs than across the study
# samples (`filter_cv`): their analytical variability is larger than the biological
# variability.

# %%
cleaned = fm.filter_cv(filtered, samples=samples, qcs=qcs)
print(f"Kept {cleaned.shape[1]} of {filtered.shape[1]} lipids.")
removed = filtered.columns.difference(cleaned.columns)
qc_cv.loc[removed].sort_values("before", ascending=False).head()

# %% [markdown]
# ## PCA
# The remaining lipids are log2 transformed and standardized, so that each lipid
# contributes equally to the distances between samples. The six missing values are
# dropped together with their lipids for the PCA only.

# %%
log2_lipids = np.log2(cleaned)
scaled = an.normalize_data(
    log2_lipids.dropna(axis=1), method="zscore", normalize="features"
)
pca_result, pca_annotation = decomposition.run_pca(
    scaled.join(group), group="group", annotation_cols=["sample"], drop_cols=[]
)
print(f"Explained variance of PC1 and PC2: {pca_result[2][:2].round(3)}")

# %% tags=["hide-input"]
fig = vuecore.interactive.get_embedding_plot(
    pca_result[0],
    annotation=pca_annotation,
    title="PCA of the Arabidopsis seedling lipids",
    colors=colors,
    width=790,
    height=600,
)
fig.update_traces(marker_size=8, selector={"showlegend": False})
fig.show()

# %% [markdown]
# The three groups separate from each other, `Sd1` to `Sd3` along a diagonal. The QC
# samples lie close together, but far away from all study samples on the first
# principal component, instead of in the middle as expected for a pool of all samples.
# The sample medians show why: every lipid is about four times (two log2 units) lower in
# the QCs than in the study samples. The QCs differ in their overall concentration, and
# PC1 mainly captures this offset.

# %%
log2_lipids.median(axis=1).groupby(group).describe()

# %% [markdown]
# To compare the lipid profiles independent of the overall concentration, subtract the
# median of each sample from its log2 values (`method="median_zero"`) and repeat the
# PCA. Now the QCs lie between the study groups. Normalizing the samples also removes
# differences in the total lipid amount between the groups, which can be biological:
# the group medians above decrease from `Sd1` to `Sd3`. The differential analysis below
# therefore uses the values as reported, without this normalization.

# %%
median_normalized = an.normalize_data(
    log2_lipids, method="median_zero", normalize="samples"
)
scaled = an.normalize_data(
    median_normalized.dropna(axis=1), method="zscore", normalize="features"
)
pca_result_norm, pca_annotation_norm = decomposition.run_pca(
    scaled.join(group), group="group", annotation_cols=["sample"], drop_cols=[]
)
print(f"Explained variance of PC1 and PC2: {pca_result_norm[2][:2].round(3)}")

# %% tags=["hide-input"]
fig = vuecore.interactive.get_embedding_plot(
    pca_result_norm[0],
    annotation=pca_annotation_norm,
    title="PCA of the median normalized Arabidopsis seedling lipids",
    colors=colors,
    width=790,
    height=600,
)
fig.update_traces(marker_size=8, selector={"showlegend": False})
fig.show()

# %% [markdown]
# ## Differential analysis
# A one-way ANOVA per lipid tests whether any of the three groups differs. Pairwise
# posthoc t-tests show which groups differ, and in which direction. As the data is log2
# transformed, `log2FC` is the difference of the group means (`group1` versus
# `group2`). P-values are FDR corrected (Benjamini-Hochberg).

# %%
anova = ad.run_anova(
    log2_lipids.loc[samples].join(group),
    group="group",
    drop_cols=[],
    alpha=alpha,
)
omnibus = anova.drop_duplicates("identifier")
print(f"Significant in omnibus ANOVA: {omnibus['rejected'].sum()} of {len(omnibus)}")
anova.groupby("posthoc comparison")["posthoc rejected"].sum().to_frame()

# %% [markdown]
# Most lipids differ between the groups, the largest number between `Sd1` and `Sd3`.
# The volcano plot of this comparison shows the posthoc adjusted p-values. Hover over a
# point to see the lipid.

# %%
comparison = "Sd1~Sd3"
fig = vuecore.interactive.get_differential_regulation_plot(
    data=anova,
    comparison=comparison,
    title=f"Posthoc volcano plot {comparison}",
    width=790,
    height=600,
)
fig.show()

# %% [markdown]
# The fold changes per lipid class show whether a class shifts as a whole. Positive
# values are higher in `Sd1`.

# %% tags=["hide-input"]
sd1_vs_sd3 = anova.query("group1 == 'Sd1' and group2 == 'Sd3'").join(
    lipid_class, on="identifier"
)
class_order = sd1_vs_sd3.groupby("class")["log2FC"].median().sort_values().index
fig, ax = plt.subplots(figsize=(9, 3.5))
ax.boxplot(
    [sd1_vs_sd3.loc[sd1_vs_sd3["class"] == c, "log2FC"] for c in class_order],
    tick_labels=class_order,
)
ax.axhline(0, color="grey", lw=0.8)
ax.set(ylabel="log2FC (Sd1 / Sd3)", title="Fold change per lipid class")
ax.tick_params(axis="x", rotation=45)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Lipid class enrichment
# Is a lipid class over-represented among the lipids that are higher in `Sd1` (or in
# `Sd3`), compared to all measured lipids? `run_up_down_regulation_enrichment` tests
# this with a one-sided Fisher's exact test per class and direction. A lipid counts as
# regulated if its posthoc adjusted p-value is below `alpha` and its absolute log2 fold
# change is at least `lfc_cutoff`. The lipid classes serve as annotation, so the
# background is the set of measured lipids, not all known lipids.

# %%
annotation = pd.DataFrame(
    {
        "identifier": lipid_class.index,
        "annotation": lipid_class.values,
        "source": "lipid class",
    }
)
enrichment = ae.run_up_down_regulation_enrichment(
    sd1_vs_sd3.drop(columns="class"),
    annotation,
    pval_col="posthoc pvalue adj",
    correction_alpha=alpha,
    lfc_cutoff=lfc_cutoff,
)
enrichment.drop(columns="identifiers").sort_values("padj").head(8)

# %% [markdown]
# Far more lipids are higher in `Sd1` (`foreground_pop` of "upregulated in Sd1") than in
# `Sd3`. This matches the overall level difference between the groups seen in the
# sample medians: in `Sd1` most lipids are about two-fold higher. The enrichment
# therefore asks which classes are increased beyond this shift.
#
# Triacylglycerols (`TG`) are over-represented among the lipids that are higher in
# `Sd1`; no other class is significant after FDR correction. Cardiolipins (`CL`) and
# ceramides (`Cer-AP`) have high odds ratios but too few lipids to reach significance.
# TGs are the storage lipids of seeds, which seedlings break down as they grow. Check
# the study description for what distinguishes the groups before interpreting this
# further.

# %% tags=["hide-input"]
fig = vuecore.interactive.get_enrichment_plot(
    enrichment,
    title="Lipid classes enriched among regulated lipids (Sd1~Sd3)",
    width=790,
    height=500,
)
fig.show()
