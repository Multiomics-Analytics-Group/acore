# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: tags,title,-all
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.3
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Similarity Network Fusion
#
# Similarity Network Fusion (SNF,
# [Wang _et al._, Nat Methods 2014](https://www.nature.com/articles/nmeth.2810))
# integrates several omics layers measured on the same samples. Instead of combining
# features, it builds a sample x sample similarity network for each layer, fuses the
# networks, and clusters the samples on the fused network.
#
# We integrate the serum proteome and metabolome of 45 sepsis patients
# ([PXD075261 / MTBLS14016](../../example_data/PXD075261_MTBLS14016.md)) with
# [`acore.network_analysis`](acore.network_analysis). The patients belong to three
# groups: culture-negative sepsis (`Con`) and sepsis with carbapenem-susceptible
# (`CSKP`) or carbapenem-resistant (`CRKP`) _Klebsiella pneumoniae_.

# %% tags=["hide-output"]
# %pip install "acore[all]" matplotlib

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

import acore.imputation_analysis
import acore.network_analysis

# %% [markdown]
# ## Load the two omics layers
#
# Both matrices have features in rows and samples in columns, including pooled quality
# control (QC) samples. Keep the patients present in the metadata and in both layers.

# %% tags=["hide-input"]
data_dir = "example_data/PXD075261_MTBLS14016"
local_dir = next(
    (
        p / data_dir
        for p in [Path.cwd(), *Path.cwd().parents]
        if (p / data_dir).is_dir()
    ),
    None,
)
base_url = "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/main"
base = local_dir or f"{base_url}/{data_dir}"

proteins_raw = pd.read_csv(f"{base}/protein_groups_matrix.tsv", sep="\t")
metabolites_raw = pd.read_csv(f"{base}/metabolite_matrix.tsv", sep="\t")
metadata = pd.read_csv(f"{base}/sample_metadata.tsv", sep="\t", index_col="sample_id")

samples = [
    s
    for s in metadata.index
    if s in proteins_raw.columns and s in metabolites_raw.columns
]
groups = metadata.loc[samples, "group"]
print(f"{len(samples)} patients in both layers")
groups.value_counts()

# %% [markdown]
# ## Prepare each layer
#
# Apply the same steps to both layers: log2-transform the intensities, keep features
# measured in at least 65 % of the patients, and replace the remaining missing values
# with half of the feature's minimum using
# `acore.imputation_analysis.imputation_half_minimum` (assuming that missing values are
# mostly below the detection limit coming from mass spectrometry instruments, see tip).
# The result is a samples x features table per layer.
#
# ```{tip}
# The imputation changes the clusters. Try `median_impute` or another strategy from
# `acore.imputation_analysis` in `prepare_layer` and compare the clusters and the ARI
# introduced below. Spoiler: Here the median separates infected from culture-negative
# patients worse than half the minimum (ARI 0.15 vs 0.42 with two clusters).
# ```
#
# SNF z-scores each feature before computing distances. Proteins and metabolites are
# measured in entirely different units on different instruments. Z-scoring make these
# comparable: it centers every single feature's average at exactly 0 and scales its
# variation to a standard range of 1. This prevents the dynamic range of one instrument
# from drowning out the other, ensuring that a 2-fold change in a metabolite is treated
# with the same mathematical respect as a 2-fold change in a protein. The two layers
# therefore do not need to be on the same scale initally.


# %% tags=["hide-input"]
def prepare_layer(wide: pd.DataFrame, feature_col: str) -> pd.DataFrame:
    """Return a log2, filtered and imputed samples x features table."""
    layer = np.log2(wide.set_index(feature_col)[samples].T)
    layer = layer.loc[:, layer.isna().mean() <= 0.35]
    return acore.imputation_analysis.imputation_half_minimum(layer)


layers = {
    "proteomics": prepare_layer(proteins_raw, "protein_group"),
    "metabolomics": prepare_layer(metabolites_raw, "metabolite"),
}
pd.DataFrame(
    {name: layer.shape for name, layer in layers.items()}, index=["samples", "features"]
)

# %% [markdown]
# ## Run SNF
#
# [`run_snf`](acore.network_analysis.snfpy.run_snf) is the main entry point. It takes one
# DataFrame per layer and aligns samples on an identifier column or on the existing index
# (keeping the samples present in every layer, in the order of the first one). It then
# builds a similarity network per layer, fuses the networks, clusters the patients and
# ranks every feature. Use `drop_cols` if a layer includes metadata columns that should
# be excluded from the similarity calculation.
#
# Two parameters control the networks: `k_affinity`, the number of nearest neighbours
# used to scale similarities (well below the number of samples), and `mu_affinity`, the
# width of the similarity kernel (typically 0.3-0.8). With 45 patients we use
# `k_affinity=15`.
#
# Without `num_clusters`, the number of clusters is selected automatically with the
# eigengap heuristic (recommended as a first look). The result is an
# [`SNFResult`](acore.types.network_analysis.SNFResult) named tuple with the validated
# outputs `feature_scores`, `fused_network`, `clusters` and `silhouette` (it can also be
# unpacked like a tuple). The fused network is a DataFrame labelled with the sample
# identifiers and the clusters start at 1.

# %%
K, MU = 15, 0.5

result_auto = acore.network_analysis.run_snf(
    layers, k_affinity=K, mu_affinity=MU, random_state=42
)
print(f"Estimated number of clusters: {result_auto.clusters['cluster'].nunique()}")
print(f"Silhouette score: {result_auto.silhouette:.3f}")
result_auto.fused_network.iloc[:5, :5]

# %% [markdown]
# Compare the clusters with the patient groups. Adjusted Rand index (ARI)
# and normalized mutual information (NMI) are 0 for no agreement beyond chance and 1 for
# identical partitions. Compare the unsupervised clusters with the patient clinical
# groups. For this purpose, we use Adjusted Rand index (ARI) and normalized mutual
# information (NMI), where 0 means no agreement beyond chance and 1 identical partitions.

# %%
print("Results with automatic number of clusters")
clusters = result_auto.clusters["cluster"].loc[samples]
print(f"ARI: {adjusted_rand_score(groups, clusters):.3f}")
print(f"NMI: {normalized_mutual_info_score(groups, clusters):.3f}")
pd.crosstab(groups, clusters).loc[["Con", "CSKP", "CRKP"]]

# %% [markdown]
# Plot the fused network with the patients ordered by group. A bright block on the
# diagonal means patients within a group are similar to each other. The diagonal
# (self-similarity) is hidden because it is much larger than the rest.
#
# The similarities have no fixed 0-1 scale. The fused network is row-normalized, so its
# off-diagonal values are small (about 1 / number of samples) and its diagonal is around
# 0.5. Only the relative differences within a matrix are meaningful, which is why the
# colour scale is clipped to the 5th-98th percentile.

# %% tags=["hide-input"]
order = np.argsort(groups.map({"Con": 0, "CSKP": 1, "CRKP": 2}).values, kind="stable")
boundaries = np.cumsum(groups.iloc[order].value_counts(sort=False).values)[:-1]


def plot_network(ax, matrix, title):
    """Heatmap of a samples x samples network, patients ordered by group."""
    ordered = np.asarray(matrix)[np.ix_(order, order)].copy()
    np.fill_diagonal(ordered, np.nan)
    image = ax.imshow(
        ordered,
        cmap="magma",
        vmin=np.nanpercentile(ordered, 5),
        vmax=np.nanpercentile(ordered, 98),
    )
    for b in boundaries:
        ax.axhline(b - 0.5, color="white", lw=1)
        ax.axvline(b - 0.5, color="white", lw=1)
    ticks = (np.r_[0, boundaries] + np.r_[boundaries, len(order)]) / 2 - 0.5
    ax.set_xticks(ticks, ["Con", "CSKP", "CRKP"])
    ax.set_yticks(ticks, ["Con", "CSKP", "CRKP"])
    ax.set_title(title)
    ax.figure.colorbar(image, ax=ax, fraction=0.046)


fig, ax = plt.subplots(figsize=(5, 4))
plot_network(ax, result_auto.fused_network.loc[samples, samples], "Fused")
fig.tight_layout()

# %% [markdown]
# ## Fix the number of clusters
#
# Set `num_clusters=2` to compare the clusters with infected and culture-negative
# patients.

# %%
layers_not_indexed = {
    name: layer.rename_axis("sample").reset_index() for name, layer in layers.items()
}
result = acore.network_analysis.run_snf(
    layers_not_indexed,
    index="sample",
    num_clusters=2,
    k_affinity=K,
    mu_affinity=MU,
    random_state=42,
)
print(f"Silhouette score: {result.silhouette:.3f}")

# %% [markdown]
# Compare the clusters with the patient groups. Adjusted Rand index (ARI) and normalized
# mutual information (NMI) are 0 for no agreement beyond chance and 1 for identical
# partitions.

# %%
clusters = result.clusters["cluster"].loc[samples]
print(f"ARI: {adjusted_rand_score(groups, clusters):.3f}")
print(f"NMI: {normalized_mutual_info_score(groups, clusters):.3f}")
pd.crosstab(groups, clusters).loc[["Con", "CSKP", "CRKP"]]

# %% [markdown]
# Cluster 1 contains 28 of the 30 infected patients (14 `CRKP`, 14 `CSKP`) and a single
# `Con` patient, while cluster 2 contains 14 of the 15 `Con` patients. SNF
# separates infected from culture-negative patients, but not resistant from susceptible
# infections.
#
# The inflammation markers C-reactive protein and procalcitonin are higher in cluster 1,
# so the dominant shared signal of the two layers is how strong the inflammatory response
# is.

# %% tags=["hide-input"]
markers = ["c_reactive_protein", "procalcitonin"]
fig, axes = plt.subplots(1, 2, figsize=(8, 3.5))
for ax, marker in zip(axes, markers):
    values = metadata.loc[samples, marker]
    ax.boxplot(
        [values[clusters == c].dropna() for c in sorted(clusters.unique())],
        tick_labels=sorted(clusters.unique()),
    )
    ax.set(yscale="log", xlabel="SNF cluster", title=marker)
fig.tight_layout()

# %% [markdown]
# ## Which features drive the clusters?
#
# `run_snf` also scores every feature: it clusters the patients on that feature alone and
# computes the normalized mutual information (`MIscore`, 0-1) with the SNF clusters. A
# high score means the feature on its own separates the patients as the fused network
# does. Show the top features per layer, with gene names for the proteins.

# %%
genes = proteins_raw.set_index("protein_group")["genes"]
top_features = result.feature_scores.groupby("dataset").head(5).copy()
top_features["gene"] = top_features.index.map(genes)
top_features

# %% [markdown]
# ## Building blocks
#
# The SNF functions in [`acore.network_analysis.snfpy`](acore.network_analysis.snfpy)
# are ported from [snfpy](https://github.com/rmarkello/snfpy), the reference Python
# implementation, and keep its names and defaults: `make_affinity`, `affinity_matrix`,
# `snf`, `get_n_clusters`, `silhouette_score` and `rank_feature_by_nmi`.
# `get_snf_affinities` and `get_snf_clusters`. Use these functions for finer
# control, e.g. a different number of fusion iterations `t`, or to get the per-layer
# affinity matrices, which `run_snf` does not return.

# %%
affinities = [
    acore.network_analysis.snfpy.make_affinity(layer, metric="euclidean", K=K, mu=MU)
    for layer in layers.values()
]
fused_t10 = acore.network_analysis.snfpy.snf(affinities, K=K, t=10)
print(
    "Best and second best number of clusters:",
    acore.network_analysis.snfpy.get_n_clusters(fused_t10),
)

# %% The per-layer affinities are plain arrays with the patients in the order [markdown]
# of the layer's rows. Their values are Gaussian kernel densities scaled by each sample's
# local neighbourhood, so they depend on the layer and the self-similarity is neither 1
# nor equal across samples, therefore we have different scales for each panel.

# %% tags=["hide-input"]
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, matrix, title in zip(
    axes, [*affinities, fused_t10], ["Proteomics", "Metabolomics", "Fused (t=10)"]
):
    plot_network(ax, matrix, title)
fig.tight_layout()

# %% [markdown]
# How to read this. Each panel is a sample-by-sample matrix, i.e. here a
# patient-by-patient matrix. A bright cell means two patients are similar. Patients are
# ordered Con | CSKP | CRKP, and the white lines split each matrix into nine blocks. The
# three blocks on the diagonal compare patients within a group; the others compare
# patients between groups.
#
# - If a group's diagonal block is brighter than the blocks beside it, patients in that
# group resemble each other more than they resemble the other groups.
# - If two groups' blocks merge into one bright square, the data do not tell those groups
# apart.
