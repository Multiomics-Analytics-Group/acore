# %% [markdown]
# # Decomposition
#
# Using a metabolomics dataset ([MTBLS13411](../../example_data/MTBLS13411.md)) as an
# example, we show how to use the decomposition methods
# for the four groups present in the data. The groups are derived based on the sample
# names. The examples pass them both as a column and as a separate sample-indexed Series.
#
# - Principal Component Analysis (PCA)
# - Uniform Manifold Approximation and Projection (UMAP)
# - t-Distributed Stochastic Neighbor Embedding (t-SNE)
#
# The focus of acore is not plotting, but getting the data in the right format for
# plotting. Nonetheless, we show some examples of how to plot the results. VueCore
# offers more examples.

# %%
# %pip install acore

# %%
from pathlib import Path
from pprint import pprint

import matplotlib.pyplot as plt
import pandas as pd

import acore.exploratory_analysis as ea
from acore.types.exploratory_analysis import (
    AnnotationResult,
    ThreeComponentSchema,
    ThreeLoadingsSchema,
    TwoComponentSchema,
    TwoLoadingsSchema,
    TwoVariance,
    VarianceRatio,
)

# %% [markdown]
# Utility function for plotting


# %%
# replace with vuecore plot
def make_plot(embeddings, annotation: AnnotationResult):
    """Utility function for static plot of dimensionality reductions."""
    map_names = annotation.model_dump(exclude_none=True)
    fig, ax = plt.subplots()
    for i, (group, group_df) in enumerate(embeddings.groupby("group")):
        ax = group_df.rename(columns=map_names).plot.scatter(
            x=annotation.x,
            y=annotation.y,
            label=group,
            c=f"C{i}",
            ax=ax,
        )
    return fig, ax


# %% [markdown]
# ## Load metabolomics example data

# %% [markdown]
# Inside a clone of the acore repository the data is read from the repository (faster,
# works offline), otherwise (e.g. on Google Colab) it is downloaded from GitHub.

# %%
local_dir = "example_data/MTBLS13411"  # searched from the working directory upwards
github_url = (
    "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/"
    "refs/heads/main/example_data/MTBLS13411"
)
local_paths = [
    parent / local_dir
    for parent in (Path.cwd(), *Path.cwd().parents)
    if (parent / local_dir).is_dir()
]
base_path = local_paths[0] if local_paths else github_url
print(f"Loading data from: {base_path}")
data = pd.read_csv(f"{base_path}/MTBLS13411_processed_data.csv", index_col=0)
# specific to this data, we shorten some column names for better readability
data.columns = data.columns.str.split("(").str[-1].str.replace(")", "")
data

# %% [markdown]
# Build a Series of group labels indexed by sample ID. A column from a separate
# metadata table with the same sample index works the same way.

# %%
groups = pd.Series(data.index.str.split("-").str[0], index=data.index, name="group")
groups.value_counts()

# %% [markdown]
# ## Principal Component Analysis (PCA)
# Show the first two principal components with the group read from the input table.
# Use `drop_cols` for any other columns that describe samples, such as age or batch.

# %%
results_dfs, annotation = ea.decomposition.run_pca(
    data.assign(group=groups), group="group", components=2
)
pcs, loadings, var_explained = results_dfs

# %% [markdown]
# See how much variance is explained by the first two components and validate that
# they adhere to the expected format:

# %%
pprint(var_explained)
TwoVariance(pd.Series(var_explained, index=["PC1", "PC2"]))

# %% [markdown]
# Show the annotation information for plotting and validate that
# they adhere to the expected format:

# %%
pprint(annotation)
annotation = AnnotationResult(**annotation)
map_names = annotation.model_dump(exclude_none=True)
annotation

# %% [markdown]
# Show what was computed and validate that
# they adhere to the expected format:
# - first two principal components of the samples
# - loadings for the features on the first two components
#
# We rename the columns for better readability.

# %%
TwoComponentSchema(pcs).rename(columns=map_names).head(10)

# %% [markdown]
# The feature communality of the loading is the absolute length of the projection.
# So the features listed first here contribute the most to the two first components,
# therefore driving the PCA separation.

# %%
TwoLoadingsSchema(loadings).rename(columns=map_names).head(10)

# %% [markdown]
# Show the PCA plot of the first two components. VueCore understands the
# annotation information (ToDo)

# %%
# replace wit vuecore plot
fig, ax = make_plot(pcs, annotation=annotation)

# %% [markdown]
# ### More than two components
# With more than two components, the results contain an additional `z` column (and
# `3`, `4`, ... for further components). The annotation then also has a `z` name set.
# The `ThreeComponentSchema` and `ThreeLoadingsSchema` validate these results, and
# `VarianceRatio` checks that the explained variances are fractions between 0 and 1.

# %%
results_dfs_3, annotation_3 = ea.decomposition.run_pca(data, group=groups, components=3)
pcs_3, loadings_3, var_explained_3 = results_dfs_3
VarianceRatio(pd.Series(var_explained_3, index=["PC1", "PC2", "PC3"]))
pprint(annotation_3)
annotation_3 = AnnotationResult(**annotation_3)
map_names = annotation_3.model_dump(exclude_none=True)
annotation_3

# %%
ThreeComponentSchema(pcs_3).rename(columns=map_names).head(10)

# %%
ThreeLoadingsSchema(loadings_3).rename(columns=map_names).head(10)

# %% [markdown]
# ## Uniform Manifold Approximation and Projection (UMAP)
# Visualize UMAP low-dimensional embedding of the data.
# This uses the `umap-learn` package, which is documented with examples at
# [umap-learn.readthedocs.io](https://umap-learn.readthedocs.io).

# %%
result, annotation = ea.decomposition.run_umap(
    data,
    group=groups,
    n_neighbors=10,
    min_dist=0.3,
    metric="cosine",
    dropna=True,
)

# %%
annotation = AnnotationResult(**annotation)
map_names = annotation.model_dump(exclude_none=True)
annotation

# %%
fig, ax = make_plot(result["umap"], annotation=annotation)
TwoComponentSchema(result["umap"]).rename(columns=map_names)

# %% [markdown]
# Make sure to check the parameters and tutorials annotations in the API docs at
# [umap-learn.readthedocs.io](https://umap-learn.readthedocs.io).


# %% [markdown]
# ## t-Distributed Stochastic Neighbor Embedding (t-SNE)
#
# Visualize the t-SNE low-dimensional embedding of the data, using
# [`sklearn.manifold.TSNE`](https://scikit-learn.org/stable/modules/generated/sklearn.manifold.TSNE.html).
# The default `barnes_hut` method can differ slightly between CPU architectures, so we
# use the `exact` method and a `random_state` for reproducible results here.

# %%
result, annotation = ea.decomposition.run_tsne(
    data,
    group=groups,
    perplexity=10,
    method="exact",
    random_state=42,
    dropna=True,
)

# %%
annotation = AnnotationResult(**annotation)
map_names = annotation.model_dump(exclude_none=True)
annotation

# %%
fig, ax = make_plot(result["tsne"], annotation=annotation)
TwoComponentSchema(result["tsne"]).rename(columns=map_names)

# %% [markdown]
# Done.
