# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: -all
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
# # Network analysis
#
# Build a protein co-abundance network from the
# [PXD010372 ovarian cancer proteome](../../example_data/ovarian_cancer.ipynb)
# and use [`acore.network_analysis`](acore.network_analysis) to find communities.
#
# From the repository root, install the package with its optional network
# dependencies and Matplotlib using `pip install -e ".[all]" matplotlib`.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

from acore.correlation_analysis import run_correlation
from acore.network_analysis import get_louvain_partitions, get_network_communities

# %%
# %pip install acore

# %% [markdown]
# ## Load protein abundances
#
# The log2 abundance table has patients as rows and protein groups as columns.
# Take a reproducible sample of 100 protein groups with complete, varying
# abundances to keep the graph readable.

# %%
data_file = "example_data/PXD010372/processed/omics.csv"
data_path = Path(data_file)
if not data_path.is_file():
    data_path = Path("../../..") / data_file

base_url = "https://raw.githubusercontent.com/Multiomics-Analytics-Group/acore/main"
omics = pd.read_csv(
    data_path if data_path.is_file() else f"{base_url}/{data_file}", index_col=0
)
complete = omics.dropna(axis=1)
proteins = complete.loc[:, complete.nunique() > 1].sample(
    n=100, axis=1, random_state=42
)
print(f"{proteins.shape[0]} patients, {proteins.shape[1]} protein groups")

# %% [markdown]
# ## Build a correlation network
#
# [`run_correlation`](acore.correlation_analysis.run_correlation) calculates
# Pearson correlations and returns an edge list in which `weight` is the signed
# correlation coefficient. Remove self-correlations and keep pairs with
# $|r| \geq 0.65$.
#
# Store the signed coefficient as `pearson_r` and use its magnitude as the
# nonnegative graph weight for community detection. The graph contains the protein
# groups with at least one retained edge.

# %%
cutoff = 0.65
correlations = run_correlation(proteins, method="pearson")
keep = (correlations["node1"] != correlations["node2"]) & (
    correlations["weight"].abs() >= cutoff
)
edges = correlations.loc[keep, ["node1", "node2", "weight"]].rename(
    columns={"weight": "pearson_r"}
)
edges["weight"] = edges["pearson_r"].abs()
graph = nx.from_pandas_edgelist(
    edges, source="node1", target="node2", edge_attr=["pearson_r", "weight"]
)
print(f"{graph.number_of_nodes()} protein groups, {graph.number_of_edges()} edges")
edges.sort_values("weight", ascending=False).head()

# %% [markdown]
# ## Detect communities
#
# Both functions return a mapping from protein group to community ID.
# Compare the weighted Louvain and greedy modularity results. Community IDs
# are local to each algorithm.

# %%
louvain = get_louvain_partitions(graph, weight="weight", random_state=42)
greedy = get_network_communities(
    graph, {"communities_algorithm": "greedy_modularity", "values": "weight"}
)
communities = pd.DataFrame({"Louvain": louvain, "Greedy modularity": greedy})
communities.index.name = "Protein group"
communities.sort_index().head()

# %% [markdown]
# ## Plot the network
#
# Node colors show Louvain communities. Gray edges show positive correlations,
# and dashed orange edges show negative correlations.

# %%
positions = nx.spring_layout(graph, seed=42, weight="weight")
positive_edges = [(u, v) for u, v, r in graph.edges(data="pearson_r") if r > 0]
negative_edges = [(u, v) for u, v, r in graph.edges(data="pearson_r") if r < 0]

fig, ax = plt.subplots(figsize=(7, 5))
nx.draw_networkx_edges(
    graph, positions, edgelist=positive_edges, edge_color="#667085", ax=ax
)
nx.draw_networkx_edges(
    graph,
    positions,
    edgelist=negative_edges,
    edge_color="#C25712",
    style="dashed",
    ax=ax,
)
nx.draw_networkx_nodes(
    graph,
    positions,
    node_color=[louvain[node] for node in graph],
    cmap=plt.get_cmap("tab10"),
    node_size=85,
    ax=ax,
)
ax.set_axis_off()
fig.tight_layout()
plt.show()
