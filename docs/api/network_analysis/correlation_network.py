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
# Build a protein co-abundance network from the [PXD010372 ovarian cancer
# proteome](../../example_data/ovarian_cancer.ipynb) and use
# [`acore.network_analysis`](acore.network_analysis) to find communities.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd

import acore.correlation_analysis
import acore.network_analysis

# %%
# %pip install "acore[all]" matplotlib

# %% [markdown]
# ## Load protein abundances
#
# The log2 abundance table has patients as rows and protein groups as columns. Take a
# reproducible sample of 100 protein groups with complete, varying abundances to keep the
# graph readable.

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
# [`run_correlation`](acore.correlation_analysis.run_correlation) calculates Pearson
# correlations and returns an edge list in which `weight` is the signed correlation
# coefficient. Remove self-correlations and keep pairs with $|r| \geq 0.65$.
#
# Store the signed coefficient as `pearson_r` and use its magnitude as the nonnegative
# graph weight for community detection. The graph contains the protein groups with at
# least one retained edge.

# %%
cutoff = 0.65
correlations = acore.correlation_analysis.run_correlation(proteins, method="pearson")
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
# Both functions return a mapping from protein group to community ID. Compare the
# weighted Louvain and greedy modularity results. Community IDs are local to each
# algorithm.

# %%
louvain = acore.network_analysis.get_louvain_partitions(
    graph, weight="weight", random_state=42
)
greedy = acore.network_analysis.get_network_communities(
    graph, {"communities_algorithm": "greedy_modularity", "values": "weight"}
)
communities = pd.DataFrame({"Louvain": louvain, "Greedy modularity": greedy})
communities.index.name = "Protein group"
communities.sort_index().head()

# %% [markdown]
# ## Compare the partitions
#
# Community IDs are arbitrary, so compare the groupings instead. The adjusted Rand index
# (ARI) is 1 for identical partitions. To find individual disagreements, pair each
# Louvain community with the greedy modularity community it overlaps most (one-to-one)
# and flag proteins that fall outside that pairing.

# %%
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

overlap = pd.crosstab(communities["Louvain"], communities["Greedy modularity"])
print(
    f"ARI: {adjusted_rand_score(communities['Louvain'], communities['Greedy modularity']):.2f}"
)
overlap

# %%
rows, cols = linear_sum_assignment(-overlap.to_numpy())
pairing = dict(zip(overlap.index[rows], overlap.columns[cols]))
communities["Matched greedy"] = communities["Louvain"].map(pairing)
communities["Disagree"] = (
    communities["Matched greedy"] != communities["Greedy modularity"]
)
disagree = communities.loc[communities["Disagree"]].copy()
disagree["Edges"] = [graph.degree(node) for node in disagree.index]
disagree.sort_index()[["Louvain", "Greedy modularity", "Edges"]]

# %% [markdown]
# The disagreements are boundary proteins with few edges, which sit between two clusters
# and can go either way.

# %% [markdown]
# ## Plot the network
#
# Node colors show Louvain communities. Gray edges show positive correlations, and dashed
# orange edges show negative correlations. Black outlines and labels mark proteins that
# the two algorithms assign differently.

# %%
positions = nx.spring_layout(graph, seed=42, weight="weight")
positive_edges = [(u, v) for u, v, r in graph.edges(data="pearson_r") if r > 0]
negative_edges = [(u, v) for u, v, r in graph.edges(data="pearson_r") if r < 0]

fig, ax = plt.subplots(figsize=(8, 6))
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
nx.draw_networkx_nodes(
    graph,
    positions,
    nodelist=list(disagree.index),
    node_color="none",
    edgecolors="black",
    linewidths=1.8,
    node_size=140,
    ax=ax,
)
offsets = [(-60, 45), (50, 55), (-70, -45), (65, -50), (0, 70)]
for (node, row), offset in zip(disagree.sort_index().iterrows(), offsets):
    ax.annotate(
        f"{node}\nLouvain {row['Louvain']} / greedy {row['Greedy modularity']}",
        xy=positions[node],
        xytext=offset,
        textcoords="offset points",
        ha="center",
        fontsize=7,
        arrowprops={"arrowstyle": "-", "color": "black", "lw": 0.8},
        bbox={"facecolor": "white", "edgecolor": "black", "pad": 2, "lw": 0.5},
    )
ax.set_axis_off()
fig.tight_layout()
plt.show()
