from collections.abc import Hashable, MutableMapping
from typing import Any

try:
    import community
    import networkx as nx
except ImportError as e:
    raise ImportError(
        "Error importing network analysis dependencies (community/python-louvain, networkx). "
        "Install them with: pip install 'acore[all]'"
        f"\n\nError: {e}"
    ) from e

from numpy.random import RandomState
from sklearn.cluster import AffinityPropagation

from acore import utils
from acore.network_analysis.snfpy import (
    get_snf_affinities,
    get_snf_clusters,
    run_snf,
)

__all__ = [
    "get_louvain_partitions",
    "get_network_communities",
    "get_snf_affinities",
    "get_snf_clusters",
    "most_central_edge",
    "run_snf",
]


def get_network_communities(
    graph: nx.Graph, args: MutableMapping[str, Any]
) -> dict[Hashable, int]:
    """
    Finds communities in a graph using different methods. For more information on the methods visit:

        - https://networkx.github.io/documentation/latest/reference/algorithms/generated/networkx.algorithms.community.modularity_max.greedy_modularity_communities.html
        - https://networkx.github.io/documentation/networkx-2.0/reference/algorithms/generated/networkx.algorithms.community.asyn_lpa.asyn_lpa_communities.html
        - https://networkx.github.io/documentation/latest/reference/algorithms/generated/networkx.algorithms.community.centrality.girvan_newman.html
        - https://networkx.github.io/documentation/latest/reference/generated/networkx.convert_matrix.to_pandas_adjacency.html

    :param graph: NetworkX graph whose nodes are grouped into communities.
    :param args: Settings, read by key. ``communities_algorithm`` picks the method and
        is one of ``'louvain'``, ``'greedy_modularity'``, ``'asyn_label_propagation'``,
        ``'girvan_newman'`` and ``'affinity_propagation'``; it defaults to
        ``'louvain'`` and is added to ``args`` when absent. ``values`` is the name of
        the edge attribute that holds the edge weight; it is required by every
        algorithm except ``girvan_newman`` and ``affinity_propagation``, which read
        the edge attribute ``width`` instead. ``random_state`` is optional and only
        used by Louvain.
    :return: Dictionary mapping each node to the number of the community it belongs
        to (from 0 to the number of communities minus one).
    """
    if "communities_algorithm" not in args:
        args["communities_algorithm"] = "louvain"

    if args["communities_algorithm"] == "louvain":
        communities = get_louvain_partitions(
            graph, args["values"], random_state=args.get("random_state")
        )
    elif args["communities_algorithm"] == "greedy_modularity":
        gcommunities = nx.algorithms.community.greedy_modularity_communities(
            graph, weight=args["values"]
        )
        communities = utils.generator_to_dict(gcommunities)
    elif args["communities_algorithm"] == "asyn_label_propagation":
        gcommunities = nx.algorithms.community.label_propagation.asyn_lpa_communities(
            graph, args["values"]
        )
        communities = utils.generator_to_dict(gcommunities)
    elif args["communities_algorithm"] == "girvan_newman":
        gcommunities = nx.algorithms.community.girvan_newman(
            graph, most_valuable_edge=most_central_edge
        )
        communities = utils.generator_to_dict(gcommunities)
    elif args["communities_algorithm"] == "affinity_propagation":
        adjacency = nx.to_pandas_adjacency(graph, weight="width")
        nodes = list(adjacency.columns)
        communities = AffinityPropagation().fit(adjacency.values).labels_
        communities = {nodes[i]: communities[i] for i in range(len(communities))}

    return communities


def most_central_edge(G: nx.Graph) -> Hashable:
    """
    Compute the eigenvector centrality for the graph G, and finds the highest value.

    This is the ``most_valuable_edge`` callable that ``girvan_newman`` takes in
    :func:`get_network_communities`. It ranks nodes, using the edge attribute ``width``
    as weight, and returns the node with the highest centrality, not the centrality value.

    :param G: NetworkX graph whose edges have a ``width`` attribute.
    :return: The node with the highest eigenvector centrality.
    """
    centrality = nx.eigenvector_centrality_numpy(G, weight="width")

    return max(centrality, key=centrality.get)


def get_louvain_partitions(
    G: nx.Graph,
    weight: str | None,
    *,
    random_state: int | RandomState | None = None,
) -> dict[Hashable, int]:
    """
    Computes the partition of the graph nodes which maximises the modularity (or try..)
    using the Louvain heuristices. For more information visit
    https://python-louvain.readthedocs.io/en/latest/api.html.

    :param G: Undirected NetworkX graph.
    :param weight: Edge attribute to use as weight. Use ``None`` for unit weights.
    :param random_state: Integer seed or NumPy RandomState for Louvain.
    :return: The partition, with communities numbered from 0 to number of communities.
    :rtype: dict
    """
    partition = community.best_partition(G, weight=weight, random_state=random_state)

    return partition
