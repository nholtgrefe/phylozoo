"""
Internal utilities for semi-directed and mixed network operations.

This module provides internal helper functions for network transformations,
including edge attribute merging, degree-2 node suppression, and the rooting
context that lets repeated subnetwork extractions share one rooted view.
"""

from collections import deque
from typing import TYPE_CHECKING, Any

import networkx as nx

from ...primitives.m_multigraph.transformations import (
    suppress_degree2_node as mm_suppress_degree2_node,
)
from phylozoo.utils.exceptions import PhyloZooValueError
from phylozoo.utils.validation import no_validation

if TYPE_CHECKING:
    from ...primitives.m_multigraph.base import MixedMultiGraph
    from .sd_phynetwork import SemiDirectedPhyNetwork


def _root_is_lsa(oriented_graph: Any, root: Any) -> bool:
    """
    Check whether ``root`` is the lowest stable ancestor of an orientation's leaves.

    The LSA is the lowest node lying on every root-to-leaf path, which is exactly the
    leaves' lowest common ancestor in the dominator tree. Deciding it here avoids
    building a :class:`DirectedPhyNetwork` purely to ask the same question.

    Parameters
    ----------
    oriented_graph : DirectedMultiGraph
        A graph whose edges are all oriented away from ``root``.
    root : Any
        The node the graph was oriented away from.

    Returns
    -------
    bool
        True if ``root`` is the LSA of the graph's leaves.

    Examples
    --------
    >>> from phylozoo.core.primitives.d_multigraph.base import DirectedMultiGraph
    >>> G = DirectedMultiGraph()
    >>> _ = G.add_edge(1, 2)
    >>> _ = G.add_edge(1, 3)
    >>> _root_is_lsa(G, 1)
    True
    >>> H = DirectedMultiGraph()
    >>> _ = H.add_edge(1, 2)
    >>> _ = H.add_edge(2, 3)
    >>> _ = H.add_edge(2, 4)
    >>> _root_is_lsa(H, 1)  # node 2 is the LSA, not the root
    False
    """
    dag = oriented_graph._graph
    leaves = [node for node in dag.nodes() if dag.out_degree(node) == 0]
    if not leaves:
        return False
    if len(leaves) == 1:
        # A single leaf's LSA is its parent, so the root qualifies only for the
        # degenerate one-edge case.
        return bool(list(dag.predecessors(leaves[0])) == [root])

    idom = nx.immediate_dominators(dag, root)
    depth: dict[Any, int] = {root: 0}
    for node in nx.topological_sort(dag):
        if node != root:
            parent = idom.get(node)
            if parent is None:
                continue  # unreachable from the root
            depth[node] = depth[parent] + 1

    current = leaves[0]
    if current not in depth:
        return False
    for other in leaves[1:]:
        if other not in depth:
            return False
        first, second = current, other
        while depth[first] > depth[second]:
            first = idom[first]
        while depth[second] > depth[first]:
            second = idom[second]
        while first != second:
            first, second = idom[first], idom[second]
        current = first
    return bool(current == root)


class _RootingContext:
    """
    A rooted view of a semi-directed network, reused across ``subnetwork`` calls.

    The vertices lying on up-down paths between a set of leaves are exactly the
    vertices lying on paths from those leaves' lowest stable ancestor down to them,
    in any valid rooting. Deriving them that way costs one traversal per leaf,
    whereas enumerating the up-down paths themselves is exponential in the number
    of reticulations.

    The rooting, its dominator tree and the per-leaf ancestor sets are computed
    once and cached, so callers that take many subnetworks of the same network
    (e.g. :func:`k_taxon_subnetworks`) pay for them only once.
    """

    __slots__ = ("rooted", "dag", "idom", "depth", "_ancestors")

    def __init__(self, network: "SemiDirectedPhyNetwork") -> None:
        # Imported here rather than at module scope: derivations imports this module.
        from .derivations import to_d_network

        with no_validation():
            self.rooted = to_d_network(network)
        self.dag = self.rooted._graph._graph
        root = self.rooted.root_node
        self.idom: dict[Any, Any] = nx.immediate_dominators(self.dag, root)
        self.depth: dict[Any, int] = {root: 0}
        for node in nx.topological_sort(self.dag):
            if node != root:
                self.depth[node] = self.depth[self.idom[node]] + 1
        self._ancestors: dict[Any, set[Any]] = {}

    def _ancestors_of(self, node: Any) -> set[Any]:
        cached = self._ancestors.get(node)
        if cached is None:
            cached = nx.ancestors(self.dag, node) | {node}
            self._ancestors[node] = cached
        return cached

    def _lsa(self, nodes: list[Any]) -> Any:
        """Lowest stable ancestor of ``nodes``: their LCA in the dominator tree."""
        current = nodes[0]
        for other in nodes[1:]:
            first, second = current, other
            while self.depth[first] > self.depth[second]:
                first = self.idom[first]
            while self.depth[second] > self.depth[first]:
                second = self.idom[second]
            while first != second:
                first, second = self.idom[first], self.idom[second]
            current = first
        return current

    def node_set(self, leaf_nodes: list[Any]) -> set[Any]:
        """Vertices on up-down paths between ``leaf_nodes``."""
        closure: set[Any] = set()
        for leaf in leaf_nodes:
            closure |= self._ancestors_of(leaf)
        lsa = self._lsa(leaf_nodes)
        at_or_below_lsa = nx.descendants(self.dag, lsa) | {lsa}
        return closure & at_or_below_lsa


def _merge_attrs_for_degree2_suppression_mixed(
    edge1_data: dict[str, Any],
    edge2_data: dict[str, Any],
) -> dict[str, Any]:
    """
    Merge edge attributes for suppressing a degree-2 node in a mixed network.

    Special handling:

    - branch_length: If both edges have branch_length, sum them. Otherwise, use the one that has it.
    - gamma: If edge2 has gamma, use it. Otherwise, don't include gamma.
    - All other attributes (bootstrap, etc.) are removed.

    Parameters
    ----------
    edge1_data : dict[str, Any]
        Attributes of the first edge.
    edge2_data : dict[str, Any]
        Attributes of the second edge.

    Returns
    -------
    dict[str, Any]
        Merged attributes containing branch_length (if present) and gamma (if edge2 has it).
        All other attributes are removed.

    Notes
    -----
    This is an internal helper function for suppressing degree-2 nodes in mixed networks.
    """
    merged: dict[str, Any] = {}

    # Handle branch_length: sum if both present, otherwise use the one that has it
    bl1 = edge1_data.get("branch_length") if edge1_data else None
    bl2 = edge2_data.get("branch_length") if edge2_data else None

    if bl1 is not None and bl2 is not None:
        merged["branch_length"] = bl1 + bl2
    elif bl1 is not None:
        merged["branch_length"] = bl1
    elif bl2 is not None:
        merged["branch_length"] = bl2

    # Handle gamma: use edge2's gamma if present
    gamma2 = edge2_data.get("gamma") if edge2_data else None
    if gamma2 is not None:
        merged["gamma"] = gamma2

    # All other attributes (bootstrap, etc.) are removed
    return merged


def _suppress_deg2_nodes(
    graph: "MixedMultiGraph",
    exclude_nodes: set[Any] | None = None,
) -> None:
    """
    Suppress all degree-2 nodes in a mixed multigraph.

    This function is intended for SemiDirectedPhyNetwork and MixedPhyNetwork operations.
    It iteratively suppresses all nodes with degree 2 (where outdegree != 2 and indegree != 2).
    For mixed graphs, a degree-2 node can have various edge configurations (directed in/out,
    undirected, or combinations). Suppression continues until no more degree-2 nodes remain,
    as suppression may create new degree-2 nodes.

    Edge attributes are properly merged using `_merge_attrs_for_degree2_suppression_mixed`,
    which handles branch_length (summed) and gamma (from edge2) correctly.

    Parameters
    ----------
    graph : MixedMultiGraph
        The mixed multigraph to modify. **This function modifies the graph in place.**
    exclude_nodes : set[Any] | None, optional
        Set of nodes to exclude from suppression. If None, no nodes are excluded.
        Default is None.

    Notes
    -----

    - The function modifies the graph in place.
    - Suppression may create parallel edges.
    - Nodes in `exclude_nodes` are never suppressed, even if they are degree-2.
    - The function handles the iterative nature of suppression (new degree-2 nodes may
      be created as others are suppressed).
    - For mixed graphs, degree-2 nodes can have various edge type combinations:
      directed_in + directed_out, directed_in + undirected, undirected + directed_out,
      or undirected + undirected.
    """
    if exclude_nodes is None:
        exclude_nodes = set()

    # Iteratively suppress degree-2 nodes until no more remain
    while True:
        # Find all degree-2 nodes that can be suppressed
        # Only consider nodes where outdegree != 2 and indegree != 2
        # (to avoid ambiguous suppression directions)
        degrees = graph.all_degrees()
        degree2_nodes = [
            node
            for node, (undirected, incoming, outgoing) in degrees.items()
            if node not in exclude_nodes
            and undirected + incoming + outgoing == 2
            and outgoing != 2
            and incoming != 2
        ]

        if not degree2_nodes:
            break

        # Track which nodes are still present. Only suppression removes nodes, so this
        # set stays in sync, and it keeps the membership test O(1).
        present_nodes = set(graph.nodes())

        # Process each degree-2 node
        for node in degree2_nodes:
            # Defensive check: node may have been removed by previous suppression
            if node not in present_nodes:
                continue

            # Re-check degrees: earlier suppressions in this round may have changed them
            # (e.g. turned the node into one with two outgoing directed edges).
            if (
                graph.degree(node) != 2
                or graph.outdegree(node) == 2
                or graph.indegree(node) == 2
            ):
                continue

            # Collect incident edges
            undirected_edges = list(graph.incident_undirected_edges(node, keys=True, data=True))
            directed_in = list(graph.incident_parent_edges(node, keys=True, data=True))
            directed_out = list(graph.incident_child_edges(node, keys=True, data=True))

            # Should have exactly 2 edges total for degree-2 node
            if len(undirected_edges) + len(directed_in) + len(directed_out) != 2:
                continue

            # Build edges_info for merging. The order (directed_in, undirected, directed_out)
            # must match mm_suppress_degree2_node, and the merge helper takes gamma from the
            # second edge: this puts an outgoing (hybrid) edge second, so its gamma is kept.
            edges_info: list[dict[str, Any]] = []
            for u, v, key, data in directed_in:
                edges_info.append(data or {})
            for u, v, key, data in undirected_edges:
                edges_info.append(data or {})
            for u, v, key, data in directed_out:
                edges_info.append(data or {})

            if len(edges_info) != 2:
                continue

            # Merge attributes using helper function
            merged_attrs = _merge_attrs_for_degree2_suppression_mixed(edges_info[0], edges_info[1])

            # Suppress degree-2 node
            mm_suppress_degree2_node(graph, node, merged_attrs=merged_attrs)
            present_nodes.discard(node)


def _merge_attrs_for_parallel_identification_mixed(
    edges_data: list[dict[str, Any]],
) -> dict[str, Any]:
    """
    Merge edge attributes for identifying parallel edges in a mixed network.

    Special handling:

    - branch_length: Weighted average by gamma values if gammas are present,
      otherwise simple average. If no branch_lengths are present, it is omitted.
    - gamma: Sum all gamma values from parallel edges.
    - All other attributes (bootstrap, etc.) are removed.

    Parameters
    ----------
    edges_data : list[dict[str, Any]]
        List of edge data dictionaries for parallel edges between the same pair of nodes.

    Returns
    -------
    dict[str, Any]
        Merged attributes containing branch_length (weighted average if present) and
        gamma (sum of all gammas). All other attributes are removed.

    Notes
    -----
    This is an internal helper function for identify_parallel_edges.
    Branch length is computed as a weighted average: sum(branch_length_i * gamma_i) / sum(gamma_i)
    when gammas are present, or as a simple average when no gammas are present.
    """
    merged: dict[str, Any] = {}

    if not edges_data:
        return merged

    # Collect branch_lengths and gammas, paired by edge index
    edge_pairs: list[tuple[float | None, float | None]] = []
    has_gamma = False

    for edge_data in edges_data:
        if edge_data:
            bl = edge_data.get("branch_length")
            gamma = edge_data.get("gamma")
            edge_pairs.append((bl, gamma))
            if gamma is not None:
                has_gamma = True

    # Compute branch_length: weighted average by gamma if gammas exist, otherwise simple average
    branch_lengths = [bl for bl, _ in edge_pairs if bl is not None]
    if branch_lengths:
        if has_gamma:
            # Weighted average: sum(branch_length_i * gamma_i) / sum(gamma_i)
            # Only use edges that have both branch_length and gamma
            weighted_sum = 0.0
            gamma_sum = 0.0
            for bl, gamma in edge_pairs:
                if bl is not None and gamma is not None:
                    weighted_sum += bl * gamma
                    gamma_sum += gamma
            if gamma_sum > 0:
                merged["branch_length"] = weighted_sum / gamma_sum
            else:
                # Fallback to simple average if no valid pairs
                merged["branch_length"] = sum(branch_lengths) / len(branch_lengths)
        else:
            # Simple average when no gammas
            merged["branch_length"] = sum(branch_lengths) / len(branch_lengths)

    # Sum gamma values from all parallel edges
    if has_gamma:
        gammas = [gamma for _, gamma in edge_pairs if gamma is not None]
        merged["gamma"] = sum(gammas)

    # All other attributes (bootstrap, etc.) are removed
    return merged


def _split_attrs_for_subdividing_edge(
    edge_data: dict[str, Any],
    subdivision_location: float = 0.5,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """
    Split edge attributes for subdividing an edge into two edges.

    When subdividing an edge (u, v) into (u, w) and (w, v), this function
    splits the attributes appropriately:

    - branch_length: Split at subdivision_location
      - First edge (u, w): branch_length * subdivision_location
      - Second edge (w, v): branch_length * (1 - subdivision_location)
    - gamma: If exists, goes to the second edge (w, v) which maintains direction
      for directed edges. The first edge does not get gamma.
    - All other attributes (bootstrap, etc.) are removed.

    Parameters
    ----------
    edge_data : dict[str, Any]
        Attributes of the edge to be subdivided.
    subdivision_location : float, optional
        Location along the edge where subdivision occurs, in [0.0, 1.0].
        A value of 0.5 means the edge is split in the middle.
        By default 0.5.

    Returns
    -------
    tuple[dict[str, Any], dict[str, Any]]
        A tuple of two edge data dictionaries:

        1. Attributes for the first edge (u, w)
        2. Attributes for the second edge (w, v)

    Raises
    ------
    PhyloZooValueError
        If subdivision_location is not in [0.0, 1.0].

    Notes
    -----
    This is an internal helper function for edge subdivision operations.

    Examples
    --------
    >>> edge_data = {'branch_length': 1.0, 'gamma': 0.6, 'bootstrap': 0.95}
    >>> first_attrs, second_attrs = _split_attrs_for_subdividing_edge(edge_data, 0.5)
    >>> first_attrs
    {'branch_length': 0.5}
    >>> second_attrs
    {'branch_length': 0.5, 'gamma': 0.6}

    >>> edge_data = {'branch_length': 2.0}
    >>> first_attrs, second_attrs = _split_attrs_for_subdividing_edge(edge_data, 0.3)
    >>> first_attrs
    {'branch_length': 0.6}
    >>> second_attrs
    {'branch_length': 1.4}
    """
    if not 0.0 <= subdivision_location <= 1.0:
        raise PhyloZooValueError(
            f"subdivision_location must be in [0.0, 1.0], got {subdivision_location}"
        )

    first_attrs: dict[str, Any] = {}
    second_attrs: dict[str, Any] = {}

    # Handle branch_length: split at subdivision_location
    branch_length = edge_data.get("branch_length") if edge_data else None
    if branch_length is not None:
        first_attrs["branch_length"] = branch_length * subdivision_location
        second_attrs["branch_length"] = branch_length * (1.0 - subdivision_location)

    # Handle gamma: goes to second edge only
    gamma = edge_data.get("gamma") if edge_data else None
    if gamma is not None:
        second_attrs["gamma"] = gamma

    # All other attributes (bootstrap, etc.) are removed
    return first_attrs, second_attrs


def _subdivide_edge(
    network: "SemiDirectedPhyNetwork",
    u: Any,
    v: Any,
    key: int,
    subdivision_location: float = 0.5,
) -> tuple["MixedMultiGraph", Any]:
    """
    Subdivide an edge in a semi-directed network.

    This function subdivides an edge (u, v) into two edges: (u, w) and (w, v),
    where w is a new subdivision node. The edge attributes are split appropriately
    using `_split_attrs_for_subdividing_edge`.

    - Directed edge u->v becomes u-w (undirected) and w->v (directed)
    - Undirected edge u-v becomes u-w-v (both undirected)

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.
    u : Any
        First endpoint of the edge to subdivide.
    v : Any
        Second endpoint of the edge to subdivide.
    key : int
        Edge key for parallel edges.
    subdivision_location : float, optional
        Location along the edge where subdivision occurs, in [0.0, 1.0].
        A value of 0.5 means the edge is split in the middle.
        By default 0.5.

    Returns
    -------
    tuple[MixedMultiGraph, Any]
        A tuple containing:

        1. The modified MixedMultiGraph with the subdivided edge
        2. The new subdivision node ID

    Raises
    ------
    PhyloZooValueError
        If the edge is not found in the network, or if subdivision_location
        is not in [0.0, 1.0].

    Notes
    -----
    This is an internal helper function for network transformations.
    The function creates a copy of the network's graph, so the original
    network is not modified.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import SemiDirectedPhyNetwork
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[{'u': 3, 'v': 1, 'key': 0, 'branch_length': 1.0}],
    ...     nodes=[(1, {'label': 'A'})]
    ... )
    >>> graph, subdiv_node = _subdivide_edge(net, 3, 1, 0, 0.5)
    >>> subdiv_node in graph.nodes()
    True
    >>> graph._undirected.has_edge(3, subdiv_node)
    True
    >>> graph._undirected.has_edge(subdiv_node, 1)
    True
    """

    # Copy the graph
    graph_copy = network._graph.copy()

    # Check if edge exists and determine if it's directed or undirected
    edge_exists = False
    is_directed = False
    edge_data: dict[str, Any] = {}

    # Check directed edges
    if graph_copy._directed.has_edge(u, v, key=key):
        edge_exists = True
        is_directed = True
        edge_data = graph_copy._directed[u][v][key].copy()
    # Check undirected edges (need to check both directions)
    elif graph_copy._undirected.has_edge(u, v, key=key):
        edge_exists = True
        is_directed = False
        edge_data = graph_copy._undirected[u][v][key].copy()
    elif graph_copy._undirected.has_edge(v, u, key=key):
        edge_exists = True
        is_directed = False
        edge_data = graph_copy._undirected[v][u][key].copy()

    if not edge_exists:
        raise PhyloZooValueError(f"Edge ({u}, {v}, key={key}) not found in the network")

    # Remove the edge
    if is_directed:
        graph_copy.remove_directed_edge(u, v, key=key)
    else:
        # For undirected edges, try both directions
        try:
            graph_copy.remove_edge(u, v, key=key)
        except (KeyError, ValueError):
            graph_copy.remove_edge(v, u, key=key)

    # Create subdivision vertex
    # Use generate_node_ids to handle both integer and non-integer node IDs
    subdiv_node = next(graph_copy.generate_node_ids(1))
    graph_copy.add_node(subdiv_node)

    # Split attributes using helper function
    first_attrs, second_attrs = _split_attrs_for_subdividing_edge(edge_data, subdivision_location)

    # Add edges:
    # - Directed u->v becomes u-w (undirected) and w->v (directed)
    # - Undirected u-v becomes u-w-v (both undirected)
    if is_directed:
        graph_copy.add_undirected_edge(u, subdiv_node, **first_attrs)
        graph_copy.add_directed_edge(subdiv_node, v, **second_attrs)
    else:
        graph_copy.add_undirected_edge(u, subdiv_node, **first_attrs)
        graph_copy.add_undirected_edge(subdiv_node, v, **second_attrs)

    return graph_copy, subdiv_node


def _prune_degree1_nodes(graph: Any, keep: "set[Any] | frozenset[Any]") -> None:
    """
    Exhaustively remove degree-1 nodes that are not in ``keep``.

    Removing a degree-1 node can expose a new degree-1 node, so the removal has to
    be repeated until nothing changes. This uses a worklist rather than rescanning
    every node each round: a degree-1 node has exactly one incident edge, so
    removing it lowers exactly one other node's degree by exactly one, and that
    node is the only one that can newly become degree-1. Total cost is O(V + E)
    instead of one degree computation per node per round.

    The graph is modified in place.

    Parameters
    ----------
    graph : DirectedMultiGraph or MixedMultiGraph
        The graph to prune. Modified in place.
    keep : set
        Nodes that must never be removed, however low their degree.
    """
    degrees = {node: sum(counts) for node, counts in graph.all_degrees().items()}
    queue = deque(node for node, degree in degrees.items() if degree == 1 and node not in keep)
    while queue:
        node = queue.popleft()
        # The queue can hold stale entries: a node whose degree has since changed,
        # or one already removed (absent from ``degrees``).
        if degrees.get(node) != 1 or node in keep:
            continue
        neighbor = next(iter(graph.neighbors(node)), None)
        graph.remove_node(node)
        del degrees[node]
        if neighbor is not None and neighbor in degrees:
            degrees[neighbor] -= 1
            if degrees[neighbor] == 1 and neighbor not in keep:
                queue.append(neighbor)
