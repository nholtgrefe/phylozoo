"""
Classification functions for semi-directed and mixed phylogenetic networks.

This module provides functions to classify and check properties of
semi-directed and mixed phylogenetic networks (e.g., is_tree, is_binary, level, etc.).
"""

from functools import lru_cache
from typing import Any, TYPE_CHECKING

from ...primitives.m_multigraph.features import has_parallel_edges as graph_has_parallel_edges
from .features import blobs, cut_edges
from ....utils.exceptions import PhyloZooNotImplementedError

if TYPE_CHECKING:
    from .base import SemiDirectedPhyNetwork
    from .base import MixedPhyNetwork


@lru_cache(maxsize=128)
def has_parallel_edges(network: "MixedPhyNetwork") -> bool:
    """
    Check if the network has any parallel edges.

    Parallel edges are multiple edges between the same pair of nodes,
    either as multiple directed edges in the same direction or multiple undirected edges.

    Parameters
    ----------
    network : MixedPhyNetwork
        The mixed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network has at least one pair of parallel edges, False otherwise.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import MixedPhyNetwork
    >>> net = MixedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 4)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})])
    >>> has_parallel_edges(net)
    False
    """
    return graph_has_parallel_edges(network._graph)


def level(network: "SemiDirectedPhyNetwork") -> int:
    """
    Return the level of the network.

    The level is the maximum over all blobs of (number of hybrid edges minus
    number of hybrid nodes) in that blob.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    int
        The level of the network.

    Notes
    -----
    For empty networks, this function returns 0.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import SemiDirectedPhyNetwork
    >>> net = SemiDirectedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 100)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})])
    >>> level(net)
    0
    """
    if network.number_of_nodes() == 0:
        return 0

    hybrid_edges = network.hybrid_edges
    hybrid_nodes = network.hybrid_nodes

    max_level = 0
    blob_set: Any
    for blob_set in blobs(network, trivial=False, leaves=False):
        # Count hybrid edges in this blob (both endpoints must be in blob)
        hybrid_edges_in_blob = sum(1 for u, v, _ in hybrid_edges if u in blob_set and v in blob_set)
        # Count hybrid nodes in this blob
        hybrid_nodes_in_blob = sum(1 for node in hybrid_nodes if node in blob_set)

        blob_level = hybrid_edges_in_blob - hybrid_nodes_in_blob
        max_level = max(max_level, blob_level)

    return max_level


def vertex_level(network: "SemiDirectedPhyNetwork") -> int:
    """
    Return the vertex level of the network.

    The vertex level is the maximum over all blobs of the number of hybrid nodes
    in that blob.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    int
        The vertex level of the network.

    Notes
    -----
    For empty networks, this function returns 0.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import SemiDirectedPhyNetwork
    >>> net = SemiDirectedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 100)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})])
    >>> vertex_level(net)
    0
    """
    if network.number_of_nodes() == 0:
        return 0

    hybrid_nodes = network.hybrid_nodes

    max_vertex_level = 0
    blob_set: Any
    for blob_set in blobs(network, trivial=False, leaves=False):
        hybrid_nodes_in_blob = sum(1 for node in hybrid_nodes if node in blob_set)
        max_vertex_level = max(max_vertex_level, hybrid_nodes_in_blob)

    return max_vertex_level


def reticulation_number(network: "SemiDirectedPhyNetwork") -> int:
    """
    Return the reticulation number of the network.

    The reticulation number is the total number of hybrid edges minus the total
    number of hybrid nodes.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    int
        The reticulation number of the network.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import SemiDirectedPhyNetwork
    >>> net = SemiDirectedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 100)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})])
    >>> reticulation_number(net)
    0
    """
    return len(network.hybrid_edges) - len(network.hybrid_nodes)


@lru_cache(maxsize=128)
def is_binary(network: "MixedPhyNetwork") -> bool:
    """
    Check if the network is binary.

    A network is binary if every internal node has degree exactly 3.

    Parameters
    ----------
    network : MixedPhyNetwork
        The mixed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is binary, False otherwise.

    Notes
    -----
    For empty networks or single-node networks, this function returns True.
    Unlike directed networks, semi-directed networks have no root node, so all
    internal nodes must have degree 3.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import MixedPhyNetwork
    >>> net = MixedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 4)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})])
    >>> is_binary(net)
    True
    """
    if network.number_of_nodes() == 0:
        return True

    internal_nodes = network.internal_nodes

    for node in internal_nodes:
        node_degree = network.degree(node)
        # All internal nodes must have degree 3
        if node_degree != 3:
            return False

    return True


@lru_cache(maxsize=128)
def is_tree(network: "MixedPhyNetwork") -> bool:
    """
    Check if the network is a tree.

    A network is a tree if it has no hybrid edges.

    Parameters
    ----------
    network : MixedPhyNetwork
        The mixed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is a tree, False otherwise.

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import MixedPhyNetwork
    >>> net = MixedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 100)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})])
    >>> is_tree(net)
    True
    """
    return len(network.hybrid_edges) == 0


@lru_cache(maxsize=128)
def is_simple(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is simple.

    A network is simple if it has at most one non-leaf blob.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network has at most one non-leaf blob, False otherwise.

    Notes
    -----
    For empty networks, this function returns True.
    Some authors call a simple network a "bloblet (network)".

    Examples
    --------
    >>> from phylozoo.core.network.sdnetwork import SemiDirectedPhyNetwork
    >>> net = SemiDirectedPhyNetwork(undirected_edges=[(3, 1), (3, 2), (3, 100)], nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})])
    >>> is_simple(net)
    True
    """
    if network.number_of_nodes() == 0:
        return True

    non_leaf_blobs: Any = list(blobs(network, leaves=False))
    return len(non_leaf_blobs) <= 1


@lru_cache(maxsize=128)
def is_galled(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is galled.

    A network is galled if no hybrid node is ancestral to another hybrid node in the same
    blob. In a semi-directed network, a hybrid node h1 is ancestral to a hybrid node h2 if
    there is a semi-directed path from h1 to h2 (a path that may use undirected edges in
    either direction and directed edges only forwards).

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is galled, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary.

    Notes
    -----
    A network is galled if and only if the outgoing edge of every hybrid node is a
    cut-edge. If the outgoing edge (h, c) of a hybrid node h is not a cut-edge, it lies on a
    cycle, which has to return to h through another hybrid node below c in the same blob.
    Conversely, if h is ancestral to a hybrid node in its own blob, the outgoing edge of h
    lies on a cycle through both. This function computes the cut-edges once and checks the
    outgoing edge of each hybrid node.

    For empty networks or networks with no hybrid nodes, this function returns True.
    All trees are galled networks.

    Examples
    --------
    >>> from phylozoo import SemiDirectedPhyNetwork
    >>> # Network with no hybrid nodes (galled)
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 100)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'})]
    ... )
    >>> is_galled(net)
    True

    >>> # Network with single hybrid in its own blob (galled)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[
    ...         (5, 4), (6, 4)  # Both lead to hybrid 4
    ...     ],
    ...     undirected_edges=[
    ...         (7, 5), (7, 6),  # Root to tree nodes
    ...         (4, 8),  # Hybrid to tree node
    ...         (8, 1), (8, 2)  # Tree node to leaves
    ...     , (5, 100), (6, 101), (7, 102)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'}), (101, {'label': 'D'}), (102, {'label': 'E'})]
    ... )
    >>> is_galled(net)
    True

    >>> # Two hybrids in one blob, neither ancestral to the other (galled)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[("a", "h1"), ("b", "h1"), ("c", "h2"), ("d", "h2")],
    ...     undirected_edges=[
    ...         ("a", "b"), ("a", "c"), ("b", "d"),
    ...         ("c", "A"), ("d", "B"), ("h1", "C"), ("h2", "D"),
    ...     ],
    ...     nodes=[(x, {'label': x}) for x in "ABCD"]
    ... )
    >>> is_galled(net)
    True

    >>> # Network with hybrid ancestral to another hybrid in same blob (not galled)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[
    ...         (5, 4), (6, 4),  # Both lead to hybrid 4
    ...         (4, 7), (8, 7)  # Hybrid 4 and tree node 8 lead to hybrid 7
    ...     ],
    ...     undirected_edges=[
    ...         (9, 5), (9, 6), (9, 102),  # Tree edges around node 9
    ...         (5, 8), (8, 100),  # Tree node 8 below 5
    ...         (7, 1), (6, 101)  # Leaves
    ...     ],
    ...     nodes=[(1, {'label': 'A'}), (100, {'label': 'B'}), (101, {'label': 'C'}), (102, {'label': 'D'})]
    ... )
    >>> is_galled(net)
    False
    """
    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError("is_galled is not implemented for non-binary networks.")

    hybrid_nodes = network.hybrid_nodes
    if not hybrid_nodes:
        return True

    cut_edge_set = {frozenset((u, v)) for u, v, _key in cut_edges(network)}
    for hybrid in hybrid_nodes:
        # A hybrid node has exactly one outgoing edge: directed if its child is a hybrid
        # node, undirected otherwise.
        children = [v for _u, v in network.incident_child_edges(hybrid, keys=False, data=False)]
        children += [
            v if u == hybrid else u
            for u, v in network.incident_undirected_edges(hybrid, keys=False, data=False)
        ]
        if frozenset((hybrid, children[0])) not in cut_edge_set:
            return False
    return True


@lru_cache(maxsize=128)
def is_stackfree(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is stack-free.

    A network is stack-free if no hybrid node has another hybrid node as its child.
    In a semi-directed network, hybrid nodes have exactly one outgoing directed edge,
    so we check if that child is also a hybrid node.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is stack-free (no hybrid has a hybrid child), False otherwise.

    Examples
    --------
    >>> from phylozoo import SemiDirectedPhyNetwork
    >>> # Network with no hybrids (stack-free)
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})]
    ... )
    >>> is_stackfree(net)
    True

    >>> # Network with hybrid that has tree node child (stack-free)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[
    ...         (5, 4), (6, 4)  # Both lead to hybrid 4
    ...     ],
    ...     undirected_edges=[
    ...         (7, 5), (7, 6),  # Root to tree nodes
    ...         (4, 8),  # Hybrid to tree node
    ...         (8, 1), (8, 2)  # Tree node to leaves
    ...     , (5, 100), (6, 101), (7, 102)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (100, {'label': 'C'}), (101, {'label': 'D'}), (102, {'label': 'E'})]
    ... )
    >>> is_stackfree(net)
    True

    >>> # Network with stacked hybrids (not stack-free)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[
    ...         (5, 4), (6, 4),  # Both lead to hybrid 4
    ...         (4, 7), (8, 7)  # Hybrid 4 and tree node 8 lead to hybrid 7
    ...     ],
    ...     undirected_edges=[
    ...         (9, 5), (9, 6), (9, 102),  # Tree edges around node 9
    ...         (5, 8), (8, 100),  # Tree node 8 below 5
    ...         (7, 1), (6, 101)  # Leaves
    ...     ],
    ...     nodes=[(1, {'label': 'A'}), (100, {'label': 'B'}), (101, {'label': 'C'}), (102, {'label': 'D'})]
    ... )
    >>> is_stackfree(net)
    False
    """
    hybrid_nodes = network.hybrid_nodes

    # If no hybrid nodes, network is stack-free
    if not hybrid_nodes:
        return True

    # Check each hybrid node: if its child (via directed edge) is also a hybrid, it's stacked
    for hybrid in hybrid_nodes:
        # Hybrid nodes have exactly one outgoing directed edge
        # Get the child via the directed edge using incident_child_edges
        out_edges = list(network.incident_child_edges(hybrid, keys=False, data=False))
        if out_edges:
            # Get the target of the first (and only) outgoing directed edge
            child = out_edges[0][1]  # (u, v) tuple, get v
            # If the child is also a hybrid node, we have a stack
            if child in hybrid_nodes:
                return False

    return True


@lru_cache(maxsize=128)
def is_siblingfree(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is sibling-free.

    Two distinct hybrid nodes are siblings if they share a parent, i.e. a node with a
    directed edge into each of them. A network is sibling-free if it has no
    siblings. Since directed edges in a semi-directed network always enter hybrid nodes,
    this means that no node has two outgoing directed edges. Rooting the network does not
    change the parents of hybrid nodes, so a semi-directed network is sibling-free if and
    only if any (equivalently, every) rooting of it is sibling-free.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is sibling-free (no node is the parent of two hybrid nodes),
        False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    For empty networks or single-node networks, this function returns True.
    All trees are sibling-free.

    Examples
    --------
    >>> from phylozoo import SemiDirectedPhyNetwork
    >>> # Each node has at most one outgoing directed edge (sibling-free)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[(5, 4), (6, 4)],
    ...     undirected_edges=[(5, 6), (4, 1), (5, 2), (6, 3)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (3, {'label': 'C'})]
    ... )
    >>> is_siblingfree(net)
    True

    >>> # Node 5 is a parent of hybrids 4 and 7 (not sibling-free)
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[(5, 4), (6, 4), (5, 7), (8, 7)],
    ...     undirected_edges=[(5, 6), (6, 8), (4, 1), (7, 2), (8, 3)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (3, {'label': 'C'})]
    ... )
    >>> is_siblingfree(net)
    False
    """
    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_siblingfree is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_siblingfree is not implemented for networks with parallel edges."
        )

    # Without parallel edges, a parent seen twice is the parent of two distinct hybrids
    seen_parents: set[Any] = set()
    for hybrid in network.hybrid_nodes:
        for parent, _hybrid in network.incident_parent_edges(hybrid, keys=False, data=False):
            if parent in seen_parents:
                return False
            seen_parents.add(parent)
    return True


def _edge_root_locations(network: "SemiDirectedPhyNetwork") -> list[tuple]:
    """
    Get all valid edge root locations (undirected + directed edges).

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    list
        List of edge root locations as (u, v, key) tuples.
    """
    from .features import root_locations

    node_locs: Any
    undir_locs: Any
    dir_locs: Any
    node_locs, undir_locs, dir_locs = root_locations(network)
    return list(undir_locs) + list(dir_locs)


@lru_cache(maxsize=128)
def is_strongly_treechild(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is strongly tree-child.

    A semi-directed network is strongly tree-child if every rooting yields a directed
    network that is tree-child.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    bool
        True if every rooting is tree-child, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    A semi-directed network is strongly tree-child if and only if it has no omnians
    :cite:`Holtgrefe2025c`. In a binary semi-directed network, an omnian is either a hybrid
    node whose child is a hybrid node (a stack), or a node with directed edges into two
    hybrid nodes (a pair of siblings). The network is therefore strongly tree-child if and
    only if it is stack-free and sibling-free, which is how this function checks it, without
    constructing any rooting.

    For empty or single-node networks, returns True (vacuously).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import (
    ...     is_strongly_treechild,
    ... )
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})],
    ... )
    >>> is_strongly_treechild(net)
    True

    >>> # Node 5 is a parent of hybrids 4 and 7, so some rooting is not tree-child
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[(5, 4), (6, 4), (5, 7), (8, 7)],
    ...     undirected_edges=[(5, 6), (6, 8), (4, 1), (7, 2), (8, 3)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (3, {'label': 'C'})],
    ... )
    >>> is_strongly_treechild(net)
    False
    """
    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_strongly_treechild is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_strongly_treechild is not implemented for networks with parallel edges."
        )

    return is_stackfree(network) and is_siblingfree(network)


@lru_cache(maxsize=128)
def is_weakly_treechild(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is weakly tree-child.

    A semi-directed network is weakly tree-child if there exists at least one
    rooting (on an edge) that yields a directed network that is tree-child.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    bool
        True if some edge rooting is tree-child, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    Only rootings on edges are considered; node rootings are ignored.
    For empty or single-node networks, returns True (vacuously).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import (
    ...     is_weakly_treechild,
    ... )
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})],
    ... )
    >>> is_weakly_treechild(net)
    True
    """
    from .derivations import to_d_network
    from ...network.dnetwork.classifications import is_treechild

    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_treechild is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_treechild is not implemented for networks with parallel edges."
        )

    edge_locs = _edge_root_locations(network)
    if not edge_locs:
        return False

    for loc in edge_locs:
        d_net = to_d_network(network, root_location=loc)
        if is_treechild(d_net):
            return True
    return False


@lru_cache(maxsize=128)
def is_strongly_treebased(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is strongly tree-based.

    A semi-directed network is strongly tree-based if every rooting (on an edge)
    yields a directed network that is tree-based.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    bool
        True if every edge rooting is tree-based, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    Only rootings on edges are considered; node rootings are ignored.
    For empty or single-node networks, returns True (vacuously).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import (
    ...     is_strongly_treebased,
    ... )
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})],
    ... )
    >>> is_strongly_treebased(net)
    True
    """
    from .derivations import to_d_network
    from ...network.dnetwork.classifications import is_treebased

    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_strongly_treebased is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_strongly_treebased is not implemented for networks with parallel edges."
        )

    edge_locs = _edge_root_locations(network)
    if not edge_locs:
        return True  # vacuously

    for loc in edge_locs:
        d_net = to_d_network(network, root_location=loc)
        if not is_treebased(d_net):
            return False
    return True


@lru_cache(maxsize=128)
def is_weakly_treebased(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is weakly tree-based.

    A semi-directed network is weakly tree-based if there exists at least one
    rooting (on an edge) that yields a directed network that is tree-based.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    bool
        True if some edge rooting is tree-based, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    Only rootings on edges are considered; node rootings are ignored.
    For empty or single-node networks, returns True (vacuously).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import (
    ...     is_weakly_treebased,
    ... )
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})],
    ... )
    >>> is_weakly_treebased(net)
    True
    """
    from .derivations import to_d_network
    from ...network.dnetwork.classifications import is_treebased

    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_treebased is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_treebased is not implemented for networks with parallel edges."
        )

    edge_locs = _edge_root_locations(network)
    if not edge_locs:
        return False

    for loc in edge_locs:
        d_net = to_d_network(network, root_location=loc)
        if is_treebased(d_net):
            return True
    return False


@lru_cache(maxsize=128)
def is_weakly_normal(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is weakly normal.

    A semi-directed network is weakly normal if there exists at least one rooting (on an
    edge) that yields a directed network that is normal, i.e. tree-child and without
    shortcuts.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network.

    Returns
    -------
    bool
        True if some edge rooting is normal, False otherwise.

    Raises
    ------
    PhyloZooNotImplementedError
        If the network is non-binary or has parallel edges.

    Notes
    -----
    Only rootings on edges are considered; node rootings are ignored.
    For empty or single-node networks, returns True (vacuously).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import is_weakly_normal
    >>> net = SemiDirectedPhyNetwork(
    ...     undirected_edges=[(3, 1), (3, 2), (3, 4)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (4, {'label': 'C'})],
    ... )
    >>> is_weakly_normal(net)
    True

    >>> # Node 5 is a parent of hybrids 4 and 7, so no rooting is tree-child
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[(5, 4), (6, 4), (5, 7), (8, 7)],
    ...     undirected_edges=[(5, 6), (6, 8), (4, 1), (7, 2), (8, 3)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (3, {'label': 'C'})],
    ... )
    >>> is_weakly_normal(net)
    False
    """
    from .derivations import to_d_network
    from ...network.dnetwork.classifications import is_normal

    if network.number_of_nodes() <= 1:
        return True
    if not is_binary(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_normal is not implemented for non-binary networks."
        )
    if has_parallel_edges(network):
        raise PhyloZooNotImplementedError(
            "is_weakly_normal is not implemented for networks with parallel edges."
        )

    for loc in _edge_root_locations(network):
        if is_normal(to_d_network(network, root_location=loc)):
            return True
    return False


@lru_cache(maxsize=128)
def is_olp(network: "SemiDirectedPhyNetwork") -> bool:
    """
    Check if the network is outer-labeled planar (OLP).

    A semi-directed network is outer-labeled planar if its underlying undirected graph has a
    planar embedding with all leaves on the outer face :cite:`Holtgrefe2025b`.

    Parameters
    ----------
    network : SemiDirectedPhyNetwork
        The semi-directed phylogenetic network to check.

    Returns
    -------
    bool
        True if the network is outer-labeled planar, False otherwise.

    Notes
    -----
    For a vertex set U of a finite graph G, the U-cone of G is obtained by adding a new
    vertex adjacent to every vertex of U. The U-cone is planar if and only if G has an
    embedding in the sphere with all vertices of U on a common face boundary (Section 5 of
    :cite:`Georgakopoulos2024`), and that face can be made the outer face of a plane
    embedding. This function builds the U-cone of the underlying undirected graph with U
    the set of leaves, and runs the linear-time planarity test of NetworkX.

    For empty or single-node networks, this function returns True. A semi-directed network
    is outer-labeled planar if some rooting of it is (see
    :func:`phylozoo.core.network.dnetwork.classifications.is_olp`).

    Examples
    --------
    >>> from phylozoo.core.network import SemiDirectedPhyNetwork
    >>> from phylozoo.core.network.sdnetwork.classifications import is_olp
    >>> net = SemiDirectedPhyNetwork(
    ...     directed_edges=[(5, 4), (6, 4)],
    ...     undirected_edges=[(5, 6), (4, 1), (5, 2), (6, 3)],
    ...     nodes=[(1, {'label': 'A'}), (2, {'label': 'B'}), (3, {'label': 'C'})]
    ... )
    >>> is_olp(net)
    True
    """
    import networkx as nx

    if network.number_of_nodes() <= 1:
        return True

    graph = nx.Graph()
    graph.add_nodes_from(network._graph.nodes())
    graph.add_edges_from((u, v) for u, v in network._graph._directed.edges())
    graph.add_edges_from((u, v) for u, v in network._graph._undirected.edges())
    apex = object()
    graph.add_edges_from((apex, leaf) for leaf in network.leaves)
    is_planar, _ = nx.check_planarity(graph)
    return is_planar
