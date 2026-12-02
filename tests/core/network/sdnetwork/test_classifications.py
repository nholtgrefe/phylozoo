"""
Tests for classification functions for semi-directed and mixed phylogenetic networks.

This module tests classification functions including:
- level
- vertex_level
- reticulation_number
- is_binary
- is_tree
"""

import warnings

import pytest

from phylozoo.core.network import SemiDirectedPhyNetwork
from phylozoo.core.network.sdnetwork.classifications import (
    has_parallel_edges,
    is_binary,
    is_galled,
    is_olp,
    is_siblingfree,
    is_simple,
    is_stackfree,
    is_strongly_treebased,
    is_strongly_treechild,
    is_tree,
    is_weakly_normal,
    is_weakly_treebased,
    is_weakly_treechild,
    level,
    reticulation_number,
    vertex_level,
)


class TestLevel:
    """Test cases for level() function."""

    def test_level_empty_network(self) -> None:
        """Test level in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert level(net) == 0

    def test_level_tree(self) -> None:
        """Test level in tree (no hybrids)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert level(net) == 0

    def test_level_single_hybrid(self) -> None:
        """Test level with single hybrid node."""
        # Network with hybrid node 5
        # Hybrid edges: (6, 5), (7, 5)
        # Blob contains {5, 6, 7}
        # Hybrid edges in blob: 2
        # Hybrid nodes in blob: 1
        # Level = 2 - 1 = 1
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 6, "v": 5, "gamma": 0.6},
                {"u": 7, "v": 5, "gamma": 0.4},
            ],
            undirected_edges=[
                (5, 1),
                (6, 2),
                (6, 3),
                (6, 7),
                (7, 8),
                (7, 9),
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (8, {"label": "D"}),
                (9, {"label": "E"}),
            ],
        )
        assert level(net) == 1

    def test_level_multiple_blobs(self) -> None:
        """Test level with multiple blobs."""
        # Two separate hybrid nodes in different blobs, connected via bridge edges
        # With bi-edge connectivity, bridge edges separate the blobs
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 5, "v": 4, "gamma": 0.5},
                {"u": 6, "v": 4, "gamma": 0.5},  # Hybrid node 4
                {"u": 8, "v": 7, "gamma": 0.5},
                {"u": 9, "v": 7, "gamma": 0.5},  # Hybrid node 7
            ],
            undirected_edges=[
                (4, 1),
                (5, 2),
                (5, 6),
                (6, 3),  # Blob around hybrid 4
                (7, 10),
                (8, 11),
                (8, 12),
                (9, 13),
                (9, 12),  # Blob around hybrid 7
                (6, 14),
                (12, 14),
                (14, 15),  # Bridge edges connecting via node 14
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (10, {"label": "D"}),
                (11, {"label": "E"}),
                (13, {"label": "F"}),
                (14, {"label": "G"}),
                (15, {"label": "H"}),
            ],
        )
        # With bi-edge connectivity, edges (6,14) and (12,14) are bridges,
        # so we get separate blobs. Each blob should have level 1 (2 edges - 1 node)
        assert level(net) == 1


class TestVertexLevel:
    """Test cases for vertex_level() function."""

    def test_vertex_level_empty_network(self) -> None:
        """Test vertex_level in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert vertex_level(net) == 0

    def test_vertex_level_tree(self) -> None:
        """Test vertex_level in tree (no hybrids)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert vertex_level(net) == 0

    def test_vertex_level_single_hybrid(self) -> None:
        """Test vertex_level with single hybrid node."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 6, "v": 5, "gamma": 0.6},
                {"u": 7, "v": 5, "gamma": 0.4},
            ],
            undirected_edges=[
                (5, 1),
                (6, 2),
                (6, 3),
                (6, 7),
                (7, 8),
                (7, 9),
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (8, {"label": "D"}),
                (9, {"label": "E"}),
            ],
        )
        # Blob contains hybrid node 5
        assert vertex_level(net) == 1

    def test_vertex_level_multiple_hybrids_same_blob(self) -> None:
        """Test vertex_level with multiple hybrids in same blob."""
        # Network with nested hybrids in same blob - need to connect them properly
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 7, "v": 5, "gamma": 0.5},
                {"u": 8, "v": 5, "gamma": 0.5},  # Hybrid node 5
                {"u": 5, "v": 4, "gamma": 0.5},
                {"u": 6, "v": 4, "gamma": 0.5},  # Hybrid node 4
            ],
            undirected_edges=[
                (4, 1),
                (6, 2),
                (6, 3),
                (6, 9),  # Connect 6 to blob
                (7, 10),
                (7, 11),
                (8, 12),
                (8, 13),  # Connect 7, 8
                (9, 10),
                (9, 14),
                (10, 15),
                (11, 12),
                (11, 16),
                (12, 18),  # Connect components to form single blob
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (9, {"label": "D"}),
                (10, {"label": "E"}),
                (11, {"label": "F"}),
                (12, {"label": "G"}),
                (13, {"label": "H"}),
                (14, {"label": "I"}),
                (15, {"label": "J"}),
                (16, {"label": "K"}),
                (18, {"label": "M"}),
            ],
        )
        # Blob contains hybrid nodes 4 and 5
        assert vertex_level(net) == 2


class TestReticulationNumber:
    """Test cases for reticulation_number() function."""

    def test_reticulation_number_empty_network(self) -> None:
        """Test reticulation_number in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert reticulation_number(net) == 0

    def test_reticulation_number_tree(self) -> None:
        """Test reticulation_number in tree (no hybrids)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert reticulation_number(net) == 0

    def test_reticulation_number_single_hybrid(self) -> None:
        """Test reticulation_number with single hybrid node."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[{"u": 5, "v": 4, "gamma": 0.5}, {"u": 6, "v": 4, "gamma": 0.5}],
            undirected_edges=[(4, 1), (5, 2), (5, 7), (6, 3), (6, 7), (7, 8)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (7, {"label": "D"}),
                (8, {"label": "E"}),
            ],
        )
        # 2 hybrid edges - 1 hybrid node = 1
        assert reticulation_number(net) == 1

    def test_reticulation_number_multiple_hybrids(self) -> None:
        """Test reticulation_number with multiple hybrid nodes."""
        # Two separate hybrid nodes, not nested
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 5, "v": 4, "gamma": 0.5},
                {"u": 6, "v": 4, "gamma": 0.5},  # Hybrid node 4
                {"u": 8, "v": 7, "gamma": 0.5},
                {"u": 9, "v": 7, "gamma": 0.5},  # Hybrid node 7
            ],
            undirected_edges=[
                (4, 1),
                (5, 2),
                (5, 6),
                (6, 3),  # Blob around hybrid 4
                (7, 10),
                (8, 11),
                (8, 12),
                (9, 13),
                (9, 12),  # Blob around hybrid 7
                (6, 14),
                (12, 14),
                (14, 15),  # Connect via bridge node 14
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (10, {"label": "D"}),
                (11, {"label": "E"}),
                (13, {"label": "F"}),
                (14, {"label": "G"}),
                (15, {"label": "H"}),
            ],
        )
        # 4 hybrid edges - 2 hybrid nodes = 2
        assert reticulation_number(net) == 2


class TestIsBinary:
    """Test cases for is_binary() function."""

    def test_is_binary_empty_network(self) -> None:
        """Test is_binary in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_binary(net) is True

    def test_is_binary_simple_tree(self) -> None:
        """Test is_binary in simple binary tree."""
        # Internal node 3 has degree 3
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_binary(net) is True

    def test_is_binary_non_binary_internal(self) -> None:
        """Test is_binary with internal node having wrong degree."""
        # Internal node 3 has degree 4, should be 3
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        assert is_binary(net) is False

    def test_is_binary_with_hybrids(self) -> None:
        """Test is_binary in network with hybrid nodes."""
        # Hybrid node 4 has degree 3 (in-degree 2, undirected degree 1)
        # Tree nodes 5, 6 have degree 3
        net = SemiDirectedPhyNetwork(
            directed_edges=[{"u": 5, "v": 4, "gamma": 0.5}, {"u": 6, "v": 4, "gamma": 0.5}],
            undirected_edges=[(4, 1), (5, 2), (5, 7), (6, 3), (6, 7), (7, 8)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (7, {"label": "D"}),
                (8, {"label": "E"}),
            ],
        )
        assert is_binary(net) is True

    def test_is_binary_single_node(self) -> None:
        """Test is_binary in single-node network."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[], undirected_edges=[], nodes=[(1, {"label": "A"})]
        )
        assert is_binary(net) is True


class TestIsTree:
    """Test cases for is_tree() function."""

    def test_is_tree_empty_network(self) -> None:
        """Test is_tree in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_tree(net) is True

    def test_is_tree_simple_tree(self) -> None:
        """Test is_tree in simple tree."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_tree(net) is True

    def test_is_tree_with_hybrids(self) -> None:
        """Test is_tree in network with hybrid nodes."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[{"u": 5, "v": 4, "gamma": 0.5}, {"u": 6, "v": 4, "gamma": 0.5}],
            undirected_edges=[(4, 1), (5, 2), (5, 7), (6, 3), (6, 7), (7, 8)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (7, {"label": "D"}),
                (8, {"label": "E"}),
            ],
        )
        assert is_tree(net) is False

    def test_is_tree_large_tree(self) -> None:
        """Test is_tree in large binary tree."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(7, 5), (7, 6), (7, 8), (5, 3), (5, 4), (6, 1), (6, 2)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (4, {"label": "D"}),
                (8, {"label": "E"}),
            ],
        )
        assert is_tree(net) is True


class TestIsSimple:
    """Test cases for is_simple() function."""

    def test_is_simple_empty_network(self) -> None:
        """Test is_simple in empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_simple(net) is True

    def test_is_simple_tree_single_internal(self) -> None:
        """Test is_simple in tree with single internal node."""
        # Semi-directed networks require internal nodes to have degree >= 3
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        # Tree with one internal node has one non-leaf blob, so it is simple
        assert is_simple(net) is True

    def test_is_simple_tree_multiple_internal(self) -> None:
        """Test is_simple in tree with multiple internal nodes."""
        # Semi-directed networks require internal nodes to have degree >= 3
        net = SemiDirectedPhyNetwork(
            undirected_edges=[
                (5, 3),
                (5, 4),
                (5, 6),  # Node 5 has degree 3
                (3, 1),
                (3, 2),
                (3, 7),  # Node 3 has degree 3
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (6, {"label": "D"}),
                (7, {"label": "E"}),
            ],
        )
        # Tree with multiple internal nodes has multiple non-leaf blobs, so it is not simple
        assert is_simple(net) is False

    def test_is_simple_single_hybrid(self) -> None:
        """Test is_simple with single hybrid node (one non-leaf blob)."""
        # Network with single hybrid
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                {"u": 6, "v": 5, "gamma": 0.6},
                {"u": 7, "v": 5, "gamma": 0.4},
            ],
            undirected_edges=[
                (5, 1),  # Hybrid node 5: in-degree 2, total degree 3
                (6, 2),
                (6, 3),
                (6, 7),  # Tree node 6
                (7, 8),
                (7, 9),  # Tree node 7
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (3, {"label": "C"}),
                (8, {"label": "D"}),
                (9, {"label": "E"}),
            ],
        )
        # Single hybrid creates one non-leaf blob
        assert is_simple(net) is True

    def test_is_simple_multiple_blobs(self) -> None:
        """Test is_simple with multiple non-leaf blobs."""
        # Use a fixture network that has multiple blobs
        from tests.fixtures import sd_networks as sdn

        # Networks with multiple blobs should not be simple
        assert is_simple(sdn.LEVEL_1_SDNETWORK_TWO_BLOBS) is False
        assert is_simple(sdn.LEVEL_2_SDNETWORK_THREE_BLOBS) is False


class TestIsStackfreeWithFixtures:
    """Test cases for is_stackfree() function using fixture networks."""

    def test_is_stackfree_tree_fixtures(self) -> None:
        """Test is_stackfree on tree fixtures (should all be stack-free)."""
        from tests.fixtures import sd_networks as sdn

        # Trees have no hybrids, so they are stack-free
        assert is_stackfree(sdn.SDTREE_EMPTY)
        assert is_stackfree(sdn.SDTREE_SINGLE_NODE)
        assert is_stackfree(sdn.SDTREE_SMALL_BINARY)
        assert is_stackfree(sdn.SDTREE_NON_BINARY_SMALL)

    def test_is_stackfree_single_hybrid_fixtures(self) -> None:
        """Test is_stackfree on networks with single hybrid (should be stack-free)."""
        from tests.fixtures import sd_networks as sdn

        # Single hybrid networks have no stacked hybrids
        assert is_stackfree(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID)
        assert is_stackfree(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY)

    def test_is_stackfree_multiple_hybrids_separate_fixtures(self) -> None:
        """Test is_stackfree on networks with multiple hybrids in separate blobs."""
        from tests.fixtures import sd_networks as sdn

        # Hybrids in separate blobs don't stack
        assert is_stackfree(sdn.LEVEL_1_SDNETWORK_TWO_HYBRIDS_SEPARATE)


class TestIsStackfreeNotStackfree:
    """Test cases for is_stackfree() function on networks with stacked hybrids."""

    def test_is_stackfree_stacked_hybrids_simple(self) -> None:
        """Test is_stackfree on network with simple stacked hybrids."""
        # Network: hybrid 4 -> hybrid 7 -> leaf
        # Hybrid 4: in-degree 2 (from 5, 6), out-degree 1 (to 7), total degree 3
        # Hybrid 7: in-degree 2 (from 4, 8), out-degree 1 (to 1), total degree 3
        # Need to ensure single source component and all internal nodes have degree >= 3
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                (5, 4),
                (6, 4),  # Both lead to hybrid 4
                (4, 7),
                (8, 7),  # Hybrid 4 and tree node 8 lead to hybrid 7
            ],
            undirected_edges=[
                (9, 5),
                (9, 6),
                (9, 8),  # Root to tree nodes (node 9 has degree 3, connects to 5, 6, 8)
                (5, 10),
                (5, 11),  # Tree node 5 has additional edges (degree 3)
                (6, 12),
                (6, 13),  # Tree node 6 has additional edges (degree 3)
                (7, 1),  # Hybrid 7 to leaf (hybrid 7 has degree 3: in-degree 2, out-degree 1)
                (8, 14),
                (8, 15),  # Tree node 8 to leaves (node 8 has degree 3)
            ],
            nodes=[
                (1, {"label": "A"}),
                (10, {"label": "B"}),
                (11, {"label": "C"}),
                (12, {"label": "D"}),
                (13, {"label": "E"}),
                (14, {"label": "F"}),
                (15, {"label": "G"}),
            ],
        )
        assert not is_stackfree(net)


class TestIsSiblingfree:
    """Test cases for is_siblingfree()."""

    def test_trees_are_siblingfree(self) -> None:
        """Trees (and empty or single-node networks) are sibling-free."""
        from tests.fixtures import sd_networks as sdn

        assert is_siblingfree(sdn.SDTREE_EMPTY)
        assert is_siblingfree(sdn.SDTREE_SINGLE_NODE)
        assert is_siblingfree(sdn.SDTREE_SMALL_BINARY)

    def test_siblingfree_network(self) -> None:
        """Each node has at most one outgoing directed edge."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(5, 4), (6, 4)],
            undirected_edges=[(5, 6), (4, 1), (5, 2), (6, 3)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (3, {"label": "C"})],
        )
        assert is_siblingfree(net)

    def test_node_with_two_hybrid_children(self) -> None:
        """A node with directed edges into two hybrids makes the network not sibling-free."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(5, 4), (6, 4), (5, 7), (8, 7)],
            undirected_edges=[(5, 6), (6, 8), (4, 1), (7, 2), (8, 3)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (3, {"label": "C"})],
        )
        assert not is_siblingfree(net)

    def test_non_binary_raises(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_siblingfree(sdn.SDTREE_NON_BINARY_SMALL)

    def test_parallel_edges_raises(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel edges"):
            is_siblingfree(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)

    def test_matches_every_edge_rooting_on_fixtures(self) -> None:
        """
        On binary fixtures without parallel edges, a semi-directed network is sibling-free
        if and only if every rooting on an edge (undirected or directed) is sibling-free.
        """
        from phylozoo.core.network.dnetwork import classifications as dc
        from phylozoo.core.network.sdnetwork.derivations import to_d_network
        from phylozoo.core.network.sdnetwork.features import root_locations
        from tests.fixtures import sd_networks as sdn

        outcomes = set()
        for net in vars(sdn).values():
            if not isinstance(net, SemiDirectedPhyNetwork) or net.number_of_nodes() < 3:
                continue
            if not is_binary(net) or has_parallel_edges(net):
                continue
            result = is_siblingfree(net)
            outcomes.add(result)
            _, undir_locs, dir_locs = root_locations(net)
            rooted = [
                dc.is_siblingfree(to_d_network(net, root_location=loc))
                for loc in [*undir_locs, *dir_locs]
            ]
            assert result == all(rooted)
        assert outcomes == {True, False}


class TestIsGalled:
    """Test cases for is_galled function."""

    def test_is_galled_empty_network(self) -> None:
        """Test is_galled with empty network."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_galled(net) is True

    def test_is_galled_tree(self) -> None:
        """Test is_galled with tree (galled)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_galled(net) is True

    def test_is_galled_single_hybrid(self) -> None:
        """Test is_galled with single hybrid in its own blob (galled)."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(5, 4), (6, 4)],  # Both lead to hybrid 4
            undirected_edges=[
                (7, 5),
                (7, 6),
                (7, 9),  # Tree node 7 joins the blob to leaf 9
                (4, 8),  # Hybrid to tree node
                (5, 10),
                (6, 11),
                (8, 1),
                (8, 2),
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (9, {"label": "C"}),
                (10, {"label": "D"}),
                (11, {"label": "E"}),
            ],
        )
        assert is_galled(net) is True

    def test_is_galled_two_hybrids_in_one_blob(self) -> None:
        """
        Two hybrids in one blob, neither ancestral to the other (galled). An up-down path
        h1 <- a - c -> h2 exists, but that only shows a common ancestor (regression).
        """
        net = SemiDirectedPhyNetwork(
            directed_edges=[("a", "h1"), ("b", "h1"), ("c", "h2"), ("d", "h2")],
            undirected_edges=[
                ("a", "b"),
                ("a", "c"),
                ("b", "d"),
                ("c", "A"),
                ("d", "B"),
                ("h1", "C"),
                ("h2", "D"),
            ],
            nodes=[(x, {"label": x}) for x in "ABCD"],
        )
        assert is_galled(net) is True

    def test_is_galled_stacked_hybrids(self) -> None:
        """Test is_galled with stacked hybrids (not galled)."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                (5, 4),
                (6, 4),  # Both lead to hybrid 4
                (4, 7),
                (8, 7),  # Hybrid 4 and tree node 8 lead to hybrid 7
            ],
            undirected_edges=[
                (9, 5),
                (9, 6),
                (9, 12),  # Tree node 9 to leaf
                (5, 8),  # Tree node 8 below 5
                (8, 10),
                (7, 1),  # Hybrid 7 to leaf
                (6, 11),
            ],
            nodes=[
                (1, {"label": "A"}),
                (10, {"label": "B"}),
                (11, {"label": "C"}),
                (12, {"label": "D"}),
            ],
        )
        assert is_galled(net) is False

    def test_is_galled_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_galled(sdn.SDTREE_NON_BINARY_SMALL)

    def test_is_galled_matches_directed_on_fixtures(self) -> None:
        """
        For every directed fixture whose semi-directed network is binary, the
        semi-directed network is galled iff the directed network is.
        """
        from phylozoo.core.network import DirectedPhyNetwork
        from phylozoo.core.network.dnetwork.classifications import is_galled as d_is_galled
        from phylozoo.core.network.dnetwork.derivations import to_sd_network
        from tests.fixtures import directed_networks as dn

        outcomes = set()
        for dnet in vars(dn).values():
            if not isinstance(dnet, DirectedPhyNetwork) or dnet.number_of_nodes() < 2:
                continue
            sdnet = to_sd_network(dnet)
            if not is_binary(sdnet):
                continue
            result = is_galled(sdnet)
            assert result == d_is_galled(dnet)
            outcomes.add(result)
        assert outcomes == {True, False}


class TestIsStronglyTreechild:
    """Test cases for is_strongly_treechild function."""

    def test_strongly_treechild_empty_network(self) -> None:
        """Empty network is vacuously strongly tree-child."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_strongly_treechild(net) is True

    def test_strongly_treechild_single_node(self) -> None:
        """Single-node network is vacuously strongly tree-child."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[], undirected_edges=[], nodes=[(1, {"label": "A"})]
        )
        assert is_strongly_treechild(net) is True

    def test_strongly_treechild_tree(self) -> None:
        """Trees are strongly tree-child (every rooting is tree-child)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_strongly_treechild(net) is True

    def test_strongly_treechild_single_hybrid_fixture(self) -> None:
        """Single-hybrid binary network is strongly tree-child."""
        from tests.fixtures import sd_networks as sdn

        assert is_strongly_treechild(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY) is True

    def test_strongly_treechild_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_strongly_treechild(net)

    def test_strongly_treechild_raises_parallel_edges(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel"):
            is_strongly_treechild(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)


class TestIsStronglyTreechildMatchesRootings:
    """is_strongly_treechild agrees with checking rootings directly."""

    @staticmethod
    def _binary_fixtures_without_parallel_edges() -> list[SemiDirectedPhyNetwork]:
        from tests.fixtures import sd_networks as sdn

        return [
            net
            for net in vars(sdn).values()
            if isinstance(net, SemiDirectedPhyNetwork)
            and net.number_of_nodes() >= 3
            and is_binary(net)
            and not has_parallel_edges(net)
        ]

    @staticmethod
    def _all_rootings_treechild(net: SemiDirectedPhyNetwork, locations: list) -> bool:
        from phylozoo.core.network.dnetwork.classifications import is_treechild
        from phylozoo.core.network.sdnetwork.derivations import to_d_network

        return all(is_treechild(to_d_network(net, root_location=loc)) for loc in locations)

    def test_matches_every_edge_rooting_on_fixtures(self) -> None:
        """
        is_strongly_treechild is True iff every rooting on an edge (undirected or directed)
        is tree-child.
        """
        from phylozoo.core.network.sdnetwork.features import root_locations

        outcomes = set()
        for net in self._binary_fixtures_without_parallel_edges():
            _, undir_locs, dir_locs = root_locations(net)
            edge_locs = [*undir_locs, *dir_locs]
            assert edge_locs, "a semi-directed network with >= 3 nodes has an edge rooting"
            result = is_strongly_treechild(net)
            assert result == self._all_rootings_treechild(net, edge_locs)
            outcomes.add(result)
        assert outcomes == {True, False}

    def test_matches_every_rooting_on_fixtures(self) -> None:
        """
        is_strongly_treechild is True iff every rooting (on a vertex, an undirected edge or
        a directed edge) is tree-child.
        """
        from phylozoo.core.network.sdnetwork.features import root_locations

        outcomes = set()
        for net in self._binary_fixtures_without_parallel_edges():
            node_locs, undir_locs, dir_locs = root_locations(net)
            result = is_strongly_treechild(net)
            assert result == self._all_rootings_treechild(net, [*node_locs, *undir_locs, *dir_locs])
            outcomes.add(result)
        assert outcomes == {True, False}


class TestIsWeaklyTreechild:
    """Test cases for is_weakly_treechild function."""

    def test_weakly_treechild_empty_network(self) -> None:
        """Empty network is vacuously weakly tree-child."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_weakly_treechild(net) is True

    def test_weakly_treechild_tree(self) -> None:
        """Trees are weakly tree-child."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_weakly_treechild(net) is True

    def test_weakly_treechild_single_hybrid_fixture(self) -> None:
        """Single-hybrid binary network is weakly tree-child."""
        from tests.fixtures import sd_networks as sdn

        assert is_weakly_treechild(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY) is True

    def test_weakly_treechild_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_weakly_treechild(net)

    def test_weakly_treechild_raises_parallel_edges(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel"):
            is_weakly_treechild(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)

    def test_strongly_implies_weakly_treechild(self) -> None:
        """If strongly tree-child then weakly tree-child."""
        from tests.fixtures import sd_networks as sdn

        for net in [
            sdn.SDTREE_SMALL_BINARY,
            sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY,
            sdn.LEVEL_1_SDNETWORK_TWO_HYBRIDS_SEPARATE,
        ]:
            if not is_binary(net) or has_parallel_edges(net):
                continue
            if is_strongly_treechild(net):
                assert is_weakly_treechild(net)


class TestIsWeaklyTreechildFigure7:
    """
    Networks N2 and N3 of Fig. 7 of Holtgrefe et al. (Theory in Biosciences, 2026).
    """

    @staticmethod
    def _labels(names: list[str]) -> list:
        return [(name, {"label": name}) for name in names]

    def test_n2_is_weakly_but_not_strongly_treechild(self) -> None:
        """
        N2 has one omnian b. Only rootings on the directed edges leaving b are tree-child,
        since the root then becomes b's parent and b's undirected edge a child edge.
        """
        from phylozoo.core.network.dnetwork.classifications import is_treechild
        from phylozoo.core.network.sdnetwork.derivations import to_d_network
        from phylozoo.core.network.sdnetwork.features import root_locations

        net = SemiDirectedPhyNetwork(
            directed_edges=[("a8", "h7"), ("b", "h7"), ("c5", "h6"), ("b", "h6")],
            undirected_edges=[
                ("t", "a1"), ("a1", "a10"), ("a10", "a9"), ("a9", "a8"),
                ("t", "c2"), ("c2", "c3"), ("c3", "c4"), ("c4", "c5"), ("t", "b"),
                ("a1", "x1"), ("a10", "x10"), ("a9", "x9"), ("a8", "x8"), ("h7", "x7"),
                ("c2", "x2"), ("c3", "x3"), ("c4", "x4"), ("c5", "x5"), ("h6", "x6"),
            ],
            nodes=self._labels([f"x{i}" for i in range(1, 11)]),
        )  # fmt: skip
        assert is_weakly_treechild(net) is True
        assert is_strongly_treechild(net) is False

        _, undir_locs, dir_locs = root_locations(net)
        treechild_locs = {
            (u, v)
            for u, v, _key in [*undir_locs, *dir_locs]
            if is_treechild(to_d_network(net, root_location=(u, v, _key)))
        }
        assert treechild_locs == {("b", "h7"), ("b", "h6")}

    def test_n3_is_not_weakly_treechild(self) -> None:
        """
        N3 is not weakly tree-child: the undirected edge {r, o} joins the omnian o to the
        reticulation r.
        """
        net = SemiDirectedPhyNetwork(
            directed_edges=[
                ("p", "r"), ("q", "r"), ("o", "h5"), ("o", "h4"), ("a6", "h5"), ("c3", "h4"),
            ],
            undirected_edges=[
                ("r", "o"), ("p", "q2"), ("q2", "q"), ("p", "a8"), ("a8", "a7"), ("a7", "a6"),
                ("q", "c1"), ("c1", "c2"), ("c2", "c3"),
                ("a8", "x8"), ("a7", "x7"), ("a6", "x6"), ("h5", "x5"), ("h4", "x4"),
                ("c3", "x3"), ("c2", "x2"), ("c1", "x1"), ("q2", "x9"),
            ],
            nodes=self._labels([f"x{i}" for i in range(1, 10)]),
        )  # fmt: skip
        assert is_weakly_treechild(net) is False
        assert is_strongly_treechild(net) is False


class TestIsStronglyTreebased:
    """Test cases for is_strongly_treebased function."""

    def test_strongly_treebased_empty_network(self) -> None:
        """Empty network is vacuously strongly tree-based."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_strongly_treebased(net) is True

    def test_strongly_treebased_single_node(self) -> None:
        """Single-node network is vacuously strongly tree-based."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[], undirected_edges=[], nodes=[(1, {"label": "A"})]
        )
        assert is_strongly_treebased(net) is True

    def test_strongly_treebased_tree(self) -> None:
        """Trees are strongly tree-based (every rooting is tree-based)."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_strongly_treebased(net) is True

    def test_strongly_treebased_single_hybrid_fixture(self) -> None:
        """Single-hybrid binary network is strongly tree-based."""
        from tests.fixtures import sd_networks as sdn

        assert is_strongly_treebased(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY) is True

    def test_strongly_treebased_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_strongly_treebased(net)

    def test_strongly_treebased_raises_parallel_edges(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel"):
            is_strongly_treebased(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)


class TestIsWeaklyTreebased:
    """Test cases for is_weakly_treebased function."""

    def test_weakly_treebased_empty_network(self) -> None:
        """Empty network is vacuously weakly tree-based."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            net = SemiDirectedPhyNetwork(directed_edges=[], undirected_edges=[])
        assert is_weakly_treebased(net) is True

    def test_weakly_treebased_tree(self) -> None:
        """Trees are weakly tree-based."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_weakly_treebased(net) is True

    def test_weakly_treebased_single_hybrid_fixture(self) -> None:
        """Single-hybrid binary network is weakly tree-based."""
        from tests.fixtures import sd_networks as sdn

        assert is_weakly_treebased(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY) is True

    def test_weakly_treebased_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_weakly_treebased(net)

    def test_weakly_treebased_raises_parallel_edges(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel"):
            is_weakly_treebased(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)

    def test_weakly_treebased_uses_to_d_network_and_root_locations(self) -> None:
        """Verify implementation uses to_d_network and root_locations (edge rootings)."""
        from phylozoo.core.network.sdnetwork.features import root_locations
        from phylozoo.core.network.sdnetwork.derivations import to_d_network
        from phylozoo.core.network.dnetwork.classifications import is_treebased

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        _, undir_locs, dir_locs = root_locations(net)
        edge_locs = list(undir_locs) + list(dir_locs)
        assert len(edge_locs) > 0
        for loc in edge_locs:
            d_net = to_d_network(net, root_location=loc)
            assert is_treebased(d_net)
        assert is_weakly_treebased(net) is True

    def test_strongly_implies_weakly_treebased(self) -> None:
        """If strongly tree-based then weakly tree-based."""
        from tests.fixtures import sd_networks as sdn

        for net in [
            sdn.SDTREE_SMALL_BINARY,
            sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY,
            sdn.LEVEL_1_SDNETWORK_TWO_HYBRIDS_SEPARATE,
        ]:
            if not is_binary(net) or has_parallel_edges(net):
                continue
            if is_strongly_treebased(net):
                assert is_weakly_treebased(net)


class TestIsWeaklyNormal:
    """Test cases for is_weakly_normal."""

    def test_empty_and_single_node(self) -> None:
        """Empty and single-node networks are vacuously weakly normal."""
        from tests.fixtures import sd_networks as sdn

        assert is_weakly_normal(sdn.SDTREE_EMPTY) is True
        assert is_weakly_normal(sdn.SDTREE_SINGLE_NODE) is True

    def test_tree(self) -> None:
        """Trees are weakly normal."""
        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (4, {"label": "C"})],
        )
        assert is_weakly_normal(net) is True

    def test_level_1_is_weakly_normal(self) -> None:
        """A level-1 network has a normal rooting on an edge."""
        from tests.fixtures import sd_networks as sdn

        assert is_weakly_normal(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY) is True

    def test_parent_of_two_hybrids_is_not_weakly_normal(self) -> None:
        """A network with a parent of two hybrids has no tree-child rooting on an edge."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(5, 4), (6, 4), (5, 7), (8, 7)],
            undirected_edges=[(5, 6), (6, 8), (4, 1), (7, 2), (8, 3)],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"}), (3, {"label": "C"})],
        )
        assert is_weakly_normal(net) is False

    def test_raises_non_binary(self) -> None:
        """Raises PhyloZooNotImplementedError for non-binary networks."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError

        net = SemiDirectedPhyNetwork(
            undirected_edges=[(3, 1), (3, 2), (3, 4), (3, 5)],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (4, {"label": "C"}),
                (5, {"label": "D"}),
            ],
        )
        with pytest.raises(PhyloZooNotImplementedError, match="non-binary"):
            is_weakly_normal(net)

    def test_raises_parallel_edges(self) -> None:
        """Raises PhyloZooNotImplementedError for networks with parallel edges."""
        from phylozoo.utils.exceptions import PhyloZooNotImplementedError
        from tests.fixtures import sd_networks as sdn

        with pytest.raises(PhyloZooNotImplementedError, match="parallel"):
            is_weakly_normal(sdn.LEVEL_1_SDNETWORK_PARALLEL_EDGES)

    def test_matches_edge_rootings_on_fixtures(self) -> None:
        """
        On binary fixtures without parallel edges, is_weakly_normal is True iff some
        rooting on an edge (undirected or directed) is normal.
        """
        from phylozoo.core.network.dnetwork.classifications import is_normal
        from phylozoo.core.network.sdnetwork.derivations import to_d_network
        from phylozoo.core.network.sdnetwork.features import root_locations
        from tests.fixtures import sd_networks as sdn

        outcomes = set()
        for net in vars(sdn).values():
            if not isinstance(net, SemiDirectedPhyNetwork) or net.number_of_nodes() < 3:
                continue
            if not is_binary(net) or has_parallel_edges(net):
                continue
            _, undir_locs, dir_locs = root_locations(net)
            result = is_weakly_normal(net)
            assert result == any(
                is_normal(to_d_network(net, root_location=loc)) for loc in [*undir_locs, *dir_locs]
            )
            outcomes.add(result)
        assert outcomes == {True, False}


class TestIsOlp:
    """Test cases for is_olp() on semi-directed networks."""

    LEAVES = [(1, {"label": "A"}), (2, {"label": "B"}), (6, {"label": "C"}),
              (8, {"label": "D"}), (12, {"label": "E"})]  # fmt: skip

    def test_trees_and_small_networks(self) -> None:
        """Empty, single-node and tree networks are OLP."""
        from tests.fixtures import sd_networks as sdn

        assert is_olp(sdn.SDTREE_EMPTY)
        assert is_olp(sdn.SDTREE_SINGLE_NODE)
        assert is_olp(sdn.SDTREE_SMALL_BINARY)

    def test_level_1_network(self) -> None:
        """Level-1 networks are OLP."""
        from tests.fixtures import sd_networks as sdn

        assert is_olp(sdn.LEVEL_1_SDNETWORK_SINGLE_HYBRID_BINARY)

    def test_not_olp(self) -> None:
        """A blob that is a subdivided K_{2,3} with a leaf on each of its three paths."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(4, 5), (9, 11), (7, 5), (10, 11)],
            undirected_edges=[
                (3, 1), (3, 9), (3, 4), (4, 2), (9, 7), (7, 8), (5, 10), (10, 6), (11, 12),
            ],
            nodes=self.LEAVES,
        )  # fmt: skip
        assert not is_olp(net)

    def test_olp_level_2(self) -> None:
        """A level-2 network whose leaves all lie on one face."""
        net = SemiDirectedPhyNetwork(
            directed_edges=[(10, 11), (3, 5), (9, 11), (4, 5)],
            undirected_edges=[
                (10, 7), (10, 3), (3, 9), (7, 4), (7, 8), (9, 2), (4, 1), (5, 6), (11, 12),
            ],
            nodes=self.LEAVES,
        )  # fmt: skip
        assert is_olp(net)

    def test_fixtures(self) -> None:
        """
        On all semi-directed fixtures, an OLP network has an embedding with all leaves on
        one face, and a network with an OLP rooting on an edge is OLP.
        """
        from phylozoo.core.network.dnetwork.classifications import is_olp as d_is_olp
        from phylozoo.core.network.sdnetwork.derivations import to_d_network
        from phylozoo.core.network.sdnetwork.features import root_locations
        from tests.core.network.dnetwork.test_classifications import _has_face_with_all
        from tests.fixtures import sd_networks as sdn

        for net in vars(sdn).values():
            if not isinstance(net, SemiDirectedPhyNetwork) or net.number_of_nodes() < 3:
                continue
            result = is_olp(net)
            edges = list(net._graph._directed.edges()) + list(net._graph._undirected.edges())
            if result:
                assert _has_face_with_all(edges, set(net.leaves))
            _, undir_locs, dir_locs = root_locations(net)
            edge_locs = [*undir_locs, *dir_locs]
            if any(d_is_olp(to_d_network(net, root_location=loc)) for loc in edge_locs):
                assert result
