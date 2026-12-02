"""
Tests for the ``to_sd_network`` conversion utility.
"""

from typing import Set, Tuple

import pytest

from phylozoo.core.network import DirectedPhyNetwork, SemiDirectedPhyNetwork
from phylozoo.core.network.dnetwork.derivations import to_sd_network


class TestToSDNetwork:
    """Tests for converting directed phylogenetic networks to semi-directed networks."""

    def test_root_suppression_merges_branch_lengths(self) -> None:
        """
        A root with degree 2 is suppressed; branch lengths on its edges are merged (summed).
        """
        dnet = DirectedPhyNetwork(
            edges=[
                {"u": 3, "v": 1, "branch_length": 0.5},
                {"u": 3, "v": 2, "branch_length": 0.7},
            ],
            nodes=[(1, {"label": "A"}), (2, {"label": "B"})],
        )

        sdnet = to_sd_network(dnet)
        assert isinstance(sdnet, SemiDirectedPhyNetwork)

        # Root (3) should be suppressed; only leaves remain with one undirected edge.
        assert 3 not in sdnet._graph.nodes()
        undirected_data = sdnet._graph._undirected.get_edge_data(1, 2)
        assert undirected_data is not None
        # Expect a single edge with merged branch_length = 0.5 + 0.7
        key = next(iter(undirected_data))
        assert pytest.approx(undirected_data[key].get("branch_length", 0.0)) == 1.2
        # Taxa preserved
        assert sdnet.taxa == {"A", "B"}

    def test_hybrid_edges_remain_directed_after_lsa_and_suppression(self) -> None:
        """
        Hybrid edges stay directed and tree edges become undirected after LSA conversion and suppression.
        """
        # Network where LSA is below the root; root will be suppressed after undirecting tree edges.
        dnet = DirectedPhyNetwork(
            edges=[
                (7, 5),
                (7, 6),
                {"u": 5, "v": 4, "gamma": 0.55},
                {"u": 6, "v": 4, "gamma": 0.45},
                (5, 8),
                (6, 9),
                (4, 10),
                (10, 1),
                (10, 2),
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (8, {"label": "C"}),
                (9, {"label": "D"}),
            ],
        )

        sdnet = to_sd_network(dnet)

        # Directed (hybrid) edges should be exactly into node 4
        directed_edges: Set[Tuple[int, int]] = {
            (u, v) for u, v, _ in sdnet._graph._directed.edges(keys=True)
        }
        assert directed_edges == {(5, 4), (6, 4)}

        # Undirected tree edges should connect remaining tree/leaf nodes (root 7 suppressed)
        undirected_edges: Set[Tuple[int, int]] = {
            (min(u, v), max(u, v)) for u, v, k in sdnet.tree_edges
        }
        expected_undirected = {
            (min(4, 10), max(4, 10)),
            (min(5, 6), max(5, 6)),
            (min(1, 10), max(1, 10)),
            (min(2, 10), max(2, 10)),
            (min(8, 5), max(8, 5)),
            (min(9, 6), max(9, 6)),
        }
        assert undirected_edges == expected_undirected

        # Taxa preserved
        assert sdnet.taxa == {"A", "B", "C", "D"}

    def test_branch_lengths_preserved_below_lsa(self) -> None:
        """
        After converting to the LSA network, edges below the LSA retain their attributes.
        """
        dnet = DirectedPhyNetwork(
            edges=[
                (7, 5),
                (7, 6),
                {"u": 5, "v": 4, "gamma": 0.6},
                {"u": 6, "v": 4, "gamma": 0.4},
                {"u": 4, "v": 10, "branch_length": 0.3},
                {"u": 10, "v": 1, "branch_length": 0.4},
                {"u": 10, "v": 2, "branch_length": 0.5},
                (5, 11),  # ensure tree node 5 has out-degree >= 2
                (6, 12),  # ensure tree node 6 has out-degree >= 2
            ],
            nodes=[
                (1, {"label": "A"}),
                (2, {"label": "B"}),
                (11, {"label": "C"}),
                (12, {"label": "D"}),
            ],
        )

        sdnet = to_sd_network(dnet)

        # Edge (10,1) should be undirected with preserved branch_length
        data_10_1 = sdnet._graph._undirected.get_edge_data(10, 1)
        assert data_10_1 is not None
        key_10_1 = next(iter(data_10_1))
        assert pytest.approx(data_10_1[key_10_1].get("branch_length", 0.0)) == 0.4

        # Edge (10,2) branch_length preserved
        data_10_2 = sdnet._graph._undirected.get_edge_data(10, 2)
        assert data_10_2 is not None
        key_10_2 = next(iter(data_10_2))
        assert pytest.approx(data_10_2[key_10_2].get("branch_length", 0.0)) == 0.5

        # Hybrid edges remain directed
        directed_edges: Set[Tuple[int, int]] = {
            (u, v) for u, v, _ in sdnet._graph._directed.edges(keys=True)
        }
        assert directed_edges == {(5, 4), (6, 4)}


class TestToSDNetworkGamma:
    """Gamma values on hybrid edges survive root suppression (regression)."""

    # Rooted network whose LSA has a hybrid child: suppressing the LSA merges a tree edge
    # with an outgoing hybrid edge.
    ENEWICK = (
        "(((((l3:0.147346075,t8:0.147346075):1.773607105)#H8:0::0.5831863447,"
        "(t3:0.139698741,l4:0.139698741):1.781254439):0.100809606,"
        "#H8:0.100809606::0.4168136553):1.354497721);"
    )

    @staticmethod
    def _assert_gamma_invariant(sdnet: SemiDirectedPhyNetwork) -> None:
        incoming: dict = {}
        for _u, v, _k, data in sdnet._graph._directed.edges(keys=True, data=True):
            incoming.setdefault(v, []).append(data.get("gamma"))
        for node, gammas in incoming.items():
            assert len(gammas) >= 2, f"directed edge into non-hybrid node {node}"
            assert all(g is not None for g in gammas), f"partial gamma at {node}: {gammas}"
            assert sum(gammas) == pytest.approx(1.0)

    def test_merged_edge_keeps_hybrid_gamma(self) -> None:
        """The edge created by suppressing the LSA keeps the hybrid edge's gamma."""
        dnet = DirectedPhyNetwork.from_string(self.ENEWICK, format="enewick")
        sdnet = to_sd_network(dnet)

        edges = sorted(
            (data.get("gamma"), data.get("branch_length"))
            for _u, _v, _k, data in sdnet._graph._directed.edges(keys=True, data=True)
        )
        assert len(edges) == 2
        assert edges[0][0] == pytest.approx(0.4168136553)
        assert edges[0][1] == pytest.approx(0.201619212)
        assert edges[1][0] == pytest.approx(0.5831863447)
        assert edges[1][1] == pytest.approx(0.0)
        self._assert_gamma_invariant(sdnet)
