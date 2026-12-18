"""Tests for the graph builders: structure, sparse/dense agreement and input validation.

Physics oracles (rings, grids, trees, hypercubes) are in ``test_graph_oracles.py``.
"""

from __future__ import annotations

import sys

import networkx as nx
import numpy as np
import pytest
import scipy.sparse as sp

from qst_transfer.graphs import (
    balanced_tree,
    from_edges,
    from_networkx,
    grid_graph,
    hypercube_graph,
    path_graph,
    ring_graph,
)
from qst_transfer.hamiltonian import perfect_chain, perfect_couplings, uniform_chain

BUILDERS = [
    lambda s: from_edges(4, [(0, 1), (2, 1), (3, 0)], [0.5, -1.0, 2.0], [0.1, 0, 0, 0.3], sparse=s),
    lambda s: path_graph(6, perfect_couplings(6), sparse=s),
    lambda s: ring_graph(5, 0.7, sparse=s),
    lambda s: grid_graph(4, 3, jx=[1.0, 2.0, 3.0], jy=[0.5, 0.25], sparse=s),
    lambda s: balanced_tree(3, 2, 1.5, sparse=s),
    lambda s: hypercube_graph(4, 0.9, sparse=s),
    lambda s: from_networkx(nx.petersen_graph(), sparse=s)[0],
]


@pytest.mark.parametrize("build", BUILDERS)
def test_sparse_equals_dense_and_types(build):
    dense, sparse = build(False), build(True)
    assert isinstance(dense, np.ndarray) and dense.dtype == float
    assert isinstance(sparse, sp.csr_array)
    assert np.array_equal(sparse.toarray(), dense)
    assert np.array_equal(dense, dense.T)


def test_from_edges_matches_hand_built_matrix():
    H = from_edges(4, [(0, 1), (2, 1), (3, 0)], [0.5, -1.0, 2.0], [0.1, 0.0, 0.0, 0.3])
    expected = np.array(
        [
            [0.1, 0.5, 0.0, 2.0],
            [0.5, 0.0, -1.0, 0.0],
            [0.0, -1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0, 0.3],
        ]
    )
    assert np.array_equal(H, expected)
    assert np.array_equal(
        from_edges(3, [(0, 1)], onsite=2.0),
        np.array([[2.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 2.0]]),
    )
    assert np.array_equal(from_edges(2, []), np.zeros((2, 2)))


def test_from_edges_keeps_explicit_zero_weight():
    H = from_edges(3, [(0, 1), (1, 2)], [1.0, 0.0], sparse=True)
    assert H.nnz == 4
    assert H.toarray()[1, 2] == 0.0


@pytest.mark.parametrize(
    ("kwargs", "error", "match"),
    [
        ({"edges": [(0, 3)]}, ValueError, "outside"),
        ({"edges": [(-1, 1)]}, ValueError, "outside"),
        ({"edges": [(1, 1)]}, ValueError, "self-loop"),
        ({"edges": [(0, 1), (1, 0)]}, ValueError, "more than once"),
        ({"edges": [(0, 1), (0, 1)]}, ValueError, "more than once"),
        ({"edges": [(0, 1), (1, 2)], "weights": [1.0]}, ValueError, "length 2"),
        ({"edges": [(0, 1)], "weights": [np.nan]}, ValueError, "finite"),
        ({"edges": [(0, 1)], "weights": [1j]}, TypeError, "real"),
        ({"edges": [(0, 1)], "onsite": [1.0, 2.0]}, ValueError, "length 3"),
        ({"edges": [(0, 1, 2)]}, ValueError, "shape"),
        ({"edges": [(0.0, 1.0)]}, TypeError, "integers"),
    ],
)
def test_from_edges_rejects_bad_input(kwargs, error, match):
    with pytest.raises(error, match=match):
        from_edges(3, **kwargs)


def test_from_edges_rejects_bad_size():
    with pytest.raises(ValueError, match="at least 1"):
        from_edges(0, [])
    with pytest.raises(TypeError, match="integer"):
        from_edges(2.0, [(0, 1)])


def test_path_graph_matches_chain_builders():
    assert np.array_equal(path_graph(7, perfect_couplings(7, 1.3)), perfect_chain(7, 1.3))
    assert np.array_equal(path_graph(5, 10.0), uniform_chain(5, 10.0, onsite=0.0))
    assert np.array_equal(path_graph(1), np.zeros((1, 1)))
    with pytest.raises(ValueError, match="length 4"):
        path_graph(5, [1.0, 2.0])


def test_ring_graph_structure():
    H = ring_graph(6, 0.4)
    assert H[0, 5] == H[5, 0] == 0.4
    assert np.array_equal(H.sum(axis=1), np.full(6, 0.8))
    with pytest.raises(ValueError, match="at least 3"):
        ring_graph(2)


def test_grid_graph_index_convention():
    lx, ly = 4, 3
    jx, jy = np.array([1.0, 2.0, 3.0]), np.array([0.5, 0.25])
    H = grid_graph(lx, ly, jx=jx, jy=jy)
    edges, weights = [], []
    for y in range(ly):
        for x in range(lx):
            if x + 1 < lx:
                edges.append((x + lx * y, x + 1 + lx * y))
                weights.append(jx[x])
            if y + 1 < ly:
                edges.append((x + lx * y, x + lx * (y + 1)))
                weights.append(jy[y])
    assert np.array_equal(H, from_edges(lx * ly, edges, weights))
    assert np.array_equal(grid_graph(5, 1), path_graph(5))
    assert np.array_equal(grid_graph(1, 5, jy=2.0), path_graph(5, 2.0))


def test_balanced_tree_structure():
    H = balanced_tree(2, 3)
    assert H.shape == (15, 15)
    assert np.count_nonzero(np.triu(H)) == 14  # a tree has n - 1 bonds
    assert np.array_equal(np.nonzero(H[0])[0], [1, 2])  # root's children
    assert np.array_equal(np.nonzero(H[2])[0], [0, 5, 6])  # parent and children of node 2
    assert np.array_equal(balanced_tree(1, 4, 0.5), path_graph(5, 0.5))
    assert balanced_tree(3, 3).shape == (40, 40)


def test_hypercube_graph_structure():
    d = 4
    H = hypercube_graph(d)
    assert H.shape == (16, 16)
    i, j = np.nonzero(H)
    assert np.all(np.array([bin(x).count("1") for x in i ^ j]) == 1)  # differ in one bit
    assert np.array_equal(H.sum(axis=1), np.full(16, float(d)))
    assert np.array_equal(hypercube_graph(1, 2.0), path_graph(2, 2.0))


def test_from_networkx_matches_path_and_returns_node_order():
    G = nx.relabel_nodes(nx.path_graph(5), {k: f"q{k}" for k in range(5)})
    H, nodes = from_networkx(G)
    assert nodes == ["q0", "q1", "q2", "q3", "q4"]
    assert np.array_equal(H, path_graph(5))
    H_rev, nodes_rev = from_networkx(G, nodelist=nodes[::-1])
    assert nodes_rev == nodes[::-1]
    assert np.array_equal(H_rev, path_graph(5))  # a reversed path is still a path


def test_from_networkx_weights_and_onsite():
    G = nx.Graph()
    G.add_edge("a", "b", weight=2.0, J=7.0)
    G.add_edge("b", "c")  # no weight attribute: counts as 1
    G.nodes["a"]["eps"] = 0.5
    H, nodes = from_networkx(G, onsite="eps")
    assert nodes == ["a", "b", "c"]
    assert np.array_equal(H, from_edges(3, [(0, 1), (1, 2)], [2.0, 1.0], [0.5, 0.0, 0.0]))
    H_j, _ = from_networkx(G, weight="J", onsite=[1.0, 2.0, 3.0])
    assert np.array_equal(H_j, from_edges(3, [(0, 1), (1, 2)], [7.0, 1.0], [1.0, 2.0, 3.0]))
    H_one, _ = from_networkx(G, weight=None)
    assert np.array_equal(H_one, from_edges(3, [(0, 1), (1, 2)]))


def test_from_networkx_grid_relabelled_matches_grid_graph():
    lx, ly = 3, 4
    G = nx.grid_2d_graph(lx, ly)  # nodes are (x, y)
    order = [(x, y) for y in range(ly) for x in range(lx)]  # index x + lx * y
    H, nodes = from_networkx(G, nodelist=order)
    assert nodes == order
    assert np.array_equal(H, grid_graph(lx, ly))


@pytest.mark.parametrize(
    ("graph", "match"),
    [
        (nx.DiGraph([(0, 1)]), "directed"),
        (nx.MultiGraph([(0, 1), (0, 1)]), "multigraph"),
        (nx.Graph([(0, 1), (1, 1)]), "self-loop"),
    ],
)
def test_from_networkx_rejects_unsupported_graphs(graph, match):
    with pytest.raises(ValueError, match=match):
        from_networkx(graph)


def test_from_networkx_rejects_bad_nodelist():
    G = nx.path_graph(3)
    for nodelist in ([0, 1], [0, 1, 1], [0, 1, 5]):
        with pytest.raises(ValueError, match="exactly once"):
            from_networkx(G, nodelist=nodelist)


def test_from_networkx_missing_networkx_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "networkx", None)
    with pytest.raises(ImportError, match=r"qst-transfer\[graphs\]"):
        from_networkx(object())
