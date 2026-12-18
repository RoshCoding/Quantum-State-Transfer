"""Property tests for graph builders, backends and graph disorder (Hypothesis).

Example counts come from the profile in ``conftest.py``: ``ci`` (default) or ``deep``.
"""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
from hypothesis import given
from hypothesis import strategies as st

from qst_transfer.evolve import evolve
from qst_transfer.graphs import from_edges
from qst_transfer.hamiltonian import add_coupling_noise

pytestmark = pytest.mark.property

weights_st = st.floats(min_value=-2.0, max_value=2.0, allow_nan=False)
seeds = st.integers(min_value=0, max_value=2**32 - 1)


@st.composite
def graphs(draw, max_n: int = 12):
    """A random simple graph: (n, unique undirected edges, weights, on-site energies)."""
    n = draw(st.integers(min_value=2, max_value=max_n))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    chosen = draw(st.lists(st.sampled_from(pairs), unique=True, max_size=len(pairs)))
    # Random orientation: (i, j) and (j, i) describe the same undirected edge.
    flips = draw(st.lists(st.booleans(), min_size=len(chosen), max_size=len(chosen)))
    edges = [(j, i) if f else (i, j) for (i, j), f in zip(chosen, flips, strict=True)]
    w = draw(st.lists(weights_st, min_size=len(edges), max_size=len(edges)))
    onsite = draw(st.lists(weights_st, min_size=n, max_size=n))
    return n, edges, w, onsite


def _random_state(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    psi = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    return psi / np.linalg.norm(psi)


@given(graph=graphs())
def test_from_edges_equals_hand_built_and_is_symmetric(graph):
    n, edges, w, onsite = graph
    H = from_edges(n, edges, w, onsite)
    expected = np.diag(np.array(onsite, dtype=float))
    for (i, j), wij in zip(edges, w, strict=True):
        expected[i, j] = expected[j, i] = wij
    assert np.array_equal(H, expected)
    assert np.array_equal(from_edges(n, edges, w, onsite, sparse=True).toarray(), H)


@given(graph=graphs(), data=st.data())
def test_from_edges_rejects_a_repeated_pair(graph, data):
    n, edges, w, _ = graph
    if not edges:
        return
    i, j = data.draw(st.sampled_from(edges))
    with pytest.raises(ValueError, match="more than once"):
        from_edges(n, [*edges, (j, i)], [*w, 1.0])


@given(
    graph=graphs(),
    seed=seeds,
    times=st.lists(st.floats(min_value=-10.0, max_value=10.0), min_size=1, max_size=6),
)
def test_dense_and_sparse_backends_agree_on_random_graphs(graph, seed, times):
    n, edges, w, onsite = graph
    H = from_edges(n, edges, w, onsite, sparse=True)
    psi0 = _random_state(n, seed)
    dense = evolve(H, psi0, times, backend="dense")
    sparse = evolve(H, psi0, times, backend="sparse")
    assert np.max(np.abs(dense - sparse)) < 1e-10
    assert np.allclose(np.linalg.norm(sparse, axis=1), 1.0, rtol=0, atol=1e-12)


@given(graph=graphs(), seed=seeds, sigma=st.floats(min_value=0.0, max_value=0.5))
def test_noise_keeps_pattern_symmetry_and_diagonal(graph, seed, sigma):
    n, edges, w, onsite = graph
    H = from_edges(n, edges, w, onsite)
    noisy = add_coupling_noise(H, sigma, rng=seed)
    noisy_sparse = add_coupling_noise(sp.csr_array(H), sigma, rng=seed)
    assert np.array_equal(noisy, noisy.T)
    assert np.array_equal(np.diag(noisy), np.diag(H))
    assert np.array_equal(noisy_sparse.toarray(), noisy)
    # A bond can only become zero if 1 + sigma * xi is exactly zero, which never happens here.
    assert np.array_equal(np.triu(noisy, 1) != 0, np.triu(H, 1) != 0)
