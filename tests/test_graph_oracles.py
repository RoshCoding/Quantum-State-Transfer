"""Exact physics checks for transfer on graphs (each test compares with a closed form)."""

from __future__ import annotations

import numpy as np
import pytest

from qst_transfer.analysis import bessel_reference, probabilities, ring_reference
from qst_transfer.evolve import evolve, site_state
from qst_transfer.graphs import balanced_tree, grid_graph, hypercube_graph, path_graph, ring_graph
from qst_transfer.hamiltonian import perfect_couplings


def _probs(H, start: int, times, backend: str = "dense") -> np.ndarray:
    return probabilities(evolve(H, site_state(H.shape[0], start), np.atleast_1d(times), backend))


@pytest.mark.parametrize("n", [5, 8, 12])
@pytest.mark.parametrize("t", [0.3, 1.0, 2.5])
def test_ring_matches_image_sum(n, t):
    J = 1.3
    P = _probs(ring_graph(n, J), 0, t)[0]
    assert np.max(np.abs(P - ring_reference(n, J, t))) < 1e-12


@pytest.mark.parametrize(("n", "t"), [(3, 50.0), (7, 10.0), (12, 500.0)])
def test_ring_reference_is_normalized_at_long_times(n, t):
    """Many wraps around the ring: the image sum must still keep every term it needs."""
    assert abs(ring_reference(n, 1.0, t).sum() - 1) < 1e-12
    assert np.max(np.abs(ring_reference(n, 1.0, t) - _probs(ring_graph(n), 0, t)[0])) < 1e-12


def test_ring_reference_rejects_small_rings():
    with pytest.raises(ValueError, match="at least 3"):
        ring_reference(2, 1.0, 1.0)


def test_four_ring_transfers_to_opposite_site():
    """Eigenvalues 2J, 0, -2J, 0: the opposite amplitude is (cos 2Jt - 1)/2."""
    J = 0.7
    P = _probs(ring_graph(4, J), 0, [np.pi / (2 * J), np.pi / J])
    assert 1 - P[0, 2] < 1e-12
    assert 1 - P[1, 0] < 1e-12  # and back home at pi / J


@pytest.mark.parametrize(("n", "period"), [(3, 2 * np.pi / 3), (4, np.pi), (6, 2 * np.pi)])
def test_ring_revivals_for_integer_spectra(n, period):
    """Only rings with n = 3, 4, 6 have integer spectra, so only they revive exactly."""
    J = 0.9
    P = _probs(ring_graph(n, J), 0, [period / J, 5 * period / J])
    assert np.all(1 - P[:, 0] < 1e-12)


@pytest.mark.parametrize("d", [1, 2, 3, 4, 5])
def test_hypercube_transfers_between_opposite_corners(d):
    """The d-cube is a product of d two-site chains, each transferring at pi / (2J)."""
    J = 0.8
    P = _probs(hypercube_graph(d, J, sparse=True), 0, np.pi / (2 * J), backend="sparse")
    assert 1 - P[0, -1] < 1e-12


def test_uniform_grid_is_a_product_of_bessel_chains():
    """Before reflection each direction is a semi-infinite chain: P(x, y) = P_x(x) P_y(y)."""
    jx, jy, t = 1.0, 0.6, 3.0
    P = _probs(grid_graph(30, 30, jx, jy), 0, t)[0]
    expected = np.outer(bessel_reference(30, jy, t), bessel_reference(30, jx, t)).ravel()
    assert np.max(np.abs(P - expected)) < 1e-12


def test_christandl_grid_transfers_corner_to_corner():
    J = perfect_couplings(8)
    P = _probs(grid_graph(8, 8, jx=J, jy=J), 0, np.pi)[0]
    assert 1 - P[-1] < 1e-12


def test_rectangular_christandl_grid_with_different_speeds():
    """lam_x = 1 arrives at odd multiples of pi; lam_y = 1/3 first arrives at 3 pi."""
    H = grid_graph(6, 4, jx=perfect_couplings(6, 1.0), jy=perfect_couplings(4, 1 / 3))
    P = _probs(H, 0, [np.pi, 3 * np.pi])
    assert P[0, -1] < 0.5
    assert 1 - P[1, -1] < 1e-12


@pytest.mark.parametrize("branching", [2, 3])
def test_tree_from_root_reduces_to_a_path(branching):
    """From the root, each level acts as one site and levels couple with J sqrt(b)."""
    depth, J = 3, 0.7
    times = np.linspace(0.0, 6.0, 13)
    P = _probs(balanced_tree(branching, depth, J), 0, times)
    sizes = [branching**level for level in range(depth + 1)]
    edges = np.cumsum([0, *sizes])
    levels = np.stack(
        [P[:, a:b].sum(axis=1) for a, b in zip(edges[:-1], edges[1:], strict=True)], axis=1
    )
    P_path = _probs(path_graph(depth + 1, J * np.sqrt(branching)), 0, times)
    assert np.max(np.abs(levels - P_path)) < 1e-12
