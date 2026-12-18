"""This file is for testing to ensure that the physics is working properly."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import comb

from qst_transfer.analysis import bessel_reference, peak_transfer, probabilities
from qst_transfer.evolve import evolve, site_state
from qst_transfer.hamiltonian import perfect_chain, uniform_chain


def test_norm_conserved():
    H = uniform_chain(64)
    t = np.linspace(0, 50, 500, endpoint=False)
    P = probabilities(evolve(H, site_state(64), t))
    assert np.allclose(P.sum(axis=1), 1.0, atol=1e-10)


def test_perfect_transfer_at_pi():
    P = probabilities(evolve(perfect_chain(64), site_state(64), np.array([np.pi])))
    assert P[0, -1] > 1 - 1e-9 and P[0, 0] < 1e-9


def test_perfect_revival_at_2pi():
    P = probabilities(evolve(perfect_chain(64), site_state(64), np.array([2 * np.pi])))
    assert P[0, 0] > 1 - 1e-9


def test_uniform_matches_bessel_before_reflection():
    J = 10.0
    H = uniform_chain(64, coupling=J)
    for t in (0.1, 0.5, 1.0):
        P = probabilities(evolve(H, site_state(64), np.array([t])))[0]
        assert np.abs(P - bessel_reference(64, J, t)).max() < 1e-8


def test_uniform_never_transfers_well():
    t = np.arange(0, 50, 0.1)
    P = probabilities(evolve(uniform_chain(64), site_state(64), t))
    assert peak_transfer(P, t)[0] < 0.5


def test_peak_transfer_reports_value_and_time_of_maximum():
    times = np.array([0.0, 0.5, 1.0, 1.5])
    P = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.2, 0.7, 0.1],
            [0.1, 0.3, 0.6],
            [0.5, 0.1, 0.4],
        ]
    )
    assert peak_transfer(P, times) == (0.6, 1.0)
    assert peak_transfer(P, times, target=1) == (0.7, 0.5)
    assert peak_transfer(P, times, target=0) == (1.0, 0.0)


def test_peak_transfer_rejects_mismatched_shapes():
    times = np.arange(4) * 0.5
    with pytest.raises(ValueError, match="P must have shape"):
        peak_transfer(np.ones(4), times)  # one site's column, not the (times, N) array
    with pytest.raises(ValueError, match="P must have shape"):
        peak_transfer(np.ones((3, 2)), times)


def test_perfect_chain_binomial_law():
    n = 12
    times = np.array([0.4, 1.3, 2.2, 3.0])
    P = probabilities(evolve(perfect_chain(n), site_state(n), times))
    sites = np.arange(n)
    for row, t in zip(P, times, strict=True):
        expected = (
            comb(n - 1, sites)
            * (np.sin(t / 2) ** (2 * sites))
            * (np.cos(t / 2) ** (2 * (n - 1 - sites)))
        )
        assert np.allclose(row, expected, atol=1e-12)

    P3 = probabilities(evolve(perfect_chain(3), site_state(3), np.array([np.pi / 2])))[0]
    assert np.allclose(P3, [0.25, 0.5, 0.25], atol=1e-12)


def test_evolve_complex_hermitian_matches_expm():
    rng = np.random.default_rng(3)
    A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    H = A + A.conj().T
    times = np.array([0.0, 0.7, 2.3])
    psi_t = evolve(H, site_state(6, 2), times)
    for t, row in zip(times, psi_t, strict=True):
        assert np.allclose(row, expm(-1j * t * H) @ site_state(6, 2), atol=1e-12)


def test_public_api_exports_resolve():
    import qst_transfer

    for name in qst_transfer.__all__:
        assert hasattr(qst_transfer, name), name
    assert len(qst_transfer.__all__) == len(set(qst_transfer.__all__))
