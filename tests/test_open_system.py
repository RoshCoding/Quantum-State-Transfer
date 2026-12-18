"""Tests for open-system evolution (dephasing and loss) in ``qst_transfer.open_system``."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.special import comb

from qst_transfer import (
    FidelityAtTime,
    average_fidelity,
    evolve,
    perfect_chain,
    site_state,
    vacuum_coherence,
)
from qst_transfer.open_system import evolve_open, lindblad_generator, populations
from qst_transfer.units import dephasing_rate, loss_rate


def _random_hermitian(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (A + A.conj().T) / 2


def test_zero_rates_reproduce_unitary_evolution():
    H = perfect_chain(8)
    t = np.linspace(0, np.pi, 32)
    psi = evolve(H, site_state(8), t)
    rho = evolve_open(H, site_state(8), t)
    expected = np.einsum("ti,tj->tij", psi, psi.conj())
    assert np.max(np.abs(rho - expected)) < 1e-10


def test_generator_matches_the_lindblad_equation_integrated_directly():
    """Independent check: integrate the matrix ODE with explicit P_j and K, no vectorizing."""
    n = 5
    H = _random_hermitian(n, 1)
    rng = np.random.default_rng(2)
    gamma, kappa = rng.uniform(0, 1, n), rng.uniform(0, 0.5, n)
    rho0 = np.zeros((n, n), complex)
    rho0[0, 0] = 1.0

    def rhs(_t, y):
        r = y.reshape(n, n)
        out = -1j * (H @ r - r @ H)
        for j in range(n):
            P = np.zeros((n, n))
            P[j, j] = 1.0
            out += gamma[j] * (P @ r @ P - 0.5 * (P @ r + r @ P))
        K = np.diag(kappa)
        return (out - 0.5 * (K @ r + r @ K)).ravel()

    t = np.linspace(0, 3, 7)
    ref = solve_ivp(rhs, (0, 3), rho0.ravel(), t_eval=t, rtol=1e-12, atol=1e-13)
    got = evolve_open(H, rho0, t, dephasing=gamma, loss=kappa)
    assert np.max(np.abs(got - ref.y.T.reshape(-1, n, n))) < 1e-10


@pytest.mark.parametrize("gamma", [0.0, 1.0, 4.0, 5.0])
def test_two_site_dephasing_closed_form(gamma):
    """z = rho_00 - rho_11 obeys z'' + gamma z' + 4 J^2 z = 0 with z(0) = 1, z'(0) = 0."""
    J = 1.0
    t = np.linspace(0, 6, 61)
    w = np.sqrt(complex(4 * J * J - gamma * gamma / 4))
    if gamma == 4 * J:  # critical damping: the limit of the general formula
        z = np.exp(-gamma * t / 2) * (1 + gamma * t / 2)
    else:
        z = (np.exp(-gamma * t / 2) * (np.cos(w * t) + gamma / (2 * w) * np.sin(w * t))).real
    H = np.array([[0.0, J], [J, 0.0]])
    P0 = populations(evolve_open(H, site_state(2), t, dephasing=gamma))[:, 0]
    assert np.max(np.abs(P0 - (1 + z) / 2)) < 1e-9


def test_dephasing_keeps_a_valid_density_matrix():
    H = perfect_chain(8)
    t = np.linspace(0, 2 * np.pi, 9)
    rho = evolve_open(H, site_state(8), t, dephasing=0.3)
    assert np.max(np.abs(np.trace(rho, axis1=1, axis2=2) - 1)) < 1e-10
    assert np.max(np.abs(rho - rho.conj().transpose(0, 2, 1))) < 1e-10
    assert min(np.linalg.eigvalsh(r).min() for r in rho) > -1e-12


def test_loss_decays_the_trace_exponentially():
    H = perfect_chain(8)
    t = np.linspace(0, 5, 11)
    rho = evolve_open(H, site_state(8), t, dephasing=0.3, loss=0.2)
    assert np.max(np.abs(np.trace(rho, axis1=1, axis2=2).real - np.exp(-0.2 * t))) < 1e-10


def test_dephasing_lowers_perfect_transfer_monotonically():
    H = perfect_chain(8)
    p = [
        populations(evolve_open(H, site_state(8), np.pi, dephasing=g))[0, -1] for g in (0, 0.1, 0.3)
    ]
    assert p[0] == pytest.approx(1.0, abs=1e-10)
    assert p[0] > p[1] > p[2]


def test_input_forms_and_time_order():
    H = perfect_chain(6) + np.diag(np.linspace(0, 1, 6))
    psi = (site_state(6, 0) + 1j * site_state(6, 2)) / np.sqrt(2)
    rho0 = np.outer(psi, psi.conj())
    t = np.array([1.5, 0.0, 0.7, 0.7, 2.0])
    ref = evolve_open(H, rho0, np.sort(t), dephasing=0.2)
    got = evolve_open(H, psi, t, dephasing=0.2)  # state vector, unsorted times with a repeat
    assert (
        np.max(np.abs(got - ref[np.argsort(np.argsort(t, kind="stable"), kind="stable")])) < 1e-12
    )
    fortran = evolve_open(H, np.asfortranarray(rho0), t, dephasing=0.2)
    assert np.array_equal(fortran, evolve_open(H, rho0, t, dephasing=0.2))
    single = evolve_open(H, psi, 0.7, dephasing=0.2)
    assert single.shape == (1, 6, 6)
    assert np.max(np.abs(single[0] - got[2])) < 1e-12
    sparse = evolve_open(sp.csr_array(H), psi, t, dephasing=0.2)
    assert np.max(np.abs(sparse - got)) < 1e-12


def test_complex_hermitian_h_and_per_site_rates():
    H = _random_hermitian(4, 7)
    gamma = np.array([0.0, 0.5, 1.0, 0.2])
    rho = evolve_open(H, site_state(4), np.linspace(0, 2, 5), dephasing=gamma)
    assert np.max(np.abs(np.trace(rho, axis1=1, axis2=2) - 1)) < 1e-10
    G = lindblad_generator(H, gamma, 0.1)
    assert isinstance(G, sp.csr_array) and G.shape == (16, 16)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"times": -0.1}, "times must be"),
        ({"times": np.nan}, "times must be"),
        ({"times": np.zeros((2, 2))}, "1-D"),
        ({"dephasing": -0.1}, "dephasing rates"),
        ({"loss": np.inf}, "loss rates"),
        ({"dephasing": [0.1, 0.2]}, "length 3"),
        ({"rho0": np.eye(2)}, "rho0 must have shape"),
    ],
)
def test_rejections(kwargs, match):
    args = {"H": perfect_chain(3), "rho0": site_state(3), "times": 1.0, **kwargs}
    with pytest.raises(ValueError, match=match):
        evolve_open(**args)


def test_non_hermitian_h_is_rejected_unless_unchecked():
    H = np.array([[0.0, 1.0], [0.5, 0.0]])
    with pytest.raises(ValueError, match="not Hermitian"):
        evolve_open(H, site_state(2), 1.0)
    assert evolve_open(H, site_state(2), 1.0, check=False).shape == (1, 2, 2)


def test_populations_shape():
    rho = evolve_open(perfect_chain(4), site_state(4), [0.0, 1.0])
    P = populations(rho)
    assert P.shape == (2, 4) and P.dtype == np.float64
    assert populations(rho[0]).shape == (4,)


def test_rate_helpers():
    assert dephasing_rate(20.0) == pytest.approx(0.1, rel=1e-12)
    assert loss_rate(50.0) == pytest.approx(0.02, rel=1e-12)
    assert np.allclose(dephasing_rate(np.array([1.0, 4.0])), [2.0, 0.5], rtol=1e-12, atol=0)


def test_array_like_h_is_accepted():
    H = [[0.0, 1.0], [1.0, 0.0]]
    ref = evolve_open(np.array(H), [1.0, 0.0], [0.5, 1.0], dephasing=0.2)
    assert np.array_equal(evolve_open(H, [1.0, 0.0], [0.5, 1.0], dephasing=0.2), ref)
    assert (lindblad_generator(H, 0.2) != lindblad_generator(np.array(H), 0.2)).nnz == 0


# --- Phase 4: coherence with the empty chain and qubit fidelity ---------------------------


def _christandl_site_probabilities(n: int, t: float) -> np.ndarray:
    """|<k| exp(-iHt) |0>|^2 on the lam = 1 Christandl chain: binomial in sin^2(t/2)."""
    k = np.arange(n)
    s, c = np.sin(t / 2) ** 2, np.cos(t / 2) ** 2
    return comb(n - 1, k) * s**k * c ** (n - 1 - k)


def test_vacuum_coherence_without_noise_is_the_closed_state():
    H = perfect_chain(6) + np.diag(np.linspace(-0.2, 0.2, 6))
    t = [0.0, 0.7, 2.5, 1.1]
    np.testing.assert_allclose(
        vacuum_coherence(H, site_state(6), t), evolve(H, site_state(6), t), atol=1e-12
    )


@pytest.mark.reference
def test_uniform_loss_fidelity_closed_form():
    n, kappa, t = 7, 0.3, 2.2
    f = (-1j) ** (n - 1) * np.sin(t / 2) ** (n - 1)
    expected = 0.5 + np.exp(-kappa * t / 2) * abs(f) / 3 + np.exp(-kappa * t) * abs(f) ** 2 / 6
    got = FidelityAtTime(t, "oracle", loss=kappa)(perfect_chain(n))
    assert got == pytest.approx(expected, abs=1e-12)


@pytest.mark.reference
@pytest.mark.parametrize("t_err", [0.0, 0.4, 1.2, 2.0, 3.0])
def test_kay_single_time_dephasing_formula(t_err):
    """Kay (2010): each qubit suffers Z with probability p once, at t_err, during PST.

    One Z error on every qubit with probability p damps site-site coherences by (1-2p)^2
    and the vacuum coherence by 1-2p: a dephasing pulse with gamma * tau = -2 ln(1-2p).
    """
    n, p, t0 = 5, 0.13, np.pi
    H, still = perfect_chain(n), np.zeros((n, n))
    pulse = -2 * np.log(1 - 2 * p)
    rho = evolve_open(H, site_state(n), [t_err])[0]
    c = vacuum_coherence(H, site_state(n), [t_err])[0]
    rho = evolve_open(still, rho, [1.0], dephasing=pulse)[0]
    c = vacuum_coherence(still, c, [1.0], dephasing=pulse)[0]
    rho = evolve_open(H, rho, [t0 - t_err])[0]
    c = vacuum_coherence(H, c, [t0 - t_err])[0]
    F = average_fidelity(c[-1], 0.0, population=rho[-1, -1].real)  # f(pi) = (-i)^4 = 1
    gamma4 = np.sum(_christandl_site_probabilities(n, t_err) ** 2)
    kay = 1 - 2 * p * (2 - p) / 3 + 2 * p * (1 - p) / 3 * gamma4
    assert F == pytest.approx(kay, abs=1e-10)


def test_open_fidelity_metric_matches_the_pieces_and_closed_limit():
    H = perfect_chain(5) + np.diag([0.1, 0.0, -0.1, 0.0, 0.05])
    gam, kap = [0.05, 0.1, 0.0, 0.2, 0.1], 0.02
    m = FidelityAtTime(np.pi, phase=0.3, dephasing=gam, loss=kap, source=1, target=3)
    rho = evolve_open(H, site_state(5, 1), [np.pi], dephasing=gam, loss=kap)[0]
    c = vacuum_coherence(H, site_state(5, 1), [np.pi], dephasing=gam, loss=kap)[0]
    assert m(H) == pytest.approx(average_fidelity(c[3], 0.3, population=rho[3, 3].real))
    closed = FidelityAtTime(np.pi, phase=0.3, source=1, target=3)
    assert FidelityAtTime(np.pi, 0.3, dephasing=0.0, source=1, target=3)(H) == closed(H)
    assert m(H) < closed(H)


def test_vacuum_coherence_validation():
    H = perfect_chain(3)
    with pytest.raises(ValueError, match="psi0"):
        vacuum_coherence(H, np.ones(4), [1.0])
    with pytest.raises(ValueError, match="times"):
        vacuum_coherence(H, site_state(3), [-1.0])
    with pytest.raises(ValueError, match="dephasing"):
        vacuum_coherence(H, site_state(3), [1.0], dephasing=[0.1, 0.2])
    with pytest.raises(ValueError, match="Hermitian"):
        vacuum_coherence(np.triu(H), site_state(3), [1.0])
