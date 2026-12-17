"""Property tests for evolution and chain builders (Hypothesis).

Example counts come from the profile in ``conftest.py``: ``ci`` (default) or ``deep``.
PST facts are from Kay, IJQI 8, 641 (2010).
"""

from __future__ import annotations

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st
from scipy.linalg import expm

import qst_transfer as q

pytestmark = pytest.mark.property

sizes = st.integers(min_value=2, max_value=12)
seeds = st.integers(min_value=0, max_value=2**32 - 1)
times = st.floats(min_value=-20.0, max_value=20.0, allow_nan=False)


def random_hermitian(n: int, seed: int, complex_: bool) -> np.ndarray:
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, n))
    if complex_:
        A = A + 1j * rng.standard_normal((n, n))
    return (A + A.conj().T) / 2


def random_state(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed + 1)
    psi = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    return psi / np.linalg.norm(psi)


@given(n=sizes, seed=seeds, t=times, complex_=st.booleans())
def test_evolve_matches_expm_and_conserves_norm(n, seed, t, complex_):
    H = random_hermitian(n, seed, complex_)
    psi0 = random_state(n, seed)
    psi_t = q.evolve(H, psi0, np.array([t]))[0]
    assert np.allclose(psi_t, expm(-1j * H * t) @ psi0, atol=1e-10)
    assert np.isclose(np.linalg.norm(psi_t), 1.0, atol=1e-12)


@given(n=sizes, seed=seeds)
def test_evolve_at_time_zero_returns_initial_state(n, seed):
    H = random_hermitian(n, seed, complex_=True)
    psi0 = random_state(n, seed)
    assert np.allclose(q.evolve(H, psi0, np.array([0.0]))[0], psi0, atol=1e-12)


@given(n=sizes, seed=seeds, t1=times, t2=times)
def test_evolution_composes(n, seed, t1, t2):
    H = random_hermitian(n, seed, complex_=True)
    psi0 = random_state(n, seed)
    step = q.evolve(H, q.evolve(H, psi0, np.array([t1]))[0], np.array([t2]))[0]
    direct = q.evolve(H, psi0, np.array([t1 + t2]))[0]
    assert np.allclose(step, direct, atol=1e-9)


@given(n=sizes, seed=seeds)
def test_probabilities_sum_to_one(n, seed):
    H = random_hermitian(n, seed, complex_=False)
    P = q.probabilities(q.evolve(H, q.site_state(n), np.linspace(0, 10, 7)))
    assert np.allclose(P.sum(axis=1), 1.0, atol=1e-12)


@given(n=st.integers(min_value=2, max_value=40), lam=st.floats(min_value=0.1, max_value=10.0))
def test_perfect_chain_satisfies_kay_pst_conditions(n, lam):
    H = q.perfect_chain(n, lam=lam)
    J = np.diag(H, 1)
    # Kay Lemma 2: mirror symmetry of couplings and (zero) on-site energies.
    assert np.allclose(J, J[::-1], rtol=1e-14, atol=0)
    assert np.allclose(np.diag(H), 0.0)
    # Kay Eq. 4: consecutive gaps are odd multiples of pi/t0; here all equal lam, so t0 = pi/lam.
    gaps = np.diff(np.linalg.eigvalsh(H))
    assert np.allclose(gaps, lam, rtol=1e-9)
    P = q.probabilities(q.evolve(H, q.site_state(n), np.array([np.pi / lam])))[0]
    assert P[-1] == pytest.approx(1.0, abs=1e-9)


@given(half=st.integers(min_value=1, max_value=20), lam=st.floats(min_value=0.1, max_value=10.0))
def test_perfect_chain_meets_kay_speed_bound_for_even_n(half, lam):
    # Kay Sec. 2.5: for even N every PST chain has J_max * t0 >= N pi / 4; this chain meets it.
    n = 2 * half
    J_max = np.diag(q.perfect_chain(n, lam=lam), 1).max()
    assert J_max * (np.pi / lam) == pytest.approx(n * np.pi / 4, rel=1e-12)


@pytest.mark.parametrize(("n", "t0"), [(2, np.pi / 2), (3, np.pi / np.sqrt(2))])
def test_short_uniform_chains_transfer_perfectly(n, t0):
    # Kay Sec. 2: uniform chains with N = 2 and N = 3 (J = 1) give PST.
    H = q.uniform_chain(n, coupling=1.0, onsite=0.0)
    P = q.probabilities(q.evolve(H, q.site_state(n), np.array([t0])))[0]
    assert P[-1] == pytest.approx(1.0, abs=1e-12)


@given(n=st.integers(min_value=2, max_value=30), sigma=st.floats(0.0, 0.5), seed=seeds)
def test_coupling_noise_is_symmetric_seeded_and_keeps_diagonal(n, sigma, seed):
    H0 = q.uniform_chain(n)
    H1 = q.add_coupling_noise(H0, sigma, rng=seed)
    H2 = q.add_coupling_noise(H0, sigma, rng=seed)
    assert np.array_equal(H1, H2)
    assert np.array_equal(H1, H1.T)
    assert np.array_equal(np.diag(H1), np.diag(H0))
    # Only the nearest-neighbour bonds may change.
    mask = np.abs(np.subtract.outer(np.arange(n), np.arange(n))) > 1
    assert np.array_equal(H1[mask], H0[mask])
