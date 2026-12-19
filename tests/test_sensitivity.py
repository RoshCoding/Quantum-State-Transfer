"""Tests for ``qst_transfer.sensitivity``: exact gradients and the second-order mean loss."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp

from qst_transfer import (
    Coupling,
    FidelityAtTime,
    OnSite,
    ProbabilityAtTime,
    amplitude,
    amplitude_gradient,
    edge_list,
    evolve,
    expected_drop,
    fidelity_gradient,
    perfect_chain,
    probability_gradient,
    run_ensemble,
    site_state,
    transit_phase,
)


def _disordered(n: int = 8) -> np.ndarray:
    """A generic real symmetric chain: disordered couplings and on-site energies."""
    return Coupling(0.2)(perfect_chain(n), 1) + np.diag(np.linspace(-0.3, 0.3, n))


def _central_difference(metric, H, edges, step=1e-6):
    """d metric / d J_e by central differences, moving both symmetric entries."""
    out = []
    for i, j in zip(*edges, strict=True):
        plus, minus = H.copy(), H.copy()
        for M, s in ((plus, step), (minus, -step)):
            M[i, j] += s
            if i != j:
                M[j, i] += s
        out.append((metric(plus) - metric(minus)) / (2 * step))
    return np.array(out)


def _amp(t, source=0, target=-1):
    return lambda H: amplitude(evolve(H, site_state(len(H), source), [t]), target)[0]


def test_amplitude_gradient_matches_finite_differences():
    H, t = _disordered(), 2.0
    edges = edge_list(H)
    f, df = amplitude_gradient(H, t)
    assert f == pytest.approx(_amp(t)(H), abs=1e-13)
    np.testing.assert_allclose(df, _central_difference(_amp(t), H, edges), atol=1e-7)
    assert np.max(np.abs(df)) > 1e-3


@pytest.mark.parametrize("phase", [None, "oracle", 0.7])
def test_fidelity_gradient_matches_finite_differences(phase):
    H, t = _disordered(), 2.0
    F, dF = fidelity_gradient(H, t, phase)
    metric = FidelityAtTime(t, phase)
    assert F == pytest.approx(metric(H), abs=1e-13)
    np.testing.assert_allclose(dF, _central_difference(metric, H, edge_list(H)), atol=1e-7)
    assert np.max(np.abs(dF)) > 1e-3


def test_probability_gradient_matches_finite_differences():
    H, t = _disordered(), 2.0
    P, dP = probability_gradient(H, t, source=1, target=6)
    metric = ProbabilityAtTime(t, source=1, target=6)
    assert P == pytest.approx(metric(H), abs=1e-13)
    np.testing.assert_allclose(dP, _central_difference(metric, H, edge_list(H)), atol=1e-7)
    assert np.max(np.abs(dP)) > 1e-3


def test_gradient_is_stable_for_nearly_degenerate_levels():
    """Two copies of a 4-site chain joined by 1e-9: pairs of levels 1e-9 apart."""
    H = np.zeros((8, 8))
    H[:4, :4] = H[4:, 4:] = perfect_chain(4)
    H[3, 4] = H[4, 3] = 1e-9
    t = 3.0
    _, df = amplitude_gradient(H, t)
    np.testing.assert_allclose(df, _central_difference(_amp(t), H, edge_list(H)), atol=1e-7)


def test_on_site_and_absent_bonds_and_edge_formats():
    H, t = _disordered(6), 1.3
    pairs = [(2, 2), (0, 5), (1, 2)]  # an on-site energy, a zero bond, a real bond
    _, df = amplitude_gradient(H, t, edges=pairs)
    edges = (np.array([2, 0, 1]), np.array([2, 5, 2]))
    np.testing.assert_allclose(df, _central_difference(_amp(t), H, edges), atol=1e-7)
    _, df2 = amplitude_gradient(H, t, edges=edges)
    np.testing.assert_array_equal(df, df2)
    _, df3 = amplitude_gradient(sp.csr_array(H), t, edges=[(-6, -1), (1, 2)])  # (0,5), (1,2)
    np.testing.assert_allclose(df3, df[[1, 2]], rtol=0, atol=1e-14)
    # A tuple of two pairs is two bonds, not (rows, cols).
    _, df4 = amplitude_gradient(H, t, edges=((0, 5), (1, 2)))
    np.testing.assert_allclose(df4, df[[1, 2]], rtol=0, atol=1e-14)


def test_edge_list_is_the_order_in_which_coupling_draws_noise():
    H = perfect_chain(5) + np.diag([0.0, 1.0, 0.0, 0.0, 0.0])
    H[0, 3] = H[3, 0] = 0.5
    rows, cols = edge_list(H)
    assert list(zip(rows.tolist(), cols.tolist(), strict=True)) == [
        (0, 1),
        (0, 3),
        (1, 2),
        (2, 3),
        (3, 4),
    ]
    shifted = Coupling(1.0, relative=False)(H, 3)
    xi = np.random.default_rng(3).standard_normal(5)
    np.testing.assert_allclose(shifted[rows, cols] - H[rows, cols], xi)


def test_sensitivity_rejects_complex_and_non_symmetric_h():
    H = perfect_chain(4).astype(complex)
    amplitude_gradient(H, 1.0)  # complex dtype with zero imaginary part is fine
    H[0, 1], H[1, 0] = 1j, -1j
    with pytest.raises(TypeError, match="real symmetric"):
        amplitude_gradient(H, 1.0)
    with pytest.raises(ValueError, match="Hermitian"):
        amplitude_gradient(np.triu(perfect_chain(4)), 1.0)
    with pytest.raises(IndexError, match="target 4"):
        amplitude_gradient(perfect_chain(4), 1.0, target=4)
    with pytest.raises(ValueError, match="edges"):
        amplitude_gradient(perfect_chain(4), 1.0, edges=[(0, 4)])
    with pytest.raises(ValueError, match="square"):
        amplitude_gradient(np.zeros((3, 4)), 1.0)


def test_oracle_gradient_is_undefined_where_the_amplitude_vanishes():
    """At t = 0 the far-end amplitude is 0 (to round-off), where |f| has no derivative."""
    with pytest.raises(ValueError, match="f = 0"):
        fidelity_gradient(perfect_chain(4), 0.0, "oracle")
    F, dF = fidelity_gradient(perfect_chain(4), 0.0, None)  # the other modes are defined
    assert F == 0.5 and np.all(dF == 0)


@pytest.mark.parametrize("n", [8, 64])
def test_first_order_sensitivity_to_couplings_vanishes_at_perfect_transfer(n):
    """Scope (REVIEW_AND_PLAN S5): coupling perturbations of a PST chain at t = pi."""
    H = perfect_chain(n)
    _, df = amplitude_gradient(H, np.pi)
    _, dP = probability_gradient(H, np.pi)
    _, dF_none = fidelity_gradient(H, np.pi)
    _, dF_oracle = fidelity_gradient(H, np.pi, "oracle")
    for g in (df, dP, dF_none, dF_oracle):
        assert np.max(np.abs(g)) < 1e-10


def test_on_site_energies_still_move_the_phase_at_perfect_transfer():
    """Counter-check: P = 1 is a maximum, so dP vanishes, but on-site energy turns f."""
    n = 64
    onsite = [(j, j) for j in range(n)]
    _, df = amplitude_gradient(perfect_chain(n), np.pi, edges=onsite)
    _, dP = probability_gradient(perfect_chain(n), np.pi, edges=onsite)
    _, dF = fidelity_gradient(perfect_chain(n), np.pi, edges=onsite)
    assert np.max(np.abs(df)) > 0.1 and np.max(np.abs(dF)) > 0.03
    assert np.max(np.abs(dP)) < 1e-8


@pytest.mark.reference
def test_expected_drop_matches_monte_carlo():
    """Brief: N = 64, sigma = 0.005, 2000 seeded devices (seed 11), agreement within 5 %."""
    H0, sigma = perfect_chain(64), 0.005
    for metric in (ProbabilityAtTime(np.pi), FidelityAtTime(np.pi, "oracle")):
        predicted = expected_drop(H0, metric, sigma)
        values = run_ensemble(H0, Coupling(sigma), metric, 2000, seed=11, workers=4)
        observed = metric(H0) - values.mean()
        assert observed == pytest.approx(predicted, rel=0.05)


def test_expected_drop_coefficients_and_options():
    c = expected_drop(perfect_chain(64), ProbabilityAtTime(np.pi), 1.0)
    assert c == pytest.approx(69.34, abs=0.01)
    oracle = expected_drop(perfect_chain(64), FidelityAtTime(np.pi, "oracle"), 1.0)
    assert oracle == pytest.approx(c / 3, rel=1e-3)  # infidelity is a third of the loss
    H0 = perfect_chain(16)
    c = expected_drop(H0, ProbabilityAtTime(np.pi), 1.0)
    assert expected_drop(H0, ProbabilityAtTime(np.pi), 0.1) == pytest.approx(c * 0.01)
    clean_ends = expected_drop(H0, ProbabilityAtTime(np.pi), 1.0, exclude=[(0, 1), (-2, -1)])
    assert 0 < clean_ends < c
    assert expected_drop(H0, ProbabilityAtTime(np.pi), 0.0) == 0.0
    with pytest.raises(ValueError, match="not a bond"):
        expected_drop(H0, ProbabilityAtTime(np.pi), 0.1, exclude=[(0, 2)])
    with pytest.raises(ValueError, match="out of range"):
        expected_drop(H0, ProbabilityAtTime(np.pi), 0.1, exclude=[(0, 16)])
    with pytest.raises(ValueError, match="sequence of site pairs"):
        expected_drop(H0, ProbabilityAtTime(np.pi), 0.1, exclude=(0, 1))
    with pytest.raises(ValueError, match="h must"):
        expected_drop(H0, ProbabilityAtTime(np.pi), 0.1, h=0.0)
    with pytest.raises(ValueError, match="sigma"):
        expected_drop(H0, ProbabilityAtTime(np.pi), -0.1)


@pytest.mark.parametrize("seed", range(5))
def test_chiral_symmetry_fixes_the_transit_phase_under_coupling_disorder(seed):
    """Even N: f is purely imaginary; odd N: purely real. On-site disorder breaks both."""
    even = Coupling(0.2)(perfect_chain(8), seed)
    odd = Coupling(0.2)(perfect_chain(7), seed)
    assert abs(_amp(np.pi)(even).real) < 1e-12
    assert abs(_amp(np.pi)(odd).imag) < 1e-12
    assert abs(_amp(np.pi)(OnSite(0.2)(even, seed)).real) > 1e-3
    # So the fixed (nominal) correction equals the oracle while f keeps the clean sign.
    alpha0 = transit_phase(perfect_chain(8), np.pi)
    assert np.sign(_amp(np.pi)(even).imag) == np.sign(np.sin(alpha0))
    assert FidelityAtTime(np.pi, alpha0)(even) == pytest.approx(
        FidelityAtTime(np.pi, "oracle")(even), abs=1e-12
    )
