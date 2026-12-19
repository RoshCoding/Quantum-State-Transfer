"""Tests for figures of merit in ``qst_transfer.metrics``."""

from __future__ import annotations

import pickle

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.linalg import expm

from qst_transfer import (
    FidelityAtTime,
    FidelityPeak,
    ProbabilityAtTime,
    amplitude,
    arrival_window,
    average_fidelity,
    evolve,
    peak_transfer,
    perfect_chain,
    probabilities,
    refine_peak,
    site_state,
    transfer_probability,
    transit_phase,
)
from qst_transfer.metrics import TransferPeak


def test_transfer_peak_clean_christandl_chain_sees_only_sampled_times():
    m = TransferPeak(6.4)
    assert len(m.times()) == 641 and m.times()[-1] == pytest.approx(6.4, abs=1e-12)
    assert m(perfect_chain(64)) == pytest.approx(0.9999600502, abs=1e-8)
    # A grid through t = pi / lam exactly gives 1.
    assert TransferPeak(np.pi, dt=np.pi / 100)(perfect_chain(64, 1.0)) == pytest.approx(
        1, abs=1e-12
    )


def test_transfer_peak_matches_peak_transfer_and_handles_sites_and_sparse():
    H = perfect_chain(9) + np.diag(np.linspace(0, 0.3, 9))
    m = TransferPeak(5.0, dt=0.05, source=2, target=6)
    P = probabilities(evolve(H, site_state(9, 2), m.times()))
    assert m(H) == peak_transfer(P, m.times(), target=6)[0]
    assert m(sp.csr_array(H)) == pytest.approx(m(H), abs=1e-12)


def test_transfer_peak_validation_and_pickling():
    with pytest.raises(ValueError, match="dt"):
        TransferPeak(1.0, dt=0.0)
    with pytest.raises(ValueError, match="t_max"):
        TransferPeak(-1.0)
    with pytest.raises(IndexError, match="target 5"):
        TransferPeak(1.0, target=5)(perfect_chain(5))
    m = TransferPeak(np.float64(2), dt=0.1, target=np.int64(-2))
    assert type(m.t_max) is float and type(m.target) is int
    assert pickle.loads(pickle.dumps(m)) == m
    assert TransferPeak(0.0).times().tolist() == [0.0]


def test_transfer_peak_accepts_array_like_h():
    H = perfect_chain(4)
    assert TransferPeak(np.pi, dt=0.1)(H.tolist()) == TransferPeak(np.pi, dt=0.1)(H)


# --- Phase 4: amplitudes, fidelity, peaks and windows ---------------------------------


def _closed_form_amplitude(n: int, t: np.ndarray) -> np.ndarray:
    """Christandl chain, lam = 1: f(t) = (-i)^(N-1) sin^(N-1)(t/2)."""
    return (-1j) ** (n - 1) * np.sin(t / 2) ** (n - 1)


@pytest.mark.reference
@pytest.mark.parametrize("n", [2, 3, 4, 5, 8, 64])
def test_perfect_chain_amplitude_matches_closed_form(n):
    t = np.linspace(0, 2 * np.pi, 41)
    f = amplitude(evolve(perfect_chain(n), site_state(n), t))
    np.testing.assert_allclose(f, _closed_form_amplitude(n, t), rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        transfer_probability(evolve(perfect_chain(n), site_state(n), t)),
        np.abs(_closed_form_amplitude(n, t)) ** 2,
        rtol=0,
        atol=1e-12,
    )


@pytest.mark.reference
@pytest.mark.parametrize(
    ("n", "expected"), [(2, 2 / 3), (3, 1 / 3), (4, 2 / 3), (5, 1.0), (8, 2 / 3), (64, 2 / 3)]
)
def test_uncorrected_fidelity_at_pi(n, expected):
    H = perfect_chain(n)
    assert FidelityAtTime(np.pi)(H) == pytest.approx(expected, abs=1e-12)
    assert FidelityAtTime(np.pi, phase="oracle")(H) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.reference
def test_two_site_closed_form():
    J, t = 0.8, np.linspace(0, 6, 25)
    H = np.array([[0.0, J], [J, 0.0]])
    f = amplitude(evolve(H, site_state(2), t))
    np.testing.assert_allclose(f, -1j * np.sin(J * t), atol=1e-13)
    s = np.abs(np.sin(J * t))
    np.testing.assert_allclose(
        average_fidelity(f, "oracle"), 0.5 + s / 3 + s**2 / 6, rtol=0, atol=1e-13
    )


def _xx_hamiltonian(J: np.ndarray) -> np.ndarray:
    """Full 2^n-dimensional sum_j (J_j/2)(X_j X_{j+1} + Y_j Y_{j+1}); qubit 0 is the leftmost."""
    n = len(J) + 1
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]])

    def op(single: np.ndarray, k: int) -> np.ndarray:
        out = np.array([[1.0 + 0j]])
        for q in range(n):
            out = np.kron(out, single if q == k else np.eye(2))
        return out

    return sum(J[k] / 2 * (op(X, k) @ op(X, k + 1) + op(Y, k) @ op(Y, k + 1)) for k in range(n - 1))


@pytest.mark.reference
def test_bose_formula_matches_brute_force_qubits():
    """Full 4-qubit evolution, partial trace, exact Bloch-sphere quadrature: never uses Bose."""
    J, t = np.array([0.7, 1.1, 0.9]), 1.9
    U = expm(-1j * t * _xx_hamiltonian(J))
    nodes, weights = np.polynomial.legendre.leggauss(8)  # in cos(theta)
    phis = 2 * np.pi * np.arange(8) / 8
    total = 0.0
    for x, w in zip(nodes, weights, strict=True):
        for phi in phis:
            a, b = np.sqrt((1 + x) / 2), np.exp(1j * phi) * np.sqrt((1 - x) / 2)
            sent = np.array([a, b])
            chain = sent
            for _ in range(3):
                chain = np.kron(chain, [1.0, 0.0])  # the other qubits start in |0>
            out = (U @ chain).reshape(8, 2)  # rows: first three qubits, columns: target
            rho = out.T @ out.conj()
            total += w / 2 / 8 * np.real(sent.conj() @ rho @ sent)
    H1 = np.diag(J, 1) + np.diag(J, -1)
    f = amplitude(evolve(H1, site_state(4), [t]))[0]
    assert average_fidelity(f) == pytest.approx(total, abs=1e-10)


def test_constant_onsite_energy_changes_only_the_uncorrected_fidelity():
    H = perfect_chain(8)
    shifted = H - 13.6 * np.eye(8)
    assert ProbabilityAtTime(np.pi)(shifted) == pytest.approx(
        ProbabilityAtTime(np.pi)(H), abs=1e-10
    )
    assert abs(FidelityAtTime(np.pi)(shifted) - FidelityAtTime(np.pi)(H)) > 0.05
    assert FidelityAtTime(np.pi, "oracle")(shifted) == pytest.approx(
        FidelityAtTime(np.pi, "oracle")(H), abs=1e-10
    )


def test_infidelity_is_about_a_third_of_probability_loss():
    f = 0.99
    ratio = (1 - average_fidelity(f, "oracle")) / (1 - f**2)
    assert 0.33 < ratio < 0.34


def test_phase_modes():
    f = 0.6 * np.exp(1j * 0.9)
    assert average_fidelity(f) == pytest.approx(0.5 + 0.6 * np.cos(0.9) / 3 + 0.36 / 6)
    assert average_fidelity(f, 0.9) == pytest.approx(0.5 + 0.6 / 3 + 0.36 / 6)
    assert average_fidelity(f, "oracle") == pytest.approx(0.5 + 0.6 / 3 + 0.36 / 6)
    assert average_fidelity(f, np.float32(0.9)) == pytest.approx(average_fidelity(f, 0.9))
    assert average_fidelity(0.0, "oracle") == 0.5
    assert average_fidelity(f, None, population=0.5) == pytest.approx(
        0.5 + 0.6 * np.cos(0.9) / 3 + 0.5 / 6
    )
    np.testing.assert_allclose(average_fidelity([1.0, -1.0]), [1.0, 1 / 3])
    with pytest.raises(ValueError, match="phase"):
        average_fidelity(f, "nominal")
    with pytest.raises(TypeError, match="phase"):
        average_fidelity(f, True)
    with pytest.raises(ValueError, match="finite"):
        average_fidelity(f, float("nan"))


def test_transit_phase_of_perfect_chains():
    # f(pi) = (-i)^(N-1): phase pi/2 for N = 64 (63 = 3 mod 4), 0 for N = 5, pi for N = 3.
    assert transit_phase(perfect_chain(64), np.pi) == pytest.approx(np.pi / 2, abs=1e-12)
    assert transit_phase(perfect_chain(5), np.pi) == pytest.approx(0.0, abs=1e-12)
    assert abs(transit_phase(perfect_chain(3), np.pi)) == pytest.approx(np.pi, abs=1e-12)
    alpha0 = transit_phase(perfect_chain(64), np.pi)
    assert FidelityAtTime(np.pi, alpha0)(perfect_chain(64)) == pytest.approx(1.0, abs=1e-12)
    with pytest.raises(ValueError, match="undefined"):
        transit_phase(perfect_chain(8), 0.0)


def test_refine_peak_recovers_the_arrival_time():
    H = perfect_chain(64)
    coarse = np.arange(0, 6.4 + 1e-9, 0.05)
    P = transfer_probability(evolve(H, site_state(64), coarse))
    assert abs(coarse[np.argmax(P)] - np.pi) > 5e-3
    value, t_peak = refine_peak(P, coarse)
    assert t_peak == pytest.approx(np.pi, abs=1e-3)
    fine = np.arange(0, 6.4 + 1e-9, 0.01)
    value, t_peak = refine_peak(transfer_probability(evolve(H, site_state(64), fine)), fine)
    assert value > 1 - 1e-6 and value <= 1 + 1e-9


def test_refine_peak_edge_cases():
    t = np.array([0.0, 1.0, 2.0])
    assert refine_peak([3.0, 2.0, 1.0], t) == (3.0, 0.0)  # maximum at the start
    assert refine_peak([1.0, 2.0, 3.0], t) == (3.0, 2.0)  # at the end
    assert refine_peak([1.0, 1.0, 1.0], t) == (1.0, 0.0)  # flat: the first sample is the maximum
    # An interior maximum whose slopes underflow to zero is not strictly concave: raw sample.
    assert refine_peak([0.0, 5e-324, 5e-324], [0.0, 1e300, 2e300]) == (5e-324, 1e300)
    assert refine_peak([5.0], [0.3]) == (5.0, 0.3)
    value, peak = refine_peak([0.0, 1.0, 0.0], [0.0, 1.0, 3.0])  # uneven spacing
    # Parabola through (0,0), (1,1), (3,0): y = -t^2/2 + 3t/2, maximum 9/8 at t = 3/2.
    assert (value, peak) == pytest.approx((9 / 8, 1.5))
    with pytest.raises(ValueError, match="increasing"):
        refine_peak([0.0, 1.0, 0.0], [0.0, 2.0, 1.0])
    with pytest.raises(ValueError, match="same non-zero length"):
        refine_peak([0.0, 1.0], t)
    with pytest.raises(ValueError, match="same non-zero length"):
        refine_peak([], [])
    with pytest.raises(ValueError, match="finite"):
        refine_peak([0.0, np.nan, 0.0], t)


@pytest.mark.reference
def test_arrival_window_matches_closed_form():
    n, thr = 64, 0.9
    t = np.arange(2.9, 3.4, 0.001)
    P = transfer_probability(evolve(perfect_chain(n), site_state(n), t))
    x = thr ** (1 / (2 * (n - 1)))
    lo, hi = arrival_window(P, t, thr)
    assert lo == pytest.approx(2 * np.arcsin(x), abs=1e-5)
    assert hi == pytest.approx(2 * (np.pi - np.arcsin(x)), abs=1e-5)
    assert arrival_window(P, t, 1.0 + 1e-9) is None


def test_arrival_window_edges_and_interpolation():
    t = np.arange(5.0)
    assert arrival_window([0.0, 1.0, 2.0, 1.0, 0.0], t, 1.5) == (1.5, 2.5)
    assert arrival_window([2.0, 2.0, 0.0, 0.0, 0.0], t, 1.0) == (0.0, 1.5)  # starts above
    # Only the interval around the maximum counts; the edge interpolates 0 -> 3 at y = 1.
    assert arrival_window([0.0, 2.0, 0.0, 3.0, 3.0], t, 1.0) == pytest.approx((2 + 1 / 3, 4.0))
    for bad in (float("nan"), float("inf")):  # NaN used to return the whole grid
        with pytest.raises(ValueError, match="threshold must be finite"):
            arrival_window([0.0, 1.0, 0.0], t[:3], bad)


def test_fixed_time_metrics_and_fidelity_peak():
    H = perfect_chain(9) + np.diag(np.linspace(0, 0.3, 9))
    t = 2.7
    psi = evolve(H, site_state(9, 1), [t])[0]
    assert ProbabilityAtTime(t, source=1, target=6)(H) == pytest.approx(abs(psi[6]) ** 2)
    assert FidelityAtTime(t, 0.4, source=1, target=6)(H) == pytest.approx(
        average_fidelity(psi[6], 0.4)
    )
    peak = FidelityPeak(4.0, dt=0.05, phase="oracle")
    f = amplitude(evolve(H, site_state(9), peak.times()))
    assert peak(H) == pytest.approx(np.max(average_fidelity(f, "oracle")))
    assert peak(sp.csr_array(H)) == pytest.approx(peak(H), abs=1e-12)
    assert FidelityAtTime(t)(H.tolist()) == FidelityAtTime(t)(H)


def test_metric_fields_are_normalized_validated_and_picklable():
    m = FidelityAtTime(np.float64(1.5), phase=1, dephasing=[0.1, 0.2], target=np.int64(2))
    assert m.phase == 1.0 and type(m.phase) is float
    assert m.dephasing == (0.1, 0.2) and m.loss == 0.0 and type(m.target) is int
    assert pickle.loads(pickle.dumps(m)) == m
    assert FidelityAtTime(1.0, phase=0) == FidelityAtTime(1.0, phase=0.0)
    assert "phase='oracle'" in repr(FidelityPeak(1.0, phase="oracle"))
    assert type(FidelityAtTime(1.0, phase=np.str_("oracle")).phase) is str
    for bad in (dict(t=-1.0), dict(t=float("inf"))):
        with pytest.raises(ValueError, match="t must"):
            ProbabilityAtTime(**bad)
    with pytest.raises(ValueError, match="dephasing"):
        FidelityAtTime(1.0, dephasing=-0.1)
    with pytest.raises(ValueError, match="phase"):
        FidelityPeak(1.0, phase="best")
    with pytest.raises(IndexError, match="source 9"):
        ProbabilityAtTime(1.0, source=9)(perfect_chain(4))
    assert ProbabilityAtTime(np.array(1.5)).t == 1.5  # a 0-d real array is a number
    assert ProbabilityAtTime(1.0, target=np.array(2)).target == 2  # and a 0-d int array a site


@pytest.mark.parametrize(
    "make, match",
    [
        (lambda: ProbabilityAtTime("1.0"), "t must be a real number"),
        (lambda: FidelityAtTime(True), "t must be a real number"),
        (lambda: TransferPeak(4.0, dt="0.01"), "dt must be a real number"),
        (lambda: FidelityPeak(np.array([1.0])), "t_max must be a real number"),
        (lambda: ProbabilityAtTime(1.0, source=1.5), "source must be an integer"),
        (lambda: TransferPeak(4.0, target=-1.0), "target must be an integer"),
        (lambda: FidelityAtTime(1.0, source=True), "source must be an integer"),
    ],
)
def test_metric_fields_reject_wrong_types(make, match):
    """Strings, bools and floats used as times or sites used to be converted silently."""
    with pytest.raises(TypeError, match=match):
        make()


def test_transit_phase_rejects_a_non_integer_site():
    with pytest.raises(TypeError, match="target must be an integer"):
        transit_phase(perfect_chain(4), 1.0, target=2.0)
