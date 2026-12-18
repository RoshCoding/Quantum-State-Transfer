"""Reference checks against published disorder results.

Values and sources live in ``tests/golden/reference.toml``.
These run only with ``pytest -m deep`` (about 10 s).
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import numpy as np
import pytest

import qst_transfer as q

pytestmark = [pytest.mark.deep, pytest.mark.reference]

GOLDEN = tomllib.loads((Path(__file__).parent / "golden" / "reference.toml").read_text())


def oracle_fidelity(f: complex) -> float:
    """Bose fidelity with the arrival phase corrected (cos gamma = 1)."""
    a = abs(f)
    return 0.5 + a / 3 + a * a / 6


def mean_disordered_fidelity(
    n: int, eps: float, devices: int, seed: int, clean_ends: bool, lam: float = 1.0
) -> float:
    """Mean oracle fidelity at t = pi/lam under uniform relative coupling disorder."""
    H0 = q.perfect_chain(n, lam=lam)
    bonds = np.arange(n - 1)
    J = H0[bonds, bonds + 1]
    psi0 = q.site_state(n)
    t = np.array([np.pi / lam])
    rng = np.random.default_rng(seed)
    F = np.empty(devices)
    for k in range(devices):
        delta = rng.uniform(-eps, eps, n - 1)
        if clean_ends:
            delta[0] = delta[-1] = 0.0
        H = H0.copy()
        H[bonds, bonds + 1] = H[bonds + 1, bonds] = J * (1.0 + delta)
        F[k] = oracle_fidelity(q.evolve(H, psi0, t)[0, -1])
    return float(F.mean())


@pytest.mark.parametrize(
    ("eps", "expected"),
    list(
        zip(GOLDEN["zwick2011_fig5"]["eps"], GOLDEN["zwick2011_fig5"]["mean_fidelity"], strict=True)
    ),
)
def test_zwick2011_fig5_linear_chain(eps, expected):
    g = GOLDEN["zwick2011_fig5"]
    got = mean_disordered_fidelity(g["n"], eps, g["devices"], g["seed"], clean_ends=False)
    assert got == pytest.approx(expected, abs=g["tolerance"])


@pytest.mark.parametrize("n", GOLDEN["zwick2015_scaling"]["n"])
@pytest.mark.parametrize("target", GOLDEN["zwick2015_scaling"]["target_fidelity"])
def test_zwick2015_scaling_law_linear_relative(n, target):
    g = GOLDEN["zwick2015_scaling"]
    # Invert F = (1 + exp(-c N eps^beta)) / 2 for the eps that the law says gives `target`.
    eps = (-np.log(2 * target - 1) / (g["c"] * n)) ** (1 / g["beta"])
    got = mean_disordered_fidelity(n, eps, g["devices"], g["seed"], clean_ends=True)
    assert got == pytest.approx(target, abs=g["tolerance"])


# The same published values through the package API: Coupling (uniform, half-width eps,
# so sigma = eps / sqrt 3), run_ensemble and FidelityAtTime(pi, "oracle"). The devices
# differ from the helper's above (another random stream), so both paths are checked.


def package_mean_fidelity(n: int, eps: float, devices: int, seed: int, clean_ends: bool) -> float:
    exclude = ((0, 1), (n - 2, n - 1)) if clean_ends else ()
    disorder = q.Coupling(eps / np.sqrt(3), dist="uniform", exclude=exclude)
    metric = q.FidelityAtTime(np.pi, phase="oracle")
    values = q.run_ensemble(q.perfect_chain(n), disorder, metric, devices, seed, workers=4)
    return float(values.mean())


@pytest.mark.parametrize(
    ("eps", "expected"),
    list(
        zip(GOLDEN["zwick2011_fig5"]["eps"], GOLDEN["zwick2011_fig5"]["mean_fidelity"], strict=True)
    ),
)
def test_zwick2011_fig5_through_fidelity_metric(eps, expected):
    g = GOLDEN["zwick2011_fig5"]
    got = package_mean_fidelity(g["n"], eps, g["devices"], g["seed"], clean_ends=False)
    assert got == pytest.approx(expected, abs=g["tolerance"])


@pytest.mark.parametrize("n", GOLDEN["zwick2015_scaling"]["n"])
@pytest.mark.parametrize("target", GOLDEN["zwick2015_scaling"]["target_fidelity"])
def test_zwick2015_scaling_law_through_fidelity_metric(n, target):
    g = GOLDEN["zwick2015_scaling"]
    eps = (-np.log(2 * target - 1) / (g["c"] * n)) ** (1 / g["beta"])
    got = package_mean_fidelity(n, eps, g["devices"], g["seed"], clean_ends=True)
    assert got == pytest.approx(target, abs=g["tolerance"])
