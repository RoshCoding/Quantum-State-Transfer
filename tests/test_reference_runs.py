"""Deep checks for ensembles, statistics and open systems.

Regression values (not from papers) live in ``tests/golden/reference.toml``. The coverage
checks simulate many intervals and count how often they contain the true value.
Run with ``pytest -m deep``.
"""

from __future__ import annotations

import tomllib
from pathlib import Path

import numpy as np
import pytest

import qst_transfer as q

pytestmark = pytest.mark.deep

GOLDEN = tomllib.loads((Path(__file__).parent / "golden" / "reference.toml").read_text())
SWEEP = GOLDEN["noise_sweep_table"]
OPEN = GOLDEN["open_system_dephasing"]


@pytest.mark.reference
@pytest.mark.parametrize("row", range(len(SWEEP["sigma"])))
def test_noise_sweep_table(row):
    g = SWEEP
    values = q.run_ensemble(
        q.perfect_chain(g["n"]),
        q.Coupling(g["sigma"][row]),
        q.TransferPeak(g["t_max"], g["dt"]),
        g["devices"],
        g["seed"],
    )
    s = q.summary(values, threshold=g["threshold"])
    assert s.mean == pytest.approx(g["mean"][row], abs=g["tolerance"])
    assert s.median == pytest.approx(g["median"][row], abs=g["tolerance"])
    assert s.p5 == pytest.approx(g["p5"][row], abs=g["tolerance"])
    assert abs(s.yield_fraction - g["yield_fraction"][row]) <= g["yield_tolerance"] + 1e-12


@pytest.mark.reference
@pytest.mark.parametrize(
    ("n", "gamma", "expected"),
    [*zip([OPEN["n"]] * len(OPEN["gamma"]), OPEN["gamma"], OPEN["probability"], strict=True)]
    + [(OPEN["n_large"], OPEN["gamma_large"], OPEN["probability_large"])],
)
def test_open_system_dephasing_values(n, gamma, expected):
    rho = q.evolve_open(q.perfect_chain(n), q.site_state(n), np.pi, dephasing=gamma)
    assert q.populations(rho)[0, -1] == pytest.approx(expected, abs=OPEN["tolerance"])


@pytest.mark.parametrize("p", [0.1, 0.5, 0.9])
def test_wilson_interval_covers_at_about_the_nominal_rate(p):
    n, reps = 50, 2000
    k = np.random.default_rng(11).binomial(n, p, reps)
    hits = [lo <= p <= hi for lo, hi in (q.wilson_interval(int(x), n) for x in k)]
    assert 0.90 <= np.mean(hits) <= 0.99


def test_bootstrap_interval_covers_the_mean_at_about_the_nominal_rate():
    rng = np.random.default_rng(12)
    reps = 1000
    hits = 0
    for r in range(reps):
        x = rng.normal(0.0, 1.0, 100)
        lo, hi = q.bootstrap_ci(x, n_boot=1000, rng=r)
        hits += lo <= 0.0 <= hi
    assert 0.90 <= hits / reps <= 0.99


FID = GOLDEN["fidelity_sweep_table"]
UNIFORM = GOLDEN["uniform_chain_fidelity"]
FINDING = GOLDEN["zwick_finding"]


@pytest.mark.reference
@pytest.mark.parametrize("row", range(len(FID["sigma"])))
def test_fidelity_sweep_table(row):
    g = FID
    H0 = q.perfect_chain(g["n"])
    alpha0 = q.transit_phase(H0, g["t_read"])
    metrics = {
        "probability": q.ProbabilityAtTime(g["t_read"]),
        "fidelity_none": q.FidelityAtTime(g["t_read"]),
        "fidelity_nominal": q.FidelityAtTime(g["t_read"], alpha0),
        "fidelity_best_oracle": q.FidelityPeak(g["t_max"], g["dt"], "oracle"),
    }
    for name, metric in metrics.items():
        values = q.run_ensemble(H0, q.Coupling(g["sigma"][row]), metric, g["devices"], g["seed"])
        assert np.median(values) == pytest.approx(g[name][row], abs=g["tolerance"]), name


@pytest.mark.reference
def test_uniform_chain_probability_and_fidelity():
    g = UNIFORM
    H = q.uniform_chain(g["n"], g["coupling"], onsite=0.0)
    times = np.arange(0, g["t_max"], g["dt"])
    f = q.amplitude(q.evolve(H, q.site_state(g["n"]), times))
    k = int(np.argmax(np.abs(f) ** 2))
    assert abs(f[k]) ** 2 == pytest.approx(g["probability"], abs=g["tolerance"])
    assert q.average_fidelity(f[k], "oracle") == pytest.approx(
        g["fidelity_oracle"], abs=g["tolerance"]
    )
    assert q.average_fidelity(f[k]) == pytest.approx(g["fidelity_none"], abs=g["tolerance"])


@pytest.mark.parametrize("eps", FINDING["eps"])
def test_zwick_finding_infidelity_per_n_eps_squared(eps):
    g = FINDING
    values = q.run_ensemble(
        q.perfect_chain(g["n"]),
        q.Coupling(eps / np.sqrt(3), dist="uniform"),
        q.FidelityAtTime(np.pi, "oracle"),
        g["devices"],
        g["seed"],
    )
    ratio = np.mean(1 - values) / (g["n"] * eps**2)
    assert g["low"] <= ratio <= g["high"]
