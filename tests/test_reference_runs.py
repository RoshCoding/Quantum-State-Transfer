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
