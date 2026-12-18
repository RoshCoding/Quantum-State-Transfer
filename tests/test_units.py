"""Tests for unit conversions, including a physical worked example."""

from __future__ import annotations

import numpy as np

from qst_transfer.analysis import probabilities
from qst_transfer.evolve import evolve, site_state
from qst_transfer.hamiltonian import perfect_chain
from qst_transfer.units import ghz, mhz, ns, to_ns


def test_conversion_factors():
    assert np.isclose(mhz(1), 2 * np.pi, rtol=1e-15, atol=0)
    assert np.isclose(mhz(10), 62.83185307179586, rtol=1e-12, atol=0)
    assert np.isclose(ghz(1), 1000 * mhz(1), rtol=1e-15, atol=0)
    assert ns(500) == 0.5
    assert to_ns(0.5) == 500.0
    assert isinstance(mhz(1), float)


def test_round_trips_and_arrays():
    t = np.array([0.0, 1.0, 12.5, 1e4])
    assert np.allclose(ns(to_ns(t)), t, rtol=1e-15, atol=0)
    assert np.allclose(to_ns(ns(t)), t, rtol=1e-15, atol=0)
    assert mhz(t).shape == t.shape


def test_one_mhz_christandl_chain_transfers_in_500_ns():
    """Level spacing 1 MHz means lam = mhz(1), so transfer takes pi / lam = 0.5 us."""
    lam = mhz(1)
    t_pst = np.pi / lam
    assert np.isclose(to_ns(t_pst), 500.0, rtol=1e-12, atol=0)
    P = probabilities(evolve(perfect_chain(16, lam), site_state(16), np.array([t_pst])))
    assert 1 - P[0, -1] < 1e-12
