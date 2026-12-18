"""Tests for figures of merit in ``qst_transfer.metrics``."""

from __future__ import annotations

import pickle

import numpy as np
import pytest
import scipy.sparse as sp

from qst_transfer import evolve, peak_transfer, perfect_chain, probabilities, site_state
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
