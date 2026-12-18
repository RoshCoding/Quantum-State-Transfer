"""Tests for seeded ensembles: reproducibility, worker invariance, caching, quadratic law."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pytest
import scipy.sparse as sp
from numpy.random import SeedSequence

import qst_transfer.ensemble as ens
from qst_transfer import Compose, Coupling, OnSite, perfect_chain
from qst_transfer.ensemble import _cache_key, cached_ensemble, run_ensemble
from qst_transfer.metrics import TransferPeak

H16 = perfect_chain(16)
MODEL = Compose((Coupling(0.05), OnSite(0.02)))
METRIC = TransferPeak(4.0, dt=0.05)


def test_same_values_for_one_and_two_workers_and_trials_differ():
    one = run_ensemble(H16, MODEL, METRIC, 24, seed=3)
    two = run_ensemble(H16, MODEL, METRIC, 24, seed=3, workers=2)
    assert one.dtype == np.float64 and one.shape == (24,)
    assert np.array_equal(one, two)  # bit-identical
    assert len(np.unique(one)) > 20


def test_workers_agree_at_a_size_where_blas_runs_threads():
    """At N = 200 a multithreaded BLAS may change the last bit of the in-process run only."""
    H0 = perfect_chain(200)
    metric = TransferPeak(3.3, dt=0.05)
    one = run_ensemble(H0, Coupling(0.03), metric, 12, seed=7)
    two = run_ensemble(H0, Coupling(0.03), metric, 12, seed=7, workers=2)
    three = run_ensemble(H0, Coupling(0.03), metric, 12, seed=7, workers=3)
    assert np.array_equal(two, three)  # every worker runs one BLAS thread
    assert np.max(np.abs(one - two)) <= 1e-14  # measured 2.2e-16 with 8 threads


def test_trial_k_is_child_k_of_the_seed():
    values = run_ensemble(H16, MODEL, METRIC, 10, seed=5)
    child = SeedSequence(5).spawn(10)[7]
    assert values[7] == METRIC(MODEL(H16, np.random.default_rng(child)))
    # Trial k does not depend on n: the first 4 of 10 are the 4 of a 4-trial run.
    assert np.array_equal(run_ensemble(H16, MODEL, METRIC, 4, seed=5), values[:4])


def test_seed_sequence_seed_equals_int_seed_and_is_not_mutated():
    ss = SeedSequence(5)
    a = run_ensemble(H16, Coupling(0.1), METRIC, 6, seed=ss)
    b = run_ensemble(H16, Coupling(0.1), METRIC, 6, seed=ss)
    assert ss.n_children_spawned == 0
    assert np.array_equal(a, b)
    assert np.array_equal(a, run_ensemble(H16, Coupling(0.1), METRIC, 6, seed=5))


def test_run_ensemble_validation():
    assert run_ensemble(H16, MODEL, METRIC, 0, seed=1).shape == (0,)
    with pytest.raises(ValueError, match="n must be"):
        run_ensemble(H16, MODEL, METRIC, -1, seed=1)
    with pytest.raises(ValueError, match="workers"):
        run_ensemble(H16, MODEL, METRIC, 3, seed=1, workers=0)
    with pytest.raises(TypeError, match="seed must be"):
        run_ensemble(H16, MODEL, METRIC, 3, seed=1.5)
    with pytest.raises(TypeError, match="picklable"):
        run_ensemble(H16, MODEL, lambda H: 0.0, 3, seed=1, workers=2)


def test_blas_variables_are_restored(monkeypatch):
    monkeypatch.delenv("OPENBLAS_NUM_THREADS", raising=False)
    monkeypatch.setenv("OMP_NUM_THREADS", "3")
    with ens._single_thread_blas():
        import os

        assert os.environ["OPENBLAS_NUM_THREADS"] == "1"
        assert os.environ["OMP_NUM_THREADS"] == "3"  # the user's choice is kept
    assert "OPENBLAS_NUM_THREADS" not in os.environ


def test_small_disorder_loss_is_quadratic():
    """Median 1 - peak at sigma 0.02 over sigma 0.01: the measured ratio is 3.93."""
    H0 = perfect_chain(64)
    metric = TransferPeak(6.4, dt=0.01)
    loss = {
        s: np.median(1 - run_ensemble(H0, Coupling(s), metric, 200, seed=7)) for s in (0.01, 0.02)
    }
    ratio = loss[0.02] / loss[0.01]
    assert 3.5 < ratio < 4.5, (loss, ratio)


def test_cached_ensemble_reads_the_file_on_rerun(tmp_path, monkeypatch):
    first = cached_ensemble(tmp_path, H16, MODEL, METRIC, 8, seed=2)
    files = list(tmp_path.glob("*.npy"))
    assert len(files) == 1 and len(files[0].stem) == 16
    assert not list(tmp_path.glob("*.tmp"))

    def boom(*args, **kwargs):
        raise AssertionError("run_ensemble called despite a cached result")

    monkeypatch.setattr(ens, "run_ensemble", boom)
    again = cached_ensemble(tmp_path, H16, MODEL, METRIC, 8, seed=2)
    assert np.array_equal(first, again)


def test_cache_key_changes_with_every_input_and_ignores_sparse_layout():
    base = _cache_key(H16, Coupling(0.05), METRIC, 8, 2)
    assert len(base) == 16
    others = [
        _cache_key(H16, Coupling(0.06), METRIC, 8, 2),
        _cache_key(H16, Coupling(0.05, "uniform"), METRIC, 8, 2),
        _cache_key(H16, Coupling(0.05, exclude=((0, 1),)), METRIC, 8, 2),
        _cache_key(perfect_chain(16, 1.1), Coupling(0.05), METRIC, 8, 2),
        _cache_key(H16, Coupling(0.05), TransferPeak(4.0, dt=0.04), 8, 2),
        _cache_key(H16, Coupling(0.05), METRIC, 9, 2),
        _cache_key(H16, Coupling(0.05), METRIC, 8, 3),
        _cache_key(H16, OnSite(0.05), METRIC, 8, 2),
    ]
    assert len({base, *others}) == len(others) + 1
    assert _cache_key(H16, Coupling(np.float64(0.05)), METRIC, 8, 2) == base
    assert _cache_key(H16, Coupling(0.05), METRIC, 8, SeedSequence(2)) == base  # same devices
    # Two layouts of the same sparse matrix (duplicates, unsorted indices) give one key.
    a = sp.csr_array(H16)
    coo = sp.coo_array(H16)
    rows = np.concatenate([coo.row[::-1], [0]])
    cols = np.concatenate([coo.col[::-1], [1]])
    data = np.concatenate([coo.data[::-1], [0.0]])
    b = sp.csr_array((data, (rows, cols)), shape=H16.shape)
    assert _cache_key(a, Coupling(0.05), METRIC, 8, 2) == _cache_key(
        b, Coupling(0.05), METRIC, 8, 2
    )


def test_cache_key_is_exact_to_the_last_float_bit(tmp_path):
    """Inputs one ulp apart are different ensembles, so they must not share a cache file."""
    up = np.nextafter(0.05, 1.0)
    H_up = H16.copy()
    H_up[0, 1] = H_up[1, 0] = np.nextafter(H16[0, 1], 2.0)
    base = _cache_key(H16, Coupling(0.05), METRIC, 8, 2)
    others = [
        _cache_key(H16, Coupling(up), METRIC, 8, 2),
        _cache_key(H16, Coupling(0.05), TransferPeak(np.nextafter(4.0, 5.0), dt=0.05), 8, 2),
        _cache_key(H_up, Coupling(0.05), METRIC, 8, 2),
    ]
    assert len({base, *others}) == len(others) + 1
    cached_ensemble(tmp_path, H16, Coupling(0.05), METRIC, 4, seed=1)
    cached_ensemble(tmp_path, H16, Coupling(up), METRIC, 4, seed=1)
    assert len(list(tmp_path.glob("*.npy"))) == 2  # the second run did not reuse the first


def test_cache_key_rejects_models_it_cannot_encode():
    with pytest.raises(TypeError, match="cannot build a cache key"):
        _cache_key(H16, Coupling(0.05), lambda H: 0.0, 8, 2)


def test_cache_key_tells_none_bool_int_float_and_complex_apart():
    """A user-defined metric may hold any of these; equal-looking values are distinct keys."""

    @dataclass(frozen=True)
    class Custom:
        value: object

        def __call__(self, H):
            return 0.0

    values = [None, False, True, 0, 1, 0.0, 1.0, 0j, 1j, 1 + 0j, "1", (1,)]
    keys = {_cache_key(H16, Coupling(0.05), Custom(v), 8, 2) for v in values}
    assert len(keys) == len(values)
    assert _cache_key(H16, Coupling(0.05), Custom(np.complex128(1j)), 8, 2) == _cache_key(
        H16, Coupling(0.05), Custom(1j), 8, 2
    )
