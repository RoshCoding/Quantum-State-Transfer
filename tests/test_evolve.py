"""Tests for the evolve backends, the automatic choice and input checks."""

from __future__ import annotations

import importlib
import warnings

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.linalg import expm

from qst_transfer.evolve import evolve, site_state
from qst_transfer.graphs import grid_graph
from qst_transfer.hamiltonian import perfect_chain

# The package exports a function named ``evolve``, which shadows the module attribute.
ev = importlib.import_module("qst_transfer.evolve")

# Unsorted, repeated and negative times exercise the stepping of the sparse backend.
TIMES = np.array([0.0, 0.3, 1.0, 2.5, -1.2, 2.5, 4.0, 0.7, 6.0, 3.3, 10.0])


def _grid_10x10() -> sp.csr_array:
    rng = np.random.default_rng(3)
    return grid_graph(10, 10, jx=rng.uniform(0.5, 1.5, 9), jy=rng.uniform(0.2, 0.8, 9), sparse=True)


def test_dense_and_sparse_backends_agree():
    H = _grid_10x10()
    psi0 = site_state(100, 37)
    dense = evolve(H, psi0, TIMES, backend="dense")
    sparse = evolve(H, psi0, TIMES, backend="sparse")
    assert dense.shape == sparse.shape == (len(TIMES), 100)
    assert np.max(np.abs(dense - sparse)) < 1e-10


def test_sparse_backend_matches_expm_on_complex_hermitian():
    rng = np.random.default_rng(8)
    A = rng.normal(size=(12, 12)) + 1j * rng.normal(size=(12, 12))
    H = (A + A.conj().T) / 2
    psi0 = rng.normal(size=12) + 1j * rng.normal(size=12)
    psi0 /= np.linalg.norm(psi0)
    out = evolve(sp.csr_array(H), psi0, TIMES, backend="sparse")
    for k, t in enumerate(TIMES):
        assert np.max(np.abs(out[k] - expm(-1j * H * t) @ psi0)) < 1e-10


def test_dense_input_runs_on_sparse_backend_and_vice_versa():
    H = perfect_chain(9)
    ref = evolve(H, site_state(9), TIMES)
    assert np.max(np.abs(evolve(H, site_state(9), TIMES, backend="sparse") - ref)) < 1e-10
    Hs = perfect_chain(9, sparse=True)
    assert np.max(np.abs(evolve(Hs, site_state(9), TIMES, backend="dense") - ref)) < 1e-12


def test_scalar_time_and_time_zero():
    H = perfect_chain(5, sparse=True)
    psi0 = site_state(5, 2)
    for backend in ("dense", "sparse"):
        out = evolve(H, psi0, 0.0, backend=backend)
        assert out.shape == (1, 5)
        assert np.max(np.abs(out[0] - psi0)) < 1e-14  # dense: V V^H psi0, exact to rounding
        assert evolve(H, psi0, 1.5, backend=backend).shape == (1, 5)


def test_auto_rule(monkeypatch):
    calls = []
    monkeypatch.setattr(ev, "_evolve_dense", lambda H, p, t: calls.append("dense"))
    monkeypatch.setattr(ev, "_evolve_sparse", lambda H, p, t: calls.append("sparse"))
    monkeypatch.setattr(ev, "SPARSE_CUTOFF", 8)
    evolve(perfect_chain(9, sparse=True), site_state(9), TIMES)  # sparse and N > cutoff
    evolve(perfect_chain(8, sparse=True), site_state(8), TIMES)  # sparse but N <= cutoff
    evolve(perfect_chain(9), site_state(9), TIMES)  # dense H is never converted
    assert calls == ["sparse", "dense", "dense"]


@pytest.mark.parametrize("sparse", [False, True])
def test_rejects_non_hermitian(sparse):
    H = perfect_chain(6)
    H[0, 1] += 1e-6
    with pytest.raises(ValueError, match="not Hermitian"):
        evolve(sp.csr_array(H) if sparse else H, site_state(6), TIMES)
    evolve(H, site_state(6), TIMES, check=False)  # the check can be switched off


def test_hermitian_tolerance_is_relative():
    H = perfect_chain(6, lam=1e6)
    H[0, 1] *= 1 + 1e-14  # relative asymmetry far below 1e-12
    evolve(H, site_state(6), TIMES)
    evolve(np.zeros((3, 3)), site_state(3), TIMES)  # zero matrix passes


@pytest.mark.parametrize(
    ("args", "kwargs", "match"),
    [
        ((np.ones((2, 3)), site_state(2), TIMES), {}, "square"),
        ((perfect_chain(4), site_state(5), TIMES), {}, "psi0"),
        ((perfect_chain(4), site_state(4), np.ones((2, 2))), {}, "1-D"),
        ((perfect_chain(4), site_state(4), [0.0, np.nan]), {}, "finite"),
        ((perfect_chain(4), site_state(4), TIMES), {"backend": "gpu"}, "backend"),
    ],
)
def test_rejects_bad_input(args, kwargs, match):
    with pytest.raises(ValueError, match=match):
        evolve(*args, **kwargs)


def test_rejects_non_finite_h():
    H = perfect_chain(4)
    H[1, 1] = np.inf
    with pytest.raises(ValueError, match="non-finite"):
        evolve(H, site_state(4), TIMES)


def test_sparse_skips_steps_below_machine_precision():
    """A subnormal step used to trigger 0/0 inside expm_multiply; it must be a clean no-op."""
    H = perfect_chain(4, sparse=True)
    psi0 = site_state(4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = evolve(H, psi0, [5e-324, 1e-300, 1.0], backend="sparse")
    assert np.max(np.abs(out[:2] - psi0)) < 1e-15
    assert np.max(np.abs(out[2] - evolve(H, psi0, 1.0, backend="dense")[0])) < 1e-12
