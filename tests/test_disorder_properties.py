"""Property tests for disorder models, ensembles and statistics (Hypothesis).

Example counts come from the profile in ``conftest.py``: ``ci`` (default) or ``deep``.
"""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
from hypothesis import given
from hypothesis import strategies as st

from qst_transfer import Compose, Coupling, OnSite, TransferPeak, perfect_chain, run_ensemble
from qst_transfer.graphs import from_edges
from qst_transfer.stats import rim, wilson_interval

pytestmark = pytest.mark.property

seeds = st.integers(min_value=0, max_value=2**32 - 1)
sigmas = st.floats(min_value=0.0, max_value=0.5)
dists = st.sampled_from(["gaussian", "uniform"])


@st.composite
def graph_matrices(draw, max_n: int = 10):
    """A random weighted simple graph with on-site energies, as a dense matrix."""
    n = draw(st.integers(min_value=2, max_value=max_n))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    edges = draw(st.lists(st.sampled_from(pairs), unique=True, max_size=len(pairs)))
    w = draw(st.lists(st.floats(0.1, 2.0), min_size=len(edges), max_size=len(edges)))
    onsite = draw(st.lists(st.floats(-1.0, 1.0), min_size=n, max_size=n))
    return from_edges(n, edges, w, onsite)


@given(H=graph_matrices(), sigma=sigmas, dist=dists, relative=st.booleans(), seed=seeds)
def test_coupling_keeps_symmetry_and_pattern_dense_equals_sparse(H, sigma, dist, relative, seed):
    model = Coupling(sigma, dist, relative)
    out = model(H, seed)
    assert np.array_equal(out, out.T)
    assert np.array_equal(np.diag(out), np.diag(H))
    off = ~np.eye(len(H), dtype=bool)
    assert np.all((out != 0)[off] <= (H != 0)[off])  # no new bonds
    assert np.array_equal(model(sp.csr_array(H), seed).toarray(), out)


@given(H=graph_matrices(), sigma=sigmas, dist=dists, relative=st.booleans(), seed=seeds)
def test_onsite_touches_only_the_diagonal_dense_equals_sparse(H, sigma, dist, relative, seed):
    model = OnSite(sigma, dist, relative)
    out = model(H, seed)
    off = ~np.eye(len(H), dtype=bool)
    assert np.array_equal(out[off], H[off])
    assert np.array_equal(model(sp.csr_array(H), seed).toarray(), out)


@given(k=st.integers(min_value=1, max_value=8), extra=st.integers(0, 8), seed=seeds, sigma=sigmas)
def test_trial_k_does_not_depend_on_the_ensemble_size(k, extra, seed, sigma):
    H0 = perfect_chain(6)
    model, metric = Compose((Coupling(sigma), OnSite(sigma))), TransferPeak(3.2, dt=0.1)
    short = run_ensemble(H0, model, metric, k, seed)
    long = run_ensemble(H0, model, metric, k + extra, seed)
    assert np.array_equal(short, long[:k])


@given(f=st.lists(st.floats(0.0, 1.0), min_size=1, max_size=50))
def test_rim_never_decreases_with_p(f):
    values = [rim(f, p) for p in (1, 1.5, 2, 3, 8)]
    assert all(a <= b + 1e-12 for a, b in zip(values, values[1:], strict=False))
    assert values[0] == pytest.approx(1 - np.mean(f), abs=1e-12)


@given(n=st.integers(1, 2000), data=st.data(), level=st.floats(0.5, 0.999))
def test_wilson_interval_contains_the_estimate_inside_unit_interval(n, data, level):
    k = data.draw(st.integers(0, n))
    lo, hi = wilson_interval(k, n, level)
    assert 0.0 <= lo <= k / n <= hi <= 1.0
