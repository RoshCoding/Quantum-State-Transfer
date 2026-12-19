"""Tests for the static disorder models in ``qst_transfer.disorder``."""

from __future__ import annotations

import pickle

import numpy as np
import pytest
import scipy.sparse as sp

from qst_transfer import grid_graph, perfect_chain, ring_graph
from qst_transfer.disorder import Compose, Coupling, OnSite, unit_noise
from qst_transfer.hamiltonian import add_coupling_noise


@pytest.mark.parametrize("dist", ["gaussian", "uniform"])
def test_unit_noise_has_mean_zero_and_unit_sd(dist):
    x = unit_noise(1, 400_000, dist)
    assert abs(x.mean()) < 0.01
    assert abs(x.std() - 1.0) < 0.01


def test_unit_noise_uniform_is_bounded_by_sqrt3():
    x = unit_noise(2, 100_000, "uniform")
    assert np.abs(x).max() <= np.sqrt(3.0)
    assert np.abs(x).max() > 1.7  # fills the interval


def test_unit_noise_gaussian_is_the_standard_normal_stream():
    assert np.array_equal(unit_noise(5, 10), np.random.default_rng(5).standard_normal(10))


def test_unit_noise_rejects_unknown_dist():
    with pytest.raises(ValueError, match="dist must be one of"):
        unit_noise(0, 3, "cauchy")


def test_coupling_keeps_symmetry_pattern_and_diagonal_but_changes_bonds():
    H = grid_graph(3, 4) + np.diag(np.arange(12.0))
    out = Coupling(0.1)(H, 3)
    assert np.array_equal(out, out.T)
    assert np.array_equal(out != 0, H != 0)
    assert np.array_equal(np.diag(out), np.diag(H))
    bonds = np.triu(H, 1) != 0
    assert np.all(np.triu(out, 1)[bonds] != np.triu(H, 1)[bonds])


@pytest.mark.parametrize("model", [Coupling(0.2), Coupling(0.2, "uniform", relative=False)])
def test_coupling_sparse_matches_dense(model):
    H = ring_graph(7, 0.8) + np.diag(np.linspace(-1, 1, 7))
    dense = model(H, 11)
    sparse = model(sp.csr_array(H), 11)
    assert isinstance(sparse, sp.csr_array)
    assert np.array_equal(sparse.toarray(), dense)


def test_coupling_sigma_zero_is_identity_and_same_seed_same_device():
    H = perfect_chain(12)
    assert np.array_equal(Coupling(0.0)(H, 1), H)
    assert np.array_equal(Coupling(0.05)(H, 9), Coupling(0.05)(H, 9))
    assert not np.array_equal(Coupling(0.05)(H, 9), Coupling(0.05)(H, 10))


def test_add_coupling_noise_is_the_coupling_model():
    H = grid_graph(3, 3)
    assert np.array_equal(add_coupling_noise(H, 0.07, rng=4), Coupling(0.07)(H, 4))


def test_coupling_relative_and_absolute_use_the_same_draws():
    H = perfect_chain(9)
    J = np.diag(H, 1)
    xi = np.random.default_rng(6).standard_normal(8)
    assert np.allclose(np.diag(Coupling(0.1)(H, 6), 1), J * (1 + 0.1 * xi), rtol=0, atol=1e-15)
    absolute = np.diag(Coupling(0.1, relative=False)(H, 6), 1)
    assert np.allclose(absolute, J + 0.1 * xi, rtol=0, atol=1e-15)


def test_coupling_uniform_relative_change_is_bounded():
    H = perfect_chain(40)
    ratio = np.diag(Coupling(0.05, "uniform")(H, 1), 1) / np.diag(H, 1)
    assert np.all(np.abs(ratio - 1) <= 0.05 * np.sqrt(3) + 1e-15)


def test_coupling_exclude_keeps_those_bonds_and_the_others_unchanged():
    n = 10
    H = perfect_chain(n)
    plain = Coupling(0.1)(H, 5)
    masked = Coupling(0.1, exclude=((0, 1), (-2, -1)))(H, 5)
    J = np.diag(H, 1)
    got = np.diag(masked, 1)
    assert got[0] == J[0] and got[-1] == J[-1]
    assert np.array_equal(got[1:-1], np.diag(plain, 1)[1:-1])  # common random numbers
    assert np.array_equal(masked, masked.T)
    reversed_pair = Coupling(0.1, exclude=((1, 0), (n - 1, n - 2)))(H, 5)
    assert np.array_equal(reversed_pair, masked)
    sparse = Coupling(0.1, exclude=((0, 1), (-2, -1)))(sp.csr_array(H), 5)
    assert np.array_equal(sparse.toarray(), masked)


def test_coupling_exclude_rejects_non_bonds_and_bad_pairs():
    H = perfect_chain(6)
    with pytest.raises(ValueError, match="not a bond"):
        Coupling(0.1, exclude=((0, 2),))(H, 0)
    with pytest.raises(ValueError, match="out of range"):
        Coupling(0.1, exclude=((0, 6),))(H, 0)
    with pytest.raises(ValueError, match="site pairs"):
        Coupling(0.1, exclude=((0, 1, 2),))
    # A single bare pair used to fail with "object of type 'int' has no len()".
    with pytest.raises(ValueError, match=r"sequence of site pairs such as \(\(0, 1\),\)"):
        Coupling(0.1, exclude=(0, 1))
    with pytest.raises(TypeError, match="sequence of site pairs"):
        Coupling(0.1, exclude=5)
    with pytest.raises(TypeError, match="sites must be integers"):
        Coupling(0.1, exclude=((0, 1.5),))
    assert Coupling(0.1, exclude=[[0, 1], np.array([2, 3])]).exclude == ((0, 1), (2, 3))


def test_coupling_complex_hermitian_stays_hermitian():
    H = ring_graph(5).astype(complex)
    H[0, 4], H[4, 0] = 1j, -1j
    out = Coupling(0.2, relative=False)(H, 3)
    assert np.array_equal(out, out.conj().T)


@pytest.mark.parametrize(
    ("kwargs", "error"),
    [
        ({"sigma": -0.1}, ValueError),
        ({"sigma": float("nan")}, ValueError),
        ({"sigma": "0.1"}, TypeError),
        ({"sigma": 0.1, "dist": "normal"}, ValueError),
    ],
)
@pytest.mark.parametrize("cls", [Coupling, OnSite])
def test_models_validate_their_parameters(cls, kwargs, error):
    with pytest.raises(error):
        cls(**kwargs)


def test_models_reject_non_square_matrices():
    with pytest.raises(ValueError, match="square"):
        Coupling(0.1)(np.zeros((2, 3)), 0)
    with pytest.raises(ValueError, match="square"):
        OnSite(0.1)(np.zeros(4), 0)


def test_onsite_changes_only_the_diagonal():
    H = grid_graph(3, 3) + np.diag(np.arange(1.0, 10.0))
    for model in (OnSite(0.3), OnSite(0.3, relative=True)):
        out = model(H, 2)
        off = ~np.eye(9, dtype=bool)
        assert np.array_equal(out[off], H[off])
        assert np.all(np.diag(out) != np.diag(H))


def test_onsite_absolute_and_relative_values():
    H = np.diag([0.0, 2.0, -1.0]) + np.diag([1.0, 1.0], 1) + np.diag([1.0, 1.0], -1)
    xi = np.random.default_rng(8).standard_normal(3)
    assert np.array_equal(np.diag(OnSite(0.2)(H, 8)), np.diag(H) + 0.2 * xi)
    rel = np.diag(OnSite(0.2, relative=True)(H, 8))
    assert np.array_equal(rel, np.diag(H) * (1 + 0.2 * xi))
    assert rel[0] == 0.0  # zero energies stay zero


@pytest.mark.parametrize("relative", [False, True])
def test_onsite_sparse_matches_dense(relative):
    H = perfect_chain(8) + np.diag([0.0, 1.0, 0.0, 2.0, 0.0, 0.0, -1.0, 0.5])
    dense = OnSite(0.4, "uniform", relative=relative)(H, 3)
    sparse = OnSite(0.4, "uniform", relative=relative)(sp.csr_array(H), 3)
    assert isinstance(sparse, sp.csr_array)
    assert np.array_equal(sparse.toarray(), dense)
    if relative:  # no new diagonal entries are stored where the energy was zero
        assert sparse.nnz == sp.csr_array(H).nnz


def test_compose_applies_parts_in_order_with_one_generator():
    H = perfect_chain(10)
    model = Compose((Coupling(0.05), OnSite(0.1, relative=False)))
    gen = np.random.default_rng(4)
    expected = OnSite(0.1)(Coupling(0.05)(H, gen), gen)
    assert np.array_equal(model(H, 4), expected)
    assert Compose([Coupling(0.05)]).parts == (Coupling(0.05),)
    with pytest.raises(TypeError, match="disorder model"):
        Compose((Coupling(0.1), 3))


def test_draws_do_not_depend_on_sigma():
    """Coupling always draws, so a later OnSite sees the same noise at every coupling sigma."""
    H = perfect_chain(8)
    a = Compose((Coupling(0.0), OnSite(0.1)))(H, 1)
    b = Compose((Coupling(0.2), OnSite(0.1)))(H, 1)
    assert np.array_equal(np.diag(a), np.diag(b))


def test_models_are_frozen_picklable_and_comparable():
    model = Compose((Coupling(0.02, exclude=[(0, 1)]), OnSite(np.float64(0.1), relative=True)))
    assert pickle.loads(pickle.dumps(model)) == model
    assert hash(model) == hash(pickle.loads(pickle.dumps(model)))
    assert type(model.parts[1].sigma) is float
    assert model.parts[0].exclude == ((0, 1),)
    with pytest.raises(AttributeError):
        model.parts[0].sigma = 0.5  # type: ignore[misc]


def test_models_do_not_mutate_input():
    H = perfect_chain(6)
    S = sp.csr_array(H)
    before, before_s = H.copy(), S.copy()
    Compose((Coupling(0.1), OnSite(0.1)))(H, 1)
    Compose((Coupling(0.1), OnSite(0.1)))(S, 1)
    assert np.array_equal(H, before)
    assert (S != before_s).nnz == 0
