"""Tests for Hamiltonian construction and perturbation helpers."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp

from qst_transfer.hamiltonian import (
    add_barrier,
    add_coupling_noise,
    perfect_chain,
    perfect_couplings,
    uniform_chain,
)


def _grid3() -> np.ndarray:
    """3 x 3 uniform grid built by hand (Kronecker sum of two 3-site paths), 12 bonds."""
    P = np.diag(np.ones(2), 1)
    P = P + P.T
    return np.kron(np.eye(3), P) + np.kron(P, np.eye(3))


def test_noise_reproducible_and_distinct_seeds():
    H = perfect_chain(16)
    H1 = add_coupling_noise(H, 0.05, rng=7)
    H2 = add_coupling_noise(H, 0.05, rng=7)
    H3 = add_coupling_noise(H, 0.05, rng=8)
    assert np.array_equal(H1, H2)
    assert not np.array_equal(H1, H3)


def test_noise_exact_symmetry():
    H = perfect_chain(32)
    H_noisy = add_coupling_noise(H, 0.1, rng=42)
    assert np.array_equal(H_noisy, H_noisy.T)


def test_noise_sigma_zero_unchanged():
    H = perfect_chain(16)
    H_zero = add_coupling_noise(H, 0.0, rng=7)
    assert np.array_equal(H_zero, H)


def test_noise_accepts_generator():
    H = perfect_chain(16)
    H_gen = add_coupling_noise(H, 0.05, rng=np.random.default_rng(123))
    H_seed = add_coupling_noise(H, 0.05, rng=123)
    assert np.array_equal(H_gen, H_seed)


def test_helpers_do_not_mutate_input():
    H = uniform_chain(16)
    H_orig = H.copy()
    _ = add_coupling_noise(H, 0.1, rng=5)
    _ = add_barrier(H, 4, 2.5)
    assert np.array_equal(H, H_orig)


def test_add_barrier_changes_one_diagonal_entry():
    H = perfect_chain(16)
    H_bar = add_barrier(H, 5, 3.5)
    diff = H_bar - H
    assert diff[5, 5] == 3.5
    diff[5, 5] = 0.0
    assert np.array_equal(diff, np.zeros_like(H))


def _add_coupling_noise_v010(H: np.ndarray, sigma: float, rng=None) -> np.ndarray:
    """Frozen copy of the v0.1.0 implementation (chain bonds only), kept as a reference."""
    out = H.copy()
    if sigma == 0:
        return out
    gen = np.random.default_rng(rng)
    n = out.shape[0]
    xi = gen.standard_normal(n - 1)
    idx = np.arange(n - 1)
    scaled = out[idx, idx + 1] * (1.0 + sigma * xi)
    out[idx, idx + 1] = scaled
    out[idx + 1, idx] = scaled
    return out


@pytest.mark.parametrize("n", [2, 3, 16, 64])
@pytest.mark.parametrize("seed", [0, 7, 12345])
def test_noise_stream_matches_v010_on_chains(n, seed):
    """Seeded chain disorder must stay bit-identical to v0.1.0, so old results reproduce."""
    for H in (perfect_chain(n), add_barrier(uniform_chain(n), n // 2, 1.5)):
        assert np.array_equal(
            add_coupling_noise(H, 0.07, rng=seed), _add_coupling_noise_v010(H, 0.07, rng=seed)
        )


@pytest.mark.parametrize(
    ("build", "n", "error"),
    [
        (perfect_chain, 0, ValueError),
        (uniform_chain, 0, ValueError),
        (perfect_couplings, -1, ValueError),
        (perfect_chain, 4.0, TypeError),
        (uniform_chain, 4.5, TypeError),
        (perfect_chain, True, TypeError),
    ],
)
def test_chain_size_must_be_a_positive_integer(build, n, error):
    with pytest.raises(error, match="n must"):
        build(n)


def test_chain_size_accepts_numpy_integers():
    assert np.array_equal(perfect_chain(np.int64(5)), perfect_chain(5))
    assert uniform_chain(1).shape == (1, 1)


def test_perfect_couplings_values():
    n, lam = 6, 0.8
    j = np.arange(1, n)
    assert np.allclose(perfect_couplings(n, lam), 0.4 * np.sqrt(j * (n - j)), rtol=0, atol=1e-15)
    assert np.array_equal(np.diag(perfect_chain(n, lam), 1), perfect_couplings(n, lam))
    with pytest.raises(ValueError, match="at least 1"):
        perfect_couplings(0)


@pytest.mark.parametrize("n", [1, 2, 7])
def test_sparse_chains_equal_dense(n):
    for dense, sparse in (
        (perfect_chain(n, 1.3), perfect_chain(n, 1.3, sparse=True)),
        (uniform_chain(n), uniform_chain(n, sparse=True)),
    ):
        assert isinstance(sparse, sp.csr_array)
        assert isinstance(dense, np.ndarray)
        assert np.array_equal(sparse.toarray(), dense)


def test_add_barrier_sparse_keeps_type_and_values():
    H = perfect_chain(8, sparse=True)
    for site in (3, -1):
        out = add_barrier(H, site, 2.5)
        assert isinstance(out, sp.csr_array)
        assert np.array_equal(out.toarray(), add_barrier(perfect_chain(8), site, 2.5))
    assert np.array_equal(H.toarray(), perfect_chain(8))  # input not mutated
    with pytest.raises(IndexError, match="out of range"):
        add_barrier(H, 8, 1.0)


def test_noise_perturbs_every_bond_of_a_grid():
    H = _grid3()
    Hn = add_coupling_noise(H, 0.1, rng=1)
    bonds = np.triu(H, 1) != 0
    assert bonds.sum() == 12
    assert np.all(np.triu(Hn, 1)[bonds] != np.triu(H, 1)[bonds])
    assert np.array_equal(Hn != 0, H != 0)  # pattern unchanged
    assert np.array_equal(Hn, Hn.T)
    assert np.array_equal(np.diag(Hn), np.diag(H))


def test_noise_sparse_matches_dense():
    H = _grid3() + np.diag(np.arange(9.0))
    dense = add_coupling_noise(H, 0.2, rng=11)
    sparse = add_coupling_noise(sp.csr_array(H), 0.2, rng=11)
    assert isinstance(sparse, sp.csr_array)
    assert np.array_equal(sparse.toarray(), dense)
    assert np.array_equal(sparse.toarray() != 0, H != 0)
    unchanged = add_coupling_noise(sp.csr_array(H), 0.0, rng=11)
    assert isinstance(unchanged, sp.csr_array)
    assert np.array_equal(unchanged.toarray(), H)


def test_noise_keeps_explicit_zero_bond_structure():
    rows, cols = np.array([0, 1, 1, 2]), np.array([1, 0, 2, 1])
    H = sp.csr_array((np.array([1.0, 1.0, 0.0, 0.0]), (rows, cols)), shape=(3, 3))
    out = add_coupling_noise(H, 0.3, rng=2)
    assert out.nnz == H.nnz  # the zero bond stays stored
    assert out.toarray()[1, 2] == 0.0
    assert out.toarray()[0, 1] == out.toarray()[1, 0] != 1.0


def test_noise_complex_hermitian_stays_hermitian():
    H = _grid3().astype(complex)
    H[0, 1], H[1, 0] = 1j, -1j
    out = add_coupling_noise(H, 0.1, rng=4)
    assert np.array_equal(out, out.conj().T)


@pytest.mark.parametrize("sparse", [False, True])
def test_integer_matrix_is_promoted_not_truncated(sparse):
    """Integer input used to keep its dtype, so noise vanished and 0.5 barriers became 0."""
    H_int = np.array([[0, 2, 0], [2, 0, 2], [0, 2, 0]])
    H_float = H_int.astype(float)
    wrap = sp.csr_array if sparse else np.asarray
    dense = (lambda M: M.toarray()) if sparse else np.asarray
    noisy = add_coupling_noise(wrap(H_int), 0.3, rng=1)
    assert dense(noisy).dtype == np.float64
    assert np.array_equal(dense(noisy), dense(add_coupling_noise(wrap(H_float), 0.3, rng=1)))
    assert not np.array_equal(dense(noisy), H_float)
    barrier = add_barrier(wrap(H_int), 0, 0.5)
    assert dense(barrier).dtype == np.float64
    assert dense(barrier)[0, 0] == 0.5


def test_complex_matrix_stays_complex():
    H = perfect_chain(4).astype(complex)
    assert add_barrier(H, 1, 0.5).dtype == np.complex128
    assert add_coupling_noise(H, 0.1, rng=3).dtype == np.complex128
