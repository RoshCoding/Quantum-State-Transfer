"""Tests for Hamiltonian construction and perturbation helpers."""

from __future__ import annotations

import numpy as np

from qst_transfer.hamiltonian import add_barrier, add_coupling_noise, perfect_chain, uniform_chain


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
