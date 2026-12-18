"""Single-excitation tight-binding Hamiltonians for an N-site chain (hbar = 1).

Builders return a dense ``numpy`` array by default and a ``scipy.sparse.csr_array`` with
``sparse=True``. The helpers that modify ``H`` return the same kind they were given.
"""

from __future__ import annotations

from typing import Literal, overload

import numpy as np
import scipy.sparse as sp

from ._types import MatrixLike, RngLike, SparseH

__all__ = [
    "RngLike",
    "add_barrier",
    "add_coupling_noise",
    "perfect_chain",
    "perfect_couplings",
    "uniform_chain",
]


def _chain(
    couplings: np.ndarray, onsite: np.ndarray | None = None, *, sparse: bool = False
) -> np.ndarray | SparseH:
    """Build a tridiagonal real-symmetric H from N-1 couplings and optional on-site energies."""
    couplings = np.asarray(couplings, dtype=float)
    if sparse:
        diagonals = [couplings, couplings]
        offsets = [1, -1]
        if onsite is not None:
            diagonals.append(np.asarray(onsite, dtype=float))
            offsets.append(0)
        n = len(couplings) + 1
        return sp.csr_array(sp.diags_array(diagonals, offsets=offsets, shape=(n, n)))
    H = np.diag(couplings, 1) + np.diag(couplings, -1)
    if onsite is not None:
        H = H + np.diag(onsite)
    return H.astype(float)


def perfect_couplings(n: int, lam: float = 1.0) -> np.ndarray:
    """Return the N-1 Christandl couplings ``J_j = (lam / 2) * sqrt(j * (n - j))``, j = 1..n-1."""
    if n < 1:
        raise ValueError(f"n must be at least 1, got {n}")
    j = np.arange(1, n)
    return 0.5 * lam * np.sqrt(j * (n - j))


@overload
def uniform_chain(
    n: int = ..., coupling: float = ..., onsite: float = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def uniform_chain(
    n: int = ..., coupling: float = ..., onsite: float = ..., *, sparse: Literal[True]
) -> SparseH: ...
def uniform_chain(
    n: int = 64, coupling: float = 10.0, onsite: float = -13.6, *, sparse: bool = False
) -> np.ndarray | SparseH:
    """Build an N-site uniform chain with constant coupling and constant on-site energy."""
    return _chain(np.full(n - 1, coupling), np.full(n, onsite), sparse=sparse)


@overload
def perfect_chain(
    n: int = ..., lam: float = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def perfect_chain(n: int = ..., lam: float = ..., *, sparse: Literal[True]) -> SparseH: ...
def perfect_chain(n: int = 64, lam: float = 1.0, *, sparse: bool = False) -> np.ndarray | SparseH:
    """Build the N-site Christandl perfect state transfer chain.

    Couplings from :func:`perfect_couplings` make H equal to lam times the spin-(n-1)/2
    operator J_x, giving equally spaced eigenvalues and perfect transfer at t = pi / lam.
    """
    return _chain(perfect_couplings(n, lam), sparse=sparse)


def _float_dtype(H: MatrixLike) -> np.dtype:
    """Return H's dtype promoted to at least float64, so integer input cannot truncate."""
    return np.result_type(H.dtype if sp.issparse(H) else np.asarray(H).dtype, np.float64)


def _site_index(site: int, n: int) -> int:
    """Normalize a possibly negative site index, raising ``IndexError`` like NumPy."""
    if not -n <= site < n:
        raise IndexError(f"site {site} is out of range for {n} sites")
    return site % n


def add_barrier(H: MatrixLike, site: int, height: float) -> np.ndarray | SparseH:
    """Return a copy of H with an on-site potential barrier added at ``site``.

    Integer H is promoted to float (complex stays complex), so the height is never truncated.
    """
    if sp.issparse(H):
        n = H.shape[0]
        i = _site_index(site, n)
        bump = sp.csr_array(([float(height)], ([i], [i])), shape=H.shape)
        return sp.csr_array(sp.csr_array(H, dtype=_float_dtype(H)) + bump)
    out = np.array(H, dtype=_float_dtype(H), copy=True)
    out[site, site] += height
    return out


def add_coupling_noise(H: MatrixLike, sigma: float, rng: RngLike = None) -> np.ndarray | SparseH:
    """Return a copy of Hermitian H with relative Gaussian disorder on every bond.

    A bond is a non-zero off-diagonal entry. Bonds are taken from the upper triangle in
    row-major order, each scaled by ``1 + sigma * xi`` with ``xi ~ N(0, 1)`` from one draw,
    and mirrored (conjugated) to the lower triangle, so H stays exactly Hermitian and the
    diagonal and sparsity pattern are unchanged. For a chain this is the same random
    stream as v0.1.0; a chain bond that is exactly zero no longer consumes a draw.
    Integer H is promoted to float (complex stays complex) before the bonds are scaled.
    """
    if sp.issparse(H):
        return _sparse_coupling_noise(H, sigma, rng)
    out = np.array(H, dtype=_float_dtype(H), copy=True)
    if sigma == 0:
        return out
    gen = np.random.default_rng(rng)
    rows, cols = np.nonzero(np.triu(out, 1))
    xi = gen.standard_normal(len(rows))
    scaled = out[rows, cols] * (1.0 + sigma * xi)
    out[rows, cols] = scaled
    out[cols, rows] = np.conj(scaled)
    return out


def _sparse_coupling_noise(H: MatrixLike, sigma: float, rng: RngLike) -> SparseH:
    """Sparse branch of :func:`add_coupling_noise`; same bond order and stream as dense."""
    csr = sp.csr_array(H, dtype=_float_dtype(H), copy=True)
    csr.sum_duplicates()  # also sorts indices, so COO below is in row-major order
    if sigma == 0:
        return csr
    coo = csr.tocoo()
    r, c, v = coo.row, coo.col, coo.data.copy()
    upper = c > r
    bond = upper & (v != 0)
    xi = np.random.default_rng(rng).standard_normal(int(bond.sum()))
    v[bond] = v[bond] * (1.0 + sigma * xi)
    # Keep the diagonal and the upper triangle, then rebuild the lower one as its mirror.
    keep = upper | (r == c)
    ru, cu, vu = r[upper], c[upper], v[upper]
    rows = np.concatenate([r[keep], cu])
    cols = np.concatenate([c[keep], ru])
    data = np.concatenate([v[keep], np.conj(vu)])
    out = sp.csr_array((data, (rows, cols)), shape=csr.shape)
    out.sort_indices()
    return out
