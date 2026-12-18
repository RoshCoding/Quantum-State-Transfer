"""Single-excitation tight-binding Hamiltonians for an N-site chain (hbar = 1).

Builders return a dense ``numpy`` array by default and a ``scipy.sparse.csr_array`` with
``sparse=True``. The helpers that modify ``H`` return the same kind they were given.
"""

from __future__ import annotations

from typing import Literal, overload

import numpy as np
import scipy.sparse as sp

from ._matrix import float_dtype
from ._types import MatrixLike, RngLike, SparseH
from .disorder import Coupling
from .graphs import _check_count

__all__ = [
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
    n = _check_count(n, 1, "n")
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
@overload
def uniform_chain(
    n: int = ..., coupling: float = ..., onsite: float = ..., *, sparse: bool
) -> np.ndarray | SparseH: ...
def uniform_chain(
    n: int = 64, coupling: float = 10.0, onsite: float = -13.6, *, sparse: bool = False
) -> np.ndarray | SparseH:
    """Build an N-site uniform chain with constant coupling and constant on-site energy."""
    n = _check_count(n, 1, "n")
    return _chain(np.full(n - 1, coupling), np.full(n, onsite), sparse=sparse)


@overload
def perfect_chain(
    n: int = ..., lam: float = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def perfect_chain(n: int = ..., lam: float = ..., *, sparse: Literal[True]) -> SparseH: ...
@overload
def perfect_chain(n: int = ..., lam: float = ..., *, sparse: bool) -> np.ndarray | SparseH: ...
def perfect_chain(n: int = 64, lam: float = 1.0, *, sparse: bool = False) -> np.ndarray | SparseH:
    """Build the N-site Christandl perfect state transfer chain.

    Couplings from :func:`perfect_couplings` make H equal to lam times the spin-(n-1)/2
    operator J_x, giving equally spaced eigenvalues and perfect transfer at t = pi / lam.
    """
    return _chain(perfect_couplings(n, lam), sparse=sparse)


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
        return sp.csr_array(sp.csr_array(H, dtype=float_dtype(H)) + bump)
    out = np.array(H, dtype=float_dtype(H), copy=True)
    out[site, site] += height
    return out


def add_coupling_noise(H: MatrixLike, sigma: float, rng: RngLike = None) -> np.ndarray | SparseH:
    """Return a copy of Hermitian H with relative Gaussian disorder on every bond.

    Shorthand for ``Coupling(sigma)(H, rng)``: each non-zero upper-triangle entry, in
    row-major order, is scaled by ``1 + sigma * xi`` with ``xi ~ N(0, 1)`` from one draw and
    mirrored, so H stays exactly Hermitian and the diagonal and sparsity pattern are kept.
    For a chain this is the same random stream as v0.1.0. Integer H is promoted to float.
    """
    return Coupling(sigma)(H, rng)
