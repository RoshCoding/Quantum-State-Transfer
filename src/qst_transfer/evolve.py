"""Exact unitary time evolution for single-excitation Hamiltonians."""

from __future__ import annotations

from typing import Literal

import numpy as np
import scipy.sparse as sp
from numpy.typing import ArrayLike
from scipy.sparse.linalg import expm_multiply

from ._matrix import as_dense
from ._types import MatrixLike

__all__ = ["SPARSE_CUTOFF", "evolve", "site_state"]

# Sites above which backend="auto" uses the sparse backend for a sparse H. Set from
# scripts/bench_backends.py (2026-12-17; Intel Core Ultra 7 258V, 8 cores, numpy 2.5.5,
# scipy 1.18.1; best of 3, times up to t = 50 with J = 1). Ratio = sparse time / dense time:
#
#     graph     N    51 times   1201 times
#     path    1000     0.34        2.80
#     path    2000     0.07        0.76
#     grid    1024     0.39        2.94
#     grid    2025     0.11        0.96
#
# Rule: sparse must win with 51 times and be at most 2x slower with 1201 times. That holds
# from N = 2000 but not at N = 1000 on both graphs, so the cutoff sits between them. Below
# about 500 sites dense wins in every case. Longer times favour dense (sparse cost grows
# with t * ||H||); pass backend= to override.
SPARSE_CUTOFF = 1500

HERMITIAN_RTOL = 1e-12
"""``check=True`` rejects H when ``max|H - H^H| > HERMITIAN_RTOL * max|H|``."""


def _check_hermitian(H: MatrixLike) -> None:
    """Raise ``ValueError`` if H has non-finite entries or is not Hermitian to HERMITIAN_RTOL."""
    data = sp.csr_array(H).data if sp.issparse(H) else np.asarray(H)
    if not np.all(np.isfinite(data)):
        raise ValueError("H contains non-finite entries")
    if sp.issparse(H):
        diff = sp.csr_array(H - H.conj().T).data
    else:
        diff = data - data.conj().T
    scale = float(np.max(np.abs(data))) if data.size else 0.0
    dev = float(np.max(np.abs(diff))) if diff.size else 0.0
    if dev > HERMITIAN_RTOL * scale:
        raise ValueError(
            f"H is not Hermitian: max|H - H^H| = {dev:.3e} exceeds {HERMITIAN_RTOL:g} * max|H|"
            " (eigh would silently use one triangle)"
        )


def _evolve_dense(H: np.ndarray, psi0: np.ndarray, times: np.ndarray) -> np.ndarray:
    """Diagonalize once: ``psi(t) = V exp(-i E t) V^H psi0`` for all times at once.

    Each row is ``V @ (phases * c)``, written as ``(phases * c) @ V.T``: a plain transpose
    because ``V`` itself (not ``V^H``) is applied, so complex Hermitian H works too.
    """
    w, V = np.linalg.eigh(H)
    c = V.conj().T @ psi0
    phases = np.exp(-1j * np.outer(times, w))
    return (phases * c) @ V.T


def _evolve_sparse(H: sp.csr_array, psi0: np.ndarray, times: np.ndarray) -> np.ndarray:
    """Step ``expm_multiply`` from t = 0 through ``times`` in the given order (any spacing)."""
    out = np.empty((len(times), H.shape[0]), dtype=complex)
    psi = psi0.astype(complex)
    # ||exp(-i H dt) psi - psi|| <= |dt| ||H||_1, so a step below machine epsilon changes
    # nothing; skipping it also avoids a 0/0 inside expm_multiply for subnormal dt.
    norm1 = float(abs(H).sum(axis=0).max()) if H.nnz else 0.0
    t_prev = 0.0
    for k, t in enumerate(times):
        if abs(t - t_prev) * norm1 > np.finfo(float).eps:
            psi = expm_multiply((-1j * (t - t_prev)) * H, psi)
            t_prev = t
        out[k] = psi
    return out


def evolve(
    H: MatrixLike,
    psi0: ArrayLike,
    times: ArrayLike,
    backend: Literal["auto", "dense", "sparse"] = "auto",
    check: bool = True,
) -> np.ndarray:
    """Evolve ``psi0`` under Hermitian ``H`` at ``times``; returns shape ``(len(times), N)``.

    ``H`` may be dense or sparse. ``backend="dense"`` diagonalizes once (best for small N
    and many times); ``"sparse"`` steps ``scipy.sparse.linalg.expm_multiply`` between the
    times (best for large sparse H). ``"auto"`` picks sparse only for a sparse H with more
    than ``SPARSE_CUTOFF`` sites; a dense H is never converted. ``times`` may be a scalar,
    unsorted, repeated or negative. ``check=True`` rejects a non-Hermitian or non-finite H,
    because ``eigh`` silently reads only one triangle.
    """
    times = np.atleast_1d(np.asarray(times, dtype=float))
    if times.ndim != 1:
        raise ValueError(f"times must be a scalar or 1-D, got shape {times.shape}")
    if not np.all(np.isfinite(times)):
        raise ValueError("times must be finite")
    is_sparse = sp.issparse(H)
    if not is_sparse:
        H = np.asarray(H)
    if H.ndim != 2 or H.shape[0] != H.shape[1]:
        raise ValueError(f"H must be a square matrix, got shape {H.shape}")
    n = H.shape[0]
    psi0 = np.asarray(psi0)
    if psi0.shape != (n,):
        raise ValueError(f"psi0 must have shape ({n},) to match H, got {psi0.shape}")
    if backend not in ("auto", "dense", "sparse"):
        raise ValueError(f"backend must be 'auto', 'dense' or 'sparse', got {backend!r}")
    if check:
        _check_hermitian(H)
    if backend == "auto":
        backend = "sparse" if is_sparse and n > SPARSE_CUTOFF else "dense"
    if backend == "sparse":
        return _evolve_sparse(sp.csr_array(H), psi0, times)
    return _evolve_dense(as_dense(H), psi0, times)


def site_state(n: int, site: int = 0) -> np.ndarray:
    """Return the normalized single-excitation basis state localized at ``site``."""
    psi = np.zeros(n, dtype=complex)
    psi[site] = 1.0
    return psi
