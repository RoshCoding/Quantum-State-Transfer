"""Exact unitary time evolution for single-excitation Hamiltonians."""

from __future__ import annotations

import numpy as np


def evolve(H: np.ndarray, psi0: np.ndarray, times: np.ndarray) -> np.ndarray:
    """Evolve ``psi0`` under real-symmetric ``H`` at ``times``.

    Computes ``psi(t) = V exp(-i E t) V^H psi0`` via a single eigendecomposition,
    returning shape ``(len(times), N)``. Because ``H`` is real-symmetric, ``V`` is
    real-orthogonal and row-major ``(phases * c) @ V.T`` computes ``(V @ ...)``
    without conjugation.
    """
    w, V = np.linalg.eigh(H)
    c = V.conj().T @ psi0
    phases = np.exp(-1j * np.outer(times, w))
    return (phases * c) @ V.T


def site_state(n: int, site: int = 0) -> np.ndarray:
    """Return the normalized single-excitation basis state localized at ``site``."""
    psi = np.zeros(n, dtype=complex)
    psi[site] = 1.0
    return psi
