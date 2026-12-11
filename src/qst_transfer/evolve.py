"""Exact unitary time evolution for single-excitation Hamiltonians."""

from __future__ import annotations

import numpy as np


def evolve(H: np.ndarray, psi0: np.ndarray, times: np.ndarray) -> np.ndarray:
    """Evolve ``psi0`` under Hermitian ``H`` at ``times``; returns shape ``(len(times), N)``.

    Computes ``psi(t) = V exp(-i E t) V^H psi0`` from one eigendecomposition. Each row
    is ``V @ (phases * c)``, written for all times at once as ``(phases * c) @ V.T``:
    a plain transpose because ``V`` itself (not ``V^H``) is applied, so complex
    Hermitian ``H`` works too. ``eigh`` reads only one triangle of ``H``, so ``H`` must
    be exactly Hermitian (Phase 2 adds a check).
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
