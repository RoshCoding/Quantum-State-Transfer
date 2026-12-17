"""Single-excitation tight-binding Hamiltonians for an N-site chain (hbar = 1)."""

from __future__ import annotations

import numpy as np
from numpy.random import Generator, SeedSequence

RngLike = int | Generator | SeedSequence | None


def _chain(couplings: np.ndarray, onsite: np.ndarray | None = None) -> np.ndarray:
    """Build a tridiagonal real-symmetric H from N-1 couplings and optional on-site energies."""
    H = np.diag(couplings, 1) + np.diag(couplings, -1)
    if onsite is not None:
        H = H + np.diag(onsite)
    return H.astype(float)


def uniform_chain(n: int = 64, coupling: float = 10.0, onsite: float = -13.6) -> np.ndarray:
    """Build an N-site uniform chain with constant coupling and constant on-site energy."""
    return _chain(np.full(n - 1, coupling), np.full(n, onsite))


def perfect_chain(n: int = 64, lam: float = 1.0) -> np.ndarray:
    """Build the N-site Christandl perfect state transfer chain.

    Couplings J_j = (lam / 2) * sqrt(j * (n - j)) for j = 1..n-1 make H equal to
    lam times the spin-(n-1)/2 operator J_x, giving equally spaced eigenvalues and
    perfect transfer at t = pi / lam.
    """
    j = np.arange(1, n)
    return _chain(0.5 * lam * np.sqrt(j * (n - j)))


def add_barrier(H: np.ndarray, site: int, height: float) -> np.ndarray:
    """Return a copy of H with an on-site potential barrier added at ``site``."""
    out = H.copy()
    out[site, site] += height
    return out


def add_coupling_noise(H: np.ndarray, sigma: float, rng: RngLike = None) -> np.ndarray:
    """Return a symmetric copy of tridiagonal H with relative Gaussian coupling disorder.

    Each nearest-neighbor bond is scaled independently by ``1 + sigma * xi`` with
    ``xi ~ N(0, 1)``, drawn once on the upper diagonal and mirrored to the lower.
    """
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
