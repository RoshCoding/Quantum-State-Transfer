"""Analysis helpers and analytic references for single-excitation transfer."""

from __future__ import annotations

import numpy as np
from scipy.special import jv


def probabilities(psi_t: np.ndarray) -> np.ndarray:
    """Convert complex state amplitudes ``psi_t`` to site probabilities ``|psi|^2``."""
    return np.abs(psi_t) ** 2


def bessel_reference(n_sites: int, coupling: float, t: float) -> np.ndarray:
    """Analytic semi-infinite uniform-chain probabilities at time ``t``.

    Valid only before the wavefront reflects from the far boundary
    (approximately ``t < n_sites / (2 * coupling)``).
    """
    n = np.arange(n_sites)
    return (jv(n, 2 * coupling * t) + jv(n + 2, 2 * coupling * t)) ** 2


def peak_transfer(P: np.ndarray, times: np.ndarray, target: int = -1) -> tuple[float, float]:
    """Return ``(max_probability, time_of_max)`` at ``target`` over ``times``."""
    k = int(np.argmax(P[:, target]))
    return float(P[k, target]), float(times[k])
