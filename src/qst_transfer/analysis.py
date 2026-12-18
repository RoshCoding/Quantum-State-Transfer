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
    """Return ``(max_probability, time_of_max)`` at ``target`` over ``times``.

    ``P`` has shape ``(len(times), N)``, as returned by :func:`probabilities`.
    """
    P = np.asarray(P)
    if P.ndim != 2 or P.shape[0] != len(times):
        raise ValueError(f"P must have shape (len(times), N) = ({len(times)}, N), got {P.shape}")
    k = int(np.argmax(P[:, target]))
    return float(P[k, target]), float(times[k])


def ring_reference(n: int, coupling: float, t: float) -> np.ndarray:
    """Analytic probabilities on a uniform ``n``-site ring (n >= 3) started on site 0.

    The infinite line gives amplitude ``(-i)^k J_k(2 J t)`` on site k; the ring wraps the
    line, so site s sums the images ``k = s + m n`` over all integers m. The sum is cut
    where the Bessel terms are negligible (order beyond ``x + 10 x^(1/3) + 40``).
    """
    if n < 3:
        raise ValueError(f"n must be at least 3, got {n}")
    x = 2.0 * coupling * t
    m_max = int(np.ceil((abs(x) + 10.0 * abs(x) ** (1 / 3) + 40.0) / n)) + 2
    k = np.arange(n)[None, :] + n * np.arange(-m_max, m_max + 1)[:, None]
    amp = ((-1j) ** (k % 4) * jv(k, x)).sum(axis=0)
    return np.abs(amp) ** 2
