"""Unit conversions between lab values and the code's units (hbar = 1).

The code measures time in microseconds and energy (or coupling) in radians per
microsecond, so ``exp(-i H t)`` needs no constants. Two silent errors to avoid:

- **Factor 2 pi.** A frequency ``f`` quoted in MHz (as ``g / 2 pi``) is an angular
  frequency ``2 pi f`` rad/us: use ``mhz(f)``, not ``f``.
- **Factor 2 from the spin model.** ``H[i, j]`` is the hopping amplitude:
  ``J (s+_i s-_j + h.c.) = (J / 2)(X_i X_j + Y_i Y_j)`` hops with amplitude ``J``, but a
  paper writing ``J (X_i X_j + Y_i Y_j)`` hops with ``2 J``. Check which form a source uses.
- **Factor 2 in dephasing.** ``evolve_open``'s ``dephasing`` is the rate at which the
  coherence between two sites decays. Each site is a qubit, so with a qubit pure-dephasing
  time ``T_phi`` that coherence decays at ``2 / T_phi``: use ``dephasing_rate(t_phi)``.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike

__all__ = ["dephasing_rate", "ghz", "loss_rate", "mhz", "ns", "to_ns"]

_TWO_PI = 2.0 * np.pi


def mhz(f: ArrayLike) -> float | np.ndarray:
    """Convert a frequency in MHz to an angular frequency in rad/us (multiply by 2 pi)."""
    return _TWO_PI * np.asarray(f, dtype=float)[()]


def ghz(f: ArrayLike) -> float | np.ndarray:
    """Convert a frequency in GHz to an angular frequency in rad/us (2 pi * 1000 * f)."""
    return _TWO_PI * 1000.0 * np.asarray(f, dtype=float)[()]


def ns(t: ArrayLike) -> float | np.ndarray:
    """Convert a time in nanoseconds to the code's microseconds."""
    return np.asarray(t, dtype=float)[()] / 1000.0


def to_ns(t_us: ArrayLike) -> float | np.ndarray:
    """Convert a time in the code's microseconds to nanoseconds."""
    return np.asarray(t_us, dtype=float)[()] * 1000.0


def dephasing_rate(t_phi: ArrayLike) -> float | np.ndarray:
    """Site dephasing rate ``2 / T_phi`` for qubits with pure-dephasing time ``t_phi``.

    Coherence between the excitation on site i and on site j involves two qubits, each
    losing phase at ``1 / T_phi``, so it decays at ``2 / T_phi`` (20 us gives 0.1 per us).
    """
    return 2.0 / np.asarray(t_phi, dtype=float)[()]


def loss_rate(t1: ArrayLike) -> float | np.ndarray:
    """Excitation loss rate ``1 / T1`` for qubits with energy-relaxation time ``t1``."""
    return 1.0 / np.asarray(t1, dtype=float)[()]
