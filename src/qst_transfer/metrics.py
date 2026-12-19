"""Figures of merit: transfer probability and qubit fidelity, at a fixed or the best time.

The sender's qubit ``a|0> + b|1>`` becomes ``a|vac> + b|source>`` on the chain, with the
vacuum energy fixed to 0. The transfer amplitude is ``f(t) = <target| exp(-iHt) |source>``.
Averaged over the Bloch sphere, the received qubit's fidelity is Bose's
``F = 1/2 + g/3 + P/6`` (PRL 91, 207901, 2003), with ``P = |f|^2`` the transfer probability
and ``g`` set by the phase mode:

- ``phase=None``: no correction, ``g = Re f``. A constant on-site energy changes this.
- ``phase=alpha0`` (a float): the receiver undoes a fixed phase chosen at design time,
  ``g = Re(f e^(-i alpha0))``; :func:`transit_phase` gives the clean device's phase.
- ``phase="oracle"``: each device's own phase is removed, ``g = |f|`` (an upper bound).

Every metric is a frozen, picklable dataclass called as ``metric(H) -> float``. Each names
the quantity it measures and its readout: at a fixed time ``t``, or the best sampled time
up to ``t_max``.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import floor, isfinite
from numbers import Real
from typing import Literal

import numpy as np
import scipy.sparse as sp
from numpy.typing import ArrayLike

from ._types import MatrixLike, Phase
from .evolve import evolve, site_state
from .open_system import evolve_open, vacuum_coherence

__all__ = [
    "FidelityAtTime",
    "FidelityPeak",
    "ProbabilityAtTime",
    "TransferPeak",
    "amplitude",
    "arrival_window",
    "average_fidelity",
    "refine_peak",
    "transfer_probability",
    "transit_phase",
]


def _check_phase(phase: object) -> float | Literal["oracle"] | None:
    """Return ``phase`` normalized (floats as ``float``), or raise for an invalid mode."""
    if phase is None:
        return None
    if isinstance(phase, str) and phase == "oracle":
        return "oracle"  # a plain str, also for numpy.str_
    if isinstance(phase, str):
        raise ValueError(f"phase must be None, a float or 'oracle', got {phase!r}")
    if isinstance(phase, bool) or not isinstance(phase, (int, float, np.integer, np.floating)):
        raise TypeError(f"phase must be None, a float or 'oracle', got {phase!r}")
    value = float(phase)
    if not isfinite(value):
        raise ValueError(f"phase must be finite, got {phase!r}")
    return value


def _scalar(x: np.ndarray) -> float | np.ndarray:
    """A 0-d array as a Python float; any other array unchanged."""
    return float(x) if np.ndim(x) == 0 else x


def amplitude(psi_t: ArrayLike, target: int = -1) -> complex | np.ndarray:
    """The complex amplitude on ``target``: ``psi_t[..., target]``.

    ``psi_t`` is a state (shape ``(N,)``) or the output of :func:`evolve` (``(T, N)``).
    """
    psi = np.asarray(psi_t)
    a = psi[..., target]
    return complex(a) if a.ndim == 0 else a


def transfer_probability(psi_t: ArrayLike, target: int = -1) -> float | np.ndarray:
    """The probability ``|psi_t[..., target]|^2`` of finding the excitation on ``target``."""
    return _scalar(np.abs(np.asarray(psi_t)[..., target]) ** 2)


def average_fidelity(
    f: ArrayLike, phase: Phase = None, population: ArrayLike | None = None
) -> float | np.ndarray:
    """Bloch-averaged qubit fidelity ``1/2 + g/3 + P/6`` for amplitude (or coherence) ``f``.

    ``phase`` selects ``g`` (see the module notes). ``population`` is the probability ``P``
    on the target; it defaults to ``|f|^2``, which holds for closed evolution. Under
    dephasing or loss pass the target population and the vacuum coherence instead (as
    :class:`FidelityAtTime` does). Perfect transfer gives 1; ``f = 0`` gives 1/2.
    """
    mode = _check_phase(phase)
    z = np.asarray(f, dtype=complex)
    if mode is None:
        g = z.real
    elif isinstance(mode, str):  # "oracle"
        g = np.abs(z)
    else:
        g = (z * np.exp(-1j * mode)).real
    P = np.abs(z) ** 2 if population is None else np.asarray(population, dtype=float)
    return _scalar(0.5 + g / 3.0 + P / 6.0)


def _site(value: object, name: str) -> int:
    """An integer site index as ``int``; floats, bools and strings raise ``TypeError``."""
    if isinstance(value, np.ndarray) and value.ndim == 0 and value.dtype.kind in "iu":
        return int(value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError(f"{name} must be an integer site index, got {value!r}")
    return int(value)


def _check_sites(n: int, source: int, target: int) -> None:
    for name, site in (("source", _site(source, "source")), ("target", _site(target, "target"))):
        if not -n <= site < n:
            raise IndexError(f"{name} {site} is out of range for {n} sites")


def _as_matrix(H: MatrixLike) -> MatrixLike:
    return H if sp.issparse(H) else np.asarray(H)


def _amplitudes(H: MatrixLike, times: ArrayLike, source: int, target: int) -> np.ndarray:
    """``f(t)`` on ``target`` for each time, starting from ``source``."""
    H = _as_matrix(H)
    n = H.shape[0]
    _check_sites(n, source, target)
    return evolve(H, site_state(n, source), times)[:, target]


def transit_phase(H: MatrixLike, t: float, source: int = 0, target: int = -1) -> float:
    """The arrival phase ``arg f(t)`` of the device ``H``: the ``alpha0`` to pass as ``phase``.

    Compute it once for the clean (designed) device and reuse it for every disordered
    copy: that is the realistic, fixed correction. Raises ``ValueError`` if ``|f| < 1e-8``,
    where the phase is numerical noise.
    """
    f = complex(_amplitudes(H, [float(t)], source, target)[0])
    if abs(f) < 1e-8:
        raise ValueError(f"|f| = {abs(f):.1e} at t = {t}: the transit phase is undefined")
    return float(np.angle(f))


def _check_series(y: ArrayLike, times: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
    y = np.asarray(y, dtype=float)
    t = np.asarray(times, dtype=float)
    if y.ndim != 1 or t.shape != y.shape or y.size == 0:
        raise ValueError(f"y and times must be 1-D of the same non-zero length, got {y.shape}")
    if y.size > 1 and not np.all(np.diff(t) > 0):
        raise ValueError("times must be strictly increasing")
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(t))):
        raise ValueError("y and times must be finite")
    return y, t


def refine_peak(y: ArrayLike, times: ArrayLike) -> tuple[float, float]:
    """Refine the maximum of sampled ``y(t)`` with a parabola: returns ``(value, time)``.

    The parabola passes through the largest sample and its two neighbours (any spacing).
    At either end of the grid, or where the three samples are not strictly concave, the
    raw sample is returned. The refined *time* is accurate even on a coarse grid; trust
    the refined *value* only on a fine one (about ``dt = 0.01`` for a 64-site chain),
    because the peak is not a parabola.
    """
    y, t = _check_series(y, times)
    k = int(np.argmax(y))
    if k == 0 or k == y.size - 1:
        return float(y[k]), float(t[k])
    d1, d2 = t[k] - t[k - 1], t[k + 1] - t[k]
    s1, s2 = (y[k] - y[k - 1]) / d1, (y[k + 1] - y[k]) / d2
    a = (s2 - s1) / (d1 + d2)  # p(t) = y_k + b (t - t_k) + a (t - t_k)^2
    if not a < 0:
        return float(y[k]), float(t[k])
    b = s1 + a * d1
    return float(y[k] - b * b / (4 * a)), float(t[k] - b / (2 * a))


def arrival_window(y: ArrayLike, times: ArrayLike, threshold: float) -> tuple[float, float] | None:
    """The contiguous time interval around the maximum of ``y`` where ``y >= threshold``.

    Edges are linearly interpolated between samples; an edge that reaches the end of the
    grid is reported as that end. Returns ``None`` if the maximum is below ``threshold``.
    Use a time step well below the window width (the edges are only as good as the
    linear interpolation).
    """
    y, t = _check_series(y, times)
    if not isfinite(threshold):
        raise ValueError(f"threshold must be finite, got {threshold}")
    k = int(np.argmax(y))
    if y[k] < threshold:
        return None
    below = np.flatnonzero(y < threshold)
    left, right = below[below < k], below[below > k]

    def cross(i: int, j: int) -> float:  # y[i] < threshold <= y[j], |i - j| = 1
        return float(t[i] + (threshold - y[i]) / (y[j] - y[i]) * (t[j] - t[i]))

    lo = cross(int(left[-1]), int(left[-1]) + 1) if left.size else float(t[0])
    hi = cross(int(right[0]), int(right[0]) - 1) if right.size else float(t[-1])
    return lo, hi


def _real(value: object, name: str) -> float:
    """A real number as ``float``; strings, bools and other types raise ``TypeError``."""
    if isinstance(value, np.ndarray) and value.ndim == 0 and value.dtype.kind in "iuf":
        return float(value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise TypeError(f"{name} must be a real number, got {value!r}")
    return float(value)


def _check_time(t: object, name: str) -> float:
    value = _real(t, name)
    if not (isfinite(value) and value >= 0):
        raise ValueError(f"{name} must be finite and >= 0, got {t}")
    return value


def _check_rates(rate: object, name: str) -> float | tuple[float, ...]:
    """A scalar rate as ``float``, per-site rates as a tuple (hashable, so it can be cached)."""
    r = np.asarray(rate, dtype=float)
    if r.ndim > 1 or not np.all(np.isfinite(r)) or np.any(r < 0):
        raise ValueError(f"{name} must be a finite rate >= 0 or a 1-D array of them")
    return float(r) if r.ndim == 0 else tuple(float(x) for x in r)


class _Grid:
    """Shared validation and time grid for best-time metrics (fields ``t_max``, ``dt``)."""

    t_max: float
    dt: float

    def _check_grid(self) -> None:
        object.__setattr__(self, "t_max", _check_time(self.t_max, "t_max"))
        dt = _real(self.dt, "dt")
        if not (isfinite(dt) and dt > 0):
            raise ValueError(f"dt must be finite and > 0, got {self.dt}")
        object.__setattr__(self, "dt", dt)

    def times(self) -> np.ndarray:
        """The sampled times ``np.arange(k) * dt``."""
        return np.arange(floor(self.t_max / self.dt + 1e-9) + 1) * self.dt


def _set_sites(obj: object) -> None:
    object.__setattr__(obj, "source", _site(obj.source, "source"))  # type: ignore[attr-defined]
    object.__setattr__(obj, "target", _site(obj.target, "target"))  # type: ignore[attr-defined]


@dataclass(frozen=True)
class TransferPeak(_Grid):
    """Best transfer probability ``max_t |<target| exp(-iHt) |source>|^2`` over a time grid.

    The grid is ``0, dt, 2 dt, ...`` up to ``t_max`` (included when it is a multiple of
    ``dt``). Only sampled times are seen: with ``dt = 0.01`` the clean 64-site Christandl
    chain scores 0.99996, not 1.
    """

    t_max: float
    dt: float = 0.01
    source: int = 0
    target: int = -1

    def __post_init__(self) -> None:
        self._check_grid()
        _set_sites(self)

    def __call__(self, H: MatrixLike) -> float:
        """Return the best sampled probability of finding the excitation on ``target``."""
        amp = _amplitudes(H, self.times(), self.source, self.target)
        return float(np.max(np.abs(amp) ** 2))


@dataclass(frozen=True)
class ProbabilityAtTime:
    """Transfer probability ``|<target| exp(-iHt) |source>|^2`` read out at the fixed time ``t``."""

    t: float
    source: int = 0
    target: int = -1

    def __post_init__(self) -> None:
        object.__setattr__(self, "t", _check_time(self.t, "t"))
        _set_sites(self)

    def __call__(self, H: MatrixLike) -> float:
        """Return the probability on ``target`` at time ``t``."""
        return float(np.abs(_amplitudes(H, [self.t], self.source, self.target)[0]) ** 2)


@dataclass(frozen=True)
class FidelityAtTime:
    """Bloch-averaged qubit fidelity read out at the fixed time ``t``, in phase mode ``phase``.

    With ``dephasing`` or ``loss`` (rates as in :func:`qst_transfer.evolve_open`, scalar or
    per site) the target population comes from the Lindblad evolution and the phase term
    from the coherence with the empty chain (:func:`qst_transfer.vacuum_coherence`); with
    both zero this is the closed-system fidelity of :func:`average_fidelity`.
    """

    t: float
    phase: Phase = None
    dephasing: float | tuple[float, ...] = 0.0
    loss: float | tuple[float, ...] = 0.0
    source: int = 0
    target: int = -1

    def __post_init__(self) -> None:
        object.__setattr__(self, "t", _check_time(self.t, "t"))
        object.__setattr__(self, "phase", _check_phase(self.phase))
        object.__setattr__(self, "dephasing", _check_rates(self.dephasing, "dephasing"))
        object.__setattr__(self, "loss", _check_rates(self.loss, "loss"))
        _set_sites(self)

    def _open(self) -> bool:
        return any(np.any(np.asarray(r) > 0) for r in (self.dephasing, self.loss))

    def __call__(self, H: MatrixLike) -> float:
        """Return the fidelity of the qubit received on ``target`` at time ``t``."""
        if not self._open():
            f = _amplitudes(H, [self.t], self.source, self.target)[0]
            return float(average_fidelity(f, self.phase))
        H = _as_matrix(H)
        n = H.shape[0]
        _check_sites(n, self.source, self.target)
        psi0 = site_state(n, self.source)
        rho = evolve_open(H, psi0, [self.t], dephasing=self.dephasing, loss=self.loss)[0]
        c = vacuum_coherence(H, psi0, [self.t], dephasing=self.dephasing, loss=self.loss)
        c = c[0, self.target]
        P = rho[self.target, self.target].real
        return float(average_fidelity(c, self.phase, population=P))


@dataclass(frozen=True)
class FidelityPeak(_Grid):
    """Best Bloch-averaged qubit fidelity over the time grid of :class:`TransferPeak`.

    A best-time readout is optimistic: the receiver would have to know each device's best
    time. Closed evolution only.
    """

    t_max: float
    dt: float = 0.01
    phase: Phase = None
    source: int = 0
    target: int = -1

    def __post_init__(self) -> None:
        self._check_grid()
        object.__setattr__(self, "phase", _check_phase(self.phase))
        _set_sites(self)

    def __call__(self, H: MatrixLike) -> float:
        """Return the best sampled fidelity on ``target``."""
        f = _amplitudes(H, self.times(), self.source, self.target)
        return float(np.max(average_fidelity(f, self.phase)))
