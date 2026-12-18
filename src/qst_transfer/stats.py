"""Statistics for device ensembles: intervals, yield and robustness summaries.

A fabricated device is one random draw, so results are distributions. These helpers report
them with intervals: percentile bootstrap for a statistic, Wilson for a yield, and the
robustness-infidelity measure RIM_p of Khalid et al., PRA 107, 032606 (2023).
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from math import isfinite, sqrt

import numpy as np
from numpy.typing import ArrayLike
from scipy.special import ndtri

from ._types import RngLike

__all__ = [
    "EnsembleSummary",
    "bootstrap_ci",
    "rim",
    "summary",
    "wilson_interval",
    "yield_above",
]

_BOOT_CHUNK = 4_000_000  # resampled values held in memory at once


def _sample(values: ArrayLike) -> np.ndarray:
    """Return ``values`` as a non-empty, finite 1-D float array, or raise ``ValueError``.

    NaN would otherwise pass silently (a NaN device counts as below every threshold).
    """
    x = np.asarray(values, dtype=float).ravel()
    if x.size == 0:
        raise ValueError("values must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError(f"values must be finite; {int(np.sum(~np.isfinite(x)))} are NaN or inf")
    return x


def _check_level(level: float) -> None:
    if not 0 < level < 1:
        raise ValueError(f"level must be in (0, 1), got {level}")


def bootstrap_ci(
    values: ArrayLike,
    stat: Callable[..., np.ndarray] = np.mean,
    n_boot: int = 2000,
    level: float = 0.95,
    rng: RngLike = 0,
) -> tuple[float, float]:
    """Percentile bootstrap interval ``(lo, hi)`` for ``stat`` of ``values``.

    ``stat`` must accept ``axis=1`` (``np.mean``, ``np.median``, ...). The default ``rng=0``
    makes the interval reproducible; pass ``None`` for fresh randomness.
    """
    x = _sample(values)
    _check_level(level)
    if n_boot < 1:
        raise ValueError(f"n_boot must be at least 1, got {n_boot}")
    gen = np.random.default_rng(rng)
    n = x.size
    chunk = max(1, _BOOT_CHUNK // n)
    boot = np.empty(n_boot)
    for start in range(0, n_boot, chunk):
        m = min(chunk, n_boot - start)
        boot[start : start + m] = stat(x[gen.integers(0, n, size=(m, n))], axis=1)
    alpha = (1.0 - level) / 2.0
    lo, hi = np.quantile(boot, [alpha, 1.0 - alpha])
    return float(lo), float(hi)


def wilson_interval(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    """Wilson score interval for a proportion of ``k`` successes in ``n`` trials.

    Unlike the textbook interval it keeps a sensible width at ``k = 0`` and ``k = n``
    (0/10 gives an upper end of 0.2775).
    """
    if n < 1 or not 0 <= k <= n:
        raise ValueError(f"need n >= 1 and 0 <= k <= n, got k={k}, n={n}")
    _check_level(level)
    z = float(ndtri(0.5 + level / 2.0))
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / denom
    half = z * sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / denom
    lo = 0.0 if k == 0 else max(0.0, centre - half)
    hi = 1.0 if k == n else min(1.0, centre + half)
    return lo, hi


def yield_above(
    values: ArrayLike, threshold: float, level: float = 0.95
) -> tuple[float, tuple[float, float]]:
    """Return the yield (fraction strictly above ``threshold``) and its Wilson interval."""
    x = _sample(values)
    k = int(np.count_nonzero(x > threshold))
    return k / x.size, wilson_interval(k, x.size, level)


def rim(fidelities: ArrayLike, p: float = 1.0) -> float:
    """Robustness-infidelity measure ``RIM_p = (mean |1 - F|^p)^(1/p)`` (Khalid et al. 2023).

    The p-Wasserstein distance between the distribution of F and a perfect device.
    ``RIM_1`` is the mean infidelity; ``RIM_p`` never decreases as p grows.
    """
    x = _sample(fidelities)
    if not (isfinite(p) and p >= 1):
        raise ValueError(f"p must be finite and >= 1, got {p}")
    return float(np.mean(np.abs(1.0 - x) ** p) ** (1.0 / p))


@dataclass(frozen=True)
class EnsembleSummary:
    """Summary of one ensemble of figures of merit (probabilities or fidelities).

    Intervals are ``(lo, hi)`` at the stated ``level``. ``adjusted_rim`` is RIM_1 minus the
    clean device's infidelity, ``baseline - mean`` (O'Neil et al. 2023); ``None`` when no
    baseline was given.
    """

    n: int
    level: float
    mean: float
    mean_ci: tuple[float, float]
    median: float
    median_ci: tuple[float, float]
    p5: float
    threshold: float
    yield_fraction: float
    yield_ci: tuple[float, float]
    rim1: float
    adjusted_rim: float | None

    def row(self) -> dict[str, float | int | None]:
        """Flatten to one CSV row (interval ends become ``*_lo`` and ``*_hi`` columns)."""
        return {
            "n": self.n,
            "mean": self.mean,
            "mean_lo": self.mean_ci[0],
            "mean_hi": self.mean_ci[1],
            "median": self.median,
            "median_lo": self.median_ci[0],
            "median_hi": self.median_ci[1],
            "p5": self.p5,
            "threshold": self.threshold,
            "yield": self.yield_fraction,
            "yield_lo": self.yield_ci[0],
            "yield_hi": self.yield_ci[1],
            "rim1": self.rim1,
            "adjusted_rim": self.adjusted_rim,
        }


def summary(
    values: ArrayLike,
    threshold: float = 0.9,
    baseline: float | None = None,
    level: float = 0.95,
    n_boot: int = 2000,
    rng: RngLike = 0,
) -> EnsembleSummary:
    """Summarize an ensemble: mean and median with bootstrap intervals, 5th percentile,
    yield above ``threshold`` with its Wilson interval, RIM_1, and the adjusted RIM when
    the clean device's value ``baseline`` is given. Name the quantity when you report it.
    """
    x = _sample(values)
    gen = np.random.default_rng(rng)
    mean_ci = bootstrap_ci(x, np.mean, n_boot, level, gen)
    median_ci = bootstrap_ci(x, np.median, n_boot, level, gen)
    frac, yci = yield_above(x, threshold, level)
    mean = float(x.mean())
    return EnsembleSummary(
        n=int(x.size),
        level=float(level),
        mean=mean,
        mean_ci=mean_ci,
        median=float(np.median(x)),
        median_ci=median_ci,
        p5=float(np.percentile(x, 5)),
        threshold=float(threshold),
        yield_fraction=frac,
        yield_ci=yci,
        rim1=rim(x, 1),
        adjusted_rim=None if baseline is None else float(baseline) - mean,
    )
