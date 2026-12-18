"""Figures of merit for one device: frozen dataclasses called as ``metric(H) -> float``.

Metrics are picklable, so ensembles can evaluate them in worker processes. Each one names
the quantity it measures (here a transfer probability, not a qubit fidelity).
"""

from __future__ import annotations

from dataclasses import dataclass
from math import floor, isfinite

import numpy as np
import scipy.sparse as sp

from ._types import MatrixLike
from .evolve import evolve, site_state

__all__ = ["TransferPeak"]


@dataclass(frozen=True)
class TransferPeak:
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
        t_max, dt = float(self.t_max), float(self.dt)
        if not (isfinite(t_max) and t_max >= 0):
            raise ValueError(f"t_max must be finite and >= 0, got {self.t_max}")
        if not (isfinite(dt) and dt > 0):
            raise ValueError(f"dt must be finite and > 0, got {self.dt}")
        object.__setattr__(self, "t_max", t_max)
        object.__setattr__(self, "dt", dt)
        object.__setattr__(self, "source", int(self.source))
        object.__setattr__(self, "target", int(self.target))

    def times(self) -> np.ndarray:
        """The sampled times ``np.arange(k) * dt``."""
        return np.arange(floor(self.t_max / self.dt + 1e-9) + 1) * self.dt

    def __call__(self, H: MatrixLike) -> float:
        """Return the best sampled probability of finding the excitation on ``target``."""
        if not sp.issparse(H):
            H = np.asarray(H)
        n = H.shape[0]
        for name, site in (("source", self.source), ("target", self.target)):
            if not -n <= site < n:
                raise IndexError(f"{name} {site} is out of range for {n} sites")
        amp = evolve(H, site_state(n, self.source), self.times())[:, self.target]
        return float(np.max(np.abs(amp) ** 2))
