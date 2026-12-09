"""Quantum state transfer simulation and robustness toolkit."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from .analysis import bessel_reference, peak_transfer, probabilities
from .evolve import evolve, site_state
from .hamiltonian import add_barrier, add_coupling_noise, perfect_chain, uniform_chain

try:
    __version__ = version("qst-transfer")
except PackageNotFoundError:
    __version__ = "0+unknown"

__all__ = [
    "__version__",
    "add_barrier",
    "add_coupling_noise",
    "bessel_reference",
    "evolve",
    "peak_transfer",
    "perfect_chain",
    "probabilities",
    "site_state",
    "uniform_chain",
]
