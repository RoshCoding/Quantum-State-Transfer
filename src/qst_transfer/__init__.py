"""Quantum state transfer simulation and robustness toolkit."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from .analysis import bessel_reference, peak_transfer, probabilities, ring_reference
from .disorder import Compose, Coupling, OnSite, unit_noise
from .ensemble import cached_ensemble, run_ensemble
from .evolve import evolve, site_state
from .graphs import (
    balanced_tree,
    from_edges,
    from_networkx,
    grid_graph,
    hypercube_graph,
    path_graph,
    ring_graph,
)
from .hamiltonian import (
    add_barrier,
    add_coupling_noise,
    perfect_chain,
    perfect_couplings,
    uniform_chain,
)
from .metrics import TransferPeak
from .open_system import evolve_open, lindblad_generator, populations
from .stats import EnsembleSummary, bootstrap_ci, rim, summary, wilson_interval, yield_above
from .units import dephasing_rate, ghz, loss_rate, mhz, ns, to_ns

try:
    __version__ = version("qst-transfer")
except PackageNotFoundError:
    __version__ = "0+unknown"

__all__ = [
    "Compose",
    "Coupling",
    "EnsembleSummary",
    "OnSite",
    "TransferPeak",
    "__version__",
    "add_barrier",
    "add_coupling_noise",
    "balanced_tree",
    "bessel_reference",
    "bootstrap_ci",
    "cached_ensemble",
    "dephasing_rate",
    "evolve",
    "evolve_open",
    "from_edges",
    "from_networkx",
    "ghz",
    "grid_graph",
    "hypercube_graph",
    "lindblad_generator",
    "loss_rate",
    "mhz",
    "ns",
    "path_graph",
    "peak_transfer",
    "perfect_chain",
    "perfect_couplings",
    "populations",
    "probabilities",
    "rim",
    "ring_graph",
    "ring_reference",
    "run_ensemble",
    "site_state",
    "summary",
    "to_ns",
    "uniform_chain",
    "unit_noise",
    "wilson_interval",
    "yield_above",
]
