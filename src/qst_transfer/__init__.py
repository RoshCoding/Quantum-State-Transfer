"""Quantum state transfer simulation and robustness toolkit."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from .analysis import bessel_reference, peak_transfer, probabilities, ring_reference
from .disorder import Compose, Coupling, OnSite, unit_noise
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
from .units import ghz, mhz, ns, to_ns

try:
    __version__ = version("qst-transfer")
except PackageNotFoundError:
    __version__ = "0+unknown"

__all__ = [
    "Compose",
    "Coupling",
    "OnSite",
    "__version__",
    "add_barrier",
    "add_coupling_noise",
    "balanced_tree",
    "bessel_reference",
    "evolve",
    "from_edges",
    "from_networkx",
    "ghz",
    "grid_graph",
    "hypercube_graph",
    "mhz",
    "ns",
    "path_graph",
    "peak_transfer",
    "perfect_chain",
    "perfect_couplings",
    "probabilities",
    "ring_graph",
    "ring_reference",
    "site_state",
    "to_ns",
    "uniform_chain",
    "unit_noise",
]
