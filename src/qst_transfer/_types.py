"""Type aliases shared across modules (kept separate to avoid import cycles)."""

from __future__ import annotations

from collections.abc import Callable
from typing import TypeAlias

import numpy as np
from numpy.random import Generator, SeedSequence
from scipy.sparse import csr_array, sparray, spmatrix

RngLike: TypeAlias = int | Generator | SeedSequence | None
"""Anything ``numpy.random.default_rng`` accepts: a seed, a generator, a seed sequence or None."""

MatrixLike: TypeAlias = np.ndarray | sparray | spmatrix
"""A Hamiltonian: a dense array or any SciPy sparse array or matrix."""

SparseH: TypeAlias = csr_array
"""The sparse type every builder returns with ``sparse=True``."""

DisorderModel: TypeAlias = Callable[[MatrixLike, Generator], MatrixLike]
"""A disorder model: ``model(H, rng)`` returns a perturbed copy of H drawn from ``rng``."""

Metric: TypeAlias = Callable[[MatrixLike], float]
"""A figure of merit for one device: ``metric(H)`` returns a float."""

Phase: TypeAlias = float | str | None
"""A phase mode for qubit fidelity: ``None`` (no correction), a fixed angle in radians, or
``"oracle"`` (each device's own phase removed)."""
