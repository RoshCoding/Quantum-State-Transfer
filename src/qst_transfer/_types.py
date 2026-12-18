"""Type aliases shared across modules (kept separate to avoid import cycles)."""

from __future__ import annotations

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
