"""Small matrix helpers shared by the modules that modify H (kept separate to avoid cycles)."""

from __future__ import annotations

from typing import cast

import numpy as np
import scipy.sparse as sp

from ._types import MatrixLike, SparseH


def float_dtype(H: MatrixLike) -> np.dtype:
    """Return H's dtype promoted to at least float64, so integer input cannot truncate."""
    return np.result_type(H.dtype if sp.issparse(H) else np.asarray(H).dtype, np.float64)


def square_size(H: MatrixLike) -> int:
    """Return N for an N x N matrix, or raise ``ValueError``."""
    shape = H.shape if sp.issparse(H) else np.shape(H)
    if len(shape) != 2 or shape[0] != shape[1]:
        raise ValueError(f"H must be a square matrix, got shape {shape}")
    return int(shape[0])


def as_dense(H: MatrixLike) -> np.ndarray:
    """Return H as a dense array: a sparse matrix is converted, a dense one is not copied."""
    if sp.issparse(H):
        return cast(SparseH, H).toarray()
    return np.asarray(H)
