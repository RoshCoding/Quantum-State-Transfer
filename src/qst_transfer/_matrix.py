"""Small matrix helpers shared by the modules that modify H (kept separate to avoid cycles)."""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from ._types import MatrixLike


def float_dtype(H: MatrixLike) -> np.dtype:
    """Return H's dtype promoted to at least float64, so integer input cannot truncate."""
    return np.result_type(H.dtype if sp.issparse(H) else np.asarray(H).dtype, np.float64)
