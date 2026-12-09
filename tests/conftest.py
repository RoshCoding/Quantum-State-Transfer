"""Pytest configuration for headless plotting."""

from __future__ import annotations

try:
    import matplotlib

    matplotlib.use("Agg")
except ImportError:
    pass
