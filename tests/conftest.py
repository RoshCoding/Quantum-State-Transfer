"""Pytest configuration: headless plotting and Hypothesis profiles."""

from __future__ import annotations

import os

try:
    import matplotlib

    matplotlib.use("Agg")
except ImportError:
    pass

try:
    from hypothesis import settings
except ImportError:  # core-only environments have no Hypothesis and run no tests
    pass
else:
    # derandomize=True makes every run explore the same examples, so a failure reproduces.
    settings.register_profile("ci", max_examples=40, derandomize=True, deadline=None)
    settings.register_profile("deep", max_examples=500, derandomize=True, deadline=None)
    settings.load_profile(os.environ.get("HYPOTHESIS_PROFILE", "ci"))
