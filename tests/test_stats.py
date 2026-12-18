"""Tests for ensemble statistics: Wilson and bootstrap intervals, yield, RIM, summary."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import ndtri

from qst_transfer.stats import bootstrap_ci, rim, summary, wilson_interval, yield_above


@pytest.mark.parametrize(
    ("k", "n", "lo", "hi"),
    [(0, 10, 0.0, 0.27753), (10, 10, 0.72247, 1.0), (50, 100, 0.40383, 0.59617)],
)
def test_wilson_known_values(k, n, lo, hi):
    got = wilson_interval(k, n)
    assert got == pytest.approx((lo, hi), abs=1e-4)


def test_wilson_ends_are_exact_and_width_shrinks_like_root_n():
    assert wilson_interval(0, 7)[0] == 0.0
    assert wilson_interval(7, 7)[1] == 1.0
    w100 = np.diff(wilson_interval(50, 100))[0]
    w1000 = np.diff(wilson_interval(500, 1000))[0]
    assert w100 == pytest.approx(0.1923, abs=1e-4)
    assert w1000 == pytest.approx(0.0619, abs=1e-4)


def test_wilson_level_widens_interval():
    lo90, hi90 = wilson_interval(30, 100, 0.90)
    lo99, hi99 = wilson_interval(30, 100, 0.99)
    assert lo99 < lo90 < 0.3 < hi90 < hi99


@pytest.mark.parametrize(("k", "n", "level"), [(-1, 10, 0.95), (11, 10, 0.95), (0, 0, 0.95)])
def test_wilson_rejects_bad_counts(k, n, level):
    with pytest.raises(ValueError, match="0 <= k <= n"):
        wilson_interval(k, n, level)


@pytest.mark.parametrize("level", [0.0, 1.0, 1.5])
def test_wilson_rejects_bad_level(level):
    with pytest.raises(ValueError, match="level"):
        wilson_interval(3, 10, level)


def test_yield_above_is_strict_and_has_wilson_interval():
    v = np.array([0.5, 0.9, 0.95, 0.99, 1.0])
    frac, ci = yield_above(v, 0.9)
    assert frac == 0.6  # 0.9 itself is not above 0.9
    assert ci == wilson_interval(3, 5)


def test_bootstrap_contains_the_statistic_and_narrows_with_more_data():
    rng = np.random.default_rng(3)
    small = rng.normal(1.0, 0.5, 100)
    large = rng.normal(1.0, 0.5, 1600)
    lo, hi = bootstrap_ci(small)
    assert lo < small.mean() < hi
    lo_l, hi_l = bootstrap_ci(large)
    assert lo_l < large.mean() < hi_l
    assert (hi_l - lo_l) < 0.4 * (hi - lo)  # 16x data: about 4x narrower
    mlo, mhi = bootstrap_ci(small, np.median)
    assert mlo <= np.median(small) <= mhi


@pytest.mark.parametrize("level", [0.5, 0.9, 0.95])
def test_bootstrap_width_matches_normal_theory_at_each_level(level):
    """For the mean of 400 normal values the interval is about 2 z s / sqrt(n) wide.

    z is the two-sided normal quantile for ``level``; the bootstrap is within 2.1 % of it
    here, while a one-sided cut (a 90 % interval labelled 95 %) would be 16 % narrower.
    """
    x = np.random.default_rng(5).normal(2.0, 0.7, 400)
    lo, hi = bootstrap_ci(x, n_boot=4000, level=level)
    z = float(ndtri(0.5 + level / 2))
    ratio = (hi - lo) / (2 * z * x.std(ddof=1) / np.sqrt(x.size))
    assert 0.93 < ratio < 1.07


def test_bootstrap_is_reproducible_by_default_and_chunking_is_seamless(monkeypatch):
    v = np.random.default_rng(0).random(50)
    assert bootstrap_ci(v) == bootstrap_ci(v)
    assert bootstrap_ci(v, rng=1) != bootstrap_ci(v, rng=2)
    import qst_transfer.stats as stats_module

    whole = bootstrap_ci(v, n_boot=300)
    monkeypatch.setattr(stats_module, "_BOOT_CHUNK", 50 * 7)  # 7 resamples per chunk
    assert bootstrap_ci(v, n_boot=300) == whole


def test_bootstrap_rejects_bad_input():
    with pytest.raises(ValueError, match="empty"):
        bootstrap_ci([])
    with pytest.raises(ValueError, match="n_boot"):
        bootstrap_ci([1.0, 2.0], n_boot=0)


def test_rim_values():
    f = np.array([1.0, 0.9, 0.8, 0.5])
    assert rim(f) == pytest.approx(1 - f.mean(), abs=1e-15)
    assert rim(f, 2) == pytest.approx(np.sqrt(np.mean((1 - f) ** 2)), abs=1e-15)
    assert rim(np.ones(5)) == 0.0
    with pytest.raises(ValueError, match="p must be"):
        rim(f, 0.5)


def test_summary_fields_agree_with_the_parts():
    v = np.random.default_rng(9).beta(20, 1, 300)
    s = summary(v, threshold=0.95, baseline=0.999)
    assert s.n == 300 and s.level == 0.95
    assert s.mean == pytest.approx(v.mean(), abs=1e-15)
    assert s.median == np.median(v)
    assert s.p5 == np.percentile(v, 5)
    assert (s.yield_fraction, s.yield_ci) == yield_above(v, 0.95)
    assert s.rim1 == pytest.approx(1 - v.mean(), abs=1e-15)
    assert s.adjusted_rim == pytest.approx(0.999 - v.mean(), abs=1e-15)
    assert s.mean_ci[0] < s.mean < s.mean_ci[1]
    assert s.median_ci[0] <= s.median <= s.median_ci[1]
    assert summary(v) == summary(v)  # reproducible by default
    assert summary(v).adjusted_rim is None
    row = s.row()
    assert list(row) == [
        "n", "mean", "mean_lo", "mean_hi", "median", "median_lo", "median_hi", "p5",
        "threshold", "yield", "yield_lo", "yield_hi", "rim1", "adjusted_rim",
    ]  # fmt: skip
    assert row["yield_lo"] == s.yield_ci[0]


@pytest.mark.parametrize("func", [bootstrap_ci, rim, summary, lambda v: yield_above(v, 0.5)])
def test_non_finite_values_are_rejected(func):
    """A failed device (NaN) must not silently count as below the threshold."""
    with pytest.raises(ValueError, match="finite"):
        func([0.9, np.nan, 0.8])
