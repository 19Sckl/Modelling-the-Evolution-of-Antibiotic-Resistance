import numpy as np

from resevo.stats import quantiles_ignoring_nan, wilson_interval


def test_wilson_interval_contains_estimate():
    lo, hi = wilson_interval(30, 100)
    assert lo < 0.3 < hi
    assert 0.2 < lo and hi < 0.41


def test_wilson_interval_at_the_edges():
    lo, hi = wilson_interval(0, 50)
    assert lo == 0 and 0 < hi < 0.1
    lo, hi = wilson_interval(50, 50)
    assert hi == 1 and 0.9 < lo < 1


def test_wilson_interval_narrows_with_n():
    lo1, hi1 = wilson_interval(5, 10)
    lo2, hi2 = wilson_interval(500, 1000)
    assert hi2 - lo2 < hi1 - lo1


def test_quantiles_ignore_nan():
    q = quantiles_ignoring_nan([1.0, np.nan, 3.0, 2.0])
    assert np.allclose(q, [1.5, 2.0, 2.5])
    assert np.all(np.isnan(quantiles_ignoring_nan([np.nan, np.nan])))
