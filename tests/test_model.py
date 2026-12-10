import numpy as np
import pytest

from resevo import Params, kill_rate, minimal_selective_concentration


def test_net_growth_is_zero_at_each_mic():
    p = Params()
    for g, mic in enumerate(p.mics):
        assert p.net_growth(mic)[g] == pytest.approx(0.0, abs=1e-12)


def test_net_growth_limits():
    p = Params()
    assert np.allclose(p.net_growth(0.0), p.psi_max)
    assert np.allclose(p.net_growth(1e9), p.psi_min, atol=1e-6)


def test_kill_rate_increases_with_concentration():
    p = Params()
    c = np.logspace(-3, 3, 200)
    assert np.all(np.diff(p.kill_rate(c), axis=0) > 0)


def test_mutations_raise_mic_and_cost_growth():
    p = Params(n_mutations=4, mic_fold=2.0, cost=0.05)
    assert np.allclose(p.mics, [1, 2, 4, 8, 16])
    assert np.all(np.diff(p.births) < 0)
    assert p.births[1] / p.births[0] == pytest.approx(0.95)


def test_resistant_genotypes_do_better_under_drug():
    p = Params()
    growth = p.net_growth(2.0)          # between MIC of wild type and first mutant
    assert growth[0] < 0 < growth[1]


def test_kill_rate_broadcasts():
    p = Params()
    assert p.kill_rate(1.0).shape == (4,)
    assert p.kill_rate(np.ones(7)).shape == (7, 4)
    assert p.kill_rate(np.ones((3, 7))).shape == (3, 7, 4)


def test_standalone_kill_rate_matches_method():
    p = Params()
    assert np.allclose(kill_rate(3.0, p.mics, p.psi_max, p.psi_min, p.kappa), p.kill_rate(3.0))


def test_minimal_selective_concentration():
    p = Params()
    msc = minimal_selective_concentration(p)
    assert 0 < msc < 1
    # a costlier mutation needs more drug before it pays off
    assert minimal_selective_concentration(p.with_(cost=0.2)) > msc
    # without a cost any trace of drug favours the mutant
    assert minimal_selective_concentration(p.with_(cost=0.0001)) < 0.01


@pytest.mark.parametrize("bad", [dict(cost=1.0), dict(psi_min=0.5), dict(n_mutations=-1),
                                 dict(cost=0.5, n_mutations=6)])
def test_bad_parameters_rejected(bad):
    with pytest.raises(ValueError):
        Params(**bad)
