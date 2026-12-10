import numpy as np
import pytest

from resevo import Constant, Dosing, NoDrug, Params, Ramp, ode, simulate

FAST = dict(dt=0.05)


def test_same_seed_same_result():
    p = Params()
    a = simulate(p, Constant(2.0), 48, n_reps=5, seed=7, **FAST)
    b = simulate(p, Constant(2.0), 48, n_reps=5, seed=7, **FAST)
    c = simulate(p, Constant(2.0), 48, n_reps=5, seed=8, **FAST)
    assert np.array_equal(a.counts, b.counts)
    assert not np.array_equal(a.counts, c.counts)


def test_shapes_and_time_axis():
    p = Params()
    res = simulate(p, NoDrug(), 48, n_reps=3, burn_in=24, record_every=2.0, seed=0, **FAST)
    assert res.t[0] == pytest.approx(-24) and res.t[-1] == pytest.approx(48)
    assert res.counts.shape == (3, len(res.t), p.n_genotypes)
    assert res.dormant.shape == res.counts.shape
    assert np.all(res.counts >= 0)
    assert np.all(res.dormant <= res.counts)


def test_grows_to_equilibrium_without_drug():
    p = Params()
    res = simulate(p, NoDrug(), 48, n_reps=10, seed=1, **FAST)
    assert res.total[:, -1].mean() == pytest.approx(p.equilibrium_size, rel=0.01)
    assert not res.cleared.any()
    assert res.outcomes().tolist() == ["sensitive"] * 10


def test_dormant_share_settles_at_expected_value():
    p = Params()
    res = simulate(p, NoDrug(), 96, n_reps=10, seed=2, **FAST)
    share = res.dormant[:, -1].sum(axis=1) / res.total[:, -1]
    assert share.mean() == pytest.approx(p.persister_fraction, rel=0.05)


def test_no_mutation_means_no_mutants():
    p = Params(mu=0.0, mu_back=0.0)
    res = simulate(p, Constant(2.0), 240, n_reps=20, seed=3, **FAST)
    assert res.resistant.sum() == 0
    assert res.cleared.all()


def test_high_dose_clears_and_extinction_is_final():
    p = Params()
    res = simulate(p, Constant(32.0), 240, n_reps=20, seed=4, **FAST)
    assert res.cleared.all()
    tot = res.total
    for r in range(res.n_reps):
        first_zero = np.argmax(tot[r] == 0)
        assert np.all(tot[r, first_zero:] == 0)


def test_dose_in_selection_window_selects_resistance():
    p = Params()
    res = simulate(p, Constant(2.0), 120, n_reps=20, seed=5, **FAST)
    s = res.summary()
    assert s["p_resistant"] == 1.0
    assert s["median_time_to_resistance"] < 48
    assert s["mean_final_log2_mic"] >= 2.0     # at least the first-step mutant


def test_explicit_initial_state():
    p = Params()
    res = simulate(p, NoDrug(), 1, n_reps=4, burn_in=0, initial=[0, 500, 0, 0], seed=6, **FAST)
    assert np.all(res.counts[:, 0, 1] == 500)
    assert np.all(res.counts[:, 0, 0] == 0)


def test_persisters_delay_clearance():
    with_p = simulate(Params(), Constant(8.0), 48, n_reps=20, seed=7, **FAST)
    without = simulate(Params(to_dormant=0.0), Constant(8.0), 48, n_reps=20, seed=7, **FAST)
    assert without.cleared.all()
    assert not with_p.cleared.any()


def test_missed_doses_use_per_replicate_profiles():
    p = Params()
    res = simulate(p, Dosing(16, n_doses=14, adherence=0.5), 200, n_reps=30, seed=8, **FAST)
    assert res.conc.shape == (30, len(res.t))
    assert np.all(res.conc[:, res.t < 0] == 0)


def test_fast_ramp_kills_slow_ramp_does_not():
    p = Params()
    fast = simulate(p, Ramp(32, doubling_time=2), 300, n_reps=20, seed=9, **FAST)
    slow = simulate(p, Ramp(32, doubling_time=24), 24 * 8 + 120, n_reps=20, seed=9, **FAST)
    assert fast.cleared.all()
    assert not slow.cleared.any()
    # survivors of the slow ramp carry all three mutations
    assert np.all(slow.counts[:, -1].argmax(axis=1) == 3)


@pytest.mark.slow
def test_mutation_selection_balance():
    """Left alone for long enough, mutants settle near mu / cost."""
    p = Params(mu=1e-6, cost=0.2, to_dormant=0.0)
    res = simulate(p, NoDrug(), 600, n_reps=40, seed=10, dt=0.1, record_every=50)
    freq = (res.counts[:, -1, 1] / res.total[:, -1]).mean()
    assert freq == pytest.approx(p.mu / p.cost, rel=0.15)


@pytest.mark.slow
def test_stochastic_mean_matches_ode():
    p = Params()
    reg = Constant(0.5)
    res = simulate(p, reg, 96, n_reps=200, seed=11)
    t, n = ode.solve(p, reg, 96, n_points=97 + 24)
    mean = res.counts.mean(axis=0)
    # compare total size and the abundant genotypes at a few time points
    for hour in (0, 24, 48, 96):
        i = np.argmin(np.abs(res.t - hour))
        j = np.argmin(np.abs(t - hour))
        assert mean[i].sum() == pytest.approx(n[j].sum(), rel=0.05)
    i, j = np.argmin(np.abs(res.t - 96)), np.argmin(np.abs(t - 96))
    assert mean[i, 1] == pytest.approx(n[j, 1], rel=0.05)
