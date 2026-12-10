import numpy as np
import pytest

from resevo import Constant, Custom, Dosing, NoDrug, OnOff, Ramp


def test_no_drug():
    assert np.all(NoDrug().concentration(np.linspace(-5, 50, 20)) == 0)


def test_constant_window():
    reg = Constant(3.0, start=0, stop=10)
    assert reg.concentration(-1.0) == 0
    assert reg.concentration(5.0) == 3.0
    assert reg.concentration(10.0) == 0
    assert reg.auc(20) == pytest.approx(30.0, rel=1e-3)


def test_single_dose_halves_every_half_life():
    reg = Dosing(8.0, interval=1000, half_life=4.0, n_doses=1)
    assert reg.concentration(0.0) == pytest.approx(8.0)
    assert reg.concentration(4.0) == pytest.approx(4.0)
    assert reg.concentration(12.0) == pytest.approx(1.0)
    assert reg.concentration(-0.1) == 0


def test_doses_accumulate_to_steady_state():
    reg = Dosing(8.0, interval=4.0, half_life=4.0, n_doses=50)
    # geometric series: peak -> dose / (1 - 1/2)
    assert reg.concentration(49 * 4.0) == pytest.approx(16.0, rel=1e-6)


@pytest.mark.parametrize("interval", [4, 6, 12, 24])
def test_from_average_delivers_the_same_total_dose(interval):
    mean, duration = 3.0, 168
    reg = Dosing.from_average(mean, interval, duration)
    assert reg.n_doses * interval == duration
    # integrate far past the last dose so that the tail is included
    assert reg.auc(duration + 200, n=400001) == pytest.approx(mean * duration, rel=2e-3)


def test_adherence_gives_each_replicate_its_own_profile():
    reg = Dosing(8.0, interval=12, n_doses=14, adherence=0.5)
    t = np.linspace(0, 168, 500)
    prof = reg.profile(t, n_reps=40, rng=np.random.default_rng(0))
    assert prof.shape == (40, 500)
    assert len({tuple(np.round(row, 6)) for row in prof}) > 30
    full = Dosing(8.0, interval=12, n_doses=14).profile(t)
    assert full.shape == (500,)
    assert np.all(prof <= full + 1e-9)
    # on average about half the drug gets taken
    assert prof.mean() / full.mean() == pytest.approx(0.5, abs=0.1)


def test_ramp():
    reg = Ramp(32.0, doubling_time=6.0, start_conc=0.125)
    assert reg.concentration(0.0) == pytest.approx(0.125)
    assert reg.concentration(6.0) == pytest.approx(0.25)
    assert reg.ramp_duration == pytest.approx(48.0)
    assert reg.concentration(48.0) == pytest.approx(32.0)
    assert reg.concentration(500.0) == pytest.approx(32.0)
    assert np.all(np.diff(reg.concentration(np.linspace(0, 100, 300))) >= 0)


def test_ramp_with_zero_doubling_time_is_a_step():
    reg = Ramp(32.0, doubling_time=0)
    assert reg.concentration(0.0) == 32.0
    assert reg.concentration(-1.0) == 0.0


def test_on_off():
    reg = OnOff(2.0, on=6, off=18, n_cycles=3)
    assert reg.concentration(3.0) == 2.0
    assert reg.concentration(10.0) == 0.0
    assert reg.concentration(24.0 + 1) == 2.0
    assert reg.concentration(72.0 + 1) == 0.0     # only three cycles
    assert reg.auc(100) == pytest.approx(3 * 6 * 2.0, rel=1e-2)


def test_custom():
    reg = Custom(lambda t: 1.0 + 0 * t)
    assert reg.concentration(5.0) == 1.0
    assert reg.concentration(-5.0) == 0.0
