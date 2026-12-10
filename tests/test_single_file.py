"""antibiotic_resistance_model.py is a one-file copy of the package and the
experiments. These tests make sure the copy has not drifted from the original."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

import resevo
from resevo import ode

SCRIPT = Path(__file__).resolve().parents[1] / "antibiotic_resistance_model.py"


@pytest.fixture(scope="module")
def single():
    spec = importlib.util.spec_from_file_location("antibiotic_resistance_model", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module      # dataclasses look the module up by name
    spec.loader.exec_module(module)
    yield module
    del sys.modules[spec.name]


def test_same_default_parameters(single):
    a, b = single.Params(), resevo.Params()
    assert a.__dict__ == b.__dict__
    conc = np.logspace(-2, 2, 30)
    np.testing.assert_array_equal(a.net_growth(conc), b.net_growth(conc))


REGIMENS = {
    "constant": lambda m: m.Constant(2.0),
    "dosing": lambda m: m.Dosing(6, interval=12, n_doses=4),
    "missed doses": lambda m: m.Dosing(16, interval=12, n_doses=4, adherence=0.6),
    "ramp": lambda m: m.Ramp(32, doubling_time=6),
    "on/off": lambda m: m.OnOff(2.0, on=12, off=12),
}


@pytest.mark.parametrize("name", REGIMENS)
def test_same_trajectories(single, name):
    make = REGIMENS[name]
    kw = dict(t_end=48, n_reps=12, seed=11)
    a = single.simulate(single.Params(), make(single), **kw)
    b = resevo.simulate(resevo.Params(), make(resevo), **kw)
    np.testing.assert_array_equal(a.counts, b.counts)
    assert a.summary() == b.summary()


def test_same_ode(single):
    t_a, n_a = single.ode_solve(single.Params(), single.Constant(2.0), 48)
    t_b, n_b = ode.solve(resevo.Params(), resevo.Constant(2.0), 48)
    np.testing.assert_array_equal(t_a, t_b)
    np.testing.assert_array_equal(n_a, n_b)


def test_command_line(single, tmp_path, capsys):
    # the two experiments that need no simulation, so this stays fast
    single.main(["--only", "1", "2", "--outdir", str(tmp_path)])
    assert (tmp_path / "figures" / "01_pharmacodynamics.png").exists()
    assert (tmp_path / "figures" / "02_model.png").exists()

    rows = [{"conc": 0.5, "label": "a", "n": 3}, {"conc": 2.0, "label": "b", "n": 4}]
    single.write_csv("check.csv", rows)
    assert single.read_csv("check.csv") == rows

    capsys.readouterr()
    single.main(["--list"])
    assert len(capsys.readouterr().out.strip().splitlines()) == len(single.EXPERIMENTS)

    with pytest.raises(SystemExit):
        single.main(["--only", "99"])
