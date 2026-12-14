"""
The table of per-exposure facts that systematics models of different missions share (ADR 0032), exercised with a second
model that is not WFC3's: a roll-angle model of the kind CHEOPS would use. Nothing here is CHEOPS science; it shows that
the base class carries what a second mission needs and that the WFC3 model is only one subclass of it.
"""
import inspect
import pickle
from types import SimpleNamespace

import numpy as np
import pytest

from firefly.missions.hst_systematics import Wfc3Systematics
from firefly.missions.systematics import TableSystematics


class RollSystematics(TableSystematics):
    """flux / (1 + c1 sin(roll) + c2 cos(roll) + c3 background): linear in regressors, as a decorrelation is."""
    columns = ('roll', 'background')

    def add(self, time, roll, background):
        self.record(time, roll=roll, background=background)

    def __call__(self, lightcurve, q0, q1, q2, t0, P):
        roll, background = self.lookup(lightcurve.times)
        return lightcurve.flux / (1 + 1e-3 * (q0 * np.sin(roll) + q1 * np.cos(roll) + q2 * background))


def curve(t, flux=None):
    return SimpleNamespace(times=np.asarray(t, float), flux=np.ones(len(t)) if flux is None else flux)


def test_a_second_model_looks_its_own_columns_up_by_time():
    m = RollSystematics()
    t = 2459000 + np.arange(5) / 100
    m.add(t, roll=np.arange(5.), background=10 + np.arange(5.))
    roll, background = m.lookup(t[[3, 1]])                 # in any order, and a subset
    assert roll.tolist() == [3., 1.] and background.tolist() == [13., 11.]


def test_a_time_that_was_not_recorded_is_refused_not_guessed():
    m = RollSystematics()
    with pytest.raises(ValueError, match='no visits have been recorded'):
        m.lookup([2459000.])
    m.add([2459000., 2459000.01], roll=[0., 1.], background=[1., 1.])
    with pytest.raises(ValueError, match='1 of 2 times were not recorded'):
        m.lookup([2459000., 2459000.005])


def test_the_columns_and_lengths_and_order_are_checked():
    m = RollSystematics()
    with pytest.raises(ValueError, match=r"records \['roll', 'background'\]"):
        m.record([1.], roll=[0.])
    with pytest.raises(ValueError, match='same length'):
        m.add([1., 2.], roll=[0.], background=[1., 1.])
    with pytest.raises(ValueError, match='increasing'):
        m.add([2., 1.], roll=[0., 0.], background=[1., 1.])


def test_two_visits_are_kept_in_time_order_and_each_found():
    m = RollSystematics()
    m.add([2459010., 2459010.01], roll=[5., 6.], background=[0., 0.])
    m.add([2459000., 2459000.01], roll=[1., 2.], background=[0., 0.])
    assert m.lookup([2459000.01, 2459010.])[0].tolist() == [2., 5.]


def test_it_pickles_with_its_table_for_the_worker_processes():
    m = RollSystematics()
    m.add([2459000., 2459000.01], roll=[1., 2.], background=[3., 4.])
    again = pickle.loads(pickle.dumps(m))
    assert again.lookup([2459000.01])[1].tolist() == [4.0]
    out = again(curve([2459000., 2459000.01]), 1, 0, 0, 0, 1)
    assert np.allclose(out, 1 / (1 + 1e-3 * np.sin([1., 2.])))


def test_transitfit_counts_the_coefficients_from_the_signature_of_each_subclass():
    """Why `__call__` is written out in a subclass: a *q could not be counted."""
    names = lambda m: list(inspect.signature(m).parameters)
    assert names(RollSystematics()) == ['lightcurve', 'q0', 'q1', 'q2', 't0', 'P']
    assert names(Wfc3Systematics()) == ['lightcurve', 'q0', 'q1', 'q2', 'q3', 'q4', 't0', 'P']


def test_wfc3_is_one_subclass_of_it_with_its_three_columns_in_the_old_order():
    assert issubclass(Wfc3Systematics, TableSystematics)
    assert Wfc3Systematics.columns == ('scan', 't_visit', 't_orb')
    m = Wfc3Systematics()
    assert m._table.shape == (0, 4)                          # time, scan, t_visit, t_orb as before
