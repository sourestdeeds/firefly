"""Small repairs found in the code review of main 0.28.2 (2026-12-15): each fails on the code before."""
import random
import sys

import pytest

from firefly.config import FitConfig
from firefly.missions.hst_reduction import run_iraclis
from firefly.missions.tess import TessMission
from firefly.utils.rng import seeded_random


def test_a_seeded_run_leaves_the_callers_random_numbers_alone():
    random.seed(5)
    expected = [random.random() for _ in range(3)]
    random.seed(5)
    with seeded_random(1):
        inside = random.random()
    assert [random.random() for _ in range(3)] == expected          # the state before the block, restored
    random.seed(1)
    assert inside == random.random()                                 # and inside it, seeded with 1


def test_no_seed_changes_nothing():
    random.seed(7)
    with seeded_random(None):
        first = random.random()
    random.seed(7)
    assert first == random.random()


def test_the_seed_is_restored_when_the_block_raises():
    random.seed(9)
    expected = random.random()
    random.seed(9)
    with pytest.raises(RuntimeError):
        with seeded_random(3):
            raise RuntimeError
    assert random.random() == expected


def test_tess_missions_do_not_share_one_hlsp_list(tmp_path):
    first = TessMission('x', str(tmp_path))
    first.hlsp.append('QLP')
    assert TessMission('x', str(tmp_path)).hlsp == ['SPOC']
    assert TessMission('x', str(tmp_path), hlsp=['QLP']).hlsp == ['QLP']


def test_a_missing_iraclis_keeps_its_cause(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, 'iraclis', None)               # an import now raises ImportError
    with pytest.raises(ValueError, match='not installed') as caught:
        run_iraclis(str(tmp_path), 'iccz30')
    assert isinstance(caught.value.__cause__, ImportError)


def test_the_note_on_ignored_settings_does_not_name_only_jwst(capsys):
    FitConfig(ldtk_uncertainty_multiplier=10.).resolve()
    out = ' '.join(capsys.readouterr().out.split())
    assert 'other than TESS' in out and "includes 'jwst'" not in out


def test_a_single_column_white_light_curve_gets_the_same_sanity_check_as_a_detector():
    import numpy as np
    from astropy.table import Table
    from firefly.missions.jwst import _read_whtlt
    t = np.linspace(59000, 59000.2, 200)
    rng = np.random.default_rng(0)
    with pytest.raises(ValueError, match='unusable'):                  # negative, +-100% scatter, like the NRS1 product
        _read_whtlt(Table({'BJD_TDB': t, 'whitelight_flux': -1000 + rng.normal(0, 1000, 200)}))
    with pytest.raises(ValueError, match='unusable'):
        _read_whtlt(Table({'BJD_TDB': t, 'whitelight_flux_order_1': 100 + rng.normal(0, 20, 200)}))   # 20% scatter
    time, flux, _ = _read_whtlt(Table({'BJD_TDB': t, 'whitelight_flux': 100 + rng.normal(0, 0.01, 200)}))
    assert len(flux) == 200


@pytest.mark.parametrize('column, value', [('Flux err', 0.0), ('Flux err', -1e-3), ('Flux err', float('inf')),
                                           ('Flux', float('inf'))])
def test_an_external_curve_with_an_unusable_error_or_flux_is_refused(tmp_path, column, value):
    import numpy as np
    import pandas as pd
    from firefly.missions import ExternalMission, FilterSet
    table = pd.DataFrame({'Time': np.linspace(2459000.0, 2459000.3, 40), 'Flux': 1.0, 'Flux err': 1e-3})
    table.loc[5, column] = value
    path = tmp_path / 'x.csv'
    table.to_csv(path, index=False)
    entry = dict(path=str(path), format='csv', time_system='BJD_TDB', filter=[500, 600])
    with pytest.raises(ValueError, match='not positive and finite'):
        list(ExternalMission('X b', str(tmp_path / 'run'), [entry]).fetch(FilterSet()))


def test_an_external_curve_with_a_non_positive_median_flux_is_refused(tmp_path):
    import numpy as np
    import pandas as pd
    from firefly.missions import ExternalMission, FilterSet
    path = tmp_path / 'neg.csv'
    pd.DataFrame({'Time': np.linspace(2459000.0, 2459000.3, 40), 'Flux': -1.0, 'Flux err': 1e-3}).to_csv(path, index=False)
    entry = dict(path=str(path), format='csv', time_system='BJD_TDB', filter=[500, 600])
    with pytest.raises(ValueError, match='median flux'):
        list(ExternalMission('X b', str(tmp_path / 'run'), [entry]).fetch(FilterSet()))
