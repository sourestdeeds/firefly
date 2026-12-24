"""ADR 0079: radii that no atmosphere can explain, and how far an uneven atmosphere moves the mid-time."""
import json
import math

import numpy as np
import pandas as pd
import pytest

from firefly.analysis import atmosphere
from firefly.config import FitConfig
from firefly.prior import archive
from firefly.retrieval import Retrieval

WASP39 = dict(pl_name='WASP-39 b', st_teff=5485., st_rad=0.939, pl_radj=1.279, pl_bmassj=0.281, pl_bmassjerr2=-0.032, pl_bmassprov='Mass')
# Murphy et al. 2024, Table 1: P, a/R*, inclination, Rp/R*, the star's radius (Sun's) and H in km
MURPHY = {'WASP-80 b': (3.06785271, 12.63, 89.02, 0.17137, 0.605, 226), 'WASP-96 b': (3.4252565, 9.03, 85.6, 0.1186, 1.15, 669),
          'WASP-39 b': (4.0552941, 11.55, 87.32, 0.1457, 0.92, 1042), 'WASP-107 b': (5.721488, 18.2, 89.7, 0.14434, 0.73, 1221)}


@pytest.mark.parametrize('planet', MURPHY)
def test_the_mid_time_moves_as_far_as_the_paper_says(planet):
    P, a, inc, k, star, km = MURPHY[planet]
    late = atmosphere.late_by(km * 1e3 / (star * 6.957e8), P, a, a * math.cos(math.radians(inc)), k)
    assert late == pytest.approx((0.00496 * km - 0.13) * 5, rel=0.1)


def test_the_scale_height_is_that_of_the_paper_and_needs_a_measured_mass():
    h = atmosphere.scale_height(5485., 11.55, 0.281, 1.279, 0.939) * 0.939 * 6.957e5
    assert h == pytest.approx(1042, abs=171)
    assert atmosphere.of_planet(WASP39, 11.55) > atmosphere.scale_height(5485., 11.55, 0.281, 1.279, 0.939)                 # the mass less its error
    for change in (dict(pl_bmassprov='M-R relationship'), dict(pl_bmassjerr2=np.nan), dict(st_teff=np.nan), dict(pl_bmassjerr2=-0.3)):
        assert math.isnan(atmosphere.of_planet({**WASP39, **change}, 11.55))
    for name in ('pl_bmassprov', 'pl_bmassjerr2'):
        assert math.isnan(atmosphere.of_planet({k: v for k, v in WASP39.items() if k != name}, 11.55))                     # a table from before this version
        assert name in archive.NASA_URL


def far(heights, error=1e-4, height=0.0015, k=0.145):
    found, = atmosphere.compare({'good': (k, 1e-5), 'other': (k + heights * height, error)}, height)
    return found['far']


def test_a_radius_is_far_only_beyond_the_heights_the_errors_and_the_share():
    assert far(6.5) and far(-6.5) and not far(5.5) and not far(-5.5)
    assert not far(6.5, error=0.0040) and far(6.5, error=0.0030)
    assert not far(20, height=2e-4) and far(24, height=2e-4)                              # 2.8% and 3.3%: a heavy planet
    assert atmosphere.compare({'a': (0.1, 0.001)}, 0.001) == [] and atmosphere.compare({'a': (0.1, 0.001), 'b': (0.2, 0.001)}, math.nan) == []


def test_the_published_radii_of_hat_p_36_b_are_named():
    """Janiak et al. 2026, Table 6: Johnson R against Sloan r, and TESS against Sloan i. The planet is heavy, and no atmosphere comes near either (ADR 0079, criterion 4)."""
    height = atmosphere.of_planet(dict(st_teff=5620., st_rad=1.041, pl_radj=1.277, pl_bmassj=1.8482, pl_bmassjerr2=-0.087, pl_bmassprov='Mass'), 4.87)
    for x, y in (((0.1271, 0.0003), (0.1180, 0.0001)), ((0.1080, 0.0007), (0.1186, 0.0012))):
        found, = atmosphere.compare({'x': x, 'y': y}, height)
        assert found['far'] and abs(found['heights']) > 20


def test_the_best_measured_filter_is_named_when_it_is_the_odd_one():
    three = {'bad': (0.13, 1e-5), 'a': (0.145, 1e-4), 'b': (0.1451, 1e-4)}
    assert atmosphere.odd_one(atmosphere.compare(three, 0.0015)) == 'bad'
    assert atmosphere.odd_one(atmosphere.compare({**three, 'c': (0.1301, 1e-4), 'd': (0.1301, 1e-4)}, 0.0015)) is None    # two against two
    assert atmosphere.odd_one(atmosphere.compare({'bad': (0.13, 1e-5), 'a': (0.145, 1e-4)}, 0.0015)) is None              # one word against another


def run(tmp_path, monkeypatch, radii, planet=WASP39, labels=None, table=None):
    monkeypatch.chdir(tmp_path)
    config = FitConfig(mission=['tess', 'jwst'])
    config.resolve()
    r = Retrieval('WASP-39 b', config)
    folder = tmp_path / 'results'
    folder.mkdir(exist_ok=True)
    (tmp_path / r.exo_folder).mkdir(parents=True, exist_ok=True)
    rows = [('P', '-', 4.0552941, 1e-7), ('a/r*', '-', 11.55, 0.1), ('inc', '-', 87.32, 0.1)] + [('rp/r*', i, k, e) for i, (k, e) in enumerate(radii)]
    if table is None:
        pd.DataFrame(rows, columns=['Parameter', 'Filter', 'Best', 'Error']).to_csv(folder / 'Complete_results.csv', index=False)
    r.results_folder = str(folder)
    monkeypatch.setattr(archive.catalog, 'nasa', pd.DataFrame([planet]) if planet else None)
    labels = labels or [f'filter {"ABCD"[i]}' for i in range(len(radii))]
    r.check_radii(labels)
    return r, labels, tmp_path / r.exo_folder / 'atmosphere.json'


def words(capsys):
    return ' '.join(capsys.readouterr().out.split())


def test_a_run_names_the_filter_and_writes_the_numbers(tmp_path, monkeypatch, capsys):
    _, _, path = run(tmp_path, monkeypatch, [(0.1457, 1e-5), (0.1460, 1e-4), (0.1300, 3e-4)])
    out, saved = words(capsys), json.loads(path.read_text())
    assert out.startswith('Warning: the Rp/R* of filter C is 10.8% smaller than that of filter A, which is ') and out.count('Warning') == 1 and 'it may also be' not in out
    assert saved['named'] == ['filter C'] and saved['limit'] == 6 and [c['far'] for c in saved['filters']] == [False, True]


def test_with_two_filters_either_may_be_wrong_and_the_odd_one_is_named_once(tmp_path, monkeypatch, capsys):
    run(tmp_path, monkeypatch, [(0.1457, 1e-5), (0.1600, 1e-4)], labels=['same', 'same'])
    out = words(capsys)
    assert 'of same (filter 1) is 9.8% larger than that of same (filter 0)' in out and 'it may also be the other one' in out
    _, _, path = run(tmp_path, monkeypatch, [(0.1300, 1e-5), (0.1460, 1e-4), (0.1457, 1e-4)])
    out = words(capsys)
    assert out.startswith('Warning: the Rp/R* of filter A differs from that of 2 of the 2 other filters by ') and out.count('Warning') == 1 and json.loads(path.read_text())['named'] == ['filter A']


def test_it_is_silent_without_what_it_needs_and_a_failure_is_one_line(tmp_path, monkeypatch, capsys):
    odd = [(0.1457, 1e-5), (0.1300, 1e-4)]
    for case in (dict(planet={**WASP39, 'pl_bmassprov': 'M-R relationship'}), dict(planet=None), dict(planet={**WASP39, 'pl_name': 'X b'}), dict(radii=odd[:1])):
        _, _, path = run(tmp_path, monkeypatch, **{'radii': odd, **case})
        assert not path.exists() and capsys.readouterr().out == ''
    run(tmp_path, monkeypatch, [(0.1457, 1e-5), (0.1460, 1e-4)])
    assert capsys.readouterr().out == ''
    (tmp_path / 'results' / 'Complete_results.csv').unlink()
    r, labels, _ = run(tmp_path, monkeypatch, odd, table='none')
    assert words(capsys).startswith('Unable to compare the radii of the filters (FileNotFoundError')
    r.say_uneven(labels)
    assert capsys.readouterr().out == ''


def test_the_timing_warning_says_what_an_atmosphere_could_do(tmp_path, monkeypatch, capsys):
    r, labels, _ = run(tmp_path, monkeypatch, [(0.1457, 1e-5), (0.1460, 1e-4)])
    r.say_uneven(labels)
    said = words(capsys)
    assert 'by no more than about ' in said and 20 < float(said.split('about ')[1].split(' s')[0]) < 32
    monkeypatch.setattr(archive.catalog, 'nasa', None)
    r.say_uneven(labels)
    assert capsys.readouterr().out == ''


def test_it_follows_every_fit_and_the_verdict_does_not_read_it():
    import inspect

    from firefly.analysis import verdict
    source = inspect.getsource(Retrieval.run)
    assert source.index('self.fit(') < source.index('self.check_radii(labels)') < source.index('self.post_process(')
    assert 'self.say_uneven(labels)' in inspect.getsource(Retrieval.check_fold) and 'atmosphere' not in inspect.getsource(verdict)
