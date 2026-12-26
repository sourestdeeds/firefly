"""What the review of 2026-12-22 found (docs/review-2026-12-22.md), one test or more for each fault that was fixed."""
import json
import math
import sys
import types

import numpy as np
import pandas as pd
import pytest

from firefly.missions import hst_reduction, jwst
from firefly.missions import targets as base
from firefly.missions.targets import Star
from test_review_round3 import SIGNIFICANT, build, with_omega

# the target names MAST gave for 'WASP-12*', 'WASP-3*', 'HAT-P-1*' and 'WASP-39*' (JWST time series) on 2026-12-21
FOUND = {'WASP-12 b': (['WASP-12', 'WASP-121', 'WASP-121B', 'WASP-127', 'WASP-127B'], ['WASP-12']),
         'WASP-3 b': (['WASP-39', 'WASP-39b'], []),
         'WASP-39 b': (['WASP-39', 'WASP-39b'], ['WASP-39', 'WASP-39b']),
         'HAT-P-1 b': (['HAT-P-1', 'HAT-P-11', 'HAT-P-12', 'HAT-P-12MAIN', 'HAT-P-13', 'HAT-P-14', 'HAT-P-17b', 'HAT-P-18'], ['HAT-P-1']),
         'HAT-P-12 b': (['HAT-P-12', 'HAT-P-12MAIN'], ['HAT-P-12', 'HAT-P-12MAIN'])}


@pytest.mark.parametrize('planet', FOUND)
def test_a_star_whose_number_only_begins_the_same_is_another_star(planet, monkeypatch):
    names, own = FOUND[planet]
    n = len(names)
    table = pd.DataFrame(dict(obs_id=[f'o{i}' for i in range(n)], target_name=names, instrument_name='NIRISS/SOSS', filters='CLEAR',
                              t_exptime=1., t_obs_release=50000., proposal_id='1', extra=0))
    asked = {}
    monkeypatch.setattr(jwst, 'host_star', lambda name: Star(base.host_name(name)))          # a star the archive has no position for: the search is by name
    monkeypatch.setattr(jwst.obs, 'query_criteria', lambda **k: asked.update(k) or types.SimpleNamespace(to_pandas=lambda: table))
    found = jwst.jwst_search(planet)
    assert asked['target_name'] == base.host_name(planet) + '*'
    assert list(found['target_name']) == own if own else found.empty
    if own:
        assert found['public'].all()


def test_a_search_that_finds_nothing_is_still_empty(monkeypatch):
    monkeypatch.setattr(jwst, 'host_star', lambda name: Star('WASP-12'))
    monkeypatch.setattr(jwst.obs, 'query_criteria', lambda **k: types.SimpleNamespace(to_pandas=lambda: pd.DataFrame()))
    assert jwst.jwst_search('WASP-12 b').empty


@pytest.mark.parametrize('target, host, same', [
    ('wasp-12', 'WASP-12', True), (' WASP-12 ', 'WASP-12', True), ('WASP-12-OFFSET', 'WASP-12', True), ('TOI-700', 'TOI-70', False),
    ('55-CNC', '55 Cnc', True), ('', 'WASP-12', False), (np.nan, 'WASP-12', False), ('WASP-94 A', 'WASP-94 A', True)])
def test_the_target_names_of_a_host(target, host, same):
    assert base.is_target_of(target, host) is same


def hst_table(names):
    return pd.DataFrame(dict(obs_id=[f'ibh7{i:02d}abq' for i in range(len(names))], target_name=names, filters='G141', t_min=1., t_max=2.,
                             proposal_id='1'))


@pytest.mark.parametrize('names', [['WASP-121', 'WASP-127'], []])
def test_hst_visits_of_another_star_are_not_the_planets(names, monkeypatch):
    table = hst_table(names)

    class Result:
        def __len__(self):
            return len(table)

        def to_pandas(self):
            return table

    class Builder:
        t0, P, t14, exoplanet = 2455000., 1.09, 180., 'WASP-12 b'

        def __init__(self, *a, **k):
            pass
        match_name = build = lambda self: None

    monkeypatch.setitem(sys.modules, 'astroquery.mast', types.SimpleNamespace(
        Observations=types.SimpleNamespace(query_criteria=lambda **k: Result())))
    monkeypatch.setattr('firefly.prior.builder.PriorBuilder', Builder)
    monkeypatch.setattr(hst_reduction, 'host_star', lambda name: Star('WASP-12'))
    with pytest.raises(ValueError, match='no WFC3/IR G141 observations of WASP-12 b'):
        hst_reduction.find_visits('WASP-12 b')
    if names:                                       # its own visits stay, and only those: the others are not even left out by name
        table = hst_table(['WASP-121', 'WASP-12', 'WASP-127'])
        seen = {}
        monkeypatch.setattr(hst_reduction, 'select_visits', lambda t, *a: seen.update(names=list(t['target_name'])) or ([], []))
        hst_reduction.find_visits('WASP-12 b')
        assert seen['names'] == ['WASP-12']


def test_a_negative_omega_is_the_same_angle_from_0_to_360():
    """TransitFit samples omega from its Gaussian and takes the absolute value: -80 degrees would be fitted as +80, the other side of the star."""
    from firefly.transitfit._params import _GaussianParam
    _, p = build(SIGNIFICANT, with_omega(-80.0, 5.0))
    kind, centre, width = p['w']
    assert kind == 'gaussian' and centre == pytest.approx(280.0) and width > 0
    sampled = _GaussianParam(centre, width, negative_allowed=False).from_unit_interval(0.5)
    assert math.sin(math.radians(sampled)) == pytest.approx(math.sin(math.radians(-80.0)))
    assert build(SIGNIFICANT, with_omega(80.0, 5.0))[1]['w'][1] == 80.0       # a positive one is left alone


def test_json_files_hold_no_nan():
    from firefly.utils.jsonable import finite
    given = {'a': float('nan'), 'b': [1.5, np.float64('inf'), (2, 'x')], 'c': None, 'd': True, 'e': {'f': -float('inf')}}
    out = finite(given)
    assert out == {'a': None, 'b': [1.5, None, [2, 'x']], 'c': None, 'd': True, 'e': {'f': None}}
    json.dumps(out, allow_nan=False)
    assert math.isnan(given['a'])                   # the original is not changed


def test_a_verdict_with_a_missing_number_is_valid_json(tmp_path, monkeypatch):
    from firefly import retrieval
    from firefly.retrieval import Retrieval
    run = types.SimpleNamespace(warn_of_lost=lambda: None, exo_folder=str(tmp_path), config=types.SimpleNamespace(detrending_limits=[[-1, 1]], a_prior_width=0.2),
                                transitfit_options=dict)
    monkeypatch.setattr(retrieval.checks.verdict, 'gather', lambda *a, **k: {'pull': float('nan')})
    monkeypatch.setattr(retrieval.checks.verdict, 'judge', lambda facts: dict(grade=retrieval.checks.verdict.CLEAR, reasons=[], unchecked=['all']))
    assert Retrieval.show_verdict(run) is not None

    def refuse(name):
        raise AssertionError(f'{name} is not JSON')
    assert json.loads((tmp_path / 'verdict.json').read_text(), parse_constant=refuse)['facts'] == {'pull': None}


def test_tess_rows_with_no_light_curve_among_them_stop_the_run_with_a_clear_message(tmp_path, monkeypatch, capsys):
    from firefly.missions import tess
    folder = tmp_path / 'run'
    folder.mkdir()
    rows = pd.DataFrame(dict(obs_id=['x'], target_name=['1'], dataURL=['mast:TESS/x_dvt.fits'], t_exptime=[120], provenance_name=['SPOC'],
                             project=['TESS'], sequence_number=[1]))
    mission = tess.TessMission('X b', str(folder), tic_id='1')
    monkeypatch.setattr(mission, '_query', lambda: types.SimpleNamespace(to_pandas=lambda: rows))
    with pytest.raises(SystemExit, match='no data products for X b'):
        mission._search()
    assert not folder.exists()


def eccentric(source, target, ecc, w):
    """A copy of a results file of a circular fit, with the eccentricity and omega given."""
    table = pd.read_csv(source, dtype=str)
    for name, value in (('ecc', ecc), ('w', w)):
        assert (table['Parameter'] == name).any()
        table.loc[table['Parameter'] == name, 'Best'] = str(value)
    table.to_csv(target, index=False)


def test_the_impact_parameter_of_the_results_and_of_the_verdict_has_the_eccentricity_in_it(tmp_path):
    """At periastron (omega 90) with e = 0.5 the planet is half as far from the star, so b is half of a cos i; the density plot always had it."""
    import shutil
    from pathlib import Path
    from firefly.analysis.verdict import gather
    from firefly.console.results_block import block
    fixtures = Path(__file__).parent / 'fixtures'
    circular = fixtures / 'results_block' / 'wasp43b_summary_output.csv'
    eccentric(circular, tmp_path / 's.csv', 0.5, 90)

    def b_of(path):
        row = next(parts for parts in block(str(path), {}) if parts[0][0].strip() == 'b')
        return [float(x) for x in row[1][0].split(' ± ')]
    assert b_of(tmp_path / 's.csv') == pytest.approx([x / 2 for x in b_of(circular)], rel=0.02)
    run = tmp_path / 'KELT-11 b'
    shutil.copytree(fixtures / 'verdict' / 'transit' / 'KELT-11 b', run)
    before = gather(str(run))['b']
    results = run / 'output_parameters' / 'Complete_results.csv'
    eccentric(results, results, 0.5, 90)
    assert gather(str(run))['b'] == pytest.approx(before / 2)
