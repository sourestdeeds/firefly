"""ADR 0045: firefly(prior_start='fit'), the option: when it changes the priors, when it leaves them, and what it says."""
import json
import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from firefly.analysis import fast_fit as ff
from firefly.config import FitConfig
from firefly.retrieval import Retrieval
from firefly.utils.constants import AU_IN_SOLAR_RADII

P, T0, A, INC, RP = 3.0, 2458000.0, 8.0, 88.0, 0.08


def run(tmp_path, monkeypatch, u=(0.3, 0.2), depth=True, archive_a=7.0, sigma=3e-4, **settings):
    monkeypatch.chdir(tmp_path)
    config = FitConfig(**{'prior_start': 'fit', **settings})
    config.resolve()
    r = Retrieval('X b', config)
    r.host_r = (1.0, 0.05)
    (tmp_path / r.exo_folder).mkdir(parents=True)
    rng, paths = np.random.default_rng(4), []
    for k in range(8):
        t = np.linspace(T0 + k * P - .25, T0 + k * P + .25, 240)
        m = ff.transit_flux(t - T0 - k * P, P, RP if depth else 1e-6, A, INC, u)
        flux = 1000 * (m + .01 * (t - t.mean())) + 1000 * sigma * rng.normal(size=t.size)
        pd.DataFrame({'Time': t, 'Flux': flux, 'Flux_err': 1000 * sigma}).to_csv(tmp_path / f'c{k}.csv', index=False)
        paths.append(str(tmp_path / f'c{k}.csv'))
    a = archive_a / AU_IN_SOLAR_RADII
    pd.DataFrame([['P', 'gaussian', P, 1e-5, None], ['t0', 'gaussian', T0, 1e-3, None], ['a', 'gaussian', a, a * .2, None], ['inc', 'gaussian', 86., 17., None], ['rp', 'uniform', .04, .12, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(r.priors_csv, index=False)
    before = open(r.priors_csv).read()
    changed = r.start_from_fit(SimpleNamespace(paths=paths))
    return r, changed, before, pd.read_csv(r.priors_csv).set_index('Parameter')


@pytest.mark.parametrize('u', [(0.3, 0.2), (0.2, 0.3), (0.45, 0.15)])          # also stars whose limb darkening is not the one it starts from
def test_the_priors_are_centred_on_the_fit_and_hold_the_truth(tmp_path, monkeypatch, capsys, u):
    r, changed, before, pr = run(tmp_path, monkeypatch, u=u)
    out = ' '.join(capsys.readouterr().out.split())
    assert changed and 'Priors from a fast fit of the folded curve' in out
    a, width = pr.loc['a', 'Input_A'] * AU_IN_SOLAR_RADII, pr.loc['a', 'Input_B'] * AU_IN_SOLAR_RADII
    assert abs(a - A) < width < 1.4 and abs(pr.loc['inc', 'Input_A'] - INC) < pr.loc['inc', 'Input_B'] < 17
    kept = pd.read_csv(__import__('io').StringIO(before)).set_index('Parameter')
    assert pr.loc[['P', 't0', 'rp']].astype(str).equals(kept.loc[['P', 't0', 'rp']].astype(str))
    saved = json.load(open(tmp_path / r.exo_folder / 'fast_fit.json'))
    assert saved['trusted'] and saved['modes'][0]['a'] == pytest.approx(a)


@pytest.mark.parametrize('case, words', [(dict(depth=False), 'improves on a flat model by only'), (dict(archive_a=25.0), 'more than 3 sigma from the archive')])
def test_a_fit_that_is_not_to_be_trusted_leaves_the_archives_priors_and_says_why(tmp_path, monkeypatch, capsys, case, words):
    r, changed, before, _ = run(tmp_path, monkeypatch, **case)
    out = ' '.join(capsys.readouterr().out.split())
    assert not changed and open(r.priors_csv).read() == before and words in out and "archive priors are kept" in out


@pytest.mark.parametrize('settings, says', [(dict(prior_start='archive'), ''), (dict(edit_priors=True), 'only applies to TESS alone'), (dict(mission=['tess', 'jwst']), 'only applies to TESS alone')])
def test_it_does_nothing_when_off_or_when_the_priors_are_the_users_or_with_another_mission(tmp_path, monkeypatch, capsys, settings, says):
    r, changed, before, _ = run(tmp_path, monkeypatch, **settings)
    out = capsys.readouterr().out
    assert not changed and open(r.priors_csv).read() == before and (says in out if says else out == '') and not (tmp_path / r.exo_folder / 'fast_fit.json').exists()


def test_a_failure_there_never_stops_a_run(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(ff, 'fit_folded', lambda *a: 1 / 0)
    r, changed, before, _ = run(tmp_path, monkeypatch)
    assert not changed and open(r.priors_csv).read() == before and 'Unable to make a fast fit for the priors (ZeroDivisionError' in capsys.readouterr().out


def test_the_setting_is_checked():
    assert FitConfig().prior_start == 'archive'
    with pytest.raises(ValueError, match="prior_start must be 'archive' or 'fit'"):
        FitConfig(prior_start='fast').resolve()


def test_a_wrong_limb_darkening_moves_the_fixed_fit_and_not_the_one_with_a_width():
    """Why it is fitted: with the generic values held fixed WASP-18 b's a/R* moved by 1.8 prior widths."""
    t = np.concatenate([np.linspace(T0 + k * P - .25, T0 + k * P + .25, 400) for k in range(6)])
    curves = [(s, 1 * ff.transit_flux((s - T0 + P / 2) % P - P / 2, P, .1, 6., 84., (.2, .3)) + np.random.default_rng(3).normal(0, 1e-4, 400), np.full(400, 1e-4)) for s in t.reshape(6, -1)]
    fixed, free = (ff.fit_folded(ff.Fold(curves, P, T0, (.45, .15), u_width=w), 6., .1)['modes'][0] for w in (0., .1))
    assert abs(free['a'] - 6) < abs(fixed['a'] - 6) and abs(free['a'] - 6) < 3 * free['a_err']
