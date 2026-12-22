"""Light curves supplied by the user (ADR 0009)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from firefly.config import FitConfig
from firefly.curves import CurveSet
from firefly.missions import MISSIONS, ExternalMission, FilterSet
from firefly.retrieval import MultiRetrieval
from firefly.runner import FireflyRun

SAMPLE = str(Path(__file__).parent / 'fixtures' / 'hatp26b_spearnet_sample.txt')
COLUMNS = dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter')
BANDS = {'i': [700, 850], 'I': [700, 900], 'R': [550, 800]}


def entry(**kw):
    return dict(path=SAMPLE, format='mrt', time_system='BJD_TDB', columns=COLUMNS,
                filters=BANDS, detrended=True, **kw)


def mission(tmp_path, *entries):
    return ExternalMission('HAT-P-26 b', str(tmp_path / 'run'), list(entries) or [entry()])


def test_the_real_table_format_is_read_one_curve_per_filter_and_epoch(tmp_path):
    m, filters = mission(tmp_path), FilterSet()
    curves = list(m.presplit(filters))
    assert len(curves) == 3                                 # i 421, I 596, R 596
    assert len(filters.rows) == 3 and all(l.startswith('External') for l in filters.labels)
    assert list(m.fetch(FilterSet())) == []                 # none are left to cut
    infos = [m.curve_info(path) for _, path in curves]
    assert sorted(i['source_epoch'] for i in infos) == [421, 596, 596]
    assert all(i['detrending'] == 'off' for i in infos)     # the table is detrended
    flux = pd.read_csv(curves[0][1])
    assert list(flux.columns) == ['Time', 'Flux', 'Flux_err'] and flux.Time.gt(2.4e6).all()


def test_a_file_without_an_epoch_column_is_left_to_be_cut(tmp_path):
    csv = tmp_path / 'one.csv'
    pd.DataFrame({'Time': np.linspace(2459000, 2459010, 50), 'Flux': 1.0,
                  'Flux err': 1e-3}).to_csv(csv, index=False)
    m = mission(tmp_path, dict(path=str(csv), format='csv', time_system='BJD_TDB',
                               filter=[500, 600]))
    assert list(m.presplit(FilterSet())) == []
    (idx, path), = list(m.fetch(FilterSet()))
    assert m.curve_info(path) == {'source_epoch': None}     # not detrended: no model key


@pytest.mark.parametrize('change, message', [
    (dict(time_system='HJD_UTC'), 'not supported'),
    (dict(time_system=None), 'required'),
    (dict(format='fits'), 'format'),
    (dict(path='/nowhere/x.txt'), 'does not exist'),
    (dict(columns={**COLUMNS, 'tme': 'BJD'}), 'unknown `columns`'),
    (dict(colour='red'), 'unknown field'),
    (dict(filter=[700, 800]), 'either `filter`'),
])
def test_a_bad_entry_is_refused_naming_it(tmp_path, change, message):
    bad = {**entry(), **change}
    bad = {k: v for k, v in bad.items() if v is not None}
    with pytest.raises(ValueError, match=message) as e:
        mission(tmp_path, bad)
    assert 'hatp26b_spearnet_sample' in str(e.value) or 'entry' in str(e.value)


def test_a_filter_value_without_a_band_is_refused(tmp_path):
    bad = entry()
    bad['filters'] = {'i': [700, 850]}
    with pytest.raises(ValueError, match="filter 'I'"):
        list(mission(tmp_path, bad).presplit(FilterSet()))


def test_two_entries_with_one_name_are_refused(tmp_path):
    with pytest.raises(ValueError, match='called'):
        mission(tmp_path, entry(), entry())
    mission(tmp_path, entry(), entry(name='second'))        # fine with distinct names


def test_times_that_are_not_julian_dates_are_refused_until_an_offset_is_given(tmp_path):
    csv = tmp_path / 'btjd.csv'
    pd.DataFrame({'Time': np.linspace(2000.0, 2000.3, 40), 'Flux': 1.0,
                  'Flux err': 1e-3}).to_csv(csv, index=False)
    base = dict(path=str(csv), format='csv', time_system='BJD_TDB', filter=[500, 600])
    with pytest.raises(ValueError, match='time_offset'):
        list(mission(tmp_path, base).fetch(FilterSet()))
    (_, path), = list(mission(tmp_path, {**base, 'time_offset': 2457000}).fetch(FilterSet()))
    assert pd.read_csv(path).Time.min() == pytest.approx(2459000.0)


def test_paths_in_a_json_file_are_relative_to_that_file(tmp_path):
    folder = tmp_path / 'data'
    folder.mkdir()
    (folder / 'table.txt').write_text(Path(SAMPLE).read_text())
    spec = [{**entry(), 'path': 'table.txt'}]
    (folder / 'curves.json').write_text(json.dumps(spec))
    m = ExternalMission('HAT-P-26 b', str(tmp_path / 'run'), str(folder / 'curves.json'))
    assert len(list(m.presplit(FilterSet()))) == 3
    with pytest.raises(ValueError, match='Cannot read'):
        ExternalMission('x', 'y', str(tmp_path / 'missing.json'))


def test_external_is_registered_last_so_the_other_missions_keep_their_filters():
    # new missions go between JWST and external, so that TESS and JWST keep the filter indices they had
    assert list(MISSIONS) == ['tess', 'jwst', 'hst', 'kepler', 'k2', 'cheops', 'external']


# --- the pipeline around it -------------------------------------------------

def run_with(**kw):
    return FireflyRun('HAT-P-26 b', FitConfig(**kw))


def test_curves_and_mission_must_agree(tmp_path):
    with pytest.raises(SystemExit, match="does not include 'external'"):
        run_with(external_curves=[entry()]).pipeline()
    with pytest.raises(SystemExit, match='no external_curves'):
        run_with(mission=['tess', 'external']).pipeline()
    assert isinstance(run_with(mission=['tess', 'external'],
                               external_curves=[entry()]).pipeline(), MultiRetrieval)


def test_limb_darkening_is_inflated_only_with_jwst():
    external_only = FitConfig(mission='external', external_curves=[entry()])
    external_only.resolve()
    assert external_only.ldtk_uncertainty_multiplier == 1. and external_only.error_scaling
    joint = FitConfig(mission=['jwst', 'external'], external_curves=[entry()])
    joint.resolve()
    assert joint.ldtk_uncertainty_multiplier == 10.
    chosen = FitConfig(mission='external', external_curves=[entry()],
                       ldtk_uncertainty_multiplier=10.)
    chosen.resolve()
    assert chosen.ldtk_uncertainty_multiplier == 10.


def multi(tmp_path, monkeypatch, **kw):
    monkeypatch.chdir(tmp_path)
    run = MultiRetrieval('HAT-P-26 b', FitConfig(mission='external', external_curves=[entry()], **kw))
    run.config.resolve()
    run.t0, run.P, run.t14 = 2455000.0, 4.2345, 110.0
    return run


def test_detrended_curves_get_an_off_model_and_its_limits(tmp_path, monkeypatch):
    run = multi(tmp_path, monkeypatch)
    mission_ = ExternalMission('HAT-P-26 b', 'run', [entry()])
    (_, path), *_ = list(mission_.presplit(FilterSet()))
    info = run.curve_info(mission_, path)
    assert info['detrending'] == 1 and info['source_epoch'] in (421, 596)
    models, limits = run.detrending_models()
    assert models == [['nth order', 2], ['off']] and limits == [[-1, 1], [-1, 1]]
    assert run.curve_info(mission_, path)['detrending'] == 1        # the same model again


def test_with_no_extra_models_transitfit_gets_the_configs_lists(tmp_path, monkeypatch):
    run = multi(tmp_path, monkeypatch)
    assert run.detrending_models() == (run.config.detrending_list, run.config.detrending_limits)
    chosen = multi(tmp_path, monkeypatch, detrending_limits=[[-5, 5]])
    assert chosen.detrending_models()[1] == [[-5, 5]]


def test_the_data_file_carries_each_curves_detrending(tmp_path):
    csv = []
    for i in range(3):
        path = tmp_path / f'c{i}.csv'
        pd.DataFrame({'Time': [1., 2., 3.], 'Flux': [2., 4., 6.], 'Flux_err': [.2, .2, .2]}
                     ).to_csv(path, index=False)
        csv.append(str(path))
    curves = CurveSet(2455000, 4, 100, 0.25, 12)
    curves.add(csv[0], 0, normalised=True)                     # the run's own model
    curves.add(csv[1], 1, normalised=True, detrending=1, source_epoch=421)
    curves.add(csv[2], 1, detrending=1)
    curves.write_data_paths(str(tmp_path / 'data.csv'))
    data = pd.read_csv(tmp_path / 'data.csv')
    assert data['Detrending'].tolist() == [0, 1, 1] and data['Telescope'].tolist() == [0, 0, 0]
    assert curves.meta[csv[1]]['source_epoch'] == 421
    assert pd.read_csv(csv[0]).Flux.median() == 1.0            # normalised, the third is not
    assert pd.read_csv(csv[2]).Flux.median() == 4.0


def test_a_curve_away_from_the_predicted_transit_is_warned_about(tmp_path, monkeypatch, capsys):
    run = multi(tmp_path, monkeypatch)
    curves = CurveSet(run.t0, run.P, run.t14, 0.25, 12)
    right = tmp_path / 'right.csv'
    wrong = tmp_path / 'wrong.csv'
    for path, centre in [(right, run.t0 + 100 * run.P), (wrong, run.t0 + 100.5 * run.P)]:
        pd.DataFrame({'Time': np.linspace(centre - 0.15, centre + 0.15, 30), 'Flux': 1.0,
                      'Flux_err': 1e-3}).to_csv(path, index=False)
        curves.add(str(path), 0, source_epoch=1)
    run.check_placement(curves)
    out = capsys.readouterr().out
    assert 'wrong.csv' in out and 'right.csv' not in out


# --- filter profiles ----------------------------------------------------------

def profile(path, wavelengths, header='Wavelength,Transmission'):
    wavelengths = np.asarray(wavelengths, float)
    body = '\n'.join(f'{w},{t}' for w, t in zip(wavelengths, np.hanning(len(wavelengths))))
    Path(path).write_text(header + '\n' + body + '\n')
    return str(path)


def test_a_profile_in_angstrom_is_rewritten_in_nm(tmp_path):
    from firefly.missions.external import parse_band
    angstrom = profile(tmp_path / 'g.csv', np.linspace(3630, 5830, 40))
    key, low, high = parse_band({'profile': angstrom, 'unit': 'angstrom'}, 'entry',
                                str(tmp_path / 'out'))
    assert high == '' and Path(low).parent == tmp_path / 'out'
    converted = pd.read_csv(low)
    assert converted.iloc[:, 0].min() == pytest.approx(363.0)
    assert converted.iloc[:, 0].max() == pytest.approx(583.0)


def test_a_profile_in_nm_is_used_as_it_is(tmp_path):
    from firefly.missions.external import parse_band
    nm = profile(tmp_path / 'g.csv', np.linspace(363, 583, 40))
    key, low, high = parse_band({'profile': nm, 'unit': 'nm'}, 'entry', str(tmp_path / 'out'))
    assert low == str(Path(nm).resolve()) and not (tmp_path / 'out').exists()


def test_a_profile_in_the_wrong_unit_is_refused_not_misread(tmp_path):
    from firefly.missions.external import parse_band
    angstrom = profile(tmp_path / 'g.csv', np.linspace(3630, 5830, 40))
    with pytest.raises(ValueError, match='needs its wavelength unit'):
        parse_band(angstrom, 'entry', str(tmp_path / 'out'))      # a bare path
    with pytest.raises(ValueError, match="'unit'"):
        parse_band({'profile': angstrom, 'unit': 'inches'}, 'entry', str(tmp_path))
    with pytest.raises(ValueError, match='does not exist'):
        parse_band({'profile': '/nowhere.csv', 'unit': 'nm'}, 'entry', str(tmp_path))
    (tmp_path / 'junk.csv').write_text('a,b\nx,y\n')
    with pytest.raises(ValueError, match='two-column'):
        parse_band({'profile': str(tmp_path / 'junk.csv'), 'unit': 'nm'}, 'entry', str(tmp_path))
    with pytest.raises(ValueError, match='check the unit'):
        parse_band({'profile': angstrom, 'unit': 'm'}, 'entry', str(tmp_path / 'out'))
    with pytest.raises(ValueError, match='low below high'):
        parse_band([900, 400], 'entry', str(tmp_path))


def test_a_bad_entry_is_raised_before_the_run_starts_not_archived():
    bad = {**entry(), 'time_system': 'HJD_UTC'}
    with pytest.raises(ValueError, match='not supported'):
        run_with(mission='external', external_curves=[bad]).pipeline()


def test_the_resolved_entries_are_written_to_the_run_folder(tmp_path, monkeypatch):
    import json
    monkeypatch.chdir(tmp_path)
    run = MultiRetrieval('HAT-P-26 b', FitConfig(mission='external', external_curves=[entry()]))
    run.config.resolve()
    run.t0, run.P, run.t14 = 2455000.0, 4.2345, 110.0
    run.curve_set = lambda: CurveSet(run.t0, run.P, run.t14, 0.25, 12)
    run.prepare_curves()
    saved = json.loads(Path(run.exo_folder, 'external_settings.json').read_text())
    assert saved[0]['time_system'] == 'BJD_TDB' and saved[0]['detrended'] is True
    assert not any(k.startswith('_') for k in saved[0])


def test_external_curves_are_summarised_by_filter_not_by_epoch():
    """Run C printed 15 wrapped lines, one per epoch, each repeating the file name."""
    from firefly.missions.external import external_summary
    rows = [dict(name='spear.txt', label='I', epoch=596, points=34, scatter=2.0e-3),
            dict(name='spear.txt', label='I', epoch=1041, points=35, scatter=5.1e-3),
            dict(name='spear.txt', label='g', epoch=502, points=197, scatter=1.9e-3),
            dict(name='wfc3', label=None, epoch=0, points=56, scatter=6.5e-4),
            dict(name='wfc3', label=None, epoch=1, points=56, scatter=6.1e-4)]
    lines = external_summary(rows)
    assert external_summary([]) == []
    assert lines[0] == 'External curves: 5 curves in 3 filters from spear.txt, wfc3, 378 points.'
    assert lines[1] == '  I: 2 curves (epochs 596, 1041), 69 points, scatter 2.0e-03 to 5.1e-03'
    assert lines[2] == '  g: 1 curve (epochs 502), 197 points, scatter 1.9e-03'
    assert lines[3] == '  wfc3 2 curves (epochs 0-1), 112 points, scatter 6.1e-04 to 6.5e-04'
    assert len(lines) == 4 and all(len(l) < 90 for l in lines)


# --- the exposure of a user's own curves (ADR 0062) ------------------------------------------------------

def long_cadence(tmp_path, name='long', minutes=30., half=0.3):
    path = tmp_path / f'{name}.csv'
    t = 2457000.0 + np.arange(-half, half, minutes / 1440)
    pd.DataFrame({'Time': t, 'Flux': 1 - 0.01 * (np.abs(t - 2457000.0) < 0.05), 'Flux err': 1e-4}).to_csv(path, index=False)
    return dict(path=str(path), format='csv', time_system='BJD_TDB', filter=[500, 1000], name=name)


@pytest.mark.parametrize('minutes, message', [(1800, 'is it in seconds'), (0, 'positive number'), (-5, 'positive number'), ('30', 'positive number'), (True, 'positive number'), (float('nan'), 'positive number'), (float('inf'), 'positive number')])
def test_an_exposure_that_cannot_be_right_is_refused_before_anything_is_downloaded(tmp_path, minutes, message):
    with pytest.raises(ValueError, match=message):
        ExternalMission('', '', [{**long_cadence(tmp_path), 'exposure': minutes}])


def test_the_step_of_a_file_is_measured_in_each_filter_and_not_across_them(tmp_path):
    """Two bands observed in turn, or at the same times, are not one curve of half the step."""
    table = pd.read_csv(long_cadence(tmp_path)['path'])
    both = pd.concat([table.assign(band='g'), table.assign(band='r', Time=table.Time + 1 / 1440)])
    both.to_csv(tmp_path / 'both.csv', index=False)
    given = dict(path=str(tmp_path / 'both.csv'), format='csv', time_system='BJD_TDB', filters={'g': [400, 500], 'r': [500, 600]}, columns={'filter': 'band'})
    m, filters = ExternalMission('X b', str(tmp_path / 'run'), [{**given, 'exposure': 30}]), FilterSet()
    assert len(list(m.fetch(filters))) == 2 and filters.exposures == [pytest.approx(30 / 1440)] * 2


def test_curves_of_one_band_with_different_exposures_are_two_filters_and_short_ones_are_not_smeared(tmp_path):
    entries = [long_cadence(tmp_path, 'a'), {**long_cadence(tmp_path, 'b'), 'exposure': 30}, {**long_cadence(tmp_path, 'c', 10), 'exposure': 10}, {**long_cadence(tmp_path, 'd', 2), 'exposure': 2}, {**long_cadence(tmp_path, 'e'), 'exposure': 30}]
    m, filters = ExternalMission('X b', str(tmp_path / 'run'), entries), FilterSet()
    assert [i for i, _ in m.fetch(filters)] == [0, 1, 2, 0, 1]
    assert filters.exposures == [None, pytest.approx(30 / 1440), pytest.approx(10 / 1440)] and m.exposure is None
    assert filters.labels == ['External (500-1000 nm)', 'External (500-1000 nm, 30 min exposures)', 'External (500-1000 nm, 10 min exposures)']
    assert m.settings()[1]['exposure'] == 30


def test_the_run_smears_the_filter_that_states_an_exposure_under_its_final_number(tmp_path, monkeypatch, capsys):
    """The first filter has no transit in it and is dropped, so the one with the exposure moves from 1 to 0."""
    monkeypatch.chdir(tmp_path)
    away = long_cadence(tmp_path, 'away', half=0.3)
    table = pd.read_csv(away['path'])
    table.assign(Time=table.Time + 1.2).to_csv(away['path'], index=False)
    away['filter'] = [400, 500]
    entries = [away, {**long_cadence(tmp_path, 'b'), 'exposure': 30}, long_cadence(tmp_path, 'c', 5)]
    run = MultiRetrieval('X b', FitConfig(mission='external', external_curves=entries, level_bound=0.05))
    run.config.resolve()
    run.t0, run.P, run.t14, run.host_r = 2457000.0, 2.5, 144.0, (1., 0.01)
    curves, rows, labels, owners = run.prepare_curves()
    assert labels == ['External (500-1000 nm, 30 min exposures)', 'External (500-1000 nm)'] and run.own_exposures == [pytest.approx(30 / 1440), None]
    pd.DataFrame([['P', 'gaussian', 2.5, 1e-5, None], ['a', 'gaussian', 0.04, 0.008, None], ['inc', 'gaussian', 89., 17., None], ['rp', 'uniform', 0.05, 0.15, 0], ['rp', 'uniform', 0.05, 0.15, 1]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(run.priors_csv, index=False)
    smeared = run.smearing_factors(owners, curves)
    assert list(smeared) == [0] and smeared[0][0] == pytest.approx(30 / 1440) and smeared[0][1] > 3
    assert 'Could not set up' not in capsys.readouterr().out


def test_with_the_exposure_transitfits_likelihood_finds_the_planet_and_without_it_does_not(tmp_path):
    """A transit averaged over 30 minutes (from a model every 10 s), without noise: the least chi-squared of TransitFit's own likelihood, patched as a run patches it."""
    import batman
    from scipy.optimize import minimize
    from transitfit._likelihood import LikelihoodCalculator
    from transitfit.retriever import Retriever

    from firefly.supersample import required_factor, supersampled
    k, a, inc, u = 0.1, 9., 88., (0.4, 0.2)
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w, p.u, p.limb_dark = 0., 3., k, a, inc, 0., 90., list(u), 'quadratic'
    t = np.arange(-0.2, 0.2, 7 / 1440)
    fine = t[:, None] + (np.arange(180) + 0.5) * 10 / 86400 - 15 / 1440
    flux = batman.TransitModel(p, fine.ravel()).light_curve(p).reshape(fine.shape).mean(axis=1)
    pd.DataFrame({'Time': t, 'Flux': flux, 'Flux_err': 1e-5}).to_csv(tmp_path / 'c.csv', index=False)
    pd.DataFrame([[str(tmp_path / 'c.csv'), 0, 0, 0, 0]], columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']).to_csv(tmp_path / 'data.csv', index=False)
    pd.DataFrame([['P', 'fixed', 3., '', ''], ['t0', 'fixed', 0., '', ''], ['a', 'gaussian', a / 215.032, 0.01, ''], ['inc', 'gaussian', 88., 4., ''], ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''], ['rp', 'uniform', 0.05, 0.15, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(tmp_path / 'priors.csv', index=False)

    def found(exposures):
        with supersampled(exposures):
            given = Retriever(str(tmp_path / 'data.csv'), str(tmp_path / 'priors.csv'), 1, 1, 1, detrending_list=[['off']], detrending_limits=[[-1, 1]], host_r=(1., .01), normalise=False)
            info, light = given._get_priors_and_curves(given.all_lightcurves, 'independent', detrend=False, normalise=False)
            likelihood = LikelihoodCalculator(light, info)
            names = [n for n, *_ in info.fitting_params]
            q = {'q0': sum(u) ** 2, 'q1': u[0] / (2 * sum(u))}

            def cost(v):
                values = {'rp': v[0] / 100, 'a': v[1] * a_unit, 'inc': 90 - abs(v[2]), **q}
                return -likelihood.find_likelihood(info._interpret_param_array(np.array([values[n] for n in names])))
            a_unit = info.priors['a'].default_value / a
            x = [100 * k * 1.02, a * 0.97, 1.6]
            for _ in range(4):                      # started again where it stopped: a/R* and the inclination trade along a narrow valley, in which one simplex gets stuck
                best = minimize(cost, x, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-7, maxiter=4000))
                x = best.x
        return best.x[0] / 100, best.x[1]
    good, bad = found({0: (30 / 1440, required_factor(30 / 1440, 7 / 1440, 3., k, a, inc, 1e-5, u))}), found({})
    # What is left (0.4% and 2%, ADR 0062, criterion 4) is batman's: its sub-exposures include both ends of the exposure, which makes it 1% too long at the most the ladder has, 101
    assert good == (pytest.approx(k, rel=0.005), pytest.approx(a, rel=0.025))
    assert abs(bad[0] / k - 1) > 0.05 and abs(bad[1] / a - 1) > 0.2
