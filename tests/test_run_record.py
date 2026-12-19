"""
What a run records about itself (advisor review of main, 2026-12-15): a zip must say what the run was given, a failed
run too, so that the test campaign and a user can repeat it; and two small settings fixes.
"""
import dataclasses
import logging
import zipfile
from pathlib import Path

import pytest

from firefly.config import FitConfig
from firefly.retrieval import MultiRetrieval, TessRetrieval
from firefly.runner import FireflyRun


def parse(text):
    """variables.txt as a dict of name to value text."""
    lines = text.split('Variables used:')[1].strip().split('\n')
    return dict(l.split('=', 1) for l in lines if '=' in l)


def test_the_record_holds_every_setting_in_field_order():
    cfg = FitConfig(mission=['tess', 'hst'], hst_visits=['iccz30'], nprocs=8)
    names = [n for n, _ in cfg.record()]
    assert names == [f.name for f in dataclasses.fields(FitConfig)]
    assert dict(cfg.record())['mission'] == ['tess', 'hst'] and dict(cfg.record())['nprocs'] == 8
    for must in ('mission', 'hst_visits', 'jwst_instruments', 'kepler_cadence', 'external_curves', 'inclination_prior',
                 'a_prior_width', 'ephemeris_source', 'ldtk_uncertainty_multiplier', 'error_scaling', 'nprocs'):
        assert must in names


def test_a_failed_multi_mission_run_records_its_missions_and_options(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run = FireflyRun('WASP-43 b', FitConfig(mission=['tess', 'hst'], hst_visits=['iccz30'], nprocs=8, nlive=800))
    try:
        raise RuntimeError('a failure')
    except RuntimeError:
        run.record_exception()
    z = next(Path('firefly/Exception').glob('*.zip'))
    text = zipfile.ZipFile(z).read('WASP-43 b/variables.txt').decode()
    v = parse(text)
    assert v['target'] == 'WASP-43 b' and v['mission'] == "['tess', 'hst']" and v['hst_visits'] == "['iccz30']"
    assert v['nprocs'] == '8' and v['nlive'] == '800' and 'ephemeris_source' in v


def test_a_finished_multi_mission_run_writes_variables_before_it_zips(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cfg = FitConfig(mission=['tess', 'jwst'], jwst_instruments=['NIRISS'], nprocs=4)
    cfg.resolve()
    run = MultiRetrieval('WASP-39 b', cfg)
    Path(run.exo_folder).mkdir(parents=True)
    seen = {}
    from firefly import retrieval
    monkeypatch.setattr(run, 'density_plots', lambda owners: None)
    monkeypatch.setattr(run, 'collect_folded_plots', lambda n: None)
    monkeypatch.setattr(retrieval, 'zip_target', lambda name, planet: seen.update(
        text=Path(run.exo_folder, 'variables.txt').read_text()))
    run.post_process(['TESS', 'JWST NIRISS'], [], 2)
    v = parse(seen['text'])
    assert v['mission'] == "['tess', 'jwst']" and v['jwst_instruments'] == "['NIRISS']" and v['nprocs'] == '4'
    assert v['ldtk_uncertainty_multiplier'] == '10.0'                       # as resolved, not as passed


def test_a_tess_only_run_records_every_setting_too(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run = TessRetrieval('WASP-43 b', FitConfig(nprocs=2))
    Path(run.exo_folder).mkdir(parents=True)
    run.write_variables()
    v = parse(Path(run.exo_folder, 'variables.txt').read_text())
    assert v['nprocs'] == '2' and v['mission'] == 'tess' and v['archive'] == 'nasa'


def test_one_visit_or_instrument_given_as_a_string_is_one_item_not_its_letters():
    cfg = FitConfig(mission=['hst', 'jwst'], hst_visits='iccz30', jwst_instruments='NIRISS')
    cfg.resolve()
    assert cfg.hst_visits == ['iccz30'] and cfg.jwst_instruments == ['NIRISS']
    cfg = FitConfig(mission='hst', hst_visits=['iccz30', 'iccz31'])
    cfg.resolve()
    assert cfg.hst_visits == ['iccz30', 'iccz31']


@pytest.mark.parametrize('level', [logging.NOTSET, logging.ERROR])
def test_hiding_dace_noise_puts_the_users_logging_level_back(level):
    """quiet_dace used to switch logging on for everything afterwards, whatever the user had set."""
    from firefly.missions.cheops import quiet_dace
    logging.disable(level)
    try:
        with quiet_dace():
            assert logging.root.manager.disable == logging.WARNING
        assert logging.root.manager.disable == level
    finally:
        logging.disable(logging.NOTSET)
