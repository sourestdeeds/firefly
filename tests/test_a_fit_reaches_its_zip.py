"""Once the sampling is done nothing may keep a fit from its zip: not a plot, not the summary table (0.47.1). The run folder is a cut-down real one of KELT-11 b."""
import shutil
import zipfile
from pathlib import Path

import pandas as pd
import pytest

from firefly import retrieval
from firefly.config import FitConfig
from firefly.retrieval import Retrieval

FOLDER = Path(__file__).parent / 'fixtures' / 'verdict' / 'transit' / 'KELT-11 b'


def finish(tmp_path, monkeypatch, **settings):
    '''The end of a finished fit: post_process on a real run folder. Returns the names in the zip and the rows of spear.csv (or None).'''
    monkeypatch.chdir(tmp_path)
    shutil.copytree(FOLDER, tmp_path / 'firefly_runs' / 'KELT-11 b')
    (tmp_path / 'firefly_runs' / 'data').mkdir()
    config = FitConfig(**settings)
    config.resolve()
    archive = Retrieval('KELT-11 b', config).post_process(['TESS'], [None], 2)
    names = zipfile.ZipFile(tmp_path / 'firefly_runs' / f'{archive}.zip').namelist()
    table = tmp_path / 'firefly_runs' / 'data' / 'spear.csv'
    return names, pd.read_csv(table) if table.exists() else None


def results_are_in(names):
    return any(n.endswith('output_parameters/Complete_results.csv') for n in names) and any(n.endswith('variables.txt') for n in names)


def test_a_density_plot_that_fails_costs_only_its_numbers(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(retrieval.output, 'density_scatter', lambda **k: 1 / 0)
    names, rows = finish(tmp_path, monkeypatch)
    assert results_are_in(names) and not (tmp_path / 'firefly_runs' / 'KELT-11 b').exists()
    assert len(rows) == 1 and rows.pl_name[0] == 'KELT-11 b' and rows.isna()['Unbinned Sigma'][0] and rows['Transit Depth'][0] == pytest.approx(0.046348 ** 2, rel=1e-3)
    assert 'Unable to make the density plot of KELT-11 b: ZeroDivisionError' in capsys.readouterr().out


def test_results_the_table_cannot_hold_cost_only_the_row(tmp_path, monkeypatch, capsys):
    """A linear limb-darkening law has no u1: reading it for the table fails after a good fit."""
    monkeypatch.setattr(retrieval.output, 'FitResults', lambda *a: (_ for _ in ()).throw(KeyError('u1')))
    names, rows = finish(tmp_path, monkeypatch)
    out = ' '.join(capsys.readouterr().out.split())
    assert results_are_in(names) and rows is None and "Unable to create the plots (KeyError: 'u1')" in out and 'Unable to add' not in out          # said once


def test_a_table_that_cannot_be_written_costs_only_the_row(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(retrieval.output, 'density_scatter', lambda **k: 1 / 0)
    monkeypatch.setattr(retrieval.output, 'append_summary', lambda *a: (_ for _ in ()).throw(PermissionError('spear.csv is open in a spreadsheet')))
    names, rows = finish(tmp_path, monkeypatch)
    assert results_are_in(names) and rows is None and 'Unable to add the fit to the summary table (PermissionError' in ' '.join(capsys.readouterr().out.split())


def test_a_keyboard_interrupt_is_not_swallowed(tmp_path, monkeypatch):
    monkeypatch.setattr(retrieval.output, 'density_scatter', lambda **k: (_ for _ in ()).throw(KeyboardInterrupt()))
    with pytest.raises(KeyboardInterrupt):
        finish(tmp_path, monkeypatch)


def test_other_missions_are_guarded_too(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(Retrieval, 'density_plots', lambda self, owners: 1 / 0)
    names, rows = finish(tmp_path, monkeypatch, mission='jwst')
    assert results_are_in(names) and rows is None and 'Unable to create the plots (ZeroDivisionError' in ' '.join(capsys.readouterr().out.split())
