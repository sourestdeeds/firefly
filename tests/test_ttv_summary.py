"""
`summarise_ttv` end to end, with the real `oc_fold` on a synthetic transit-timing series (ADR 0029): the O-C step moved between modules without ever
being exercised by a finished TTV run, so this pins what it writes today: the two O-C figures under firefly_runs/plots/oc, one row in firefly_runs/data/spear_ttv.csv
and, when it cannot work, a traceback file instead of an exception. No network, no fit.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
import pytest

from firefly import retrieval
from firefly.config import FitConfig
from firefly.retrieval import Retrieval

P, T0, PLANET, N = 3.0, 2458000.0, 'TTV b', 40
AMPLITUDE_D, PERIOD_EPOCHS = 2e-3, 7          # an O-C of 2.9 minutes repeating every seven epochs


@pytest.fixture
def ttv_run(tmp_path, monkeypatch):
    """A TESS-only TTV run folder: per-epoch t0 rows with an injected sinusoid, the curves' own times, and a SPEARNET row for the planet."""
    monkeypatch.chdir(tmp_path)
    run = Retrieval(PLANET, FitConfig(fit_ttv=True))
    folder = Path(run.exo_folder)
    folder.mkdir(parents=True)
    epochs = np.arange(N)
    Path(run.results_folder).mkdir()
    pd.DataFrame({'Parameter': 't0', 'Telescope': 0, 'Filter': 0, 'Epoch': epochs,
                  'Best': T0 + AMPLITUDE_D * np.sin(2 * np.pi * epochs / PERIOD_EPOCHS), 'Error': 2e-4}
                 ).to_csv(run.results_folder + '/Complete_results.csv', index=False)
    for i in epochs:
        pd.DataFrame({'Time': [T0 + P * i]}).to_csv(folder / f'{i}.csv')
    pd.DataFrame({'Path': [str(folder / f'{i}.csv') for i in epochs], 'Epochs': epochs}).to_csv(run.data_paths, index=False)
    data = tmp_path / 'package_data'
    data.mkdir()
    pd.DataFrame({'pl_name': [PLANET], 'pl_tranmid': [T0], 'pl_tranmiderr1': [1e-4]}).to_csv(data / 'spear.csv', index=False)
    monkeypatch.setattr(retrieval.output, 'DATA_DIR', str(data))
    Path('firefly_runs/plots/oc').mkdir(parents=True)
    Path('firefly_runs/data').mkdir(exist_ok=True)
    results = type('Results', (), dict(P=P))()
    return run, results


def test_it_writes_both_figures_and_one_row_with_the_o_c_numbers(ttv_run):
    run, results = ttv_run
    run.summarise_ttv(results, {'Transits': N, 'Archive': 'SPEARNET'})
    assert not Path(run.exo_folder, 'ttv_traceback.txt').exists()
    assert Path(f'firefly_runs/plots/oc/{PLANET} long.jpg').stat().st_size > 1000
    assert Path(f'firefly_runs/plots/oc/{PLANET}.jpg').stat().st_size > 1000
    table = pd.read_csv('firefly_runs/data/spear_ttv.csv')
    assert len(table) == 1
    row = table.iloc[0]
    assert list(table.columns)[:8] == ['pl_name', 'red_chi2', 'sigma', 'mean_avg_err', 'fap', 'o-c_period', 'faplong', 'o-c_periodlong']
    assert row.pl_name == PLANET and row.Transits == N and row.Archive == 'SPEARNET'      # the caller's row follows the O-C columns
    assert row.red_chi2 > 5 and row.sigma > 5                                              # 2.9 minutes against 0.3 minute errors is a signal
    assert row.fap < 1e-3 and row.faplong < 1e-3
    assert row['o-c_period'] == pytest.approx(PERIOD_EPOCHS * P, rel=0.1)               # seven epochs of 3 days; the periods are in days


def test_a_planet_missing_from_the_spearnet_table_is_written_to_a_file_not_raised(ttv_run):
    run, results = ttv_run
    pd.DataFrame({'pl_name': ['Other b'], 'pl_tranmid': [T0], 'pl_tranmiderr1': [1e-4]}).to_csv(Path(retrieval.output.DATA_DIR) / 'spear.csv', index=False)
    run.summarise_ttv(results, {})
    assert 'KeyError' in Path(run.exo_folder, 'ttv_traceback.txt').read_text() or 'TTV b' in Path(run.exo_folder, 'ttv_traceback.txt').read_text()
    assert not Path('firefly_runs/data/spear_ttv.csv').exists()


def test_a_second_run_of_the_same_planet_adds_a_row_and_replaces_nothing(ttv_run):
    run, results = ttv_run
    run.summarise_ttv(results, {'Transits': N})
    run.summarise_ttv(results, {'Transits': N + 1})
    table = pd.read_csv('firefly_runs/data/spear_ttv.csv')
    assert list(table.Transits) == [N, N + 1]
