"""ADR 0075: the samples of the final fit are kept, and those and the corner plots of the batches with clean=False."""
import numpy as np
import pandas as pd
import pytest
from test_posterior import NAMES, leave, valley

from firefly.analysis import posterior
from firefly.config import FitConfig
from firefly.retrieval import MultiRetrieval

BATCH = [['a', None, None, None], ['inc', None, None, None], ['rp', None, 0, None], ['norm', 0, 0, 3]]


def finished(tmp_path, monkeypatch, folded=True, **settings):
    '''A TESS run whose fit is over: the final stage with two batches, two batches before it, and their corner plots and tables.'''
    monkeypatch.chdir(tmp_path)
    config = FitConfig(**settings)
    config.resolve()
    r = MultiRetrieval('X b', config)
    out = tmp_path / 'firefly' / 'X b'
    leave(out / 'output_parameters', valley(1, 20000), valley(2, 20000))
    if folded:
        leave(out / 'output_parameters' / 'filter_0_parameters', valley(3, 20000), valley(4, 20000), names=BATCH)
    for stage in ('folded', 'filter_0_plots/unfolded') if folded else ('unfolded',):
        (out / 'plots' / 'posteriors' / stage).mkdir(parents=True)
        for n in (0, 1):
            (out / 'plots' / 'posteriors' / stage / f'batch_{n}_samples.png').write_text('plot')
            (out / 'plots' / 'posteriors' / stage / f'batch_{n}_samples_results_with_asymmetric_errors.csv').write_text('Parameter\n')
    r.keep_posteriors()
    r.clear_quicksaves()
    return out, sorted(p.name for p in (out / 'output_parameters' / 'samples').glob('*')), sorted(str(p.relative_to(out / 'plots' / 'posteriors')) for p in out.rglob('*.png'))


FINAL, PLOTS = ['final_batch_0.csv.gz', 'final_batch_1.csv.gz'], ['folded/batch_0_samples.png', 'folded/batch_1_samples.png']


def test_by_default_the_final_fit_is_kept_and_the_plots_of_the_batches_are_not(tmp_path, monkeypatch, capsys):
    out, samples, plots = finished(tmp_path, monkeypatch)
    assert samples == FINAL and plots == PLOTS and len(list(out.rglob('*asymmetric_errors.csv'))) == 4            # the tables stay: the batch check reads them
    assert not list(out.rglob('*.pkl')) and capsys.readouterr().out == ''


def test_a_run_that_is_not_cleaned_keeps_every_batch(tmp_path, monkeypatch):
    out, samples, plots = finished(tmp_path, monkeypatch, clean=False)
    assert samples == ['filter_0_batch_0.csv.gz', 'filter_0_batch_1.csv.gz', *FINAL] and plots == ['filter_0_plots/unfolded/batch_0_samples.png', 'filter_0_plots/unfolded/batch_1_samples.png', *PLOTS]
    assert list(pd.read_csv(out / 'output_parameters' / 'samples' / 'filter_0_batch_1.csv.gz')) == ['weight', 'loglike', 'a', 'inc', 'rp_f0', 'norm_t0_f0_e3']
    assert len(list(out.rglob('*.pkl'))) == 4                # and what TransitFit left, as before


def test_a_fit_of_one_stage_keeps_its_plots(tmp_path, monkeypatch):
    _, samples, plots = finished(tmp_path, monkeypatch, folded=False)
    assert samples == FINAL and plots == ['unfolded/batch_0_samples.png', 'unfolded/batch_1_samples.png']


def test_the_file_gives_the_values_that_the_run_reports(tmp_path):
    folder = leave(tmp_path / 'o', valley(n=100000))
    posterior.write_posterior(folder)
    path, = posterior.save_samples(folder)
    told, d = posterior.read_posterior(folder), pd.read_csv(path)
    assert list(d) == ['weight', 'loglike', 'a', 'inc', 'rp_f0', 'q0_f0'] and d.weight.sum() == pytest.approx(1) and 1000 < len(d) < 100000
    for name, key in (('a', ('a/r*', '-')), ('inc', ('inc', '-')), ('rp_f0', ('rp/r*', '0'))):
        low, mid, high = posterior.quantiles(d[name], d.weight)
        assert [mid, mid - low, high - mid] == pytest.approx(told[key], abs=1e-3 * told[key][1])
    samples, logwt, logl = valley(n=100000)
    for row in (d.iloc[0], d.iloc[-1]):                     # each sample with its own likelihood, though others were left out
        at = np.flatnonzero(np.isclose(samples[:, 0], row.a, rtol=1e-9))[0]
        assert [row.inc, row.rp_f0, row.loglike] == pytest.approx([samples[at, 1], samples[at, 2], logl[at]], rel=1e-8) and len(NAMES) == 4


def test_a_failure_is_one_line_and_no_samples_are_none(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    r = MultiRetrieval('X b', FitConfig())
    r.keep_posteriors()                                     # a fit that left nothing
    assert capsys.readouterr().out == ''
    folder = tmp_path / 'firefly' / 'X b' / 'output_parameters' / 'quicksaves'
    folder.mkdir(parents=True)
    (folder / 'all_filters_batch_0_results.pkl').write_bytes(b'broken')
    r.keep_posteriors()
    assert ' '.join(capsys.readouterr().out.split()).startswith('Unable to save the posterior samples (UnpicklingError')


def test_a_run_keeps_them_before_it_clears_and_zips():
    import inspect

    from firefly.retrieval import Retrieval
    source = inspect.getsource(Retrieval.post_process)
    assert source.index('self.make_plots(') < source.index('self.keep_posteriors()') < source.index('self.clear_quicksaves()') < source.index('zip_target(')
