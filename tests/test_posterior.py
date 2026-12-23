"""The middle of the posterior is what a run reports (ADR 0065)."""
import pickle

import numpy as np
import pandas as pd
import pytest
from transitfit.output_handler import Results

from firefly.analysis import posterior
from firefly.console.results_block import block, difference, value
from firefly.plotting.system import read_fit
from firefly.results import FitResults
from firefly.utils.geometry import impact_parameter

NAMES = [['a', None, None, None], ['inc', None, None, None], ['rp', None, 0, None], ['q0', None, 0, None]]


def valley(seed=0, n=200000, shift=0.):
    '''
    Weighted samples like nested ones of a shallow planet: drawn evenly over a wide prior, weighted by a posterior centred on a/R* 4.3 + `shift`, with the highest likelihood at
    the far end (a/R* 2.8), as TransitFit reported HD 3167 b. (samples, log weights, log likelihoods).
    '''
    rng = np.random.default_rng(seed)
    a, inc = rng.uniform(2, 7, n), rng.uniform(75, 90, n)
    k, q = rng.uniform(0.015, 0.021, n), rng.uniform(0, 1, n)
    logwt = -0.5 * (((a - 4.3 - shift) / 0.5) ** 2 + ((inc - 85) / 2) ** 2 + ((k - 0.0176) / 0.0004) ** 2)
    return np.column_stack([a, inc, k, q]), logwt, -np.abs(a - 2.8)


def leave(folder, *batches, names=NAMES, ecc=0., w=90.):
    '''What TransitFit leaves in `folder` for these batches of (samples, logwt, logl): its own Results objects, pickled, and the tables Firefly reads. Returns the folder as text.'''
    (folder / 'quicksaves').mkdir(parents=True)
    for i, (samples, logwt, logl) in enumerate(batches):
        r = Results.__new__(Results)
        r.samples, r.logwt, r.logl, r.fitting_params = samples, logwt, logl, [list(p) for p in names]
        r.best = samples[np.argmax(logl)]
        with open(folder / 'quicksaves' / f'all_filters_batch_{i}_results.pkl', 'wb') as f:
            pickle.dump(r, f)
    a, inc, k, q = r.best[:4]
    rows = [('P', '-', 0.96, '-'), ('t0', '-', 2459000., 0.001), ('a/r*', '-', a, 0.5), ('a/AU', '-', a / 250, 0.002), ('rp/r*', 0, k, 0.0007), ('inc', '-', inc, 4.), ('ecc', '-', ecc, '-'),
            ('w', '-', w, '-'), ('q0', 0, q, 0.1), ('q1', 0, 0.3, 0.1), ('u0', 0, 0.4, 0.1), ('u1', 0, 0.2, 0.1)]
    table = pd.DataFrame([dict(Parameter=p, Telescope='-', Filter=f, Epoch='-', Best=b, Error=e) for p, f, b, e in rows])
    for name in ('Complete_results.csv', 'summary_output.csv'):
        table.to_csv(folder / name, index=False)
    return str(folder)


def test_the_median_is_weighted_and_not_where_the_likelihood_is_highest(tmp_path):
    folder = leave(tmp_path / 'o', valley())
    posterior.write_posterior(folder)
    table = pd.read_csv(f'{folder}/posterior.csv').set_index('Parameter')
    assert list(table.columns) == ['Filter', 'Median', 'Lower_error', 'Upper_error', 'Best', 'Below'] and list(table.index) == ['a/r*', 'inc', 'rp/r*', 'b']
    a = table.loc['a/r*']
    assert a.Median == pytest.approx(4.3, abs=0.03) and a.Lower_error == pytest.approx(0.497, abs=0.03) and a.Upper_error == pytest.approx(0.497, abs=0.03)
    assert a.Best == pytest.approx(2.8, abs=0.01) and a.Below == pytest.approx(0.0013, abs=0.001)
    assert table.loc['rp/r*', 'Median'] == pytest.approx(0.0176, abs=3e-5) and table.loc['rp/r*', 'Filter'] == '0' and a.Filter == '-'
    assert abs(np.median(valley()[0][:, 0]) - 4.3) > 0.1                    # what the samples say without their weights


def test_the_sides_of_the_error_are_the_16th_and_84th_percentiles():
    rng = np.random.default_rng(1)
    x = rng.exponential(size=200000)
    low, mid, high = posterior.quantiles(x, np.ones(len(x)))
    assert [low, mid, high] == pytest.approx([-np.log(0.84), np.log(2), -np.log(0.16)], abs=0.01)
    found = posterior.summarise_batch([('inc', None)], x[:, None], np.full(len(x), 1 / len(x)), np.array([0.]))['inc', None]
    assert found['lower'] == pytest.approx(mid - low) and found['upper'] == pytest.approx(high - mid) and found['upper'] > 2 * found['lower']


def test_b_is_the_median_over_the_samples_and_has_the_orbit_in_it():
    samples, logwt, _ = valley()
    weights = np.exp(logwt) / np.exp(logwt).sum()
    names = [(p[0], p[2]) for p in NAMES]
    found = posterior.summarise_batch(names, samples, weights, samples[0], orbit=(0.3, 40.))['b', None]
    each = np.array([impact_parameter(a, i, 0.3, 40.) for a, i in samples[:, :2]])
    assert found['median'] == pytest.approx(posterior.quantiles(each, weights)[1]) and found['best'] == pytest.approx(each[0])
    free = posterior.summarise_batch(names[:3] + [('ecc', None)], samples, weights, samples[0])['b', None]          # e fitted: each sample's own
    assert free['best'] == pytest.approx(impact_parameter(samples[0, 0], samples[0, 1], samples[0, 3], 90.))


def test_batches_are_averaged_as_transitfit_does_and_not_pooled(tmp_path):
    folder = leave(tmp_path / 'o', valley(1, shift=-0.5), valley(2, shift=0.5))
    posterior.write_posterior(folder)
    a = pd.read_csv(f'{folder}/posterior.csv').set_index('Parameter').loc['a/r*']
    assert a.Median == pytest.approx(4.3, abs=0.03) and a.Lower_error == pytest.approx(0.497 / 2 ** 0.5, abs=0.02) and np.isnan(a.Below)          # pooled it would be 0.7


def test_the_run_reports_the_middle(tmp_path):
    folder = leave(tmp_path / 'firefly' / 'X b' / 'output_parameters', valley())
    before = FitResults(f'{folder}/Complete_results.csv')
    posterior.write_posterior(folder)
    after, middle = FitResults(f'{folder}/Complete_results.csv'), posterior.read_posterior(folder)
    assert before.ar == pytest.approx(2.8, abs=0.01) and after.ar == middle['a/r*', '-'][0] and after.a == pytest.approx(after.ar / 250)
    assert after.rp == middle['rp/r*', '0'][0] and after.inc == middle['inc', '-'][0] and after.q0 == before.q0 and after.P == before.P
    assert after.asymmetric['a_rs_lower'] == -middle['a/r*', '-'][1] and after.asymmetric['a_rs_upper'] == middle['a/r*', '-'][2]
    info = read_fit('X b', 0, str(tmp_path / 'firefly'))
    assert (info.a, info.k, info.b) == (middle['a/r*', '-'][0], middle['rp/r*', '0'][0], middle['b', '-'][0])


def test_the_results_block_shows_the_median_its_two_errors_and_says_so(tmp_path):
    folder = leave(tmp_path / 'o', valley())
    middle = {('a/r*', '-'): (4.32, 0.52, 0.38), ('b', '-'): (0.36, 0.2, 0.25), ('inc', '-'): (85.2, 2., 2.), ('rp/r*', '0'): (0.0176, 0.0004, 0.0004)}
    rows = [''.join(t for t, _ in parts) for parts in block(f'{folder}/summary_output.csv', {'a/R*': (4.48, None)}, posterior=middle)]
    shown = {r[:16].strip(): r[16:] for r in rows}
    assert shown['a/R*'].startswith('4.32 +0.38 −0.52') and '+' not in shown['Rp/R*'] and shown['b'].startswith('0.36 +0.25 −0.20') and shown['inclination'].startswith('85.2 ± 2.0 °')
    assert any('median of the posterior' in r for r in rows) and '−0.4 σ' in shown['a/R*']                # 0.16 below, and the upper error is 0.38
    without = [''.join(t for t, _ in parts) for parts in block(f'{folder}/summary_output.csv', {})]
    assert not any('median' in r for r in without) and any(r.startswith('a/R*') and '2.8' in r for r in without)


def test_long_numbers_do_not_run_into_the_next_column(tmp_path):
    """HAT-P-2 b: 0.068628 +0.000089 -0.000092 is as wide as its column."""
    folder = leave(tmp_path / 'o', valley(n=2000))
    middle = {('rp/r*', '0'): (0.06862773831484636, 9.215923763607192e-05, 8.881151248456287e-05)}
    row = [''.join(t for t, _ in parts) for parts in block(f'{folder}/summary_output.csv', {'Rp/R*': (0.070307, None)}, posterior=middle)][1]
    assert '+0.000089 −0.000092  0.070307' in row


def test_the_side_towards_the_archive_counts():
    assert difference(5., (0.5, 1.), 4., None)[0] == pytest.approx(2.) and difference(5., (0.5, 1.), 6., None)[0] == pytest.approx(-1.)
    assert value(1.5, (0.1, 0.1)) == '1.50 ± 0.10' and value(1.5, (0.1, 0.2)) == '1.50 +0.20 −0.10'


def test_without_samples_the_run_goes_on_and_says_what_it_reports(tmp_path, capsys):
    from firefly.retrieval import MultiRetrieval
    run = MultiRetrieval.__new__(MultiRetrieval)
    run.exo_folder = str(tmp_path)
    (tmp_path / 'output_parameters').mkdir()
    type(run).results_folder.fget if isinstance(getattr(type(run), 'results_folder', None), property) else setattr(run, 'results_folder', str(tmp_path / 'output_parameters'))
    run.summarise_posterior()
    said = ' '.join(capsys.readouterr().out.split())
    assert 'The middle of the posterior could not be read (FileNotFoundError' in said and 'highest-likelihood sample' in said
    assert posterior.read_posterior(run.results_folder) == {}


def test_real_nested_samples_of_a_flat_valley_give_the_exact_posterior():
    '''dynesty itself, on a likelihood that is flat along a/R* and i (only a cos i and a prior on a are known): the answer is known from the prior.'''
    import dynesty
    from scipy.stats import norm
    sampler = dynesty.NestedSampler(lambda x: -0.5 * ((x[1] - 0.1 * x[0]) / 0.05) ** 2, lambda u: np.array([norm.ppf(u[0], 4.3, 0.5), 2 * u[1] - 0.5]), 2, nlive=300,
                                    rstate=np.random.default_rng(3))
    sampler.run_nested(print_progress=False)
    r = sampler.results
    weights = np.exp(r.logwt - r.logwt.max())
    low, mid, high = posterior.quantiles(r.samples[:, 0], weights)
    assert mid == pytest.approx(4.3, abs=0.08) and mid - low == pytest.approx(0.497, abs=0.08) and high - mid == pytest.approx(0.497, abs=0.08)


def test_a_fit_that_was_stopped_early_reports_no_false_error(tmp_path):
    samples, logwt, logl = valley(n=2000)
    logwt[7] = 60.                                                           # all the weight on one sample, as in a fit that maxiter ended
    folder = leave(tmp_path / 'o', (samples, logwt, logl))
    with pytest.raises(ValueError, match='stopped too early: 1 effective samples'):
        posterior.write_posterior(folder)
    assert posterior.read_posterior(folder) == {}


def test_a_run_makes_the_medians_before_it_shows_them(tmp_path, capsys):
    import inspect

    from firefly.retrieval import MultiRetrieval
    run = MultiRetrieval.__new__(MultiRetrieval)
    folder = leave(tmp_path / 'output_parameters', valley())
    if not isinstance(getattr(type(run), 'results_folder', None), property):
        run.results_folder = folder
    run.exo_folder = str(tmp_path)
    run.summarise_posterior()
    run.show_results(['TESS'])
    shown = capsys.readouterr().out
    assert '4.30 ±' in shown or '4.30 +' in shown
    assert 'median of the posterior' in ' '.join(shown.split())
    steps = inspect.getsource(MultiRetrieval.run)
    assert steps.index('self.fit(') < steps.index('self.summarise_posterior()') < steps.index('self.show_results(') < steps.index('self.post_process(')
