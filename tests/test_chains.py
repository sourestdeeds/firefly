'''ADR 0097: the chains give the posterior of the original problem, know when they have not, and are used only if asked for.'''
import os
import pickle
import types

import numpy as np
import pytest
from scipy.special import logsumexp

from firefly import chains

WIDTHS = np.array([0.01, 0.02, 0.005, 0.03])
MIDDLE = np.array([0.3, 0.6, 0.45, 0.5])


def doubled(x):
    return 2 * np.asarray(x)


def one_peak(v):                    # of the physical values, which `doubled` makes
    return -0.5 * np.sum(((np.asarray(v) / 2 - MIDDLE) / WIDTHS) ** 2)


def valley(x):                      # curved, and much longer than it is wide, as a/R*, the inclination and the radius are
    a, b = (np.asarray(x)[:2] - 0.5) / 0.05
    return -0.5 * (a ** 2 + ((b - a ** 2 + 1) / 0.4) ** 2)


def same(x):
    return np.asarray(x)


def run(loglikelihood, transform, n, seed=3, **options):
    s = chains.ChainSampler(loglikelihood, transform, n, nlive=100, sample='rslice', slices=5, bound='multi', rstate=np.random.default_rng(seed), **options)
    s.run_nested(dlogz=0.5, print_progress=False)
    return s


def real(r):                        # the samples without the peak, which is there for TransitFit's best sample and has no weight
    return r.samples[np.exp(r.logwt) > 0.5]


def test_the_posterior_is_right_and_the_best_sample_is_the_peak(capsys):
    s = run(one_peak, doubled, 4)
    r = s.results
    x = real(r) / 2
    assert s.found is not None and 'nested' not in capsys.readouterr().out and len(r.samples) == len(x) + 1 <= chains.KEPT + 1
    assert np.allclose(np.median(x, axis=0), MIDDLE, atol=0.12 * WIDTHS) and np.allclose(x.std(axis=0), WIDTHS, rtol=0.1)
    assert np.allclose(r.logl, [one_peak(v) for v in r.samples])
    assert np.allclose(r.samples[np.argmax(r.logl)] / 2, MIDDLE, atol=0.05 * WIDTHS)
    from firefly.transitfit.output_handler import Results                       # as TransitFit reads it
    read = Results(types.SimpleNamespace(results=r))
    assert np.allclose(read.uncertainties / 2, WIDTHS, rtol=0.1) and np.allclose(read.best / 2, MIDDLE, atol=0.05 * WIDTHS)


def test_a_curved_valley_is_followed_to_its_ends():
    x = (real(run(valley, same, 2).results) - 0.5) / 0.05
    assert x[:, 0].mean() == pytest.approx(0, abs=0.12) and x[:, 0].std() == pytest.approx(1, rel=0.1)
    assert np.percentile(x[:, 1], 97.5) == pytest.approx(5.02 - 1, abs=0.8)                          # the square of a normal number, less 1


def test_it_says_when_the_chains_do_not_agree_and_samples_as_before(monkeypatch, capsys):
    def apart(v):                   # two peaks so far from each other that no chain crosses
        return logsumexp([-0.5 * np.sum(((np.asarray(v) - c) / 0.01) ** 2) for c in (0.2, 0.8)])
    monkeypatch.setattr(chains, 'ROUNDS', 2)
    monkeypatch.setattr(chains, 'WARM', (20, 20))
    monkeypatch.setattr(chains, 'starts', lambda *a, **k: [np.full(3, c) for c in (0.2, 0.8, 0.2, 0.8)])
    s = run(apart, same, 3)
    assert 'did not agree' in capsys.readouterr().out and s.found is None
    w = np.exp(s.results.logwt - s.results.logwt.max())
    assert 0.2 < w[s.results.samples[:, 0] > 0.5].sum() / w.sum() < 0.8                             # nested sampling has both


def test_without_a_transit_to_be_found_nested_sampling_runs(capsys):
    s = run(lambda v: -5e6 - float(np.sum((np.asarray(v) - 0.5) ** 2)), same, 2)
    assert 'nested sampling is used' in capsys.readouterr().out and s.found is None and s.results.samples.shape[1] == 2


def test_r_hat_and_the_count_of_independent_samples():
    rng = np.random.default_rng(0)
    free = [rng.standard_normal((4000, 2)) for _ in range(4)]
    assert chains.r_hat(free) < 1.005 and chains.independent(free) == pytest.approx(16000, rel=0.15)
    assert chains.r_hat([free[0], free[1] + 1]) > 1.1
    slow = []                       # each sample remembers 0.9 of the one before: 19 of them are worth one
    for _ in range(4):
        x = np.zeros((20000, 1))
        for i in range(1, len(x)):
            x[i] = 0.9 * x[i - 1] + rng.standard_normal()
        slow.append(x)
    assert chains.independent(slow) == pytest.approx(80000 / 19, rel=0.2)


def test_a_pool_gives_the_same_answer_as_one_process():
    class Pool:                     # what is sent to a worker has to survive pickling
        def map(self, f, jobs):
            return [f(pickle.loads(pickle.dumps(j))) for j in jobs]
    a, b = run(one_peak, doubled, 4).results, run(one_peak, doubled, 4, pool=Pool(), queue_size=4).results
    assert np.array_equal(a.samples, b.samples)


def test_they_are_in_place_only_for_a_run_that_asks(monkeypatch):
    from firefly.config import FitConfig
    from firefly.transitfit import retriever
    monkeypatch.delenv(chains.ENV, raising=False)
    nested = retriever.NestedSampler
    with chains.chained(False):
        assert retriever.NestedSampler is nested and chains.ENV not in os.environ
    with chains.chained(True):
        assert retriever.NestedSampler is chains.ChainSampler
        worker = types.SimpleNamespace(NestedSampler=nested)
        chains.install(worker)                                    # what a worker process does when it starts
        assert worker.NestedSampler is chains.ChainSampler
    assert retriever.NestedSampler is nested and chains.ENV not in os.environ and FitConfig().sampler == 'nested'
    with pytest.raises(ValueError, match="'nested' or 'chains'"):
        FitConfig(sampler='emcee').resolve()
