'''ADR 0096: guided sampling gives the posterior and the evidence of the original problem, whatever the guess.'''
import os
import pickle
import types

import numpy as np
import pytest
from scipy.special import logsumexp

from firefly import guided

WIDTHS = np.array([0.01, 0.02, 0.005, 0.03])
MIDDLE = np.array([0.3, 0.6, 0.45, 0.5])


def same(x):                        # a prior transform which is picklable
    return np.asarray(x)


def doubled(x):
    return 2 * np.asarray(x)


def one_peak(v):                    # of the physical values, which `doubled` makes
    return -0.5 * np.sum(((np.asarray(v) / 2 - MIDDLE) / WIDTHS) ** 2)


EVIDENCE = np.log(WIDTHS).sum() + 2 * np.log(2 * np.pi)            # of a Gaussian well inside a flat cube of four


def quantile(r, i, q=0.5):
    order = np.argsort(r.samples[:, i])
    w = np.exp(r.logwt - r.logwt.max())[order]
    return np.interp(q, (np.cumsum(w) - w / 2) / w.sum(), r.samples[order, i])


def run(loglikelihood, transform, n, **options):
    s = guided.GuidedSampler(loglikelihood, transform, n, nlive=300, sample='rslice', slices=10, bound='multi', rstate=np.random.default_rng(3), **options)
    s.run_nested(dlogz=0.1, print_progress=False)
    return s


def test_the_answer_is_that_of_the_original_problem():
    s = run(one_peak, doubled, 4)
    r = s.results
    assert abs(r.logz[-1] - EVIDENCE) < 0.4
    for i in range(4):
        assert abs(quantile(r, i) / 2 - MIDDLE[i]) < 0.2 * WIDTHS[i]
        assert (quantile(r, i, .84) - quantile(r, i, .16)) / 4 == pytest.approx(WIDTHS[i], rel=0.15)
    assert np.allclose(r.logl, [one_peak(v) for v in r.samples])                 # the original likelihoods, so that the best sample is TransitFit's


@pytest.mark.parametrize('shift, scale', [(3.0, 1.0), (0.0, 0.3), (0.0, 5.0)])
def test_a_poor_guess_costs_time_and_not_the_answer(monkeypatch, shift, scale):
    monkeypatch.setattr(guided, 'climb', lambda logl, x, rounds=60: (MIDDLE + shift * WIDTHS, np.diag((WIDTHS * scale) ** -2.), 0.0))
    r = run(one_peak, doubled, 4).results
    assert abs(r.logz[-1] - EVIDENCE) < 0.5
    assert all(abs(quantile(r, i) / 2 - MIDDLE[i]) < 0.3 * WIDTHS[i] for i in range(4))


def two_peaks(v):                   # the second 12 higher in log likelihood
    a = -0.5 * np.sum(((np.asarray(v) - 0.25) / 0.02) ** 2)
    b = -0.5 * np.sum(((np.asarray(v) - 0.75) / 0.02) ** 2) + 12
    return logsumexp([a, b])


def test_a_guess_on_the_lower_peak_is_seen_and_made_again(monkeypatch, capsys):
    real = guided.climb
    monkeypatch.setattr(guided, 'starts', lambda *a, **k: [np.full(3, 0.25)])
    r = run(two_peaks, same, 3).results
    out = capsys.readouterr().out
    assert 'on a lower peak' in out and 'ordinary sampler' not in out and real is guided.climb
    assert abs(quantile(r, 0) - 0.75) < 0.01
    assert abs(r.logz[-1] - (12 + 3 * np.log(0.02) + 1.5 * np.log(2 * np.pi))) < 0.4


def test_two_peaks_of_equal_height_are_both_kept(monkeypatch):
    monkeypatch.setattr(guided, 'starts', lambda *a, **k: [np.full(3, 0.25)])
    r = run(lambda v: two_peaks(v) if np.mean(v) < 0.5 else two_peaks(v) - 12, same, 3).results
    w = np.exp(r.logwt - r.logwt.max())
    assert 0.3 < w[r.samples[:, 0] > 0.5].sum() / w.sum() < 0.7


def test_without_a_transit_to_be_found_the_ordinary_sampler_runs(capsys):
    s = run(lambda v: -5e6 - float(np.sum((np.asarray(v) - 0.5) ** 2)), same, 2)
    assert 'the ordinary sampler is used' in capsys.readouterr().out and s.guide is None and s.results.samples.shape[1] == 2


def test_parameters_that_the_data_do_not_hold_stay_flat():
    precision = np.diag([1e4, 1e-3, 2.5e3])
    g = guided.Guide(np.array([0.5, 0.0, 0.5]), precision)
    assert list(g.free) == [1] and g.x(np.array([.5, .123, .5, .1]))[1] == .123
    points = np.random.default_rng(0).random((200000, 3))                      # the density is one: it adds up to 1 over the cube
    assert np.mean([np.exp(g.logdensity(p)) for p in points[:60000]]) == pytest.approx(1, abs=0.1)


def test_what_the_workers_are_sent_can_be_pickled_and_is_small():
    g = guided.Guide(MIDDLE, np.diag(WIDTHS ** -2.))
    f = pickle.loads(pickle.dumps(guided.LogLikelihood(one_peak, doubled, g)))
    w = np.array([.4, .5, .6, .5, .2])
    v = guided.Transform(g)(w)
    assert f(v) == guided.LogLikelihood(one_peak, doubled, g)(v) and len(pickle.dumps(f)) < 5000


def test_it_is_in_place_only_for_a_run_that_asks(monkeypatch):
    from firefly.transitfit import retriever
    monkeypatch.delenv(guided.ENV, raising=False)
    real = retriever.NestedSampler
    with guided.guided(False):
        assert retriever.NestedSampler is real and guided.ENV not in os.environ
    with guided.guided(True):
        assert retriever.NestedSampler is guided.GuidedSampler
        worker = types.SimpleNamespace(NestedSampler=real)
        guided.install(worker)                                    # what a worker process does when it starts
        assert worker.NestedSampler is guided.GuidedSampler
    assert retriever.NestedSampler is real and guided.ENV not in os.environ
