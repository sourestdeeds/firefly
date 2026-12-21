"""ADR 0048: the estimate of what is left of a batch, the time left of a stage, the place in the fit, and what the bar of a single process says."""
import io
import json
import math
import os

import pytest

import firefly.console as look
from firefly.console.messages import batches_text, sampler_text
from firefly.console.sampling import FIRST_SHOWN, HEARTBEAT, POINTS, Place, Trajectory, time_left

FIXTURE = os.path.join(os.path.dirname(__file__), 'fixtures', 'sampler_trajectories.json')


def test_on_real_batches_the_estimate_is_within_a_quarter_from_where_it_is_first_shown():
    """Criterion 1, on the sampler of a real TransitFit fit (tests/fixtures/README.md)."""
    for batch in json.load(open(FIXTURE)):
        t, end, first, checked = Trajectory(), batch['iterations'], None, 0
        for n, dlogz, theirs in batch['points']:
            t.next = 0                                    # the fixture is thinned already: read every point
            t.add(n, f'logz: -1.0 | dlogz: {dlogz} > {batch["goal"]}', theirs)
            total = t.total()
            if total:
                first = first or n / end
                assert 0.75 <= total / end <= 1.25, (n / end, total / end)
                checked += 1
        assert checked >= 15 and first < 0.6, first


def test_too_early_flat_or_unreadable_gives_no_estimate_and_the_points_kept_are_bounded():
    t = Trajectory()
    assert t.total() is None
    for n in range(0, 2000, 20):
        t.add(n, 'dlogz: 50.0 > 0.8')
    assert t.total() is None                               # not falling
    t = Trajectory()
    for n in range(0, 1000, 20):
        t.add(n, f'dlogz: {1000 * math.exp(-n / 5000):.3f} > 0.5')          # 38,000 iterations to go
    assert t.total() is None and 1000 < FIRST_SHOWN * 38000
    t.add(5000, 'dlogz:    inf >  0.500')
    t.add(6000, 'no such thing')
    assert t.points[-1][0] == 980
    t = Trajectory()
    for n in range(200000):
        t.add(n, f'dlogz: {1000 * math.exp(-n / 40000):.6f} > 0.5')
    assert len(t.points) <= POINTS
    assert t.total() == pytest.approx(40000 * math.log(2000), rel=0.01)


def test_the_samplers_own_estimate_is_averaged_in_by_its_recent_median():
    t = Trajectory()
    for n in range(20000):
        wild = 10 ** 9 if n % 100 == 0 else 20000              # one estimate in five of those read is absurd: the median leaves it out
        t.add(n, f'dlogz: {1000 * math.exp(-n / 4000):.6f} > 0.5', wild)
    line = 4000 * math.log(2000)
    assert t.total() == pytest.approx(math.sqrt(line * 20000), rel=0.01) and line > 30000


def running(fraction, seconds, now=1000.0):
    return {'n': int(1000 * fraction), 'total': 1000 if fraction else None, 'began': now - seconds}


def test_the_time_left_follows_the_batches_through_the_processes():
    left = lambda *a: time_left(*a, now=1000.0)
    assert left([running(0.5, 300), running(0.25, 300)], 0, [], 2) == pytest.approx(900)      # all running: the slowest
    assert left([running(0.5, 300)], 0, [], 4) == pytest.approx(300)
    # one process of two is free after 300 s, then takes one that lasts the mean of 600 s
    assert left([running(0.5, 300), running(0.5, 300)], 1, [], 2) == pytest.approx(900)
    assert left([running(0.5, 300), running(0.5, 300)], 2, [], 2) == pytest.approx(900)
    assert left([running(0.5, 300), running(0.5, 300)], 3, [], 2) == pytest.approx(1500)
    # a sampler that cannot say yet takes the mean of those finished; nothing at all to go on is None
    assert left([running(0, 100)], 0, [400.0], 1) == pytest.approx(300)
    assert left([running(0, 100)], 3, [], 2) is None
    assert left([running(0, 900)], 0, [400.0], 1) == 0


def test_the_words_for_the_batches():
    say = lambda *a: ' · '.join(batches_text(*a))
    assert say(2, 5, [0.41, 0.6, 0.83], 2631, 310) == 'Sampling batches: 2 of 5 done, 3 at 41-83% · 43:51 elapsed · about 5:10 left'
    assert say(0, 0, [], 5, None) == 'Sampling batches: 0 done · 0:05 elapsed'
    assert say(0, 5, [None, None], 5, None) == 'Sampling batches: 0 of 5 done, 2 running · 0:05 elapsed'
    assert say(0, 5, [None] * 5, 700, None, 12300) == 'Sampling batches: 0 of 5 done, 5 running (12,300 it) · 11:40 elapsed'
    assert say(0, 5, [None, 0.3], 5, None) == 'Sampling batches: 0 of 5 done, 2 running (to 30%) · 0:05 elapsed'
    assert say(4, 5, [0.5], 5, 5) == 'Sampling batches: 4 of 5 done, 1 at 50% · 0:05 elapsed · about 0:05 left'


def test_the_place_follows_transitfits_own_lines():
    p = Place()
    assert p.short() == '' and p.finished(5) == (0, 0)
    for line, short in (('Filter 1 of 1', ''), ('Running batch 1 of 3', 'Batch 1/3'), ('Filter 1 of 2', 'Filter 1/2'), ('Running batch 2 of 5', 'Filter 1/2 batch 2/5'),
                        ('Filter 2 of 2', 'Filter 2/2'), ('Running folded retrievals...', 'Folded fit'), ('Running batch 1 of 1', 'Folded fit'),
                        ('Running batch 2 of 3', 'Folded fit batch 2/3'), ('Not a batch 1 of 2', 'Folded fit batch 2/3')):
        p.line(line)
        assert p.short() == short, line
    p.line('Filter 1 of 1')
    p.line('Running batch 1 of 3')
    assert p.finished(100) == (2, 200)
    p.line('Running batch 2 of 3')
    assert p.finished(200) == (1, 150)
    p.line('Filter 1 of 2')
    assert p.durations == []                               # another filter's batches may be another size


def test_the_status_line_with_a_place_fits_80_columns():
    text = sampler_text(123400, 187000, 5400, 'logz: 1.0 | dlogz: 1250.123 >  0.809', 'Filter 1/2 batch 12/15')
    assert text == 'Filter 1/2 batch 12/15 66% · 123,400 it · 1:30:00 · 46:23 left · dlogz 1.25e+03 → 0.81'
    assert len(sampler_text(12300, 28600, 319, 'dlogz: 12.0 > 0.809', 'Batch 2/5')) + 6 <= 80


@pytest.fixture
def one_process(monkeypatch, tmp_path):
    """A sampler's bar in the process that runs TransitFit, writing to a log."""
    monkeypatch.setattr(look, '_terminals', [io.StringIO()])
    monkeypatch.setattr(look, '_main', [os.getpid()])
    monkeypatch.setattr(look, 'pinned', look.PinnedStatus())
    place = Place()
    monkeypatch.setattr(look, '_places', [place])
    return place


def test_a_log_hears_from_a_long_batch_and_is_told_what_is_left_after_it(one_process, capsys):
    one_process.line('Filter 1 of 1')
    one_process.line('Running batch 1 of 3')
    bar = look.FireflyBar()
    for _ in range(4000):
        bar.set_postfix_str(f'logz: -5.5 | dlogz: {1000 * math.exp(-bar.n / 1000):.3f} > 0.5', refresh=False)
        bar.update(1)
    assert capsys.readouterr().out == ''                   # not a line more than before for a short one
    bar.spoke -= HEARTBEAT
    bar.started -= 600
    bar.update(1)
    bar.update(1)
    assert capsys.readouterr().out == 'Batch 1/3 53%, 4,001 it, 10:00, 9:00 left, dlogz 18.3 → 0.5.\n'
    bar.close()
    assert capsys.readouterr().out == 'Sampling done: 4,002 iterations in 10:00, logz -5.5. 2 batches left, about 20:00.\n'


def test_a_process_that_does_not_own_the_terminal_says_nothing_even_when_a_line_is_due(one_process, capsys, monkeypatch):
    monkeypatch.setattr(look, '_main', [os.getpid() + 1])
    bar = look.FireflyBar()
    bar.spoke -= 2 * HEARTBEAT
    bar.update(700)
    bar.close()
    assert capsys.readouterr().out == ''


def test_the_output_filter_keeps_the_place_and_the_fit_removes_it(tmp_path):
    import sys
    with look.transitfit_output(str(tmp_path / 'p.txt')):
        print('Filter 2 of 3')
        print('Running batch 4 of 9')
        assert look._places[-1].short() == 'Filter 2/3 batch 4/9' and isinstance(sys.stdout, look.TransitFitOutput)
    assert look._places == []
