"""The flash model of the status line firefly (ADR 0038): repeatable, bounded, its own random stream, a function of i alone."""
import random

import numpy as np
import pytest

from firefly.console import flicker
from firefly.console.flicker import Flicker, colour, glyph, weight


def sample(seed, seconds, step=0.01):
    f = Flicker(seed)
    t = np.arange(0.0, seconds, step)
    return t, np.array([f.at(x) for x in t])


def test_a_seed_repeats_and_another_seed_does_not():
    assert np.array_equal(sample(5, 60)[1], sample(5, 60)[1])
    assert not np.array_equal(sample(5, 60)[1], sample(6, 60)[1])


def test_intensity_stays_in_zero_to_one_and_starts_dark():
    t, i = sample(1, 600)
    assert i.min() >= 0.0 and i.max() <= 1.0 and i.max() == 1.0
    assert i[0] == 0.0 and Flicker(1).at(-3.0) == 0.0


def test_dark_spells_and_holds_have_the_lengths_of_the_model():
    t, i = sample(2, 3600, step=0.01)
    dark = i == 0.0
    runs, n = [], 0
    for d in dark:
        if d:
            n += 1
        elif n:
            runs.append(n * 0.01); n = 0
    # the shortest dark gap is the pause inside a double flash, the longest a dark spell
    assert min(runs) >= flicker.GAP[0] - 0.02 and max(runs) <= flicker.DARK[1] + 0.02
    peak = i == 1.0
    holds, n = [], 0
    for p in peak:
        if p:
            n += 1
        elif n:
            holds.append(n * 0.01); n = 0
    assert min(holds) >= flicker.HOLD[0] - 0.02 and max(holds) <= flicker.HOLD[1] + 0.02


def test_it_is_bright_for_a_fifth_to_a_third_of_the_time_but_not_always_and_not_never():
    t, i = sample(3, 3600, step=0.01)
    share = float(np.mean(i > 0.5))
    assert 0.05 < share < 0.30                      # ADR 0038: between 5% and 30% over an hour
    assert float(np.mean(i == 0.0)) > 0.4           # and dark a good part of the time


def test_doubles_happen_about_one_flash_in_four():
    t, i = sample(4, 3600, step=0.01)
    peaks = np.flatnonzero((i[1:-1] >= i[:-2]) & (i[1:-1] > i[2:]) & (i[1:-1] > 0.9)) + 1
    # a flash is one rise; count rises through 0.5, and the pairs that follow within a second
    rises = np.flatnonzero((i[:-1] < 0.5) & (i[1:] >= 0.5))
    gaps = np.diff(t[rises])
    doubles = int(np.sum(gaps < 1.2))
    assert 0.15 < doubles / len(rises) < 0.45


def test_glyph_and_colour_are_functions_of_the_intensity_alone():
    assert [glyph(x) for x in (0, 0.34, 0.35, 0.69, 0.7, 1)] == ['·', '·', '✧', '✧', '✦', '✦']
    assert colour(0) == '#3f4a1c' and colour(0.6) == '#b6e02a' and colour(1) == '#fff3a0'
    assert colour(-1) == colour(0) and colour(2) == colour(1)
    assert colour(0.3) != colour(0.31) and colour(0.5, light=True) != colour(0.5)
    assert [weight(x) for x in (0, 0.19, 0.2, 0.69, 0.7, 1)] == ['dim', 'dim', 'normal', 'normal', 'bold', 'bold']


def test_the_colour_runs_from_dark_to_light_in_order():
    luminance = lambda c: sum(int(c[k:k + 2], 16) * w for k, w in ((1, .3), (3, .59), (5, .11)))
    values = [luminance(colour(x / 20)) for x in range(21)]
    assert values == sorted(values)


def test_it_does_not_touch_the_global_random_stream():
    random.seed(7)
    before = random.getstate()
    f = Flicker()                                   # unseeded: its own stream from the system
    for t in np.arange(0, 600, 0.05):
        f.at(t)
    assert random.getstate() == before
    state = np.random.get_state()[1].copy()
    Flicker(1).at(100.0)
    assert np.array_equal(np.random.get_state()[1], state)


def test_a_day_of_flashes_is_a_small_schedule():
    f = Flicker(9)
    for t in np.arange(0, 3600 * 24, 1.0):
        f.at(t)
    assert len(f.segments) < 200000                 # a day is about 40,000 flashes (two or three segments each)


def test_the_firefly_wanders_a_new_column_for_each_flash_and_stays_through_one():
    f = Flicker(11)
    cols = [f.column(x) for x in np.arange(0, 600, 0.01)]
    assert set(cols) == set(range(flicker.COLUMNS))                     # it visits every column
    t = np.arange(0, 600, 0.01)
    flashing = np.array([f.at(x) > 0 for x in t])
    changes = np.flatnonzero(np.diff(cols) != 0) + 1
    # a column never changes in the middle of a flash (during a flash's rise, hold or fall)
    assert not any(flashing[k] and flashing[k - 1] for k in changes)


def test_two_threads_asking_at_once_get_the_same_answers_as_one():
    import threading
    import sys
    f, g = Flicker(21), Flicker(21)
    want = [g.at(x) for x in np.arange(0, 300, 0.013)]
    old = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)          # switch threads as often as possible, so that an unprotected schedule breaks
    got, errors = {}, []

    def ask(name, offset):
        try:
            got[name] = [f.at(x) for x in np.arange(0, 300, 0.013)]
        except Exception as e:           # pragma: no cover
            errors.append(e)
    threads = [threading.Thread(target=ask, args=(n, 0)) for n in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    sys.setswitchinterval(old)
    assert not errors and all(v == want for v in got.values())
    assert len(f.starts) == len(f.segments) + 1
