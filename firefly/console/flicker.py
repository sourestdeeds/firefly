"""
The firefly of the status line: when it is dark, when it flashes and how bright (ADR 0038).

A flash is an intensity i in [0, 1] that rises over RISE seconds, holds, and falls over FALL seconds; between flashes it is
dark for a random time, and one flash in DOUBLE_ODDS is followed, after a short gap, by a second. The glyph, the colour and
the weight of the text beside it are all functions of i alone. This is a design, not a model of any real firefly.

The generator has a random stream of its own (`random.Random`), so that drawing it never moves Python's global stream,
which TransitFit's batch trimming uses while the status line is being refreshed by another thread.
"""
import bisect
import os
import random
import threading

RISE = 0.1                  # seconds from dark to peak
HOLD = (0.1, 0.4)           # seconds at the peak (uniform)
FALL = 0.3                  # seconds from peak to dark
DARK = (0.4, 2.4)           # seconds between flashes (uniform)
GAP = (0.15, 0.3)           # seconds between the two flashes of a double
DOUBLE_ODDS = 0.25          # the share of flashes that are followed by a second one

# the colour of a flash by intensity: olive, chartreuse, pale gold (a light terminal gets amber and brown)
RAMP = ((0.0, (0x3f, 0x4a, 0x1c)), (0.6, (0xb6, 0xe0, 0x2a)), (1.0, (0xff, 0xf3, 0xa0)))
RAMP_LIGHT = ((0.0, (0x8a, 0x7a, 0x40)), (0.6, (0xc9, 0x8a, 0x00)), (1.0, (0x8a, 0x4a, 0x00)))

# with FIREFLY_COLOURS=warm, the colours which the firefly and the status line go round (ADR 0095): white, yellow, orange, red (darker for a light terminal)
WARM = ((0xff, 0xff, 0xff), (0xff, 0xd7, 0x3a), (0xff, 0x8c, 0x1a), (0xf0, 0x38, 0x2c))
WARM_LIGHT = ((0x4a, 0x4a, 0x4a), (0x8a, 0x6d, 0x00), (0xb3, 0x52, 0x00), (0xa8, 0x14, 0x0e))
CYCLE = 8.0                 # seconds for the colours to go round once
SPREAD = 48                 # characters over which the status line holds one whole round
COLUMNS = 5                 # the firefly wanders over this many columns, a new one for each flash
GLYPHS = ((0.7, '✦'), (0.35, '✧'), (0.0, '·'))      # a star, a small star, a dot


def glyph(i):
    '''The character for intensity `i`: a star from 0.7, a small star from 0.35, a dot below.'''
    return next(g for floor, g in GLYPHS if i >= floor)


def colour(i, light=False):
    '''The colour of a flash at intensity `i` as '#rrggbb', interpolated along the ramp (clamped to [0, 1]).'''
    stops = RAMP_LIGHT if light else RAMP
    i = min(max(i, 0.0), 1.0)
    for (a, ca), (b, cb) in zip(stops, stops[1:]):
        if i <= b:
            t = (i - a) / (b - a)
            return '#' + ''.join(f'{round(x + (y - x) * t):02x}' for x, y in zip(ca, cb))
    return '#' + ''.join(f'{x:02x}' for x in stops[-1][1])


def warm_wanted():
    '''True if FIREFLY_COLOURS=warm asks for the status line to go round the warm colours (ADR 0095).'''
    return os.environ.get('FIREFLY_COLOURS', '').strip().lower() == 'warm'


def warm(phase, light=False):
    '''The palette at `phase` (any number; 1 is a whole round) as (r, g, b), blended between neighbouring colours.'''
    stops = WARM_LIGHT if light else WARM
    at = (phase % 1.0) * len(stops)
    k = int(at) % len(stops)
    t = at - int(at)
    return tuple(round(x + (y - x) * t) for x, y in zip(stops[k], stops[(k + 1) % len(stops)]))


def shade(column, seconds, light=False):
    '''The colour ('#rrggbb') of the character at `column` of the status line at `seconds`: the colours move to the right.'''
    return '#%02x%02x%02x' % warm(column / SPREAD - seconds / CYCLE, light)


def flash_colour(i, column, seconds, light=False):
    '''The colour of the firefly at intensity `i`: the line's colour at its place, faded towards the dark (or the light page) between flashes.'''
    rest = (0x4a, 0x3a, 0x2a) if not light else (0xc8, 0xbc, 0xa8)
    strength = 0.15 + 0.85 * min(max(i, 0.0), 1.0)
    return '#%02x%02x%02x' % tuple(round(a + (b - a) * strength) for a, b in zip(rest, warm(column / SPREAD - seconds / CYCLE, light)))


def weight(i):
    '''How the text beside the firefly is drawn: 'dim' in the dark, 'normal' in a flash, 'bold' at its peak.'''
    return 'bold' if i >= 0.7 else 'normal' if i >= 0.2 else 'dim'


class Flicker:
    '''
    The intensity of one firefly as a function of time in seconds: `Flicker(seed).at(t)`. Times may be asked for in
    any order; the schedule is made as far as it is needed and kept (about 40,000 flashes, a few hundred kilobytes, for a day).
    '''

    def __init__(self, seed=None):
        self.rng = random.Random(seed)
        self._lock = threading.RLock()       # the status line is drawn from two threads (the pulse and whoever prints)
        self.starts = [0.0]       # when each segment begins
        self.segments = []        # (duration, hold or None, column): hold is None for a dark spell
        self._extend()

    def _extend(self):
        '''Add a dark spell and a flash (and sometimes a second flash) to the schedule.'''
        r = self.rng
        column = r.randrange(COLUMNS)
        self._add(r.uniform(*DARK), None, column)
        for k in range(2 if r.random() < DOUBLE_ODDS else 1):
            if k:
                self._add(r.uniform(*GAP), None, column)      # the second flash of a double is in the same place
            hold = r.uniform(*HOLD)
            self._add(RISE + hold + FALL, hold, column)

    def _add(self, duration, hold, column):
        self.segments.append((duration, hold, column))
        self.starts.append(self.starts[-1] + duration)

    def _segment(self, t):
        '''The index of the segment that holds time `t` (made if needed).'''
        t = max(float(t), 0.0)
        with self._lock:
            while self.starts[-1] <= t:
                self._extend()
            return bisect.bisect_right(self.starts, t) - 1

    def column(self, t):
        '''Which of the COLUMNS columns the firefly is in at `t`: the same through a dark spell and the flash that ends it.'''
        with self._lock:
            return self.segments[self._segment(t)][2]

    def at(self, t):
        '''The intensity, in [0, 1], at `t` seconds after the start (0 before it).'''
        t = max(float(t), 0.0)
        with self._lock:
            k = self._segment(t)
            duration, hold, _ = self.segments[k]
            start = self.starts[k]
        if hold is None:
            return 0.0
        x = t - start
        if x < RISE:
            return x / RISE
        if x < RISE + hold:
            return 1.0
        return max(1.0 - (x - RISE - hold) / FALL, 0.0)
