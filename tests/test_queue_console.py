"""What a queue shows while it runs (ADR 0069): a pinned line for itself and one for each open planet, in a real pseudo-terminal, and lines now and then in a log."""
import os
import re
import threading
import time
import types

import pytest

from firefly import Queue, planet_queue
from firefly import console as look
from firefly.console import telling

STAND_IN = '''
import json, os, pickle, sys, time, zipfile
planet, settings = pickle.load(open(sys.argv[2], 'rb'))
def tell(text):
    with open(os.environ['FIREFLY_STATUS'] + '.part', 'w') as f: f.write(text)
    os.replace(os.environ['FIREFLY_STATUS'] + '.part', os.environ['FIREFLY_STATUS'])
sys.path.insert(0, sys.argv[1])
import runpy; Slots = runpy.run_path(sys.argv[1] + '/firefly/utils/slots.py')['Slots']
with Slots.shared().take(2):
    for n in range(12): tell(f'Sampling batches: 1 of 3 done, 2 at {40 + n}% \\u00b7 4:0{n % 10} \\u00b7 about 2:10 left'); time.sleep(0.25)
path = os.path.abspath(planet + '.zip'); zipfile.ZipFile(path, 'w').close()
json.dump(dict(planet=planet, reasons=[], zip=path, verdict='no inconsistency found'), open(os.environ['FIREFLY_OUTCOME'], 'w'))
'''
DRIVER = f'''
import sys; sys.path.insert(0, {planet_queue.PACKAGE!r})
from firefly import Queue, planet_queue
planet_queue.START, planet_queue.SETTLED, planet_queue.LOOK, planet_queue.resolved = {STAND_IN!r}, 0.3, 0.05, str
Queue('queue', share=True, cores=6).add('HD 3167 b').add('WASP-43 b').add('GJ 436 b').add('TrES-2 b').run()
'''


def screens_of(raw):
    """What the terminal showed just before each redraw, as lists of lines: a redraw begins by erasing the line it is on."""
    import pyte
    screen = pyte.Screen(100, 30)
    stream, screens = pyte.ByteStream(screen), []
    for n, piece in enumerate(re.split(rb'(?=\r\x1b\[2K)', raw)):
        if n:
            screens.append(list(screen.display))
        stream.feed(piece)
    return screens


def test_each_open_planet_has_a_line_of_its_own_under_that_of_the_queue(tmp_path):
    pytest.importorskip('pyte')
    from test_console_acceptance import run_in_terminal
    raw, final, _, status = run_in_terminal(tmp_path, 'spawn', timeout=120, driver=DRIVER.replace('{', '{{').replace('}', '}}'))
    assert os.waitstatus_to_exitcode(status) == 0, final
    screens = screens_of(raw)
    whole = [s for s in screens if sum('Sampling batches: 1 of 3' in line for line in s) == 3]
    assert whole, 'never three planets on the screen at once'
    lines = [line.strip() for line in whole[len(whole) // 2] if line.strip()]
    at = next(n for n, line in enumerate(lines) if 'Queue: ' in line and 'cores' in line)
    assert re.search(r'Queue: [01] of 4 done · [01] waiting · 6 of 6 cores · 0:\d\d', lines[at])
    assert len(lines) == at + 4                                                                                 # nothing below the three planets
    assert len({re.search(r'(HD 3167 b|WASP-43 b|GJ 436 b|TrES-2 b): +Sampling', line)[1] for line in lines[at + 1:]}) == 3
    text = final
    assert 'Sampling batches' not in text and 'Queue: ' not in text                                                 # the pinned lines are gone at the end
    assert 'could not be read from its zip (FileNotFoundError: it has no posterior.csv)' in text
    assert text.count('done in 0 min: no inconsistency found') == 4 and '| TrES-2 b' in text


def queue(states, share=True):
    q = Queue('queue', share=share, cores=8)
    q.in_use = 5
    entries = [dict(state=s, asked=f'P{n}') for n, s in enumerate(states)]
    return q, entries


def test_the_queues_own_line():
    q, entries = queue(['done', 'failed', 'running', 'waiting', 'waiting'])
    assert q.lines(entries, [], time.monotonic() - 3725) == ['Queue: 1 of 5 done, 1 failed · 2 waiting · 5 of 8 cores · 1:02:05']
    q, entries = queue(['running'], share=False)
    assert q.lines(entries, [], time.monotonic()) == ['Queue: 0 of 1 done · 0 waiting · 0:00']


def test_a_planet_shows_what_its_run_told_last(tmp_path):
    r = planet_queue.Running(dict(asked='HD 3167 b'), '', None, '', '', str(tmp_path / 's'), '')
    assert r.text() == 'HD 3167 b: Starting'
    (tmp_path / 's').write_text('Folding\n')
    assert r.text() == 'HD 3167 b: Folding' and r.text(12) == 'HD 3167 b:   Folding'


def test_a_log_gets_the_lines_now_and_then(monkeypatch, tmp_path, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(planet_queue, 'resolved', str)
    monkeypatch.setattr(planet_queue, 'HEARTBEAT', 0.2)
    monkeypatch.setattr(planet_queue, 'LOOK', 0.05)
    monkeypatch.setattr(planet_queue, 'START', "import os, time; open(os.environ['FIREFLY_STATUS'], 'w').write('Sampling 40% \\u00b7 1:00'); time.sleep(1.5)")
    Queue('queue').add('A').run()
    out = capsys.readouterr().out
    assert 'Queue: 0 of 1 done, 0 waiting, 0:0' in out and 'A: Sampling 40%, 1:00.' in out and not [f for f in os.listdir('firefly/queue/queue') if f.endswith('.status')]


# --- the fit tells ----------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def status(monkeypatch, tmp_path):
    path = tmp_path / 'status'
    monkeypatch.setenv(telling.STATUS, str(path))
    monkeypatch.setattr(telling, '_last', [-100.])
    return lambda: telling.last_told(path)


def test_a_fit_tells_its_stage_what_it_waits_for_and_how_far_it_is(status, monkeypatch, tmp_path):
    look.stage('Fitting')
    assert status() == 'Fitting'
    with look.waiting('Reading the exoplanet archives'):
        assert status() == 'Reading the exoplanet archives'
    telling._last[0] = -100.
    monkeypatch.setattr(look, '_main', [os.getpid()])
    bar = look.FireflyBar(initial=0)
    bar.update(600)
    assert status().startswith('Sampling') and '600' in status()
    bar.update(1)                                                                                          # within a second: not written again
    assert '601' not in status()


def test_the_batches_of_a_fit_are_told_while_they_are_sampled(status, tmp_path):
    from firefly.console.workers import WorkerWatch
    watch = WorkerWatch(str(tmp_path / 'w'), types.SimpleNamespace(write=lambda s: None), types.SimpleNamespace(running=False, stack=[]), interval=0.05)
    watch.expect(3)
    watch.begin()
    began = time.time()
    while not status() and time.time() - began < 10:
        time.sleep(0.05)
    watch.end()
    assert status().startswith('Sampling batches: 0 done')


def test_without_a_queue_nothing_is_written_and_a_bad_place_is_no_error(monkeypatch, tmp_path):
    monkeypatch.delenv(telling.STATUS, raising=False)
    telling.tell('x', now=True)
    monkeypatch.setenv(telling.STATUS, '/nowhere/status')
    telling.tell('x', now=True)
    assert telling.last_told('/nowhere/status') == ''


def test_each_line_has_a_firefly_of_its_own_and_one_text_is_one_line():
    import io

    from rich.console import Console
    pinned = look.PinnedStatus()
    pinned.stack.append([lambda: ['one', 'two', 'three']])
    out = io.StringIO()
    Console(file=out, width=60).print(look._PinnedLine(pinned))
    assert [line.split()[-1] for line in out.getvalue().splitlines()] == ['one', 'two', 'three'] and len({id(pinned.fly(n)) for n in range(3)}) == 3 and pinned.fly(0) is pinned.flicker
    asked = []
    drawn = types.SimpleNamespace(hidden=False, began=0., text=pinned.text, fly=lambda n: asked.append(n) or pinned.fly(n))
    Console(file=io.StringIO(), width=60).print(look._PinnedLine(drawn))
    assert asked == [0, 1, 2]
    pinned.stack.append(['[only] this'])
    out = io.StringIO()
    Console(file=out, width=60).print(look._PinnedLine(pinned))
    assert out.getvalue().splitlines()[0].endswith('[only] this') and len(out.getvalue().splitlines()) == 1
    assert threading.active_count() < 50
