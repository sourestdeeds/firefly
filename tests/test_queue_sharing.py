"""The planets of a queue share the cores (ADR 0069, step 2): the slots, TransitFit asking for one, and the queue that opens planets."""
import json
import os
import signal
import subprocess
import sys
import threading
import time
import types

import pytest

from firefly import Queue, planet_queue
from firefly.utils import slots as slots_module
from firefly.utils.slots import SHARED, Slots, locked, share_the_sampler

pytestmark = pytest.mark.skipif(slots_module.fcntl is None, reason='needs flock')
HOLDER = 'import sys, time; sys.path.insert(0, sys.argv[1])\nfrom firefly.utils.slots import Slots\ns = Slots(sys.argv[2], int(sys.argv[3]), "other")\nwith s.take(int(sys.argv[4])) as n:\n    print(n, flush=True); time.sleep(600)'


def holder(folder, cores, most):
    p = subprocess.Popen([sys.executable, '-c', HOLDER, planet_queue.PACKAGE, str(folder), str(cores), str(most)], stdout=subprocess.PIPE, text=True)
    return p, int(p.stdout.readline())


def test_slots_are_counted_and_given_back(tmp_path):
    s = Slots(tmp_path / 'c', 4, 'a')
    assert s.free() == 4 and not s.begun('a')
    with s.take(3) as n, s.take(8) as rest:
        assert (n, rest, s.free()) == (3, 1, 0)
    assert s.free() == 4 and s.begun('a') and not s.begun('b') and not s.asking()
    s.clear()
    assert not s.begun('a')


def test_a_killed_process_gives_its_slots_back(tmp_path):
    s = Slots(tmp_path / 'c', 3)
    p, n = holder(tmp_path / 'c', 3, 2)
    assert n == 2 and s.free() == 1
    p.kill()
    p.wait()
    assert s.free() == 3


def test_one_that_finds_no_slot_waits_is_seen_to_wait_and_gets_the_next(tmp_path):
    s = Slots(tmp_path / 'c', 1, 'a')
    p, _ = holder(tmp_path / 'c', 1, 1)
    got = []

    def wait():
        with s.take() as n:
            got.append(n)
    t = threading.Thread(target=wait)
    t.start()
    began = time.time()
    while not s.asking():
        assert time.time() - began < 30
        time.sleep(0.05)
    assert not got and not s.begun('a')
    p.kill()
    p.wait()
    t.join(10)
    assert got == [1] and not s.asking()


def test_one_that_died_while_it_waited_is_not_waited_for(tmp_path):
    s = Slots(tmp_path / 'c', 1)
    p = subprocess.Popen([sys.executable, '-c', ''])
    p.wait()
    open(s.path(f'ask_{p.pid}'), 'w').close()
    assert not s.asking() and not os.path.exists(s.path(f'ask_{p.pid}'))


def test_the_summary_table_keeps_every_row_when_planets_end_together(tmp_path):
    code = 'import sys; sys.path.insert(0, sys.argv[1])\nfrom firefly.results import append_summary\nfor n in range(8): append_summary(sys.argv[2], dict(pl_name=f"P{sys.argv[3]}", n=n))'
    runs = [subprocess.Popen([sys.executable, '-c', code, planet_queue.PACKAGE, str(tmp_path / 'spear.csv'), str(k)]) for k in range(5)]
    assert [p.wait() for p in runs] == [0] * 5
    import pandas as pd
    table = pd.read_csv(tmp_path / 'spear.csv')
    assert len(table) == 40 and (table.groupby('pl_name').n.apply(list) == [list(range(8))] * 5).all()


# --- TransitFit asks --------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def sampler(monkeypatch):
    """TransitFit's Retriever with a sampler that notes how many cores it was given and how many slots were free meanwhile."""
    from firefly.transitfit.retriever import Retriever
    seen = []
    monkeypatch.setattr(Retriever, '_run_dynesty', lambda self, *a, **k: seen.append((self.dynesty_procs, Slots.shared().free() if Slots.shared() else None)) or 'sampled')
    return Retriever, seen


def test_a_single_fit_is_not_touched(sampler, monkeypatch):
    monkeypatch.delenv(SHARED, raising=False)
    Retriever, _ = sampler
    before = Retriever._run_dynesty
    share_the_sampler()
    assert Retriever._run_dynesty is before


def test_a_batch_takes_one_core_and_the_last_stage_those_that_are_free(sampler, monkeypatch, tmp_path):
    Retriever, seen = sampler
    s = Slots(tmp_path / 'c', 4, 7)
    monkeypatch.setenv(SHARED, s.environment()[SHARED])
    share_the_sampler()
    share_the_sampler()                                                         # a forked worker calls it again: once is enough
    one, last = types.SimpleNamespace(dynesty_procs=1), types.SimpleNamespace(dynesty_procs=8)
    assert Retriever._run_dynesty(one) == 'sampled' and Retriever._run_dynesty(last) == 'sampled'
    with s.take(3):
        Retriever._run_dynesty(last)
    assert seen == [(1, 3), (4, 0), (1, 0)] and last.dynesty_procs == 8 and s.free() == 4 and s.begun(7)


@pytest.mark.slow
@pytest.mark.parametrize('method', ['spawn', 'fork'])
def test_a_real_retrieval_never_samples_more_batches_than_there_are_cores(tmp_path, method):
    """TransitFit itself, six curves in three batches or more with three workers, and two cores to share, one of which another process holds for a while."""
    from test_console_acceptance import DRIVER, write_inputs
    write_inputs(tmp_path)
    s = Slots(tmp_path / 'cores', 2, 'x')
    p, _ = holder(tmp_path / 'cores', 2, 1)
    driver = DRIVER.format(root=planet_queue.PACKAGE, method=method).replace('n_procs=2', 'n_procs=3')
    (tmp_path / 'driver.py').write_text(driver)
    run = subprocess.Popen([sys.executable, 'driver.py'], cwd=tmp_path, env={**os.environ, **s.environment()}, stdout=open(tmp_path / 'out.txt', 'w'), stderr=subprocess.STDOUT)
    most, asked, began = 0, False, time.time()                # a state file is written beside itself as .part and moved over: only whole ones are batches
    while run.poll() is None:
        assert time.time() - began < 400
        states = [f for f in os.listdir(tmp_path / 'worker_logs') if f.startswith('progress_') and f.endswith('.json')] if (tmp_path / 'worker_logs').exists() else []
        most, asked = max(most, len(states)), asked or s.asking()
        if len(states) and p.poll() is None and time.time() - began > 15:
            assert most == 1                                                      # the other slot is taken: one batch at a time
            p.kill()
        time.sleep(0.1)
    p.kill()
    assert run.returncode == 0, open(tmp_path / 'out.txt').read()[-2000:]
    assert most <= 2 and asked and s.begun('x') and s.free() == 2 and (tmp_path / 'out' / 'Complete_results.csv').exists()


# --- the queue opens planets ------------------------------------------------------------------------------------------------------------

STAND_IN = '''
import json, os, pickle, subprocess, sys, time, zipfile
import runpy                    # the module by itself: importing the package takes seconds
Slots = runpy.run_path(sys.argv[1] + '/firefly/utils/slots.py')['Slots']
planet, settings = pickle.load(open(sys.argv[2], 'rb'))
batches, seconds, prepare = [float(x) for x in planet.split()[1:4]]
def note(what):
    with open('events.txt', 'a') as f: f.write(json.dumps([time.time(), planet, what, settings.get('nprocs')]) + '\\n')
note('open'); time.sleep(prepare)
s = Slots.shared()
code = 'import runpy, sys, time\\nSlots = runpy.run_path(sys.argv[1] + "/firefly/utils/slots.py")["Slots"]\\nwith Slots.shared().take():\\n    time.sleep(float(sys.argv[2]))'
for p in [subprocess.Popen([sys.executable, '-c', code, sys.argv[1], str(seconds)]) for _ in range(int(batches))]: p.wait()
if 'dies' in planet: os.kill(os.getpid(), 9)
with s.take(8) as n: note(f'last {n}'); time.sleep(0.3)
note('end')
path = os.path.abspath(planet + '.zip')
with zipfile.ZipFile(path, 'w') as z: z.writestr('x/output_parameters/posterior.csv', 'Parameter,Filter,Median,Lower_error,Upper_error\\nb,-,0.3,0.1,0.1\\n')
json.dump(dict(planet=planet, reasons=[], zip=path, verdict='no inconsistency found'), open(os.environ['FIREFLY_OUTCOME'], 'w'))
'''


@pytest.fixture
def here(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(planet_queue, 'START', STAND_IN)
    monkeypatch.setattr(planet_queue, 'LOOK', 0.05)
    monkeypatch.setattr(planet_queue, 'SETTLED', 1.5)
    monkeypatch.setattr(planet_queue, 'resolved', lambda planet: planet.split()[0].lower())


def events():
    return [json.loads(line) for line in open('events.txt')]


def watched(q):
    """Run the queue while a thread counts the slots in use and the planets that are open."""
    most, stop = [0, 0], threading.Event()

    def look():
        s = Slots(os.path.join(q.folder, 'cores'), q.cores)
        while not stop.is_set():
            most[0] = max(most[0], q.cores - s.free())
            n = {p: w for _, p, w, _ in events()} if os.path.exists('events.txt') else {}
            most[1] = max(most[1], sum(w != 'end' for p, w in n.items() if 'dies' not in p))
            time.sleep(0.02)
    t = threading.Thread(target=look)
    t.start()
    try:
        return q.run(), most
    finally:
        stop.set()
        t.join()


@pytest.mark.slow
def test_planets_overlap_within_the_cores_and_no_more_than_three_are_open(here):
    q = Queue('queue', share=True, cores=4)
    for n in range(5):
        q.add(f'P{n} 1 6 0.1')
    began = time.time()
    table, (cores, planets) = watched(q)
    took = time.time() - began
    assert list(table.state) == ['done'] * 5 and cores <= 4 and 2 <= planets <= 3
    at = {(p, w.split()[0]): t for t, p, w, _ in events()}
    assert sum(at[p, 'end'] - at[p, 'open'] for p, w in at if w == 'end') > 1.3 * took         # the planets' own times add up to more than the queue took
    assert all(e[3] == 4 for e in events())                                           # each planet may use all the cores


def test_a_planet_opens_only_when_the_others_have_begun_to_sample(here):
    Queue('queue', share=True, cores=4).add('A 1 6 1.5').add('B 1 0.2 0').run()
    at = {(p[0], w.split()[0]): t for t, p, w, _ in events()}
    assert at['B', 'open'] - at['A', 'open'] > 1.5 + 1.4 and at['B', 'open'] < at['A', 'end']


def test_no_planet_opens_while_another_waits_for_a_core(here):
    Queue('queue', share=True, cores=2).add('A 4 3 0').add('B 1 0.2 0').run()
    at = {(p[0], w.split()[0]): t for t, p, w, _ in events()}
    assert at['B', 'open'] - at['A', 'open'] > 6                                           # four batches of 3 s on two cores: no core is left over before


def test_the_same_planet_is_never_open_twice_and_another_goes_first(here):
    Queue('queue', share=True, cores=4).add('Same 1 6 0').add('same 1 0.5 0').add('Other 1 0.2 0').run()
    order = [p.split()[0] for _, p, w, _ in events() if w == 'open']
    at = {(p.split()[0], w.split()[0]): t for t, p, w, _ in events()}
    assert order == ['Same', 'Other', 'same'] and at['same', 'open'] > at['Same', 'end']


def test_a_planet_that_is_killed_frees_its_cores_and_the_rest_finish(here):
    table = Queue('queue', share=True, cores=2).add('Bad 1 0.3 0 dies').add('Good 2 0.3 0').add('Good2 2 0.3 0').run()
    assert list(table.state) == ['failed', 'done', 'done'] and 'SIGKILL' in table.error[0]


def test_two_ways_to_write_a_planet_are_one(monkeypatch):
    monkeypatch.setattr('firefly.prior.archive.catalog', types.SimpleNamespace(nasa=1, search=lambda p: (['WASP-43 b'], [100])))
    assert planet_queue.resolved('wasp43b') == planet_queue.resolved('WASP-43 b') == 'WASP-43 b'
    monkeypatch.setattr('firefly.prior.archive.catalog', types.SimpleNamespace(nasa=None, load=lambda: 1 / 0))
    assert planet_queue.resolved('WASP-43 b') == 'WASP-43 b' and planet_queue.resolved('wasp43b') == 'wasp43b'


def test_wrong_cores_are_refused_and_sharing_is_the_default_where_it_can_be(monkeypatch):
    for cores in (0, -1, 2.5, True):
        with pytest.raises(ValueError, match='cores must be a whole number'):
            Queue('queue', cores=cores)
        with pytest.raises(ValueError, match='planets must be a whole number'):
            Queue('queue', planets=cores)
    assert Queue('queue').share is True and Queue('queue', share=False).share is False and Queue('queue', cores=3).cores == 3
    monkeypatch.setattr(planet_queue, 'fcntl', None)
    with pytest.raises(ValueError, match='flock'):
        Queue('queue', share=True)
    assert Queue('queue').share is False and len(Queue('queue').add('WASP-43 b')) == 1


def test_the_end_of_the_queue_ends_every_open_planet(here, tmp_path):
    # a shell that starts the tests in the background makes them ignore Ctrl-C, and what they start inherits that
    script = f"import signal, sys; signal.signal(signal.SIGINT, signal.default_int_handler); sys.path.insert(0, {planet_queue.PACKAGE!r})\nfrom firefly import Queue, planet_queue\nplanet_queue.START, planet_queue.PATIENCE = {STAND_IN!r}, 2\nplanet_queue.resolved, planet_queue.SETTLED = str, 0.5\nQueue('queue', share=True, cores=4).add('A 1 600 0').add('B 1 600 0').run()\n"
    (tmp_path / 'user.py').write_text(script)
    p = subprocess.Popen([sys.executable, 'user.py'], stdout=open('user.out', 'w'), stderr=subprocess.STDOUT)
    s, began = Slots(tmp_path / 'firefly_runs' / 'queue' / 'queue' / 'cores', 4), time.time()
    while s.free() > 2:
        assert time.time() - began < 60 and p.poll() is None, open('user.out').read()
        time.sleep(0.1)
    p.send_signal(signal.SIGINT)
    p.wait(30)
    time.sleep(0.3)
    assert s.free() == 4 and [e['state'] for e in json.load(open('firefly_runs/queue/queue/queue.json'))] == ['stopped', 'stopped']


def test_those_that_count_the_free_cores_do_not_count_each_other(tmp_path):
    s, seen = Slots(tmp_path, 4), []
    with s.take(1):
        threads = [threading.Thread(target=lambda: seen.extend(s.free() for _ in range(300))) for _ in range(4)]
        [t.start() for t in threads]
        [t.join() for t in threads]
    assert set(seen) == {3} and s.free() == 4


def test_the_lock_is_one_at_a_time(tmp_path):
    inside, most = [], []

    def work():
        with locked(tmp_path / 'l'):
            inside.append(1)
            most.append(len(inside))
            time.sleep(0.05)
            inside.pop()
    threads = [threading.Thread(target=work) for _ in range(6)]
    [t.start() for t in threads]
    [t.join() for t in threads]
    assert most == [1] * 6


@pytest.mark.slow
def test_a_small_machine_can_have_fewer_planets_open_and_a_large_one_more(here):
    q = Queue('queue', share=True, cores=6, planets=2)
    for n in range(4):
        q.add(f'P{n} 1 4 0')
    assert watched(q)[1][1] == 2
    os.remove('events.txt')
    q = Queue('large', share=True, cores=12, planets=5)
    for n in range(5):
        q.add(f'P{n} 1 14 0')
    assert watched(q)[1][1] == 5 and all(e[3] == 12 for e in events())


def test_a_core_that_is_free_for_a_moment_does_not_open_a_planet(here, monkeypatch):
    """The workers of a planet do not all ask at once: the first samples while the others are being started."""
    monkeypatch.setattr(planet_queue, 'SETTLED', 5.)
    slots, opened = types.SimpleNamespace(clear=lambda: None, free=lambda: 1, folder='c', cores=2), []
    monkeypatch.setattr(planet_queue, 'Slots', lambda *a: slots)
    clock, room = [0.], {0.: False, 2.: True, 6.: False, 8.: True}
    monkeypatch.setattr(planet_queue.time, 'monotonic', lambda: clock[0])
    monkeypatch.setattr(planet_queue.time, 'sleep', lambda s: clock.__setitem__(0, clock[0] + 0.5))
    q = Queue('queue', share=True, cores=2).add('A').add('B')

    def start(entry, entries, s):
        opened.append((entry['asked'], clock[0]))
        return types.SimpleNamespace(entry=entry, process=types.SimpleNamespace(poll=lambda: 0 if clock[0] > 20 else None))
    monkeypatch.setattr(q, 'start', start)
    monkeypatch.setattr(q, 'finish', lambda r, entries: None)
    monkeypatch.setattr(q, 'room', lambda s, running: not running or room[max(t for t in room if t <= clock[0])])
    q.fit_all(q.match([]), [], [])
    assert opened == [('A', 0.), ('B', 13.)]                              # free from 2 to 6, which is not long enough, and from 8 on


def test_each_condition_for_another_planet_counts():
    """`room` by itself: one open planet that samples, and one thing at a time that speaks against a second."""
    q, running = Queue('queue', share=True, cores=4, planets=2), [types.SimpleNamespace(entry=dict(number=1))]

    def slots(begun=True, asking=False, free=1):
        return types.SimpleNamespace(begun=lambda job: begun, asking=lambda: asking, free=lambda: free)
    assert q.room(slots(), running) and q.room(slots(False, True, 0), []) and q.room(None, [])
    assert not q.room(slots(begun=False), running) and not q.room(slots(asking=True), running) and not q.room(slots(free=0), running)
    assert not q.room(slots(), running * 2) and not q.room(None, running)


def test_the_last_stage_asks_too_because_the_planets_own_process_is_told(sampler, monkeypatch, tmp_path):
    """It is sampled in the planet's process and not in a worker: what TransitFit's pools are wrapped in has to say it there."""
    from firefly.console.workers import quiet_pools
    Retriever, _ = sampler
    watch = types.SimpleNamespace(end=lambda: None)
    monkeypatch.delenv(SHARED, raising=False)
    with quiet_pools(str(tmp_path), watch):
        assert not getattr(Retriever._run_dynesty, 'asks', False)
    monkeypatch.setenv(SHARED, Slots(tmp_path / 'c', 2, 1).environment()[SHARED])
    with quiet_pools(str(tmp_path), watch):
        assert Retriever._run_dynesty.asks
