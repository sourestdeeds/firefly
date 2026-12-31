"""Several planets, each with its own settings (ADR 0069, step 1). The runs are stand-ins that end as a real one can; the real ones are made by hand (criterion 4)."""
import json
import os
import re
import signal
import subprocess
import sys
import time
import types
import zipfile

import pandas as pd
import pytest

from firefly import Queue, planet_queue
from firefly.config import FitConfig
from firefly.runner import OUTCOME, FireflyRun

# In place of `from firefly import firefly; firefly(planet, **settings)`: does what the planet's name says, and notes that it ran
STAND_IN = '''
import json, os, pickle, signal, sys, time, zipfile
planet, settings = pickle.load(open(sys.argv[2], 'rb'))
with open('ran.txt', 'a') as f: print(planet, settings.get('nlive'), os.getpid(), file=f)
print('working on', planet)
told = lambda **k: json.dump(dict(planet=planet + ' b', reasons=[], **k), open(os.environ['FIREFLY_OUTCOME'], 'w'))
if planet.startswith('good') or os.path.exists('mended'):
    path = os.path.abspath(f'{planet} {len(open("ran.txt").readlines())}.zip')
    with zipfile.ZipFile(path, 'w') as z:
        z.writestr('x/output_parameters/posterior.csv', 'Parameter,Filter,Median,Lower_error,Upper_error,Best,Below\\na/r*,-,4.5,0.2,0.3,4.4,0.4\\nrp/r*,0,0.1,0.001,0.001,0.1,0.5\\nrp/r*,1,0.2,0.001,0.001,0.2,0.5\\nb,-,0.3,0.1,0.1,0.3,0.5\\n')
    told(zip=path, verdict='no inconsistency found')
elif planet == 'raises': told(zip='firefly_runs/Exception/x.zip', verdict=None, error='ValueError: no data')
elif planet == 'killed': os.kill(os.getpid(), signal.SIGKILL)
elif planet == 'exits': print('Unknown mission'); sys.exit(3)
elif planet == 'long':
    import subprocess
    child = subprocess.Popen([sys.executable, '-c', 'import signal, time; signal.signal(signal.SIGINT, signal.SIG_IGN); time.sleep(600)'])
    with open('child.txt', 'w') as f: print(child.pid, file=f)
    time.sleep(600)
'''


@pytest.fixture(autouse=True)
def here(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(planet_queue, 'START', STAND_IN)
    monkeypatch.setattr(planet_queue, 'resolved', str)


def ran():
    return [line.split()[0] for line in open('ran.txt')] if os.path.exists('ran.txt') else []


@pytest.mark.parametrize('settings, error, words', [
    (dict(nliv=400), TypeError, "no argument 'nliv'"), (dict(targets='x'), TypeError, 'no argument'), (dict(edit_priors=True), ValueError, 'waits for you'), (dict(curve_sample=1.5), ValueError, 'range'),
    (dict(ephemeris_source='mine'), ValueError, 'ephemeris_source'), (dict(level_bound=3), ValueError, 'level_bound')])
def test_a_wrong_setting_is_refused_when_it_is_added(settings, error, words):
    q = Queue('queue').add('good')
    with pytest.raises(error, match=words):
        q.add('WASP-43 b', **settings)
    assert len(q) == 1


def test_a_model_of_the_script_is_refused_and_one_of_a_module_is_not():
    def mine(times, a):
        return times * a
    mine.__module__ = '__main__'
    with pytest.raises(ValueError, match='Put it in a module'):
        Queue('queue').add('good', detrending_list=[['custom', mine]])
    assert len(Queue('queue').add('good', detrending_list=[['custom', os.path.join]])) == 1


@pytest.mark.parametrize('name', ['', '..', 'a/b', 'a\\b'])
def test_a_name_that_is_no_folder_is_refused(name):
    with pytest.raises(ValueError, match='name of a queue'):
        Queue(name)
    with pytest.raises(ValueError, match='by its name'):
        Queue('queue').add(['WASP-43 b'])


def test_a_planet_that_fails_does_not_stop_the_others_and_only_those_without_a_result_run_again(capsys):
    q = Queue('queue', share=False).add('good1').add('raises').add('killed', nlive=50).add('exits').add('good2')
    table = q.run().set_index('planet')
    assert list(table.state) == ['done', 'failed', 'failed', 'failed', 'done'] and ran() == ['good1', 'raises', 'killed', 'exits', 'good2']
    assert table.loc['raises b', 'error'] == 'ValueError: no data' and 'ended by SIGKILL' in table.loc['killed', 'error'] and 'ended with code 3 and no result ("Unknown mission")' in table.loc['exits', 'error']
    good = table.loc['good1 b']
    assert (good['a/R*'], good['a/R* lower'], good['a/R* upper'], good['Rp/R*']) == (4.5, 0.2, 0.3, 0.1) and good.verdict == 'no inconsistency found' and pd.isna(good.inclination)
    said = ' '.join(capsys.readouterr().out.split())
    assert '5 planets to fit' in said and '3 of 5: killed (nlive=50)' in said and '2 of 5: raises failed after 0 min: ValueError: no data.' in said and '4.50 +0.30 −0.20' in said
    assert '| killed | failed |' in said and 'nan' not in said
    assert 'working on good1' in open('firefly_runs/queue/queue/1 good1.log').read() and len(pd.read_csv('firefly_runs/queue/queue/summary.csv')) == 5

    open('mended', 'w').close()                                             # a new queue of the same name, as when the script is started again
    again = Queue('queue', share=False).add('good1').add('raises').add('killed', nlive=50).add('exits').add('good2').run()
    assert again.error.isna().all() and list(again.state) == ['done'] * 5 and ran()[5:] == ['raises', 'killed', 'exits'] and list(again['a/R*']) == [4.5] * 5
    assert '3 planets to fit, one after another. 2 planets done before' in ' '.join(capsys.readouterr().out.split())


def test_the_results_that_still_apply_are_kept_when_the_queue_changes():
    Queue('queue', share=False).add('good1').add('good2', nlive=400).run()
    Queue('queue', share=False).add('good3').add('good2', nlive=400).add('good1', nlive=900).add('good1').run()
    assert ran() == ['good1', 'good2', 'good3', 'good1']                       # good3 is new, and good1 with another nlive
    assert open('ran.txt').readlines()[-1].split()[1] == '900'
    os.remove([f for f in os.listdir('.') if f.startswith('good2')][0])          # its zip is gone: so is its result
    Queue('queue', share=False).add('good2', nlive=400).run()
    assert ran()[-1] == 'good2' and len(ran()) == 5
    Queue('another').add('good1').run()
    assert len(ran()) == 6


def test_the_same_job_twice_is_two_jobs():
    q = Queue('queue').add('good').add('good')
    assert list(q.run().state) == ['done', 'done'] and ran() == ['good', 'good']
    assert q.run().zip.nunique() == 2 and len(ran()) == 2


def test_a_record_that_cannot_be_read_starts_the_queue_again(capsys):
    q = Queue('queue').add('good')
    q.run()
    with open(q.record, 'w') as f:
        f.write('[{"state": "do')
    q.run()
    assert len(ran()) == 2 and 'Unable to read the progress of this queue' in capsys.readouterr().out


def test_an_empty_queue_says_so(capsys):
    assert len(Queue('queue', share=False).run()) == 0 and 'empty' in capsys.readouterr().out and not os.path.exists('firefly_runs')


def alive(pid):
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False


@pytest.mark.parametrize('sent, words', [(signal.SIGINT, 'KeyboardInterrupt'), (signal.SIGTERM, 'ended by SIGTERM'), (signal.SIGHUP, 'ended by SIGHUP')])
def test_ctrl_c_a_kill_and_a_closed_terminal_end_the_planet_with_its_workers_and_the_next_run_goes_on(tmp_path, sent, words):
    """Real signals to a script of a user, without a __main__ guard. The planet has a worker that does not listen to Ctrl-C."""
    script = f'''
import signal, sys; sys.path.insert(0, {planet_queue.PACKAGE!r})
signal.signal(signal.SIGINT, signal.default_int_handler)            # a shell that starts the tests in the background makes them ignore Ctrl-C
from firefly import Queue, planet_queue
planet_queue.START, planet_queue.PATIENCE, planet_queue.resolved = {STAND_IN!r}, 3, str
Queue('queue', share=False).add('good').add('long').add('good2').run()
'''
    (tmp_path / 'user.py').write_text(script)
    p = subprocess.Popen([sys.executable, 'user.py'], stdout=open('user.out', 'w'), stderr=subprocess.STDOUT)
    began = time.time()
    while not os.path.exists('child.txt') or not open('child.txt').read().strip():
        assert time.time() - began < 60 and p.poll() is None
        time.sleep(0.1)
    pids = [int(open('ran.txt').readlines()[-1].split()[-1]), int(open('child.txt').read())]
    assert all(alive(pid) for pid in pids)
    assert open('user.out').read().count('2 of 3: long') == 1 and 'working on long' in open('firefly_runs/queue/queue/2 long.log').read()       # written at once, not at the end
    p.send_signal(sent)
    p.wait(60)
    out = open('user.out').read()
    time.sleep(0.5)
    assert words in out and p.returncode != 0 and not any(alive(pid) for pid in pids)
    states = [e['state'] for e in json.load(open('firefly_runs/queue/queue/queue.json'))]
    assert states == ['done', 'stopped', 'waiting'] and 'stopped' in out
    open('mended', 'w').close()
    assert list(Queue('queue', share=False).add('good').add('long').add('good2').run().state) == ['done'] * 3 and ran() == ['good', 'long', 'long', 'good2']


# --- what a run tells the queue ---------------------------------------------------------------------------------------------------------

def made(monkeypatch, verdict, fail=False, repairs=False):
    run = FireflyRun('X b', FitConfig())
    pipelines = [types.SimpleNamespace(run=lambda: 1 / 0 if fail else 'folded/X b one', verdict=verdict, priors_edited=False, repaired=None),
                 types.SimpleNamespace(run=lambda: 'folded/X b two', verdict=dict(grade='no inconsistency found', reasons=[]), priors_edited=False, repaired=None)]
    monkeypatch.setattr(run, 'pipeline', lambda: pipelines.pop(0))
    monkeypatch.setattr('firefly.runner.remedy', lambda *a: (dict(level_bound=0.05), 'It lost the transit.') if repairs else None)
    return run


def test_a_run_says_how_it_ended_only_when_it_is_asked(monkeypatch, tmp_path, capsys):
    os.makedirs('firefly_runs/folded')
    zipfile.ZipFile('firefly_runs/folded/X b one.zip', 'w').close()
    verdict = dict(grade='questionable solution', reasons=['b is open'])
    made(monkeypatch, verdict).run()
    assert not os.path.exists('told.json') and 'queue' not in capsys.readouterr().out
    monkeypatch.setenv(OUTCOME, str(tmp_path / 'told.json'))
    made(monkeypatch, verdict).run()
    told = json.load(open('told.json'))
    assert told == dict(planet='X b', zip=f'{os.getcwd()}/firefly_runs/folded/X b one.zip', verdict='questionable solution', reasons=['b is open'])
    made(monkeypatch, verdict, repairs=True).run()
    told = json.load(open('told.json'))
    assert told['zip'].endswith('X b two.zip') and told['verdict'] == 'no inconsistency found' and told['repaired'] is True
    made(monkeypatch, verdict, fail=True).run()
    told = json.load(open('told.json'))
    assert told['error'] == 'ZeroDivisionError: division by zero' and os.path.exists(told['zip']) and 'Exception' in told['zip']


def test_a_place_that_cannot_be_written_does_not_stop_a_run(monkeypatch, capsys):
    monkeypatch.setenv(OUTCOME, '/nowhere/told.json')
    made(monkeypatch, None).run()
    assert 'Unable to tell the queue' in capsys.readouterr().out


def test_the_process_of_a_planet_runs_firefly_with_the_planet_and_its_settings(monkeypatch, tmp_path):
    """The real START, with `firefly` replaced by a function that writes down what it was given."""
    import importlib
    import pickle
    monkeypatch.undo()
    monkeypatch.chdir(tmp_path)
    start = importlib.reload(planet_queue).START
    package = tmp_path / 'p' / 'firefly'
    package.mkdir(parents=True)
    (package / '__init__.py').write_text('def firefly(targets, **settings): open("given.txt", "w").write(repr((targets, settings)))')
    with open('job.pkl', 'wb') as f:
        pickle.dump(('WASP-43 b', dict(nlive=50)), f)
    (tmp_path / 'firefly').mkdir()                                                   # an output folder of before 0.75, which must not be taken for the package
    subprocess.run([sys.executable, '-c', start, str(tmp_path / 'p'), 'job.pkl'], check=True)
    assert open('given.txt').read() == "('WASP-43 b', {'nlive': 50})"


def test_a_queue_that_does_not_share_gives_each_planet_its_cores(monkeypatch):
    monkeypatch.setattr(planet_queue, 'START', "import pickle, sys; print(pickle.load(open(sys.argv[2], 'rb')))")
    Queue('queue', cores=3).add('A').add('B', nprocs=1).run()
    assert [open(f'firefly_runs/queue/queue/{log}.log').read().strip() for log in ('1 A', '2 B')] == ["('A', {'nprocs': 3})", "('B', {'nprocs': 1})"]


@pytest.mark.parametrize('share', [False, True])
def test_a_planet_is_called_by_its_name_in_the_archive_and_not_as_it_was_typed(share, monkeypatch, capsys):
    monkeypatch.setattr(planet_queue, 'resolved', lambda planet: {'good43b': 'GOOD-43 b', 'exits': 'EXITS-1 b'}[planet])
    q, seen = Queue('queue', share=share, cores=2), []
    lines = q.lines
    monkeypatch.setattr(planet_queue, 'HEARTBEAT', 0)           # a log says the pinned lines at every look
    monkeypatch.setattr(q, 'lines', lambda *a: seen.extend(lines(*a)) or lines(*a))
    table = q.add('good43b').add('exits').run()
    out = capsys.readouterr().out
    assert '1 of 2: GOOD-43 b\n' in out and '1 of 2: GOOD-43 b done' in out and '2 of 2: EXITS-1 b failed' in out and any(line.startswith('GOOD-43 b:') for line in seen)
    assert 'good43b' not in out.replace('good43b b', '') and table.planet[1] == 'EXITS-1 b'        # the stand-in calls what it fitted 'good43b b'
    assert ran() == ['good43b', 'exits']                        # the fit is given what the user wrote
    q.run()
    assert ran() == ['good43b', 'exits', 'exits']               # and the result is found again


def folders():
    return sorted(os.listdir('firefly_runs/queue')) if os.path.isdir('firefly_runs/queue') else []


def test_a_queue_without_a_name_gets_a_folder_of_its_own_and_never_one_that_would_lose_a_planet(capsys):
    """Criterion 12. The times of the folders are to the second, so two queues of one second also get two."""
    Queue().add('good').add('exits', nlive=50).run()
    first, = folders()
    assert re.fullmatch(r'good and 1 more \d\d-\S+-\d{4} \d\d:\d\d:\d\d', first) and 'earlier queue' not in capsys.readouterr().out
    record = open(f'firefly_runs/queue/{first}/queue.json').read()
    Queue().add('good').run()                               # a planet left out
    Queue().add('good').add('exits', nlive=60).run()        # a setting changed
    Queue().add('good5').run()
    Queue('mine').add('good').add('exits', nlive=50).run()
    assert len(folders()) == 5 and open(f'firefly_runs/queue/{first}/queue.json').read() == record and 'summary.csv' in os.listdir(f'firefly_runs/queue/{first}')
    before = len(ran())
    table = Queue().add('good').add('good9').add('exits', nlive=50).run()       # with a planet more: a new folder, and the result of `good` with it
    assert len(folders()) == 6 and len(ran()) == before + 2 and list(table.state) == ['done', 'done', 'failed'] and f'1 result carried over from firefly_runs/queue/{first}.' in capsys.readouterr().out
    assert open(f'firefly_runs/queue/{first}/queue.json').read() == record
    Queue().add('good').add('good9').add('exits', nlive=50).run()               # started again: only what failed
    assert len(folders()) == 6 and len(ran()) == before + 3 and 'Continuing the earlier queue' in capsys.readouterr().out
    q = Queue().add('good7')
    q.run()
    q.add('good8').run()
    assert len(folders()) == 7 and ran()[-2:] == ['good7', 'good8']


def test_two_folders_of_the_same_second_are_two(monkeypatch):
    times = iter(['23-Dec-2026 15:31:50', '23-Dec-2026 15:31:50', '23-Dec-2026 15:31:51'])
    monkeypatch.setattr(planet_queue, 'timestamp', lambda: next(times))
    assert planet_queue.new_folder(['WASP-100 b', 'B', 'C']).endswith('WASP-100 b and 2 more 23-Dec-2026 15:31:50') and planet_queue.new_folder(['WASP-100 b', 'B', 'C']).endswith(':51')


@pytest.mark.parametrize('share', [False, True])
def test_a_second_ctrl_c_does_not_leave_a_planet_behind(tmp_path, share):
    """Criterion 13: it lived on, and removed the folder of the same planet in the next queue when it ended."""
    script = f"""
import signal, sys; sys.path.insert(0, {planet_queue.PACKAGE!r})
signal.signal(signal.SIGINT, signal.default_int_handler)
from firefly import Queue, planet_queue
planet_queue.START = '''
import os, time
open('pid', 'w').write(str(os.getpid()))
try: time.sleep(600)
except KeyboardInterrupt: open('asked', 'w').close(); time.sleep(600)
'''
planet_queue.resolved = str
Queue('queue', share={share}).add('A').run()
"""
    (tmp_path / 'user.py').write_text(script)
    p = subprocess.Popen([sys.executable, 'user.py'], stdout=open('user.out', 'w'), stderr=subprocess.STDOUT)
    for name in ('pid', 'asked'):
        began = time.time()
        while not os.path.exists(name) or name == 'pid' and not open(name).read():
            assert time.time() - began < 60 and p.poll() is None, open('user.out').read()
            time.sleep(0.05)
        time.sleep(0.3)
        p.send_signal(signal.SIGINT)
    p.wait(15)                      # well under PATIENCE
    out = open('user.out').read()
    assert not alive(int(open('pid').read())) and p.returncode != 0 and 'Ending 1 planet, which can take up to 20 s. Press Ctrl-C again to end it immediately.' in out
    assert json.load(open('firefly_runs/queue/queue/queue.json'))[0]['state'] == 'stopped'
