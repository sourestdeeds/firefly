"""
Acceptance tests of ADR 0038 in a real pseudo-terminal: a small real TransitFit retrieval with worker processes, under both start
methods, run through Firefly's console. A pseudo-terminal of 100 by 30 is fed to a pyte terminal emulator, so that what the screen
and its scrollback show is checked, not only what was written. Slow (a few minutes): a real retrieval on a synthetic planet.
"""
import json
import os
import pty
import re
import select
import struct
import sys
import termios
import time
import fcntl

import numpy as np
import pandas as pd
import pytest

pyte = pytest.importorskip('pyte')
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TRUE = dict(P=3.0, t0=2455000.0, rp=0.10, a_au=0.04, inc=88.0)
R_SUN_PER_AU = 215.032

DRIVER = '''
import multiprocessing, sys
sys.path.insert(0, {root!r})
import firefly.console as look
from firefly.transitfit import run_retrieval

if __name__ == '__main__':
    multiprocessing.set_start_method({method!r}, force=True)
    with look.quiet_known_warnings(), look.pinned_status():      # as firefly() runs it
        look.stage('Fitting')
        look.say('Passing 6 curves in 1 filter to TransitFit: nlive 60, 2 processes.')
        with look.transitfit_output('transitfit_priors.txt'):
            run_retrieval('data.csv', 'priors.csv', 'filters.csv', host_r=(1.0, 0.01), fitting_mode='folded',
                          ld_fit_method='independent', detrending_list=[['nth order', 1]], detrending_limits=[[-1, 1]],
                          normalise=True, detrend=True, error_scaling=True, error_scaling_limits=[1e-7, 1e-2],
                          nlive=60, walks=25, slices=5, dynesty_sample='rslice', max_batch_parameters=11, n_procs=2,
                          results_output_folder='out', final_lightcurve_folder='curves', plot_folder='plots', plot=False)
        look.say('Light curves: 6 generated, all used.')
'''


# the same retrieval, but the first worker to start ends abruptly four seconds later, as the out-of-memory killer would end it. The killing initializer
# is in a module beside the driver, not in the driver: a worker no longer imports the user's script (ADR 0044), so a function defined there could not be found
KILLER = '''
import os, threading
import firefly.console.workers as workers

ORIGINAL_WORKER = workers.quiet_worker        # before the patch of the driver, in the parent and, under spawn, in each worker


def killing_worker(folder):
    ORIGINAL_WORKER(folder)
    try:
        os.close(os.open(os.path.join(folder, 'killed'), os.O_CREAT | os.O_EXCL))    # only the first worker to get here dies
    except OSError:
        return
    threading.Timer(4.0, lambda: os._exit(9)).start()
'''
DRIVER_KILL = DRIVER.replace("import firefly.console as look", """import firefly.console as look
import firefly.console.workers as workers
import killer""").replace("if __name__ == '__main__':", """if __name__ == '__main__':
    workers.quiet_worker = killer.killing_worker""", 1)

# the same retrieval, whose workers write how far they are every 0.2 s and not every 2 s: a batch here takes 4 to 7 s and has an estimate only in its second
# half, so it wrote one or two of them, often at 51 to 58%, and on a slower machine none
QUICK = '''
import firefly.console.sampling as sampling
import firefly.console.workers as workers

ORIGINAL_WORKER = workers.quiet_worker


def quick_worker(folder):
    sampling.WRITE_EVERY = 0.2
    ORIGINAL_WORKER(folder)
'''
DRIVER_QUICK = DRIVER_KILL.replace('import killer', 'import quick').replace('killer.killing_worker', 'quick.quick_worker')


def write_inputs(root, n=6):
    batman = pytest.importorskip('batman')
    rng = np.random.default_rng(2)
    rows = []
    for i in range(n):
        t0 = TRUE['t0'] + i * TRUE['P']
        time_ = np.linspace(t0 - 0.2, t0 + 0.2, 200)
        m = batman.TransitParams()
        m.t0, m.per, m.rp = t0, TRUE['P'], TRUE['rp']
        m.a, m.inc = TRUE['a_au'] * R_SUN_PER_AU, TRUE['inc']
        m.ecc, m.w, m.u, m.limb_dark = 0, 90, [0.3, 0.2], 'quadratic'
        flux = batman.TransitModel(m, time_).light_curve(m) + rng.normal(0, 5e-4, time_.size)
        path = root / f'curve{i}.csv'
        pd.DataFrame({'Time': time_, 'Flux': flux, 'Flux_err': 5e-4}).to_csv(path, index=False)
        rows.append([str(path), 0, 0, i, 0])
    pd.DataFrame(rows, columns=['Path', 'Telescope', 'Filter', 'Epochs', 'Detrending']).to_csv(root / 'data.csv', index=False)
    pd.DataFrame([['P', 'fixed', TRUE['P'], '', ''], ['t0', 'gaussian', TRUE['t0'], 7e-3, ''],
                  ['a', 'gaussian', TRUE['a_au'], TRUE['a_au'] * 0.2, ''], ['inc', 'gaussian', TRUE['inc'], 2.0, ''],
                  ['w', 'fixed', 90, '', ''], ['ecc', 'fixed', 0, '', ''], ['rp', 'uniform', 0.05, 0.15, 0]],
                 columns=['Parameter', 'Distribution', 'Input_A', 'Input_B', 'Filter']).to_csv(root / 'priors.csv', index=False)
    pd.DataFrame([[0, 600, 1000]], columns=['filter_idx', 'low_wl', 'high_wl']).to_csv(root / 'filters.csv', index=False)


def run_in_terminal(folder, method, timeout=900, driver=None):
    '''Run the driver in a pseudo-terminal; returns (raw bytes, the screen after it, its scrollback as text, the exit status).'''
    (folder / 'driver.py').write_text((driver or DRIVER).format(root=ROOT, method=method))
    pid, fd = pty.fork()
    if pid == 0:
        os.chdir(folder)
        fcntl.ioctl(0, termios.TIOCSWINSZ, struct.pack('HHHH', 30, 100, 0, 0))
        env = dict(os.environ, TERM='xterm-256color', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1')
        for k in ('NO_COLOR', 'FIREFLY_PLAIN', 'PYTHONWARNINGS'):
            env.pop(k, None)
        os.execvpe(sys.executable, [sys.executable, '-u', 'driver.py'], env)
    raw, deadline = b'', time.time() + timeout
    status = None
    while time.time() < deadline:
        ready, _, _ = select.select([fd], [], [], 1.0)
        if fd in ready:
            try:
                data = os.read(fd, 65536)
            except OSError:
                break
            if not data:
                break
            raw += data
        done, code = os.waitpid(pid, os.WNOHANG)
        if done:
            status = code
            while True:                                   # what is still in the pipe
                try:
                    more = os.read(fd, 65536)
                except OSError:
                    break
                if not more:
                    break
                raw += more
            break
    else:
        os.kill(pid, 9)
        os.waitpid(pid, 0)
        pytest.fail('the run hung under ' + method)
    if status is None:                                    # the terminal closed first: collect the exit status
        _, status = os.waitpid(pid, 0)
    screen = pyte.HistoryScreen(100, 30, history=20000)
    stream = pyte.ByteStream(screen)
    stream.feed(raw)
    scrollback = '\n'.join(''.join(c.data for c in line.values()) if hasattr(line, 'values') else str(line) for line in screen.history.top)
    return raw, '\n'.join(screen.display), scrollback, status


@pytest.mark.slow
@pytest.mark.parametrize('method', ['spawn', 'fork'])
def test_workers_are_quiet_and_the_batches_are_counted_in_a_real_terminal(tmp_path, method):
    import multiprocessing
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip(f'no {method} on this platform')
    write_inputs(tmp_path)
    (tmp_path / 'quick.py').write_text(QUICK)
    raw, screen, scrollback, status = run_in_terminal(tmp_path, method, driver=DRIVER_QUICK)
    seen = screen + '\n' + scrollback
    assert status is not None and os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0, (status, seen[-2000:])
    for noise in ('Priors:', 'Extracting results dict', 'Quicksaving', 'Plotting batch', 'UserWarning', 'Sampler time:'):
        assert noise not in seen, f'{noise!r} reached the terminal under {method}'
    # the workers' output and TransitFit's own messages are in files
    logs = sorted((tmp_path / 'worker_logs').glob('worker_*.log'))
    assert logs
    text = ''.join(p.read_text() for p in logs)
    assert 'Priors:' in text and 'Sampler time:' in text
    batches = int(re.search(r'Running batch \d+ of (\d+)', text)[1])
    assert batches >= 3
    assert 'Extracting results dict' in (tmp_path / 'transitfit.log').read_text()
    # the status line counted them, and one line says what was done
    printed = re.sub(r'\x1b\[[0-9;]*m', '', raw.decode(errors='replace'))     # each letter of the status line has a colour of its own (ADR 0095)
    assert re.search(rf'Sampled {batches} batches in \d+:\d\d \(2 processes\)', seen), seen[-1500:]
    assert re.search(rf'Sampling batches: \d+ of {batches} done', printed) or f'Sampled {batches} batches' in seen
    assert re.search(r"The messages from TransitFit \(\d+ lines\) are saved in transitfit.log", seen)
    # ADR 0048: how far a batch is was on the screen while it ran, and the workers' state files are gone
    assert re.search(rf'Sampling batches: \d+ of {batches} done, [12] (at (\d+-)?\d+%|running \(to \d+%\))', printed), 'no percentage of a running batch was shown'
    assert not list((tmp_path / 'worker_logs').glob('progress_*'))
    # the fit itself is unchanged: the geometry is recovered as in the compatibility test
    results = pd.read_csv(tmp_path / 'out' / 'Complete_results.csv', index_col='Parameter')
    assert float(results.loc['a/AU', 'Best']) == pytest.approx(TRUE['a_au'], rel=0.15)
    assert float(results.loc['rp/r*', 'Best'].iloc[0] if hasattr(results.loc['rp/r*', 'Best'], 'iloc') else results.loc['rp/r*', 'Best']) == pytest.approx(TRUE['rp'], rel=0.1)


@pytest.mark.slow
@pytest.mark.parametrize('method', ['spawn', 'fork'])
def test_a_worker_killed_in_a_real_retrieval_ends_the_run_with_a_message_not_a_hang(tmp_path, method):
    """ADR 0038: a worker that dies used to leave the whole fit waiting for ever; now the parent names the signal and the worker logs."""
    import multiprocessing
    if method not in multiprocessing.get_all_start_methods():
        pytest.skip(f'no {method} on this platform')
    write_inputs(tmp_path)
    (tmp_path / 'killer.py').write_text(KILLER)
    began = time.time()
    raw, screen, scrollback, status = run_in_terminal(tmp_path, method, timeout=600, driver=DRIVER_KILL)
    seen = ' '.join((screen + '\n' + scrollback).split())
    assert status is not None and os.WIFEXITED(status) and os.WEXITSTATUS(status) != 0, seen[-1500:]      # it stopped, with an error
    solid = ''.join(seen.split())            # the terminal breaks the traceback at its edge, in the middle of a word that depends on the length of the process number
    assert 'Oneoftheprocessesendedduringthefit' in solid and 'exitedwithcode9' in solid, seen[-1500:]
    assert 'worker_logs' in seen and 'nprocs' in seen
    assert time.time() - began < 400
    assert (tmp_path / 'worker_logs' / 'killed').exists()


@pytest.mark.slow
def test_a_script_without_the_main_guard_and_without_blas_variables_completes_under_spawn(tmp_path):
    """ADR 0044, G1: the same real retrieval with the call at the top of the script, as a user would write it, and none of the BLAS variables set.
    Before, the workers imported the script, started their own pools and the run ended in `WorkerDied` (an exit code of 1 in each worker)."""
    import subprocess
    import multiprocessing
    if 'spawn' not in multiprocessing.get_all_start_methods():
        pytest.skip('no spawn on this platform')
    write_inputs(tmp_path)
    head, body = DRIVER.format(root=ROOT, method='spawn').split("if __name__ == '__main__':\n")
    (tmp_path / 'driver.py').write_text(head + '\n'.join(line[4:] for line in body.splitlines()) + '\n')
    env = {k: v for k, v in os.environ.items() if k not in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')}
    done = subprocess.run([sys.executable, '-u', 'driver.py'], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=600)
    seen = done.stdout + done.stderr
    assert done.returncode == 0, seen[-2000:]
    assert 'bootstrapping' not in seen and 'Traceback' not in seen and 'Warning: nprocs' not in seen
    results = pd.read_csv(tmp_path / 'out' / 'Complete_results.csv', index_col='Parameter')
    assert float(results.loc['a/AU', 'Best']) == pytest.approx(TRUE['a_au'], rel=0.15)
    assert len(list((tmp_path / 'worker_logs').glob('worker_*.log'))) >= 2
