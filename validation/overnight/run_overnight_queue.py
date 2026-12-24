"""
Overnight queue, one job at a time (concurrent fits interfered with each other before). Code under test is a fixed
snapshot worktree, never the one being edited. Results: <job>/ (log, pty capture, status), status.json, summary.md.

    python overnight.py NIGHT_WORKTREE START_EPOCH

START_EPOCH (seconds) is when the budget began: long jobs are only started if enough of the budget is left.
"""
import json, os, pty, select, shutil, signal, struct, subprocess, sys, time, fcntl, termios
from pathlib import Path

NIGHT = Path(sys.argv[1]).resolve()
START = float(sys.argv[2]) if len(sys.argv) > 2 else time.time()
BUDGET_MIN = 285                       # about 5 hours less a margin
HOME = Path('~/DEV/firefly-runs').expanduser()
HERE = Path(__file__).resolve().parent
PY = str(Path('~/Documents/GitHub/firefly/.venv/bin/python').expanduser())
DATA = str(HOME / 'rerun_default' / 'firefly' / 'data')
HST = str(HOME / 'rerun_default' / 'firefly' / 'HAT-P-26 b HST')
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1', TERM='xterm-256color')
STATUS = HERE / 'status.json'
status = json.loads(STATUS.read_text()) if STATUS.exists() else {}


def left():
    return BUDGET_MIN - (time.time() - START) / 60


def save(name, **kw):
    status.setdefault(name, {}).update(kw)
    STATUS.write_text(json.dumps(status, indent=1))


def setup(job, link_cache=True):
    d = HERE / job
    shutil.rmtree(d, ignore_errors=True)
    (d / 'firefly' / 'data').mkdir(parents=True)
    for f in Path(DATA).glob('*.csv.gz'):
        shutil.copy(f, d / 'firefly' / 'data' / f.name)
    shutil.copy(Path(DATA) / 'TESS_filter_path.csv', d / 'firefly' / 'data')
    if link_cache:
        os.symlink(Path(DATA) / 'ldtk', d / 'firefly' / 'data' / 'ldtk')
    os.symlink(HST, d / 'firefly' / 'HAT-P-26 b HST')
    return d


def run_plain(job, cmd, timeout_min, cwd):
    save(job, started=time.strftime('%H:%M:%S'), state='running')
    t = time.time()
    with open(Path(cwd) / 'log.txt', 'w') as log:
        p = subprocess.Popen(cmd, cwd=cwd, env=ENV, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            p.wait(timeout=timeout_min * 60)
            state = 'done' if p.returncode == 0 else f'exit {p.returncode}'
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            state = f'timed out after {timeout_min} min'
    save(job, state=state, minutes=round((time.time() - t) / 60, 1), finished=time.strftime('%H:%M:%S'))


def run_pty(job, cmd, timeout_min, cwd, env_extra=None):
    save(job, started=time.strftime('%H:%M:%S'), state='running')
    t = time.time()
    pid, fd = pty.fork()
    if pid == 0:
        os.environ.update(ENV); os.environ.update(env_extra or {})
        os.chdir(cwd); os.execv(cmd[0], cmd)
    fcntl.ioctl(fd, termios.TIOCSWINSZ, struct.pack('HHHH', 24, 80, 0, 0))
    out, state, end = b'', 'done', time.time() + timeout_min * 60
    while True:
        if time.time() > end:
            os.kill(pid, signal.SIGKILL); state = f'timed out after {timeout_min} min'; break
        r, _, _ = select.select([fd], [], [], 2.0)
        if r:
            try:
                data = os.read(fd, 65536)
            except OSError:
                data = b''
            if not data:
                break
            out += data
    try:
        _, ws = os.waitpid(pid, 0)
        if state == 'done' and os.WEXITSTATUS(ws) != 0:
            state = f'exit {os.WEXITSTATUS(ws)}'
    except ChildProcessError:
        pass
    (Path(cwd) / 'pty.bin').write_bytes(out)
    save(job, state=state, minutes=round((time.time() - t) / 60, 1), finished=time.strftime('%H:%M:%S'))


def fit_script(ecc_fixed, data_ephemeris):
    prep = ""
    if ecc_fixed:
        prep = """
    import pandas as pd
    from firefly.prior.builder import priors
    import os
    os.makedirs('firefly/HAT-P-26 b', exist_ok=True)
    priors('HAT-P-26 b', archive='nasa', save=True, user=False)
    path = 'firefly/HAT-P-26 b/HAT-P-26 b Priors.csv'
    pr = pd.read_csv(path)
    pr.loc[pr.Parameter == 'ecc', ['Distribution', 'Input_A', 'Input_B']] = ['fixed', 0.0, float('nan')]
    pr.loc[pr.Parameter == 'w', ['Distribution', 'Input_A', 'Input_B']] = ['fixed', 90.0, float('nan')]
    pr.to_csv(path, index=False)
"""
    return f'''import sys, time
sys.path.insert(0, {str(NIGHT)!r})
import firefly, firefly.prior.archive as A
from firefly.missions.external import load_entries
DATA = {str(NIGHT / 'examples' / 'data' / 'hatp26b_spearnet_all_epochs_decimated.txt')!r}
BANDS = {{c: [400 + 100 * i, 500 + 100 * i] for i, c in enumerate('grizRI')}}
if __name__ == '__main__':
    A.ARCHIVE_FIRST_TIMEOUT = 5{prep}
    ground = [dict(path=DATA, format='mrt', time_system='BJD_TDB', detrended=True,
                   columns=dict(time='BJD', flux='NFlux', error='e_NFlux', epoch='Epoch', filter='Filter'), filters=BANDS)]
    hst = load_entries('firefly/HAT-P-26 b HST/external_curves.json')
    t = time.time()
    firefly.firefly('hatp26b', mission=['tess', 'jwst', 'external'], jwst_instruments=['NIRISS'],
                    external_curves=ground + hst, seed=1, nlive=800, nprocs=8, data_ephemeris={data_ephemeris})
    print(f'DRIVER DONE after {{(time.time() - t) / 60:.1f}} min', flush=True)
'''


def fit_job(job, ecc_fixed, data_ephemeris, minutes_needed):
    if left() < minutes_needed:
        save(job, state=f'skipped: {left():.0f} min left, needs about {minutes_needed}')
        return
    d = setup(job)
    (d / 'run.py').write_text(fit_script(ecc_fixed, data_ephemeris))
    run_plain(job, [PY, 'run.py'], min(minutes_needed + 40, max(left(), 30)), d)


def main():
    save('_meta', night_worktree=str(NIGHT), budget_min=BUDGET_MIN, started=time.strftime('%Y-%m-%d %H:%M:%S'))
    # 1. the real firefly() end to end on a terminal, with an empty LDTk cache (a real download), the pinned line
    if status.get('e2e_wasp39_pinned', {}).get('state') == 'done':
        d = None
    else:
        d = setup('e2e_wasp39_pinned', link_cache=False)
    if d is not None:
        (d / 'run.py').write_text(f"""import sys
sys.path.insert(0, {str(NIGHT)!r})
import firefly
if __name__ == '__main__':
    firefly.firefly('wasp39b', curve_sample=0.15, nlive=150, nprocs=2, seed=1)
""")
    if d is not None:
        run_pty('e2e_wasp39_pinned', [PY, 'run.py'], 45, d)
    # 2 and 3. the experiments, repeats of B (ecc fixed, data ephemeris on) and C (the default pipeline)
    fit_job('rerun_B2', True, True, 95)
    fit_job('rerun_C2', False, True, 175)
    # 4. repeat of A (ecc fixed, data ephemeris off) if the budget allows
    fit_job('rerun_A2', True, False, 95)
    # 5. the archive product count (about 15 minutes against MAST), in a disposable worktree
    if left() > 20:
        d = setup('generate_tess', link_cache=False)
        (d / 'run.py').write_text(f"""import sys
sys.path.insert(0, {str(NIGHT)!r})
import firefly.prior.archive as A
if __name__ == '__main__':
    A.catalog.generate_tess('nasa', 120)
""")
        run_pty('generate_tess', [PY, 'run.py'], min(25, int(left())), d)
    else:
        save('generate_tess', state=f'skipped: {left():.0f} min left')
    save('_meta', all_finished=time.strftime('%Y-%m-%d %H:%M:%S'))


if __name__ == '__main__':
    main()
