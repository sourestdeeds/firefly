"""
The dry run: what a fit would be given, without fitting (ADR 0023, and the plan for ADR 0025, 0026 and the other
prior changes).

For each planet it runs the real pipeline up to the call to TransitFit, in a folder of its own, and stops there. It
writes `dry.json`: the Firefly and TransitFit versions, the priors TransitFit would read, the ephemeris lines, the
number of curves and points, the fitting mode, and a hash of the priors and a hash of the curves that were cut. Two
dry runs of two versions of the code then say, by `--compare`, which planets' inputs changed. Only those need a refit,
and the others cannot have changed (the fit is a function of those two things and the sampler's seed).

    # one version of the code, the planets of the scoreboard (the TESS-only fit the baseline runs)
    python -I dry_run.py --code ~/DEV/firefly-snap-0221 --out ~/DEV/firefly-runs/dry/base --data <archive cache dir>
    # another, with a setting changed
    python -I dry_run.py --code <worktree> --out .../dry/scatter --data <archive cache dir> \\
        --kwargs '{"inclination_prior": "scatter"}'
    python -I dry_run.py --compare .../dry/base .../dry/scatter

Needs the network for MAST unless `--cache` points at a folder of downloaded curves that an earlier run filled, which
every run then shares (the curves are the same for every version of the code). One planet at a time. Nothing is
written to the code folder. `--code` is put first on sys.path, so it can be a worktree or a frozen snapshot.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLANETS = ['TrES-2 b', 'GJ 436 b', 'TrES-3 b', 'Kepler-7 b', 'KOI-94 d', '55 Cnc e', 'GJ 3470 b', 'WASP-18 b',
           'KELT-11 b', 'WASP-4 b', 'WASP-127 b', 'WASP-39 b', 'WASP-43 b', 'HAT-P-26 b']     # ADR 0023
EPHEMERIS = re.compile(r'(Ephemeris[^\n]*|P unchanged[^\n]*|No data ephemeris[^\n]*)')


def folder_name(planet):
    return planet.replace(' ', '_')


def digest(paths):
    '''SHA-1 of the contents of the files in `paths`, in the order given, as a hex string.'''
    h = hashlib.sha1()
    for p in paths:
        h.update(Path(p).read_bytes())
    return h.hexdigest()


def digest_text(text):
    return hashlib.sha1(text.encode()).hexdigest()


def state(obj):
    '''The contents of a model object as text: its attributes, an array by its dtype, shape and bytes. It does not depend on the
    module the class is defined in, so moving a class between modules is not a change of the fit.'''
    import numpy as np
    parts = []
    for key, value in sorted(vars(obj).items()):
        if isinstance(value, np.ndarray):
            value = (str(value.dtype), value.shape, value.tobytes().hex())
        parts.append(f'{key}={value!r}')
    return ';'.join(parts)


def describe_models(models, limits):
    '''
    The detrending models TransitFit would be given, as JSON-able text: a model is a list such as
    ['nth order', 2] or ['custom', callable, 1-based indices...]. A callable is named by its class and a hash of its
    contents (`state`; for the WFC3 model that is its tables of scan directions and orbit starts, so a visit routed to the wrong
    table shows). `limits` is the list of limits, one per model. Returns {'models': [...], 'limits': [...]}.
    '''
    out = []
    for model in models:
        out.append([x if isinstance(x, (str, int, float, list, tuple, type(None)))
                    else f'{type(x).__name__}:{digest_text(state(x))}' for x in model])
    return {'models': out, 'limits': [list(l) for l in limits]}


def read_filters(path):
    '''
    The filter file TransitFit would be given, as a list of [index, low, high] rows of text. A filter profile given by a
    path (TESS) is reduced to its file name, so that the folder a run happens in is not a difference. The bands are what
    TransitFit uses for limb darkening, so a band that changed is a change of the fit (ADR 0032).
    '''
    import os

    import pandas as pd
    table = pd.read_csv(path, dtype=str).fillna('')
    return [[os.path.basename(c) if os.sep in c else c for c in row] for row in table.values.tolist()]


def jsonable(value, code):
    '''
    A value given to run_retrieval as JSON-able text, the same for the same value wherever the code lives: a path under the code folder
    `code` is made relative to it, an array is a list, a model object is named by its class and a hash of its contents (`state`), a
    function by its name.
    '''
    import numpy as np
    if isinstance(value, np.ndarray):
        return jsonable(value.tolist(), code)
    if isinstance(value, np.generic):
        return jsonable(value.item(), code)
    if isinstance(value, str):
        return value.replace(str(code), '<code>')
    if isinstance(value, (int, float, bool, type(None))):
        return value
    if isinstance(value, (list, tuple)):
        return [jsonable(v, code) for v in value]
    if isinstance(value, dict):
        return {str(k): jsonable(v, code) for k, v in value.items()}
    if hasattr(value, '__qualname__'):                  # a function or a class
        return f'function:{getattr(value, "__qualname__", repr(value))}'
    return f'{type(value).__name__}:{digest_text(state(value))}'


def describe_call(real, args, kwargs, code):
    '''
    The arguments run_retrieval was called with, as a dict of JSON-able values: bound to the real function's signature with every
    default applied (so that "left out" and "given the default" are the same call, and an argument that was given as None
    instead of the default shows). The filter file's path is left out (its content is compared as `filters`).
    '''
    import inspect
    bound = inspect.signature(real).bind(*args, **kwargs)
    bound.apply_defaults()
    out = {name: jsonable(value, code) for name, value in bound.arguments.items()}
    out['filter_info'] = '<filter file>'
    return out


def capture_fit(retrieval, filter_file):
    '''
    What the stopped fit call was about to give TransitFit besides the priors and the curves (ADR 0032): the detrending
    models and limits, the filter bands, the limb-darkening multiplier and the error scaling. `retrieval` is the
    Retrieval whose fit was replaced and `filter_file` the path it was given. Returns a dict for read_state's `fit`.
    '''
    models, limits = retrieval.detrending_models() if hasattr(retrieval, 'detrending_models') \
        else (retrieval.config.detrending_list, retrieval.config.detrending_limits)
    return dict(describe_models(models, limits), filters=read_filters(filter_file),
                ldtk_uncertainty_multiplier=retrieval.config.ldtk_uncertainty_multiplier,
                error_scaling=retrieval.config.error_scaling,
                transitfit_options=retrieval.transitfit_options(),     # what run_retrieval is given besides the files (ADR 0029)
                fitting_mode_used=retrieval.fitting_mode())


def normalise_console(text):
    '''The console of a dry run as a list of lines, with what changes from run to run (folders, times) made constant. Compared line by line.'''
    text = re.sub(r'/[^\s]*/(firefly(?:_runs)?)/', r'<run>/\1/', text)      # the run's folder, and the package's own data
    text = re.sub(r'\d{2}-[A-Z][a-z]{2}-\d{4} \d{2}:\d{2}:\d{2}', '<time>', text)
    return [line.rstrip() for line in text.splitlines()]


def read_state(planet, workdir, log_text, fit=None, call=None):
    '''
    What the pipeline left in `workdir` (the run folder firefly_runs/<planet>/) once it stopped before TransitFit:
    a dict that is written to dry.json. `log_text` is the console output of the run and `fit` what the stopped
    fit call was about to give TransitFit (from describe_models, with the limb-darkening multiplier), or None. Raises
    FileNotFoundError if the priors or data files are missing, which means the run stopped earlier.
    '''
    import pandas as pd
    folder = Path(workdir) / 'firefly_runs' / planet
    priors_path = folder / f'{planet} Priors.csv'
    priors = pd.read_csv(priors_path)
    data = pd.read_csv(folder / 'data_paths.csv')
    curves = [str(p) for p in data['Path']]
    points = int(sum(len(pd.read_csv(p)) for p in curves))
    mode_file = folder / 'fitting_mode.json'
    return {
        'planet': planet,
        'priors': priors.astype(str).values.tolist(),
        'priors_columns': list(priors.columns),
        'priors_hash': digest_text(priors.to_csv(index=False)),
        'n_curves': len(curves), 'n_points': points,
        'curves_hash': digest(curves),
        'filters': sorted({int(f) for f in data['Filter']}),
        # the model each curve is routed to; a curve sent to the wrong one changes nothing else we hash
        'detrending_column': [int(d) for d in data['Detrending']] if 'Detrending' in data else None,
        'fit': fit,
        'call': call,                    # the arguments of the run_retrieval call, bound with their defaults (ADR 0029, step 5)
        'fitting_mode': json.loads(mode_file.read_text())['used'] if mode_file.exists() else (fit or {}).get('fitting_mode_used'),
        'ephemeris_lines': [m.group(1).strip() for m in EPHEMERIS.finditer(log_text)],
        'console': normalise_console(log_text),
    }


def child(args):
    '''Run in the planet's folder: the pipeline up to TransitFit, then dry.json.'''
    sys.path.insert(0, str(Path(args.code).expanduser()))
    import firefly
    try:
        import firefly.prior.archive as archive
    except ImportError:                   # before 0.68.0 (ADR 0078): the code under --code can be older than this tool
        import firefly.archive as archive
    from firefly.config import FitConfig
    from firefly.retrieval import Retrieval
    from firefly.runner import FireflyRun

    class Stop(BaseException):
        pass

    taken, call = {}, {}
    import firefly.retrieval as retrieval_module
    real = retrieval_module.run_retrieval
    code = Path(args.code).expanduser().resolve()

    def stop(*a, **k):                    # in place of TransitFit: what it is given, bound with its defaults, then stop
        call.update(describe_call(real, a, k, code))
        raise Stop

    original_fit = Retrieval.fit

    def fit(self, filter_file):           # the real fit() up to the call: the same options, contexts and seeding as a run
        taken.update(capture_fit(self, filter_file))
        return original_fit(self, filter_file)

    archive.ARCHIVE_FIRST_TIMEOUT = 5
    Retrieval.fit = fit
    retrieval_module.run_retrieval = stop
    config = FitConfig(**json.loads(args.kwargs))
    retrieval = FireflyRun(args.planet, config).pipeline()
    try:
        retrieval.run()
    except Stop:
        pass
    sys.stdout.flush()                    # the log is read below: what is still buffered (the Fitting stage) would be missing from it
    sys.stderr.flush()
    try:
        from firefly import transitfit             # in the package since 0.71.0 (ADR 0083)
    except ImportError:
        import transitfit
    state = read_state(args.planet, os.getcwd(), Path('dry.log').read_text() if Path('dry.log').exists() else '',
                       fit=taken or None, call=call or None)
    state.update(firefly_version=firefly.__version__, firefly_file=firefly.__file__, kwargs=json.loads(args.kwargs),
                 transitfit_version=transitfit.__version__,
                 transitfit_has_folding_fix=hasattr(__import__(f'{transitfit.__name__}.retriever', fromlist=['x']).Retriever,
                                                    '_joint_P_t0'))
    Path('dry.json').write_text(json.dumps(state, indent=1))


def prepare(workdir, data, cache):
    '''Make the planet's folder: a copy of the archive tables, and the shared cache of curves linked in.'''
    folder = Path(workdir) / 'firefly_runs'
    (folder).mkdir(parents=True, exist_ok=True)
    if data and not (folder / 'data').exists():
        shutil.copytree(Path(data).expanduser(), folder / 'data', symlinks=True)
    (folder / 'data').mkdir(exist_ok=True)
    if cache:
        link = folder / 'data' / 'cache'
        if link.is_symlink() or link.exists():
            if link.is_symlink():
                link.unlink()
            else:
                shutil.rmtree(link)
        Path(cache).expanduser().mkdir(parents=True, exist_ok=True)
        link.symlink_to(Path(cache).expanduser())


def run_all(args):
    out = Path(args.out).expanduser()
    planets = args.planets.split(',') if args.planets else PLANETS
    for planet in planets:
        workdir = out / folder_name(planet)
        if (workdir / 'dry.json').exists() and not args.again:
            print(f'{planet}: done already')
            continue
        shutil.rmtree(workdir / 'firefly_runs' / planet, ignore_errors=True)
        prepare(workdir, args.data, args.cache)
        command = [sys.executable, '-I', str(Path(__file__).resolve()), '--child', '--code', args.code,
                   '--planet', planet, '--kwargs', args.kwargs]
        with open(workdir / 'dry.log', 'w') as log:
            code = subprocess.run(command, cwd=workdir, stdout=log, stderr=subprocess.STDOUT, timeout=args.timeout, input=b'y\n' * 5,
                                  env={**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1',
                                       'OMP_NUM_THREADS': '1'}).returncode
        ok = (workdir / 'dry.json').exists()
        print(f'{planet}: {"ok" if ok else "FAILED"} (exit {code})', flush=True)


def load(folder):
    '''{planet: dry.json dict} for the planets of a dry-run folder.'''
    out = {}
    for path in sorted(Path(folder).expanduser().glob('*/dry.json')):
        state = json.loads(path.read_text())
        out[state['planet']] = state
    return out


def row_name(row):
    '''The name of a priors row for the report: the parameter, and the filter if it has one (an empty one may be nan).'''
    filt = row[4]
    return row[0] + (f' filter {filt}' if isinstance(filt, str) and filt not in ('nan', '') else '')


def compare(a, b):
    '''
    Which planets' fit inputs differ between two dry-run folders, as a list of lines. A planet is changed if its
    priors hash or its curves hash differs; for each changed parameter the old and new rows are given. A planet in
    only one folder is listed. The last line counts the planets to refit.
    '''
    A, B = load(a), load(b)
    lines, changed = [], 0
    for planet in sorted(set(A) | set(B)):
        if planet not in A or planet not in B:
            lines.append(f'{planet}: only in {"second" if planet in B else "first"} folder')
            changed += 1
            continue
        x, y = A[planet], B[planet]
        notes = []
        if x['priors_hash'] != y['priors_hash']:
            old = {row_name(r): r[1:4] for r in x['priors']}
            new = {row_name(r): r[1:4] for r in y['priors']}
            for key in sorted(set(old) | set(new)):
                if old.get(key) != new.get(key):
                    notes.append(f'  {key}: {old.get(key)} -> {new.get(key)}')
        if x['curves_hash'] != y['curves_hash'] or x['n_curves'] != y['n_curves']:
            notes.append(f"  curves: {x['n_curves']} curves / {x['n_points']} points -> {y['n_curves']} / {y['n_points']}"
                         ' (the cut or the sampling changed)')
        if x.get('detrending_column') != y.get('detrending_column'):
            notes.append(f"  detrending column: {x.get('detrending_column')} -> {y.get('detrending_column')}")
        if x.get('call') != y.get('call'):
            for key in sorted(set(x.get('call') or {}) | set(y.get('call') or {})):
                if (x.get('call') or {}).get(key) != (y.get('call') or {}).get(key):
                    notes.append(f"  run_retrieval {key}: {(x.get('call') or {}).get(key)} -> {(y.get('call') or {}).get(key)}")
        if x.get('fit') != y.get('fit'):
            for key in sorted(set(x.get('fit') or {}) | set(y.get('fit') or {})):
                if (x.get('fit') or {}).get(key) != (y.get('fit') or {}).get(key):
                    notes.append(f"  {key}: {(x.get('fit') or {}).get(key)} -> {(y.get('fit') or {}).get(key)}")
        if x['fitting_mode'] != y['fitting_mode']:
            notes.append(f"  fitting mode: {x['fitting_mode']} -> {y['fitting_mode']}")
        if x.get('console') != y.get('console') and x.get('console') is not None and y.get('console') is not None:
            import difflib
            diff = [l for l in difflib.unified_diff(x['console'], y['console'], 'first', 'second', n=0, lineterm='') if not l.startswith(('---', '+++', '@@'))]
            notes.append(f'  console: {len(diff)} lines differ' + ''.join(f'\n    {l}' for l in diff[:12]))
        if x['ephemeris_lines'] != y['ephemeris_lines']:
            notes.append(f"  ephemeris lines: {x['ephemeris_lines']} -> {y['ephemeris_lines']}")
        if notes:
            changed += 1
            lines.append(f'{planet}: CHANGED')
            lines += notes
        else:
            lines.append(f'{planet}: same inputs')
    lines.append(f'{changed} of {len(set(A) | set(B))} planets differ and need a refit.')
    return lines


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--code', help='folder holding the firefly package to test')
    p.add_argument('--out', help='folder for the dry runs')
    p.add_argument('--data', help='folder of cached archive tables (firefly_runs/data) copied into each planet folder')
    p.add_argument('--cache', help='folder shared by every run for downloaded curves')
    p.add_argument('--planets', help='comma separated, default the 14 of the scoreboard')
    p.add_argument('--kwargs', default='{}', help='JSON of firefly() arguments to set')
    p.add_argument('--timeout', type=int, default=3600)
    p.add_argument('--again', action='store_true', help='redo planets that have a dry.json')
    p.add_argument('--compare', nargs=2, metavar=('A', 'B'))
    p.add_argument('--child', action='store_true', help=argparse.SUPPRESS)
    p.add_argument('--planet', help=argparse.SUPPRESS)
    args = p.parse_args(argv)
    if args.compare:
        print('\n'.join(compare(*args.compare)))
    elif args.child:
        child(args)
    else:
        if not (args.code and args.out):
            p.error('--code and --out are needed')
        run_all(args)


if __name__ == '__main__':
    main()
