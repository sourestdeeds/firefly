"""
What the end of a TESS-only run leaves behind, for ADR 0029 (one pipeline): the dry run stops at TransitFit and does not see this.

Takes a finished run's zip (the planet's folder as zip_target made it), puts it back as <scratch>/firefly_runs/<planet>, runs the Retrieval's
post-processing of the code given (`--code`, a worktree or snapshot) in that folder with the config the run had, and writes `tree.json`:
the console of the Results stage and of the end, and every file under the scratch `firefly_runs/` folder (path, size, and a hash of the contents for text files), the returned archive name with its
timestamp made constant, and the row `append_summary` added to firefly_runs/data/spear.csv with its Date removed. Two such outputs are compared
with `--compare A B`. Images are compared by presence and by their size in pixels, not byte for byte (matplotlib output carries no
guarantee). `--kwargs` is the FitConfig of the run (default: the TESS-only default).

    python -I post_process_compare.py --code ~/DEV/firefly-snap-034-2 --zip '<run zip>' --planet 'WASP-4 b' --out /tmp/pp/base
    python -I post_process_compare.py --code <worktree> --zip '<run zip>' --planet 'WASP-4 b' --out /tmp/pp/new
    python -I post_process_compare.py --compare /tmp/pp/base /tmp/pp/new
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dry_run import normalise_console  # noqa: E402

TEXT = ('.csv', '.txt', '.json', '.log')
STAMP = re.compile(r'\d{2}-[A-Z][a-z]{2}-\d{4} \d{2}:\d{2}:\d{2}')


def tree(root):
    '''{relative path: description} of every file under root: text files by hash, images by size, the rest by size.'''
    out = {}
    for path in sorted(Path(root).rglob('*')):
        if not path.is_file():
            continue
        name = str(path.relative_to(root))
        name = STAMP.sub('<time>', name)
        if path.suffix in TEXT and path.stat().st_size < 50_000_000:
            text = STAMP.sub('<time>', path.read_text(errors='replace'))
            out[name] = 'text ' + hashlib.sha1(text.encode()).hexdigest()
        elif path.suffix in ('.png', '.jpg', '.jpeg'):
            from PIL import Image
            with Image.open(path) as im:
                out[name] = f'image {im.size[0]}x{im.size[1]}'
        elif path.suffix == '.zip':                      # the archive the run leaves: its members are what the user gets
            import tempfile
            with tempfile.TemporaryDirectory() as scratch, zipfile.ZipFile(path) as z:
                z.extractall(scratch)
                for member, what in tree(scratch).items():
                    out[f'{name}!{member}'] = what
        else:
            out[name] = f'file {path.stat().st_size}'
    return out


def child(args):
    sys.path.insert(0, str(Path(args.code).expanduser()))
    import firefly
    from firefly.config import FitConfig
    from firefly.runner import FireflyRun
    config = FitConfig(**json.loads(args.kwargs))
    run = FireflyRun(args.planet, config)
    retrieval = run.pipeline()
    transits = int(args.transits)
    post = retrieval.post_process
    import inspect
    names = list(inspect.signature(post).parameters)
    labels_file = Path(f'firefly_runs/{args.planet}/filter_labels.csv')
    if hasattr(retrieval, 'chosen_missions') and labels_file.exists():        # a multi-mission run: the labels are in the folder, the owner of each is its mission
        import pandas as pd
        labels = pd.read_csv(labels_file)['label'].tolist()
        owners = [next(m for m in retrieval.chosen_missions() if label.upper().startswith(m.name.upper())) for label in labels]
    else:                                              # a TESS-only run, which writes no label file (ADR 0029, step 5: one class, owners unused for it)
        labels, owners = ['TESS'], [None]
    # the Results stage of run(), then the end (ADR 0029, step 5: what the user reads after the fit is part of what is compared)
    if hasattr(retrieval, 'check_fold'):
        retrieval.check_fold(labels, transits)
    retrieval.check_inclination()
    retrieval.check_curve_levels(labels)
    retrieval.show_results(labels)
    if names == ['labels', 'owners']:
        archive = post(labels, owners)
    elif names == ['transits']:                       # before step 3 of ADR 0029
        archive = post(transits)
    else:
        archive = post(labels, owners, transits)
    Path('result.json').write_text(json.dumps({'archive': STAMP.sub('<time>', str(archive)), 'version': firefly.__version__}))


def run(args):
    out = Path(args.out).expanduser()
    shutil.rmtree(out, ignore_errors=True)
    (out / 'firefly_runs').mkdir(parents=True)
    zipfile.ZipFile(args.zip).extractall(out / 'firefly_runs')
    (out / 'firefly_runs' / 'data').mkdir(exist_ok=True)
    if args.data:
        shutil.copytree(Path(args.data).expanduser(), out / 'firefly_runs' / 'data', dirs_exist_ok=True)
    env = {**os.environ, 'OPENBLAS_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OMP_NUM_THREADS': '1', 'MPLBACKEND': 'Agg'}
    command = [sys.executable, '-I', str(Path(__file__).resolve()), '--child', '--code', args.code, '--planet', args.planet,
               '--kwargs', args.kwargs, '--transits', str(args.transits)]
    done = subprocess.run(command, cwd=out, capture_output=True, text=True, env=env)
    (out / 'child.log').write_text(done.stdout + done.stderr)
    state = json.loads((out / 'result.json').read_text()) if (out / 'result.json').exists() else {'archive': None}
    summary = out / 'firefly_runs' / 'data' / 'spear.csv'
    state['console'] = normalise_console(done.stdout + done.stderr)
    state['spear_last_row'] = None
    if summary.exists():
        import csv
        rows = list(csv.DictReader(summary.open()))
        if rows:
            state['spear_last_row'] = {k: ('<date>' if k == 'Date' else v) for k, v in rows[-1].items()}
    state['tree'] = tree(out / 'firefly_runs')
    (out / 'tree.json').write_text(json.dumps(state, indent=1))
    print(f'{args.out}: exit {done.returncode}, {len(state["tree"])} files, archive {state["archive"]}')


def compare(a, b):
    A, B = (json.loads((Path(x).expanduser() / 'tree.json').read_text()) for x in (a, b))
    lines = []
    for key in ('archive', 'spear_last_row'):
        if A.get(key) != B.get(key):
            lines.append(f'{key}: {A.get(key)} -> {B.get(key)}')
    if A.get('console') != B.get('console'):
        import difflib
        diff = [l for l in difflib.unified_diff(A.get('console') or [], B.get('console') or [], 'first', 'second', n=0, lineterm='')
                if not l.startswith(('---', '+++', '@@'))]
        lines.append(f'console: {len(diff)} lines differ' + ''.join(f'\n    {l}' for l in diff[:20]))
    for name in sorted(set(A['tree']) | set(B['tree'])):
        x, y = A['tree'].get(name), B['tree'].get(name)
        if x != y:
            lines.append(f'{name}: {x} -> {y}')
    print('\n'.join(lines) if lines else 'identical')
    return not lines


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--code')
    p.add_argument('--zip')
    p.add_argument('--planet')
    p.add_argument('--out')
    p.add_argument('--data', default=None, help='a folder of archive tables to copy to firefly_runs/data (optional)')
    p.add_argument('--kwargs', default='{}')
    p.add_argument('--transits', default=121)
    p.add_argument('--compare', nargs=2)
    p.add_argument('--child', action='store_true')
    args = p.parse_args()
    if args.child:
        child(args)
    elif args.compare:
        sys.exit(0 if compare(*args.compare) else 1)
    else:
        run(args)
