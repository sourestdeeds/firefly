"""
Run a case against a copy of a package tree and reduce what it produced to a
{name: content} dictionary that can be compared.

The package is copied into the run folder under the name `firefly`, so both trees
are imported identically and anything they write inside the package is captured.
"""
import io
import os
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LEGACY = REPO / 'legacy' / 'firefly_legacy.tar.gz'
CURRENT = REPO / 'firefly'
RUNS = Path(os.environ.get('FIREFLY_PARITY_RUNS', '~/DEV/firefly-runs/parity')).expanduser()

DATE = re.compile(r'\d{2}-[A-Z][a-z]{2}-\d{4}[ _]\d{2}:\d{2}:\d{2}')


def place_package(source, pkg):
    '''
    Put a package tree at `pkg`. The legacy tarball holds code only: its data
    folder was identical to the current one, which is copied in.
    '''
    ignore = shutil.ignore_patterns('__pycache__', '.DS_Store')
    if source != LEGACY:
        shutil.copytree(source, pkg, ignore=ignore)
        return
    with tarfile.open(LEGACY) as archive:
        pkg.parent.mkdir(parents=True, exist_ok=True)
        archive.extractall(pkg.parent, filter='data')
    (pkg.parent / 'firefly_legacy').rename(pkg)
    shutil.copytree(CURRENT / 'data', pkg / 'data', ignore=ignore)


def run_case(source, case, side):
    """side is 'a' or 'b': both folder names have the same length on purpose."""
    root = RUNS / case / side
    shutil.rmtree(root, ignore_errors=True)
    pkg = root / 'pkg' / 'firefly'
    place_package(source, pkg)
    before = {p.relative_to(pkg): p.stat().st_mtime_ns for p in pkg.rglob('*') if p.is_file()}
    work = root / 'work'
    work.mkdir()
    env = dict(os.environ, MPLBACKEND='Agg', COLUMNS='500', PYTHONHASHSEED='0', TZ='UTC',
               PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='', OMP_NUM_THREADS='')
    command = [sys.executable, '-I', '-B']
    if os.environ.get('FIREFLY_PARITY_COVERAGE'):
        # Which lines do the cases reach, in old (a) and new (b)? See README.md.
        command += ['-m', 'coverage', 'run', '--parallel-mode', '--branch',
                    f'--source={pkg}', f'--data-file={RUNS}/coverage-{side}']
    proc = subprocess.run(
        command + [str(HERE / 'driver.py'), str(root / 'pkg'), case, str(work)],
        env=env, capture_output=True, text=True, timeout=600)
    (root / 'stdout.txt').write_text(proc.stdout)
    (root / 'stderr.txt').write_text(proc.stderr)
    if proc.returncode or not (work / 'result.txt').exists():
        raise RuntimeError(f'{case}: driver failed\n{proc.stderr[-4000:]}')

    def clean(text):
        text = text.replace(str(root), '<ROOT>')
        return DATE.sub('<DATE>', text)

    out = {'stdout': clean(_without_traceback(proc.stdout))}
    for path in sorted(work.rglob('*')):
        name = clean(str(path.relative_to(work)))
        if path.is_dir():
            out[name + '/'] = ''
        else:
            _add(out, name, path.read_bytes(), clean)
    # anything Firefly wrote inside its own package
    for path in sorted(pkg.rglob('*')):
        rel = path.relative_to(pkg)
        if path.is_file() and before.get(rel) != path.stat().st_mtime_ns:
            _add(out, f'<package>/{rel}', path.read_bytes(), clean)
    return out


def _without_traceback(text):
    """Tracebacks name files and line numbers, which differ by design."""
    text = re.sub(r'Traceback \(most recent call last\):\n(?:[ \t].*\n|\n)*', '<traceback> ', text)
    return text


def _add(out, name, raw, clean):
    if name.endswith('.zip'):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            out[name] = ''
            for member in sorted(z.namelist()):
                _add(out, f'{name}!{clean(member)}', z.read(member), clean)
    elif name.endswith(('.png', '.jpg')) and raw[:4] in (b'\x89PNG', b'\xff\xd8\xff\xe0'):
        from PIL import Image
        Image.MAX_IMAGE_PIXELS = None
        image = np.asarray(Image.open(io.BytesIO(raw)).convert('RGBA'))
        out[name] = (image.shape, image.tobytes())
    elif name.endswith(('.gz', '.xz')):
        import gzip
        import lzma
        data = (gzip if name.endswith('.gz') else lzma).decompress(raw)
        out[name] = clean(data.decode(errors='replace'))
    elif name.endswith('traceback.txt'):
        lines = raw.decode().strip().splitlines()
        out[name] = clean(lines[-1] if lines else '')
    else:
        try:
            out[name] = clean(raw.decode())
        except UnicodeDecodeError:
            out[name] = raw


def differences(a, b):
    found = [f'only in legacy: {k}' for k in sorted(set(a) - set(b))]
    found += [f'only in current: {k}' for k in sorted(set(b) - set(a))]
    for key in sorted(set(a) & set(b)):
        if a[key] != b[key]:
            detail = ''
            if isinstance(a[key], str) and isinstance(b[key], str):
                import difflib
                detail = '\n' + '\n'.join(list(difflib.unified_diff(
                    a[key].splitlines(), b[key].splitlines(), lineterm='', n=1))[:30])
            found.append(f'differs: {key}{detail}')
    return found
