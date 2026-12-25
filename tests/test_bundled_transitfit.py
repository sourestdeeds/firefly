"""ADR 0083: TransitFit is copied into the package from a commit of the fork. Nobody may edit the copy by hand, and nothing may import another TransitFit."""
import ast
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COPY = ROOT / 'firefly' / 'transitfit'
SOURCE = json.loads((COPY / 'SOURCE.json').read_text())
spec = importlib.util.spec_from_file_location('bundle_transitfit', ROOT / 'validation' / 'packaging' / 'bundle_transitfit.py')
bundle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bundle)


def test_every_file_of_the_copy_is_the_forks_but_for_the_listed_lines():
    assert sorted(p.name for p in COPY.glob('*.py')) == sorted(SOURCE['files'])
    for name, wanted in SOURCE['files'].items():
        text = (COPY / name).read_text()
        for old, new in bundle.CHANGES.get(name, []):
            assert text.count(new) == 1, name
            text = text.replace(new, old)
        assert hashlib.sha256(text.encode()).hexdigest() == wanted, f'{name} is not what the fork has at {SOURCE["commit"]}: change the fork and run bundle_transitfit.py'


def test_the_copy_carries_its_licence_its_authors_and_what_was_changed():
    assert 'GNU GENERAL PUBLIC LICENSE' in (COPY / 'LICENSE').read_text()
    assert 'combines P and t0 together' in (COPY / 'MODIFICATIONS.md').read_text()
    assert 'Joshua Hayes' in SOURCE['authors'] and re.fullmatch('[0-9a-f]{40}', SOURCE['commit'])


def test_nothing_in_the_package_imports_another_transitfit():
    """The transitfit 3.4.1 of PyPI, which firefly-tess installs, has the same import name."""
    for path in (ROOT / 'firefly').rglob('*.py'):
        for node in ast.walk(ast.parse(path.read_text(encoding='utf-8'))):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else [node.module or ''] if isinstance(node, ast.ImportFrom) and not node.level else []
            assert not [n for n in names if n.split('.')[0] == 'transitfit'], f'{path}:{node.lineno}'


def test_an_older_transitfit_in_the_same_environment_is_not_used(tmp_path):
    (tmp_path / 'transitfit').mkdir()
    (tmp_path / 'transitfit' / '__init__.py').write_text("raise RuntimeError('the wrong transitfit')")
    code = (f'import sys; sys.path[:0] = [{str(ROOT)!r}, {str(tmp_path)!r}]; import firefly, firefly.supersample as s\n'
            'with s.supersampled({0: 0.02}) as n: print(firefly.transitfit.__version__, n)')
    out = subprocess.run([sys.executable, '-I', '-c', code], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert out.stdout.split() == ['4.3.0', '5']           # the exposure smearing (ADR 0028) reaches the five modules that build models
