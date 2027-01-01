"""ADR 0046: the layout of the package. The names that `firefly.console` offered are still offered (they moved into submodules and are re-exported), the pieces of
the console that have no state import nothing from Firefly at the top, and a test that patches the console's state reaches the functions that read it."""
import ast
import os
import re
from pathlib import Path

import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
PACKAGE = os.path.join(ROOT, 'firefly')

# every name that firefly.console offered before the move, public or used by a test, a tool or another module
CONSOLE_NAMES = '''active PinnedStatus pinned light_background firefly_line pinned_status pinned_paused stage waiting progress quiet_known_warnings quiet say_parts say
match_line plural tess_found_line sector_ranges jwst_found_line sector_of quality_mask_line quiet_astroquery curve_table clock sampler_text FireflyBar LdtkSpinner
TransitFitOutput transitfit_output transitfit_figures quiet_progress_bars quiet_ldtk_bars console _waiting _terminals _main _PinnedLine SPINNERS'''.split()


def module_level_firefly_imports(path):
    '''The Firefly modules a file imports at its top level (not inside a function): ["curves", "workers", ...] as written.'''
    tree = ast.parse(open(path, encoding='utf-8').read())
    found = []
    for node in tree.body:
        if isinstance(node, ast.ImportFrom) and node.level > 0:
            found.append(('.' * node.level + (node.module or '')))
        elif isinstance(node, ast.ImportFrom) and node.module and node.module.split('.')[0] == 'firefly':
            found.append(node.module)
        elif isinstance(node, ast.Import):
            found += [a.name for a in node.names if a.name.split('.')[0] == 'firefly']
    return found


def test_every_name_the_console_offered_is_still_there():
    import firefly.console as console
    missing = [n for n in CONSOLE_NAMES if not hasattr(console, n)]
    assert not missing, missing


@pytest.mark.parametrize('module, allowed', [('messages', ['..utils.text']), ('styling', []), ('flicker', []), ('results_block', ['..utils.geometry']), ('sampling', []), ('telling', []),
                                             ('workers', ['..utils.slots', '.messages', '.sampling', '.telling'])])        # two of the others, never the stateful part (ADR 0048)
def test_the_parts_of_the_console_with_no_state_import_only_utils_and_each_other_at_the_top(module, allowed):
    imports = module_level_firefly_imports(os.path.join(PACKAGE, 'console', f'{module}.py'))
    assert imports == allowed, f'{module} imports {imports}: the pure parts of the console must not depend on the rest of the package'


def test_a_patch_of_the_consoles_state_reaches_the_functions_that_read_it(monkeypatch):
    """The reason the stateful part is the package's own __init__ (ADR 0046): tests patch `console` and `pinned` on the module that `say` and `stage` read."""
    import io

    from rich.console import Console

    import firefly.console as look
    out = io.StringIO()
    monkeypatch.setattr(look, 'console', Console(file=out, force_terminal=True, width=60, color_system=None))
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.delenv('FIREFLY_PLAIN', raising=False)
    look.stage('Patched title')
    assert 'Patched title' in out.getvalue()


def test_the_old_top_level_modules_are_gone_not_left_as_copies():
    for name in ('console.py', 'styling.py', 'flicker.py', 'results_block.py', 'workers.py'):
        assert not os.path.exists(os.path.join(PACKAGE, name)), f'firefly_runs/{name} should live in firefly/console/'
    for name in ('paths.py', 'binning.py'):
        assert not os.path.exists(os.path.join(PACKAGE, name)), f'firefly_runs/{name} should live in firefly/utils/'


def test_utils_imports_nothing_from_firefly_anywhere_and_the_console_only_utils():
    """Step 2 of ADR 0046. An import inside a function counts too for utils: it is the bottom of the package."""
    folder = os.path.join(PACKAGE, 'utils')
    files = sorted(n for n in os.listdir(folder) if n.endswith('.py'))
    assert files == ['__init__.py', 'binning.py', 'cache.py', 'constants.py', 'geometry.py', 'jsonable.py', 'paths.py', 'processes.py', 'retry.py', 'rng.py', 'slots.py', 'star.py', 'text.py']
    for name in files:
        for node in ast.walk(ast.parse(open(os.path.join(folder, name), encoding='utf-8').read())):
            modules = [('.' * node.level) + (node.module or '')] if isinstance(node, ast.ImportFrom) else [a.name for a in node.names] if isinstance(node, ast.Import) else []
            # the copy of TransitFit (ADR 0083) counts as a dependency, not as Firefly: it imports nothing from it
            assert not [m for m in modules if (m.startswith('.') or m.split('.')[0] == 'firefly') and m != '..transitfit.retriever'], f'utils/{name} imports {modules}'
    top = module_level_firefly_imports(os.path.join(PACKAGE, 'console', '__init__.py'))
    assert all(m == '.' or not m.startswith('..') or m.startswith('..utils') for m in top), top


def test_analysis_imports_only_utils_and_its_own_files_from_firefly():
    """Step 3 of ADR 0046: the analysis of the curves does not depend on the priors, the missions or the pipeline."""
    folder = os.path.join(PACKAGE, 'analysis')
    for name in sorted(n for n in os.listdir(folder) if n.endswith('.py')):
        found = module_level_firefly_imports(os.path.join(folder, name))
        assert all(m.startswith('..utils.') or (m.startswith('.') and not m.startswith('..')) for m in found), f'analysis/{name} imports {found}'
        assert not os.path.exists(os.path.join(PACKAGE, name)) or name == '__init__.py'


def test_the_data_folder_is_still_the_one_shipped_with_the_package():
    from firefly.utils.paths import DATA_DIR
    assert os.path.samefile(DATA_DIR, os.path.join(PACKAGE, 'data')) and os.path.exists(os.path.join(DATA_DIR, 'Filters', 'TESS_filter.csv'))


def test_the_parts_of_the_retrieval_do_not_import_each_other():
    """ADR 0078: they meet in the class, through `self`, and nowhere else."""
    folder = os.path.join(PACKAGE, 'retrieval')
    parts = {'inputs', 'ephemeris', 'checks', 'output'}
    assert {n[:-3] for n in os.listdir(folder) if n.endswith('.py')} == parts | {'__init__'}
    for part in parts:
        found = [n.module or '' for n in ast.walk(ast.parse(open(os.path.join(folder, f'{part}.py')).read())) if isinstance(n, ast.ImportFrom)]
        assert all(n.level == 2 for n in ast.walk(ast.parse(open(os.path.join(folder, f'{part}.py')).read())) if isinstance(n, ast.ImportFrom) and n.level), part
        assert not any(m.split('.')[0] == 'retrieval' for m in found), part


def test_no_method_of_the_retrieval_is_defined_twice():
    from firefly.retrieval import Retrieval
    seen = {}
    for c in Retrieval.__mro__[:-1]:
        for name, value in vars(c).items():
            if callable(value):
                assert name not in seen, f'{name} is in {seen.get(name)} and {c.__name__}'
                seen[name] = c.__name__
    assert len(seen) > 55


def test_no_file_of_the_package_is_too_long():
    """800 lines: the one that had 1,609 grew with every feature."""
    for folder, _, names in os.walk(PACKAGE):
        for n in names:
            if n.endswith('.py') and os.path.basename(folder) != 'transitfit':             # the copy of TransitFit is not ours to divide (ADR 0083)
                assert sum(1 for _ in open(os.path.join(folder, n), encoding='utf-8')) <= 800, n


def test_nothing_in_the_package_writes_to_the_folder_named_as_the_package():
    '''ADR 0088: a run writes to firefly_runs/. A path into firefly/ would put output beside, or among, the code.'''
    old = re.compile(r"""(?<![\w./-])firefly/(data/(?![Tt]arget)|queue|velocities/|plots|ttv|jwst/|Exception|<|\{)|['"]firefly['"], ?['"](data|queue|velocities)|['"]firefly/['"]""")
    package = Path(PACKAGE)
    found = [f'{p.relative_to(package)}:{n}' for p in package.rglob('*.py') if 'transitfit' not in p.parts
             for n, line in enumerate(p.read_text().splitlines(), 1) if old.search(line)]
    assert not found, found

