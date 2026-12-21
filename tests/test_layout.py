"""ADR 0046: the layout of the package. The names that `firefly.console` offered are still offered (they moved into submodules and are re-exported), the pieces of
the console that have no state import nothing from Firefly at the top, and a test that patches the console's state reaches the functions that read it."""
import ast
import os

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


@pytest.mark.parametrize('module, allowed', [('messages', []), ('styling', []), ('flicker', []), ('results_block', []), ('sampling', []),
                                             ('workers', ['.messages', '.sampling'])])        # two of the others, never the stateful part (ADR 0048)
def test_the_parts_of_the_console_with_no_state_import_nothing_from_firefly_at_the_top(module, allowed):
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
        assert not os.path.exists(os.path.join(PACKAGE, name)), f'firefly/{name} should live in firefly/console/'
