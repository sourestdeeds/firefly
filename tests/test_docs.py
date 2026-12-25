"""
The documentation site (ADR 0043) cannot drift from the code on the points the acceptance test names: every `firefly()` argument
is documented in the docstring that the site's argument reference is built from, every mission and every environment variable the
package reads has its place on a page, and every warning prefix the code prints is listed. Reads files only; no build, no network.
"""
import dataclasses
import inspect
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)        # the code beside these docs, not another copy that is installed

import firefly  # noqa: E402
from firefly.config import FitConfig  # noqa: E402
from firefly.missions import MISSIONS  # noqa: E402

DOCS = os.path.join(ROOT, 'docs')


def page(*parts):
    with open(os.path.join(DOCS, *parts), encoding='utf-8') as f:
        return f.read()


def documented_parameters(doc):
    """The names that head an entry of the Parameters section of a numpy docstring (a line indented one level, with or without ' : type')."""
    section = doc.split('Parameters\n    ----------\n', 1)[1]
    names = set()
    for line in section.splitlines():
        if line.startswith('    ') and not line.startswith('     ') and line.strip():
            names |= set(re.split(r',\s*', line.split(' : ')[0].strip()))
    return names


def test_every_fitconfig_field_is_in_the_firefly_docstring():
    documented = documented_parameters(firefly.firefly.__doc__)
    missing = [f.name for f in dataclasses.fields(FitConfig) if f.name not in documented]
    assert not missing, f'not an entry of the firefly() docstring, so not on the site: {missing}'


def test_every_firefly_argument_is_a_fitconfig_field_or_the_target():
    arguments = set(inspect.signature(firefly.firefly).parameters) - {'targets'}
    fields = {f.name for f in dataclasses.fields(FitConfig)}
    assert arguments <= fields, sorted(arguments - fields)


def test_every_mission_is_on_the_missions_page():
    text = page('reference', 'missions.md')
    assert all(f"`'{name}'`" in text for name in MISSIONS), [n for n in MISSIONS if f"`'{n}'`" not in text]


def test_every_environment_variable_the_package_reads_is_documented():
    names = set()
    package = os.path.join(ROOT, 'firefly')
    for folder, _, files in os.walk(package):
        for name in files:
            if name.endswith('.py'):
                with open(os.path.join(folder, name), encoding='utf-8') as f:
                    names |= set(re.findall(r"os\.environ(?:\.get|\.pop)?[\[(]\s*'([A-Z_]+)'", f.read()))
                    f.seek(0)
                    names |= set(re.findall(r"^ENV = '([A-Z_]+)'", f.read(), re.M))
    text = page('reference', 'environment.md')
    missing = sorted(n for n in names if n not in text)
    assert names and not missing, missing


def test_every_warning_prefix_is_in_the_warnings_page():
    stems = set()
    for folder, _, files in os.walk(os.path.join(ROOT, 'firefly')):
        if os.path.basename(folder) == 'transitfit':            # the copy of TransitFit: its messages go to transitfit.log (ADR 0083)
            continue
        for name in files:
            if name.endswith('.py'):
                with open(os.path.join(folder, name), encoding='utf-8') as f:
                    stems |= set(re.findall(r"print\(f?['\"](Warning: [A-Za-z' ]{12})", f.read()))
    text = page('reference', 'warnings.md').lower()
    missing = sorted(s for s in stems if s.lower()[:20] not in text)
    assert stems and not missing, missing


def test_every_adr_is_reachable():
    index = page('adr', 'README.md')
    adrs = [n for n in os.listdir(os.path.join(DOCS, 'adr')) if re.match(r'\d{4}-.*\.md$', n)]
    assert adrs and [n for n in adrs if f'({n})' not in index] == []
