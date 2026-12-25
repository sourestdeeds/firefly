"""
docs/literature.md is the one index of every paper read. Every arXiv id cited anywhere in the docs, the code or the
tests has a row there, so a paper cannot be used without being recorded (CLAUDE.md, "Starting a new feature").
"""
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / 'docs' / 'literature.md'
# an id: YYMM.NNNN or YYMM.NNNNN with a real year and month, not part of a longer number; or an old-style one
ID = re.compile(r'(?<![\d.])((?:0[7-9]|1\d|2[0-6])(?:0[1-9]|1[0-2])\.\d{4,5})(?!\d)|astro-ph/\d{7}')
PREFIXED = re.compile(r'arXiv:\s*((?:0[7-9]|1\d|2[0-6])(?:0[1-9]|1[0-2])\.\d{4,5})(?!\d)')


def ids_in(text, pattern):
    return {m.group(1) or m.group(0) for m in pattern.finditer(text)}


def cited():
    found = {}
    files = [ROOT / 'README.md', ROOT / 'CLAUDE.md']
    for folder in ('docs', 'firefly', 'examples', 'validation', 'tests', '.claude'):
        files += [p for p in (ROOT / folder).rglob('*') if p.suffix in ('.md', '.py') and 'fixtures' not in p.parts and (ROOT / 'firefly' / 'transitfit') not in p.parents]
    for path in files:
        if path == INDEX or path == Path(__file__):
            continue
        for i in ids_in(path.read_text(errors='ignore'), ID):
            found.setdefault(i, set()).add(str(path.relative_to(ROOT)))
    register = ROOT / 'docs' / 'reference-values.csv'
    for i in ids_in(register.read_text(errors='ignore'), PREFIXED):      # the register cites its sources as "arXiv:<id>"
        found.setdefault(i, set()).add('docs/reference-values.csv')
    return found


def test_every_arxiv_id_cited_in_the_repo_has_a_row_in_the_literature_index():
    indexed = ids_in(INDEX.read_text(), ID)
    missing = {i: sorted(where)[:3] for i, where in cited().items() if i not in indexed}
    assert not missing, f'add a row to docs/literature.md for: {missing}'


def test_the_index_rows_say_how_each_paper_was_read():
    rows = [l for l in INDEX.read_text().splitlines() if l.startswith('| ') and ID.search(l.split('|')[1])]
    assert len(rows) >= 50
    words = ('raw', 'agent', 'register', 'id only')
    bad = [l.split('|')[1].strip() for l in rows if not any(w in l.split('|')[3] for w in words)]
    assert not bad, f'say how it was read (raw, agent, register or id only): {bad}'
