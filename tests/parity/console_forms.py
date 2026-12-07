"""
ADR 0018 reworded what a run prints. The parity tests compare stdout, so both sides are reduced here to the
facts each message carries, and every message that is not listed is compared as it is.

Each family has the legacy wording and the current wording, and both become the same canonical line.
A fact that only the current wording has (the total of cadences, the host radius, the plan of the fit) is
dropped from the current side, never invented for the legacy side. tests/test_parity_console.py checks every
family with the real formatting functions of the package, so a change of wording there fails that test and
not silently the parity run.
"""
import re

TABLE = re.compile(r'(?:\+-[-+]*\+\n(?:\|.*\n|\+-[-+]*\+\n)+)')


def cells(table):
    """The rows of a psql table as lists of cells (rules dropped)."""
    return [[c.strip() for c in line.strip().strip('|').split('|')]
            for line in table.split('\n') if line.startswith('|') and set(line) - set('|-+ ')]


def number(text):
    """A cell as a number with 6 significant digits, so '2.45534e+06' and '2455340.1' agree; text stays."""
    try:
        return f'{float(text):.6g}'
    except ValueError:
        return text


def archives(text):
    """Caching/updating/failure lines (legacy) and the 'Archives:' line (current) -> one line per archive."""
    status = {}
    patterns = [
        (r'Caching the (\w+) Exoplanet Archive\.\n', lambda m: status.setdefault(m[1].lower(), ['downloaded', ''])),
        (r'(\w+) Archive is \d+ days old\. Updating\.\n', lambda m: status.setdefault(m[1].lower(), ['updated', ''])),
        (r'Could not download the (\w+) archive \((\w+)\) and no cached copy exists\.\n',
         lambda m: status.__setitem__(m[1].lower(), ['missing', m[2]])),
        (r'Could not update the (\w+) archive \((\w+)\)\. Using the stale cached copy\.\n',
         lambda m: status.__setitem__(m[1].lower(), ['stale', m[2]])),
        (r'(\w+) archive unavailable \(not cached and download failed\)\. Continuing without it\.\n', lambda m: None),
    ]
    first = None
    for pattern, action in patterns:
        for m in list(re.finditer(pattern, text)):
            action(m)
            first = m.start() if first is None else min(first, m.start())
    for pattern, _ in patterns:
        text = re.sub(pattern, '', text)
    m = re.search(r'Archives: (.*)\.\n', text)
    if m:
        first = m.start() if first is None else min(first, m.start())
        for part in m[1].split('; '):
            for key, state in (('downloaded', 'downloaded'), ('updated', 'updated')):
                if part.endswith(f' {key}'):
                    for name in part[:-len(key) - 1].split(', '):
                        status[name.lower()] = [state, '']
            found = re.match(r'(\w+) unavailable, continuing without it \((\w+)\)$', part)
            if found:
                status[found[1].lower()] = ['missing', found[2]]
            found = re.match(r'(\w+) update failed, using the old copy \((\w+)\)$', part)
            if found:
                status[found[1].lower()] = ['stale', found[2]]
        text = text.replace(m[0], '')
    if not status:
        return text
    lines = ''.join(f'archive {n} {s} {e}'.rstrip() + '\n' for n, (s, e) in sorted(status.items()))
    return text[:first] + lines + text[first:]


def target(text):
    """The closest-match warning and 'Target search chose' (legacy), or 'Target: ...' (current)."""
    def legacy(m):
        if m[1]:
            return f'target {m[4]} similarity {m[2]} also {m[3]}\n'
        return f'target {m[4]}\n'
    text = re.sub(r"(?:WARNING! Exact match not found\. Using closest match: '(.+?)' \(similarity: (\d+)%\)\n"
                  r"Other alternatives: (.*)\n)?\nTarget search chose (.+?)\.\n", legacy, text)

    text = re.sub(r"WARNING! Exoplanet '.*?' not found\. Using closest match: '(.+?)' \(similarity: (\d+)%\)\n"
                  r"Other alternatives: (.*)\n", r'target \1 similarity \2 also \3\n', text)    # mast()

    def current(m):
        if m[2]:
            return f'target {m[1]} similarity {m[2]} also {m[3] or ""}\n'
        return f'target {m[1]}\n'
    return re.sub(r"Target: (.+?)(?:, the closest match to '.*?' \((\d+)%\)(?:; also close: (.+?))?)?\.\n", current, text)


def tess_mast(text):
    def facts(name, tic, n, cadence, hlsp):
        return f'mast tess {name} tic {tic} products {n} cadence {number(cadence)} hlsp {hlsp}\n'

    def legacy(m):
        rows = cells(m[5])
        head, body = rows[0], rows[1:]
        cadence = {r[head.index('Cadence')] for r in body}
        hlsp = sorted({r[head.index('HLSP')] for r in body})
        return facts(m[1], m[2], m[3], next(iter(cadence), '0'), ', '.join(hlsp))
    text = re.sub(r"\nSearching MAST for (.+?) \(TIC (\d+)\)\.\n\nQuery from MAST returned (\d+) data products "
                  r"for (.+?) \(TIC \d+\)\.\n\n(" + TABLE.pattern + r")\n", legacy, text)
    return re.sub(r"MAST: (\d+) TESS light curves? for (.+?) \(TIC (\d+)\), (\S+) s cadence, (.+?), sectors? "
                  r"[\d, -]+\.\n(?:" + TABLE.pattern + r")?",
                  lambda m: facts(m[2], m[3], m[1], m[4], m[5]), text)


def jwst_mast(text):
    def facts(name, n, rows):
        return f'mast jwst {name} products {n} ' + '; '.join(sorted(' '.join(r) for r in rows)) + '\n'

    def legacy(m):
        rows = []
        if m[3]:
            table = cells(m[3])
            head = table[0]
            rows = [[r[head.index('Instrument')], r[head.index('Filters')], str(number(r[head.index('Proposal')]))]
                    for r in table[1:]]
        return facts(m[1], m[2], rows)
    text = re.sub(r"\nSearching MAST for JWST observations of (.+?)\.\n\nQuery from MAST returned (\d+) JWST data "
                  r"products for .+?\.\n\n(" + TABLE.pattern + r")?", legacy, text)

    def current(m):
        if m[1]:
            return facts(m[1], 0, [])
        if m[2]:
            return facts(m[2], 1, [[m[3], m[4], number(m[5])]])
        rows = []
        if m[7]:
            table = cells(m[7])
            head = table[0]
            rows = [[r[head.index('Instrument')], r[head.index('Filters')], number(r[head.index('Proposal')])]
                    for r in table[1:]]
        return facts(m[6], len(rows), rows)
    return re.sub(r"MAST: (?:no JWST products for (.+?)\.\n|1 JWST product for (.+?): (\S+) (\S+), proposal (\S+)\.\n|"
                  r"\d+ JWST products for (.+?)\.\n(" + TABLE.pattern + r")?)", current, text)


def cadences(text):
    """Per-file 'Removed N bad cadences.' lines (legacy) and the one 'Quality mask' line (current) -> the total and the files."""
    text = re.sub(r"Quality mask '\w+': removed (\d+) of \d+ cadences \([\d.]+%\) in (\d+) files?(?: \(from [^)]*\))?\.\n",
                  r'removed \1 bad cadences in \2 files\n', text)

    # the legacy printed a line per file, wherever the downloads left it (retry messages come between); the one
    # new line comes after the last file, so the total goes where the last of them was. A run ends where its
    # light curves are split, so a second run in the same process gets its own total.
    def one_run(chunk):
        found = list(re.finditer(r'Removed (\d+) bad cadences\.\n', chunk))
        if not found:
            return chunk
        total = f'removed {sum(int(m[1]) for m in found)} bad cadences in {len(found)} files\n'
        last = found[-1]
        chunk = chunk[:last.start()] + total + chunk[last.end():]
        for m in reversed(found[:-1]):
            chunk = chunk[:m.start()] + chunk[m.end():]
        return chunk
    return ''.join(one_run(c) for c in re.split(r'(?=\n?Splitting up the lightcurves into sep[ae]rate epochs:)', text))


def splitting(text):
    discards = r'(?:Light curve \d+ discarded\n)+'
    text = re.sub(r'\n?Splitting up the lightcurves into sep[ae]rate epochs:\n\n?', 'splitting\n', text)

    def legacy(m):
        return 'discarded ' + ','.join(re.findall(r'Light curve (\d+) discarded', m[0])) + '\n'
    text = re.sub(discards, legacy, text)

    def expand(spec):
        out = []
        for part in spec.split(', '):
            a, _, b = part.partition('-')
            out += range(int(a), int(b or a) + 1)
        return out
    cut = r'Cut \d+ epochs(?: from \d+ files)?: kept \d+, discarded \d+ with no data within \S+ x T14 of a predicted transit \((.*?)\)\.\n'
    return re.sub(r'(?:' + cut + r')+', lambda m: 'discarded ' + ','.join(
        str(i) for s in re.findall(r'epochs ([\d, -]+?)(?=;|\))', m[0]) for i in expand(s)) + '\n', text)


def counts(text):
    text = re.sub(r'\nA total of (\d+) lightcurves? (?:were|was) generated\.\n\nA total of (\d+) lightcurves? will be used\.\n',
                  r'lightcurves generated \1 used \2\n', text)
    text = re.sub(r'Light curves: (\d+) generated, all used\.\n\n', r'lightcurves generated \1 used \1\n', text)
    text = re.sub(r'Light curves: (\d+) generated, (\d+) used \(curve_sample [\d.]+\)\.\n\n',
                  r'lightcurves generated \1 used \2\n', text)
    text = re.sub(r"\nA total of (\d+) lightcurves across (\d+) filter\(s\): \[.*?\]\n",
                  r'lightcurves \1 filters \2\n', text, flags=re.S)
    text = re.sub(r'Light curves: (\d+) in (?:\d+ of )?(\d+) filters?\.\n(?:  .*\n)*\n', r'lightcurves \1 filters \2\n', text)
    return re.sub(r'curve_sample [\d.]+ keeps \d+ of \d+ curves\.\n', '', text)    # the sampled number is new


def ephemeris(text):
    def facts(sigma, n, a, b):
        return f'ephemeris P {sigma} t0 moved {n} epochs from {a} to {b}\n'

    def legacy(m):
        sigma = m[1] if m[1] else ('fixed' if m[0].startswith('No archive') else 'unchanged')
        return facts(sigma, m[2], m[3], m[4])
    text = re.sub(r'(?:Constrained the P prior to sigma = (\S+) d \(archive uncertainty\)\.\n|'
                  r'No archive period uncertainty; fixing P at the archive value\.\n)?'
                  r'Moved the t0 prior from (\S+) to (\S+) \((\d+) epochs\) to sit[ \n]+on the[ \n]+data\.\n',
                  lambda m: facts(m[1] or ('fixed' if m[0].startswith('No archive') else 'unchanged'), m[4], m[2], m[3]),
                  text)

    def current(m):
        sigma = m[2] or ('fixed' if m[1].startswith('P fixed') else 'unchanged')
        return facts(sigma, m[3], m[4], m[5])
    return re.sub(r'Ephemeris priors: (P sigma (\S+) d \(archive uncertainty\)|P fixed at the archive value \(it gives no '
                  r'uncertainty\)|P unchanged); t0 moved (\d+) epochs from (\S+) to (\S+) to sit on the data\.\n',
                  current, text)


def passing(text):
    """Both the legacy TESS message and the plan line (which the legacy multi path never printed) are dropped."""
    text = re.sub(r'\nPassing all the data to TransitFit\.\n\n', '', text)
    return re.sub(r'Passing \d+ curves? in \d+ filters? to TransitFit: nlive \S+, \d+ process(?:es)?\.\n', '', text)


def priors_tables(text):
    """Every table that is left (the priors) as its cells; the a/R* line of the current output is dropped."""
    text = re.sub(r'a = \S+ AU is a/R\* = \S+ for a host radius of \S+ solar radii\.\n', '', text)
    return TABLE.sub(lambda m: ''.join(' | '.join(number(c) for c in row) + '\n' for row in cells(m[0])), text)


FAMILIES = (archives, target, tess_mast, jwst_mast, cadences, splitting, counts, ephemeris, passing, priors_tables)


def canonical(text):
    for family in FAMILIES:
        text = family(text)
    return text
