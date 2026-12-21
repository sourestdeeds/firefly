"""
The sentences and tables of a run, built from data and printed by nobody here (ADR 0046): no state and no printing, so that they can be tested without a
terminal and used from anywhere. `firefly.console` offers every name below as well.
"""
import re


def match_line(query, highest, ratios):
    '''
    The one line that says which planet a name was matched to. `highest` is (name, score) of the best match
    and `ratios` every (name, score), best first, as ArchiveCatalog.search gives them. An exact match is
    only named; otherwise the line says what it was matched from, how close, and the next three.
    '''
    name, score = highest
    if score == 100:
        return f'Target: {name}.'
    also = ', '.join(f'{n} ({s}%)' for n, s in ratios[1:4])
    return (f"Target: {name}, the closest match to '{query}' ({score}%)"
            + (f'; also close: {also}.' if also else '.'))


def plural(n, word, many=None):
    '''"1 light curve", "3 light curves" (`many` for an irregular plural).'''
    return f'{n} {word if n == 1 else (many or word + "s")}'


def tess_found_line(exoplanet, tic, cadence, hlsp, sectors):
    '''The one line for the TESS light curves MAST returned.'''
    sectors = sorted(int(s) for s in sectors)
    return (f'MAST: {plural(len(sectors), "TESS light curve")} for {exoplanet} (TIC {tic}), '
            f'{cadence:g} s cadence, {hlsp}, sector{"" if len(sectors) == 1 else "s"} {sector_ranges(sectors)}.')


def sector_ranges(sectors):
    '''[1, 2, 3, 7] -> "1-3, 7".'''
    from ..curves import ranges           # a helper of curves.py; ADR 0046 step 2 moves it to utils/
    return ranges(sectors)


def jwst_found_line(exoplanet, found):
    '''The one line for the JWST products MAST returned (`found` is a DataFrame), or the count if several.'''
    if found.empty:
        return f'MAST: no JWST products for {exoplanet}.'
    if len(found) == 1:
        row = found.iloc[0]
        return (f'MAST: 1 JWST product for {exoplanet}: {row["instrument_name"]} {row["filters"]}, '
                f'proposal {row["proposal_id"]}.')
    return f'MAST: {len(found)} JWST products for {exoplanet}.'


def sector_of(path):
    '''"sector 50" from a TESS light curve's file name (...-s0050-...), or None.'''
    m = re.search(r'-s(\d{4})-', str(path))
    return f'sector {int(m[1])}' if m else None


def quality_mask_line(records, bitmask):
    '''
    What the quality mask removed, over every file together. `records` is a list of (label, removed, total) per
    file. Gives the totals, the share and, if there are several files, the lowest and highest share of one file.
    '''
    removed = sum(r for _, r, _ in records)
    total = sum(t for _, _, t in records)
    share = 100 * removed / total if total else 0.
    line = (f"Quality mask '{bitmask}': removed {removed} of {total} cadences ({share:.1f}%) "
            f"in {plural(len(records), 'file')}")
    shares = [(100 * r / t, label) for label, r, t in records if t]
    if len(shares) > 1:
        low, high = min(shares), max(shares)
        line += f' (from {low[0]:.1f}% in {low[1]} to {high[0]:.1f}% in {high[1]})'
    return line + '.'


def curve_table(rows, n_filters=None):
    '''
    The lines that list the curves of a run by filter. `rows` is a list of (label, curves, points) for the
    filters that have curves and `n_filters` the number of filters the run asked for (default: the same).
    Columns are aligned to the longest label, capped at 34 characters so that the lines stay under 80 columns.
    '''
    n_filters = len(rows) if n_filters is None else n_filters
    width = min(34, max(len(label) for label, _, _ in rows))
    of = f'{len(rows)} of {n_filters}' if len(rows) != n_filters else f'{n_filters}'
    lines = [f'Light curves: {sum(c for _, c, _ in rows)} in {of} filter{"" if n_filters == 1 else "s"}.']
    for label, curves, points in rows:
        shown = label if len(label) <= width else label[:width - 1] + '~'
        lines.append(f'  {shown:<{width}}  {plural(curves, "curve"):>9}  {points:>6} points')
    return lines


def clock(seconds):
    '''73 -> "1:13", 4000 -> "1:06:40".'''
    seconds = int(max(seconds, 0))
    hours, rest = divmod(seconds, 3600)
    minutes, secs = divmod(rest, 60)
    return f'{hours}:{minutes:02d}:{secs:02d}' if hours else f'{minutes}:{secs:02d}'


def sampler_text(n, total, elapsed, postfix, place=''):
    '''
    The line a nested-sampling bar shows, from iterations done `n`, the estimated total (or None while there is none, ADR 0048),
    seconds `elapsed`, dynesty's postfix string ("bound: 3 | nc: 2 | eff(%): 1.9 | logz: -2864.6 | dlogz: 651.1 > 0.8") and the
    `place` in the fit ("Batch 2/5"), if there is more than one batch or filter.
    Short enough for 80 columns with the spinner in front, so that dlogz, the number that says how near the end is,
    is not cut off.
    '''
    known = bool(total and total > n and n >= 500)      # early on an estimate of the total is wild
    name = place or 'Sampling'
    parts = [f'{name} {100 * n / total:.0f}%' if known else name,
             f'{n:,} it' if known or place else f'{n:,} iterations', clock(elapsed) + ('' if place else ' elapsed')]
    if known and elapsed > 0:
        parts.append(f'{clock(elapsed * (total - n) / n)} left')
    dlogz = re.search(r'dlogz:\s*([-\d.eE+]+)\s*>\s*([-\d.eE+]+)', postfix)
    if dlogz:
        parts.append(f'dlogz {float(dlogz[1]):.3g} → {float(dlogz[2]):.2g}')
    return ' · '.join(parts)


def batches_text(done, total, running, elapsed, left, iterations=0):
    '''
    The parts of the line for batches sampled in several processes: how many of `total` (0 if not known yet) are done and how far
    those `running` are (a list of fractions, None for one that cannot say yet; until one can, the `iterations` of the most advanced),
    seconds `elapsed` and seconds `left` (or None).
    ["Sampling batches: 2 of 5 done, 3 at 41-83%", "43:51 elapsed", "about 5:10 left"]
    '''
    first = f'Sampling batches: {done}{f" of {total}" if total else ""} done'
    if running:
        known = sorted(round(100 * f) for f in running if f is not None)
        spread = '' if not known else f'{known[0]}%' if known[0] == known[-1] else f'{known[0]}-{known[-1]}%'
        first += f', {len(running)} ' + ((f'running ({iterations:,} it)' if iterations else 'running') if not known else f'at {spread}' if len(known) == len(running) else f'running (to {known[-1]}%)')
    parts = [first, f'{clock(elapsed)} elapsed']
    if left is not None:
        parts.append(f'about {clock(left)} left')
    return parts
