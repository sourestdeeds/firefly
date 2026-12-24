"""
The block that ends a run: the fit beside the archive's value (ADR 0038).

It uses `summary_output.csv`, the medians of `posterior.csv` in place of TransitFit's highest-likelihood values where there are any (ADR 0065), and what the priors were built from. A difference is coloured only where the
archive gives an error for that value (the inclination, for most planets): amber when the fit and the archive are more than 3 sigma
apart, with the two errors added, green otherwise. Where it gives none, the difference is in the fit's own error, dim, with no colour:
a fit's formal error can be far too small (WASP-18 b's was 30 times), and the archive's value is one published solution, not the
truth. Every number is in the text as well as the colour.
"""
import math

import pandas as pd

from ..utils.geometry import impact_parameter

SOURCES = {'nasa': 'NASA', 'eu': 'EU', 'org': 'ORG', 'oec': 'OEC', 'spearnet': 'SPEARNET', 'all': 'archive'}
SIGMA_LIMIT = 3.0
NAMES = 16, 24           # columns for the names: the usual number, and the most that leaves a row under 80


def digits(error):
    '''Decimal places that show two significant figures of `error` (at least 0).'''
    return max(0, 1 - math.floor(math.log10(error))) if error and error > 0 else 3


def value(v, e=None, unit='', figures=8):
    '''
    "0.15836 ± 0.00026" (two figures of the error), or the value alone with `figures` significant figures when there is no error. `e` can be (lower, upper): then
    "4.32 +0.38 −0.52", or the ± form where the two are the same to those figures.
    '''
    if isinstance(e, tuple):
        low, high = e
        if not (low > 0 and high > 0):
            return value(v, max(e), unit, figures)
        d = digits(min(e))
        if f'{low:.{d}f}' != f'{high:.{d}f}':
            return f'{v:.{d}f} +{high:.{d}f} −{low:.{d}f}{unit}'
        e = low
    if e is None or not e > 0:
        return f'{v:.{figures}g}{unit}'               # no error to say how many figures: `figures`, trimmed
    d = digits(e)
    return f'{v:.{d}f} ± {e:.{d}f}{unit}'


def read_fit(path):
    '''The rows of a summary_output.csv as {parameter: [(filter, best, error or None)]}; a parameter with no error ('-') has None.'''
    out = {}
    table = pd.read_csv(path, dtype=str)
    for _, row in table.iterrows():
        try:
            best = float(row['Best'])
        except (TypeError, ValueError):
            continue
        try:
            err = float(row['Error'])
        except (TypeError, ValueError):
            err = None
        out.setdefault(row['Parameter'], []).append((row['Filter'], best, err))
    return out


def difference(fit, error, archive, archive_error):
    '''
    (sigma, role): the fit minus the archive in sigma, and 'warn', 'good' or 'dim'. Colour only if the archive gave an error. Of an `error` that is (lower, upper) the side
    towards the archive counts.
    '''
    if isinstance(error, tuple):
        error = error[0] if archive < fit else error[1]
    if error is None or not error > 0:
        return None, 'dim'
    if archive_error and archive_error > 0:
        sigma = (fit - archive) / math.hypot(error, archive_error)
        return sigma, ('warn' if abs(sigma) > SIGMA_LIMIT else 'good')
    return (fit - archive) / error, 'dim'


def block(path, archive, source='archive', labels=('TESS',), archive_name='archive', posterior=None):
    '''
    The lines of the block as lists of (text, role) parts. `path` is summary_output.csv, `archive` a dict of what the archive says:
    'a/R*', 'inc' and 'Rp/R*' each as (value, error or None); `labels` names the filters in order, and the archive's Rp/R* is shown against
    TESS's only. `posterior` is what `analysis.posterior.read_posterior` returns: its medians and errors are shown in place of the file's. Roles: 'dim', 'bold', 'good', 'warn', 'note' or '' for none.
    '''
    fit, posterior = read_fit(path), posterior or {}

    def middle(name, row):
        '''(filter, median, (lower, upper)) where the posterior has the parameter, else the row of the file.'''
        found = posterior.get((name, str(row[0])))
        return (row[0], found[0], found[1:]) if found else row

    a, inc = middle('a/r*', fit['a/r*'][0]), middle('inc', fit['inc'][0])
    names = [f'Rp/R* ({label})' for label in labels] if len(labels) > 1 else []
    wide = max([NAMES[0]] + [len(n) + 1 for n in names if len(n) < NAMES[1]])          # a longer name has a line of its own
    lines = [[(f'{"":{wide}}{"fit":<26}{archive_name:<20}difference', 'dim')]]

    def row(name, best, err, unit='', arch=None, decimals=None):
        if len(name) >= wide:
            lines.append([(name, 'dim')])
            name = ''
        parts = [(f'{name:<{wide}}', 'dim'), (f'{value(best, err, unit) + "  ":<26}', 'bold')]
        if arch is None:
            return lines.append(parts)
        if (arch[1] is None or not arch[1] > 0) and err:
            text = f'{arch[0]:.{digits(min(err) if isinstance(err, tuple) else err)}f}{unit}'     # no archive error: the fit's decimals, so the columns line up
        else:
            text = value(arch[0], arch[1], unit, figures=4)   # a catalogue number with no error is not eight figures
        sigma, role = difference(best, err, arch[0], arch[1])
        parts.append((f'{text:<20}', 'dim'))
        if sigma is not None:
            parts.append((f'{sigma:+.1f} σ'.replace('-', '−'), role))
        lines.append(parts)

    for filt, best, err in (middle('rp/r*', r) for r in fit.get('rp/r*', [])):
        k = int(filt) if str(filt).lstrip('-').isdigit() else 0
        label = labels[k] if k < len(labels) else f'filter {k}'
        name = 'Rp/R*' if len(labels) == 1 else f'Rp/R* ({label})'
        row(name, best, err, arch=archive.get('Rp/R*') if label == 'TESS' else None)
    row('a/R*', a[1], a[2], arch=archive.get('a/R*'))
    row('inclination', inc[1], inc[2], ' °', arch=archive.get('inc'))
    if ('b', '-') in posterior:
        b = posterior['b', '-']                       # its own median: b of the medians of a/R* and i is another number
        row('b', b[0], b[1:])
    elif a[2] is not None and inc[2] is not None:
        orbit = (fit['ecc'][0][1], fit['w'][0][1]) if 'ecc' in fit and 'w' in fit else ()
        i, share = math.radians(inc[1]), impact_parameter(1., 0., *orbit)           # share: what an eccentric orbit makes of a cos i
        b = impact_parameter(a[1], inc[1], *orbit)
        err = share * math.hypot(math.cos(i) * a[2], a[1] * math.sin(i) * math.radians(inc[2]))
        row('b', b, err)
    if 'P' in fit:
        row('P', fit['P'][0][1], fit['P'][0][2], ' d')
    if 'ecc' in fit and fit['ecc'][0][2] is not None:
        row('e', fit['ecc'][0][1], fit['ecc'][0][2])
    if posterior:
        lines.append([('Rp/R*, a/R*, inclination and b: the median of the posterior, with its 16th and 84th percentiles.', 'note')])
    lines.append([('σ: both errors are used where the archive provides one (green within 3, amber beyond),', 'note')])
    lines.append([('otherwise only that of the fit (dim). The archive gives one published solution, which may be wrong.', 'note')])
    return lines
