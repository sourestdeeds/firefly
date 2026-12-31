"""
A verdict on a finished fit (ADR 0049): what its own files say about it, as one of three grades with the reasons.

    facts = gather('firefly_runs/WASP-43 b', detrending_limit=1000.)
    judge(facts)      # {'grade': 'questionable solution', 'reasons': [...], 'unchecked': [...]}

`gather` reads the run folder and computes numbers; `judge` turns the numbers into words, and is the only place with thresholds. Only
what the run itself knows is used: no archive or published value. A run can tell that it failed and often cannot tell that it is biased,
so the best grade is "no inconsistency found" and says what was not tested. The thresholds come from Firefly's own saved runs, not from a paper.
"""
import glob
import json
import math
import os
import re

import numpy as np
from pandas import read_csv

from ..utils.binning import red_noise_beta
from ..utils.geometry import impact_parameter
from .alignment import LEVEL_TOLERANCE
from .duration import differs, of_geometry
from .orbit_check import disagree
from .preflight import MIN_SNR
from .stars import in_words, questioned

FAILED, CAUTION, CLEAR = 'no valid solution', 'questionable solution', 'no inconsistency found'
BEFORE_050 = {'do not use': FAILED, 'caution': CAUTION, 'no problem found': CLEAR}        # the words in the verdict.json of a run of 0.38 to 0.49

DEPTH_ERRORS = 5.          # Rp/R* over its error: under this no transit was measured (1.8 to 4.7 without one, 36 and up with)
CHI2 = 2.                  # chi-squared per point of the fitted curves
BETA = 2.                  # red noise of the folded residuals in 10-minute bins
BATCHES = 8.               # reduced chi-squared of the first-stage batches about their mean
BATCHES_FAILED = 100.      # and the value above which they did not fit the same planet (sound fits reach 16; broken ones start at 700)
NARROW = {'inc': 0.15, 'a': 0.6}      # a posterior wider than this share of its prior's width measures little
PULL = 2.                  # prior widths between the posterior and the prior's centre
AT_LIMIT = 0.05            # share of the detrending coefficients beyond 90% of their limit
EDGE = 0.02                # of the limb darkening's q0 and q1, which run from 0 to 1
BIN_MINUTES = 10

NAMES = {'inc': 'the inclination', 'a': 'a/R*', 'rp/r*': 'Rp/R*', 'a/r*': 'a/R*'}
START = {'inc': 'The inclination', 'a': 'a/R*'}
ALWAYS_UNCHECKED = 'whether another solution fits equally well (a single run cannot show it)'


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def _curves(folder):
    '''{filter: (phase, residual, error, model depth, medians)} of the fitted curves, pooled over the epochs of each filter.'''
    found = {}
    for path in sorted(glob.glob(os.path.join(glob.escape(folder), 'fitted_lightcurves', 't0_f*_e*_detrended.csv'))):
        name = re.search(r't0_f(\d+)_e\d+_detrended\.csv$', path)
        table = read_csv(path)
        columns = [table[c].to_numpy(float) for c in ('Phase', 'Normalised flux', 'Best fit curve', 'Flux uncertainty')]
        phase, flux, model, error = (c[np.all(np.isfinite(columns), axis=0)] for c in columns)
        if len(flux):
            found.setdefault(int(name[1]), []).append((phase, flux - model, error, np.median(flux)))
    return found


def _batch_scatter(folder):
    '''The largest reduced chi-squared of the first-stage batches about their weighted mean, as (value, parameter), or None with one batch.'''
    worst = None
    for path in sorted(glob.glob(os.path.join(glob.escape(folder), 'output_parameters', 'filter_*_parameters', 'filter_*_full_output.csv'))):
        table = read_csv(path)
        for name in ('a/r*', 'inc', 'rp/r*'):
            rows = table[table.Parameter == name]
            best, error = (np.array([_number(v) for v in rows[c]]) for c in ('Best', 'Error'))
            good = np.isfinite(best) & np.isfinite(error) & (error > 0)
            if good.sum() < 2:
                continue
            best, weight = best[good], error[good] ** -2.
            scatter = float(np.sum(weight * (best - np.sum(weight * best) / np.sum(weight)) ** 2) / (len(best) - 1))
            if worst is None or scatter > worst[0]:
                worst = (scatter, name)
    return worst


def _duration(before, table, first):
    '''
    The fitted duration beside the one measured in the data before the fit (ADR 0071), for the filter where they differ most: {'duration': (fitted, measured, error of the measured) in minutes},
    or {} if nothing was measured. The fitted orbit is the one TransitFit has, whatever is made of it afterwards.
    '''
    value = lambda name, default: first[name][0] if name in first and math.isfinite(first[name][0]) else default
    P, a, inc, ecc, w = value('P', math.nan), value('a/r*', math.nan), value('inc', math.nan), value('ecc', 0.), value('w', 90.)
    radii = {int(_number(r.Filter)): _number(r.Best) for r in table[table.Parameter == 'rp/r*'].itertuples() if math.isfinite(_number(r.Filter))}
    worst = None
    for row in before:
        rp = radii.get(row['filter'], math.nan)
        if not row.get('duration') or not all(math.isfinite(v) for v in (P, a, inc, rp)):
            continue
        fitted = of_geometry(P, rp, a, inc, ecc, w)
        if math.isfinite(fitted) and (worst is None or abs(fitted / row['duration'] - 1) > abs(worst[0] / worst[1] - 1)):
            worst = (fitted, row['duration'], row['duration_error'])
    return {'duration': worst} if worst else {}


def gather(folder, detrending_limit=None, jitter=False, out_of_line=False, star_prior=False, stars=None, orbit=None, orbit_seen=None):
    '''
    The numbers a verdict is made from, a dict, read from the run folder `folder` (`output_parameters/Complete_results.csv`, the priors file,
    the fitted curves, the first-stage batches). `detrending_limit` is the largest coefficient the detrending polynomial could take, or
    {index of the detrending model: that} where the filters have their own (ADR 0062), `jitter`
    whether the fit had an error term per curve (`error_scaling`), and `out_of_line` whether a filter was found folded out of line. With a jitter
    term the scatter is not compared with the errors: TransitFit saves the curves with the errors they came with, without the term it fitted.
    `star_prior` says that the prior on a/R* came from the star (ADR 0051). `stars` is a/R* from the star in each archive (`stars.ratios`) and `orbit` the eccentric orbit that the result of a circular
    fit is converted to, or None (ADR 0066): a/R* is compared with the stars as that of the true orbit. `orbit_seen` is that orbit beside the velocities' (`orbit_check.compare`), or None. What cannot be read is left out of the dict.
    '''
    facts = {'out_of_line': bool(out_of_line), 'star_prior': bool(star_prior)}
    table = read_csv(os.path.join(folder, 'output_parameters', 'Complete_results.csv'))
    first = {}
    for row in table.itertuples():
        first.setdefault(row.Parameter, (_number(row.Best), _number(row.Error)))
    radii = [(_number(r.Best), _number(r.Error)) for r in table[table.Parameter == 'rp/r*'].itertuples()]
    (a, a_err), (inc, inc_err), (a_au, a_au_err) = (first.get(k, (math.nan, math.nan)) for k in ('a/r*', 'inc', 'a/AU'))
    ecc, w = (first.get(k, (math.nan,))[0] for k in ('ecc', 'w'))
    shape = (ecc, w) if math.isfinite(ecc) and math.isfinite(w) else ()         # circular if the run says nothing of it
    facts.update(a=a, inc=inc, radii=radii, b=abs(impact_parameter(a, inc, *shape)))

    if stars:
        g = orbit['g'] if orbit and not (math.isfinite(ecc) and ecc > 0) else 1.
        facts['a_orbit'], facts['a_error'], facts['stars'] = a / g, a_err / g, [list(s) for s in stars]
    if orbit_seen:
        facts['orbit_seen'] = [float(v) for v in orbit_seen]
    edges = [_number(v) for v in table[table.Parameter.isin(('q0', 'q1'))].Best]
    if edges:
        facts['limb_edge'] = bool(min(edges) < EDGE or max(edges) > 1 - EDGE)          # kept for the record: it is no reason (ADR 0071)

    try:
        priors = read_csv(glob.glob(os.path.join(glob.escape(folder), '* Priors.csv'))[0]).set_index('Parameter')
        for key, value, error in (('inc', inc, inc_err), ('a', a_au, a_au_err)):
            if key in priors.index and priors.loc[key, 'Distribution'] == 'gaussian':
                centre, width = _number(priors.loc[key, 'Input_A']), _number(priors.loc[key, 'Input_B'])
                facts[f'{key}_pull'], facts[f'{key}_width'] = abs(value - centre) / width, error / width
    except (IndexError, KeyError, OSError, ValueError, TypeError):
        pass

    period, curves = first.get('P', (math.nan,))[0], _curves(folder)
    if curves:
        medians = [m for f in curves.values() for *_, m in f]
        facts['curves'], facts['wrong_level'] = len(medians), int(sum(abs(m - 1) > LEVEL_TOLERANCE for m in medians))
        chi2, beta = [], []
        for pieces in curves.values():
            phase, residual, error = (np.concatenate([p[i] for p in pieces]) for i in range(3))
            chi2.append(float(np.mean((residual / error) ** 2)))
            if period > 0:
                order = np.argsort(phase)
                beta.append(float(red_noise_beta(phase[order], residual[order], error[order], BIN_MINUTES / (1440 * period))))
        if not jitter:
            facts['chi2'] = max(chi2)
        if any(math.isfinite(v) for v in beta):
            facts['beta'] = max(v for v in beta if math.isfinite(v))

    limits = detrending_limit if isinstance(detrending_limit, dict) else {0: detrending_limit} if detrending_limit else {}
    shares = [abs(_number(v)) / limit for k, limit in limits.items() for v in table[table.Parameter.str.fullmatch(rf'd\d+_{k}')].Best]
    if shares:
        facts['at_limit'] = float(np.mean(np.array(shares) > 0.9))
    try:
        batches = _batch_scatter(folder)
    except (OSError, KeyError, ValueError):
        batches = None
    if batches:
        facts['batches'], facts['batches_parameter'] = batches
    try:
        with open(os.path.join(folder, 'preflight.json')) as f:
            before = json.load(f)
        facts['snr_before'] = max(row['snr'] for row in before)
        facts.update(_duration(before, table, first))
    except (OSError, KeyError, ValueError, TypeError):          # not checked, or nothing measured
        pass
    return facts


def judge(facts):
    '''
    {'grade', 'reasons', 'unchecked'} for the numbers of `gather`: `reasons` are sentences, those of a failure alone if there is one, and
    `unchecked` says what the grade does not cover, which always includes that one run cannot tell whether another solution fits as well.
    '''
    failed, caution, unchecked = [], [], []
    b, radii = facts['b'], facts['radii']
    if not all(math.isfinite(v) for v in (b, facts['a'], facts['inc'], *[k for k, _ in radii])) or not radii:
        failed.append('The solution contains a value which is not finite.')
    else:
        largest = max(k for k, _ in radii)
        if b > 1 + largest:
            failed.append(f'The fitted orbit does not transit, as b = {b:.2f} is greater than 1 + Rp/R* = {1 + largest:.2f}.')
        for i, (k, error) in enumerate(radii):
            if error > 0 and k / error < DEPTH_ERRORS:
                where = f' of filter {i}' if len(radii) > 1 else ''
                failed.append(f'The transit depth is not significant. Rp/R*{where} is {k / error:.1f} times its error, below the {DEPTH_ERRORS:g} required.')
    if facts.get('wrong_level'):
        failed.append(f"{facts['wrong_level']} of {facts['curves']} lightcurves have a level more than {LEVEL_TOLERANCE:.0%} from 1, and so did not converge.")
    if failed and 'snr_before' in facts:
        snr = facts['snr_before']
        failed.append(f'The transit is present in the data (S/N {snr:.0f} at the predicted times), so the fault lies with the fit and not the data.' if snr >= MIN_SNR else
                      f'The transit was also not significant in the data before the fit (S/N {snr:.1f}, below the {MIN_SNR} required).')

    if facts.get('batches', 0) > BATCHES_FAILED:
        failed.append(f"The batches found different solutions. The reduced chi-squared between them is {facts['batches']:.0f} for {NAMES[facts['batches_parameter']]}, where 1 is expected.")

    if facts.get('chi2', 0) > CHI2:
        caution.append(f"The scatter of the data is larger than its errors (chi-squared per point {facts['chi2']:.1f}), so the errors on the results are too small by a factor of around {math.sqrt(facts['chi2']):.1f}.")
    if facts.get('beta', 0) > BETA:
        caution.append(f"The residuals contain correlated noise. In {BIN_MINUTES} minute bins the scatter is {facts['beta']:.1f} times that expected of random noise (beta), so the model does not describe everything in the lightcurves.")
    if facts.get('batches', 0) > BATCHES:
        caution.append(f"The batches disagree by more than their errors. The reduced chi-squared between them is {facts['batches']:.0f} for {NAMES[facts['batches_parameter']]}, where 1 is expected.")
    if 'duration' in facts:
        fitted, measured, error = facts['duration']
        if differs(fitted, dict(duration=measured, error=error)):
            caution.append(f'The fitted transit lasts {fitted / 60:.2f} h, whereas those in the data last {measured / 60:.2f} +- {error / 60:.2f} h, so the fitted geometry is unlikely to be correct.')
    if facts.get('stars') and not facts.get('star_prior') and questioned(facts['a_orbit'], facts['stars'], facts['a_error'] if math.isfinite(facts['a_error']) else 0.):
        caution.append(f"The fitted a/R* of {facts['a_orbit']:.2f} does not agree with the mass and radius of the star, which give {in_words(facts['stars'])}. Either the fit or the values for the star are wrong.")
    if facts.get('orbit_seen') and disagree(*facts['orbit_seen']):
        used, _, seen, _ = facts['orbit_seen']
        caution.append(f'The eccentricity used to convert a/R* does not agree with the radial velocities, which give a factor of {seen:.3f} rather than {used:.3f}, so the converted a/R* and inclination may be wrong.')
    for key, most in NARROW.items():
        if key == 'a' and facts.get('star_prior'):
            continue                    # meant to come from the star: said below, and not a fault
        if facts.get(f'{key}_width', 0) > most:
            other = 'a/R*' if key == 'inc' else 'the inclination'
            caution.append(f"{START[key]} is poorly constrained by the data. Its error is {facts[f'{key}_width']:.2f} of the width of the prior, "
                           f'so it and {other} may be one of several equally good solutions.')
    for key in ('inc', 'a'):
        if facts.get(f'{key}_pull', 0) > PULL:
            caution.append(f"{START[key]} is {facts[f'{key}_pull']:.1f} prior widths from the centre of its prior.")
    if facts.get('at_limit', 0) > AT_LIMIT:
        caution.append(f"{facts['at_limit']:.0%} of the detrending coefficients are at their limits.")
    if facts['out_of_line']:
        caution.append('One of the filters does not agree with the ephemeris used to fold it, as shown in the warning above.')

    for key, what in ('chi2', 'whether the scatter of the data matches its errors'), ('inc_width', 'how much of the geometry comes from the prior'):
        if key not in facts:
            unchecked.append(what)
    if facts.get('star_prior') and facts.get('a_width', 0) > NARROW['a']:
        unchecked.append("whether the lightcurve alone gives the same a/R*, as it comes mostly from the mass and radius of the star")
    unchecked.append(ALWAYS_UNCHECKED)
    return {'grade': FAILED if failed else CAUTION if caution else CLEAR, 'reasons': failed or caution, 'unchecked': unchecked}
