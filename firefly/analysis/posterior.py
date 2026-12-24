"""
The middle of the posterior, for what a run reports (ADR 0065).

TransitFit's `Best` is the sample of highest likelihood. It leaves the prior out, and where the light curves hardly tell the solutions apart
chance decides which sample it is. Its own `median` is of the samples without their weights, which nested samples need. So the samples of
the last stage are read here from the pickles that TransitFit leaves in `output_parameters/quicksaves/`, and the weighted median and the 16th
and 84th percentiles of Rp/R*, a/R*, the inclination and b are written to `output_parameters/posterior.csv`. The fit, its curves and
TransitFit's own files are not touched: a median of each parameter by itself is a summary and not a model of the light curve.
"""
import json
import os
import pickle
import re
from glob import glob

import numpy as np
from pandas import DataFrame, read_csv

from ..utils.geometry import circular_twin, eccentric_twin
from ..utils.jsonable import finite

FILE = 'posterior.csv'
ORBIT = 'orbit.json'
# TransitFit's names in its samples -> those of its tables
NAMES = {'rp': 'rp/r*', 'rp/r*': 'rp/r*', 'a': 'a/r*', 'a/r*': 'a/r*', 'inc': 'inc'}
QUANTILES = (0.16, 0.5, 0.84)
# Fewer effective samples than this, 1 / sum(weight^2), and the posterior was not sampled: a fit that `maxiter` stopped early has all its weight on one sample, and its errors would be tiny
ENOUGH = 100
# Where the samples are kept (ADR 0075), and the share of the largest weight under which one is left out: most of nested samples weigh nothing
SAMPLES, NEGLIGIBLE = 'samples', 1e-6


def quantiles(values, weights, q=QUANTILES):
    '''The quantiles `q` of `values` whose probabilities are proportional to `weights`, an array. Each sample stands at the middle of its own weight.'''
    order = np.argsort(values)
    v, w = np.asarray(values, float)[order], np.asarray(weights, float)[order]
    return np.interp(q, (np.cumsum(w) - w / 2) / w.sum(), v)


def read_batch(path):
    '''(names, samples, weights, best) of one of TransitFit's results pickles: names as [(parameter, filter or None)], one for each column of the samples.'''
    with open(path, 'rb') as f:
        results = pickle.load(f)
    weights = np.exp(results.logwt - np.max(results.logwt))
    names = [(p[0], None if p[2] is None else int(p[2])) for p in results.fitting_params]
    return names, np.asarray(results.samples, float), weights / weights.sum(), np.asarray(results.best, float)


def impact(a, inc, ecc, w):
    '''b of each sample, as `utils.geometry.impact_parameter` gives it for one, without its sign.'''
    return np.abs(a * np.cos(np.radians(inc)) * (1 - ecc ** 2) / (1 + ecc * np.sin(np.radians(w))))


def summarise_batch(names, samples, weights, best, orbit=(0., 90.)):
    '''
    {(parameter, filter or None): dict(median, lower, upper, sd, best, below)} of one batch, for Rp/R*, a/R*, the inclination and, where both of these are fitted, b, which is computed for
    each sample. `lower` and `upper` are the distances to the 16th and 84th percentiles, `below` is the share of the posterior under `best`, and `orbit` the eccentricity and the
    argument of periastron (degrees) of a fit that holds them fixed.
    '''
    columns = {(NAMES[p], f if p.startswith('rp') else None): (samples[:, i], best[i]) for i, (p, f) in enumerate(names) if p in NAMES}
    fitted = {p: i for i, (p, _) in enumerate(names)}
    if ('a/r*', None) in columns and ('inc', None) in columns:
        ecc, w = ((samples[:, fitted[p]], best[fitted[p]]) if p in fitted else (fixed, fixed) for p, fixed in zip(('ecc', 'w'), orbit))
        a, inc = columns['a/r*', None], columns['inc', None]
        columns['b', None] = tuple(impact(a[k], inc[k], ecc[k], w[k]) for k in (0, 1))
    out = {}
    for key, (values, at) in columns.items():
        low, mid, high = quantiles(values, weights)
        mean = np.sum(weights * values)
        out[key] = dict(median=float(mid), lower=float(mid - low), upper=float(high - mid), sd=float(np.sqrt(np.sum(weights * (values - mean) ** 2))),
                        best=float(at), below=float(weights[values < at].sum()))
    return out


def convert(names, samples, weights, best, orbit):
    '''The batch (what `read_batch` returns) of a circular fit with a/R* and the inclination of each sample, and of `best`, turned into those of the eccentric `orbit` with the same transit.'''
    at = {NAMES[p]: i for i, (p, _) in enumerate(names) if NAMES.get(p) in ('a/r*', 'inc')}
    samples, best = samples.copy(), best.copy()
    for rows in (samples, best[None]):
        rows[:, at['a/r*']], rows[:, at['inc']] = eccentric_twin(rows[:, at['a/r*']], rows[:, at['inc']], orbit['ecc'], orbit['w'])
    return names, samples, weights, best[:]


def read_orbit(folder):
    '''The dict in the `orbit.json` of `folder`, or None if the fit was not converted.'''
    try:
        with open(os.path.join(folder, ORBIT), encoding='utf-8') as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def combine(batches):
    '''
    One summary from those of the batches of the last stage (a list of what `summarise_batch` returns). A parameter that several batches fitted is averaged with the inverse of its
    variance as the weight, as TransitFit averages `Best`, and so is each side's error; the share below `best` is then not known (NaN).
    '''
    out = {}
    for key in dict.fromkeys(k for batch in batches for k in batch):
        rows = [batch[key] for batch in batches if key in batch]
        if len(rows) == 1:
            out[key] = {k: v for k, v in rows[0].items() if k != 'sd'}
            continue
        inverse = np.array([1 / r['sd'] ** 2 for r in rows])
        out[key] = {k: float(np.average([r[k] for r in rows], weights=inverse)) for k in ('median', 'best')}
        out[key].update({k: float(np.sum([1 / r[k] ** 2 for r in rows]) ** -0.5) for k in ('lower', 'upper')}, below=float('nan'))
    return out


def with_orbit_errors(found, orbit, seed=0, draws=20000):
    '''
    `found` (what `combine` returns, converted to the eccentric `orbit`) with what the archive's errors of e and omega add to those of a/R* and the inclination, once and in quadrature: from
    `draws` orbits, taken as Gaussian and independent, at the medians. b and Rp/R* do not depend on them.
    '''
    if not {('a/r*', None), ('inc', None)} <= set(found):
        return found
    rng = np.random.default_rng(seed)
    ecc, w = np.clip(rng.normal(orbit['ecc'], orbit['ecc_err'], draws), 0, 0.99), rng.normal(orbit['w'], orbit['w_err'], draws)
    a, inc = circular_twin(found['a/r*', None]['median'], found['inc', None]['median'], orbit['ecc'], orbit['w'])
    for key, values in zip((('a/r*', None), ('inc', None)), eccentric_twin(a, inc, ecc, w)):
        low, mid, high = np.percentile(values, (16, 50, 84))
        found[key]['lower'], found[key]['upper'] = float(np.hypot(found[key]['lower'], mid - low)), float(np.hypot(found[key]['upper'], high - mid))
    return found


def write_posterior(folder, orbit=None):
    '''
    Read the samples of the last stage below `folder` (TransitFit's `output_parameters`), write `posterior.csv` there and return its path. Columns: Parameter, Filter ('-' where all share it),
    Median, Lower_error, Upper_error, Best (TransitFit's) and Below, the share of the posterior under `Best`. With `orbit`, a dict of ecc, w (degrees), their errors and g, the fit is that of the circular
    orbit with the same transit, and a/R* and the inclination are converted (ADR 0066); `orbit.json` then holds the orbit and the circle's values. Raises FileNotFoundError if TransitFit left no samples, and
    ValueError if they are too few to say anything.
    '''
    files = sorted(glob(os.path.join(folder, 'quicksaves', '*results.pkl')))
    if not files:
        raise FileNotFoundError(f'no samples in {folder}/quicksaves')
    table = read_csv(os.path.join(folder, 'Complete_results.csv'), dtype=str).drop_duplicates('Parameter').set_index('Parameter')['Best']
    fitted_orbit = tuple(float(table[p]) if p in table else fixed for p, fixed in (('ecc', 0.), ('w', 90.)))
    batches = [read_batch(f) for f in files]
    effective = min(1 / np.sum(weights ** 2) for _, _, weights, _ in batches)
    if effective < ENOUGH:
        raise ValueError(f'the sampler stopped too early: {effective:.0f} effective samples, {ENOUGH} are needed')
    if orbit and fitted_orbit[0] == 0:
        circle = combine([summarise_batch(*batch) for batch in batches])
        batches = [convert(*batch, orbit) for batch in batches]
        fitted_orbit = orbit['ecc'], orbit['w']
    else:
        orbit = None                    # priors that the user edited can hold an eccentric orbit: nothing is converted twice
    found = combine([summarise_batch(*batch, orbit=fitted_orbit) for batch in batches])
    if not found:
        raise ValueError('none of Rp/R*, a/R* and the inclination was fitted')
    if orbit:
        found = with_orbit_errors(found, orbit)
        with open(os.path.join(folder, ORBIT), 'w', encoding='utf-8') as f:
            json.dump(finite(dict(orbit, circle={p: {k: r[k] for k in ('median', 'lower', 'upper')} for (p, i), r in circle.items() if i is None})), f, indent=2, allow_nan=False)
    rows = [dict(Parameter=p, Filter='-' if f is None else f, Median=r['median'], Lower_error=r['lower'], Upper_error=r['upper'], Best=r['best'], Below=r['below'])
            for (p, f), r in found.items()]
    path = os.path.join(folder, FILE)
    DataFrame(rows).to_csv(path, index=False)
    return path


def read_posterior(folder):
    '''{(parameter, filter as text, '-' where shared): (median, lower error, upper error)} from the `posterior.csv` in `folder`; {} if there is none.'''
    path = os.path.join(folder, FILE)
    if not os.path.exists(path):
        return {}
    table = read_csv(path, dtype={'Filter': str})
    return {(r.Parameter, r.Filter): (float(r.Median), float(r.Lower_error), float(r.Upper_error)) for r in table.itertuples()}


def sample_table(path):
    '''
    The samples in one of TransitFit's results pickles as a DataFrame: `weight` (they add up to 1), `loglike`, and a column for each parameter, called as TransitFit does with the telescope, filter and epoch
    it belongs to (`a`, `rp_f0`, `norm_t0_f0_e3`). Samples of negligible weight are left out.
    '''
    with open(path, 'rb') as f:
        results = pickle.load(f)
    names = [p[0] + ''.join(f'_{letter}{int(i)}' for letter, i in zip('tfe', p[1:]) if i is not None) for p in results.fitting_params]
    weights = np.exp(results.logwt - np.max(results.logwt))
    kept = weights > NEGLIGIBLE
    table = DataFrame(np.asarray(results.samples, float)[kept], columns=names)
    table.insert(0, 'loglike', np.asarray(results.logl, float)[kept])
    table.insert(0, 'weight', weights[kept] / weights[kept].sum())
    return table


def save_samples(folder, every=False):
    '''
    Write the samples of the final fit below `folder` (TransitFit's `output_parameters`) to samples/final_batch_<n>.csv.gz, and with `every` those of the batches before it to
    samples/filter_<i>_batch_<n>.csv.gz. Returns the paths, an empty list if TransitFit left no samples.
    '''
    jobs = [(path, 'final') for path in sorted(glob(os.path.join(folder, 'quicksaves', '*results.pkl')))]
    if every:
        jobs += [(path, re.sub(r'_parameters$', '', path.split(os.sep)[-3])) for path in sorted(glob(os.path.join(folder, 'filter_*_parameters', 'quicksaves', '*results.pkl')))]
    out = []
    for path, stage in jobs:
        batch = re.search(r'batch_(\d+)', os.path.basename(path))
        out.append(os.path.join(folder, SAMPLES, f'{stage}_batch_{batch.group(1) if batch else 0}.csv.gz'))
        os.makedirs(os.path.dirname(out[-1]), exist_ok=True)
        sample_table(path).to_csv(out[-1], index=False, float_format='%.10g')
    return out


def drop_batch_plots(plots):
    '''Delete the corner plots of the batches below `plots`, a run's plot folder, that were followed by a final fit; those of a fit of one stage are in another folder. The tables beside them stay.'''
    for path in glob(os.path.join(plots, 'posteriors', 'filter_*_plots', 'unfolded', '*_samples.png')):
        os.remove(path)
