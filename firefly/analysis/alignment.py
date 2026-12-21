"""
Check that the filters of a folded fit agree with the ephemeris they were folded with.

TransitFit's 'folded' mode fits each filter alone, averages the periods and times,
and folds every filter with the average. A filter whose own fit disagrees with that
average is folded out of line, which bends the shared geometry (ADR 0010).
"""
import math
import os
import re

from pandas import DataFrame, read_csv

from ..utils.text import ranges

SECONDS_PER_DAY = 86400.0
THRESHOLD = 3.0        # sigma of the filter's own fit
# A shift of the folded curve is reported only if it is also this large, whatever its sigma: a
# filter timed to a few seconds would otherwise be flagged for an offset that bends nothing (the
# recorded WASP-39 b joint fit has NIRISS 17 +- 2 s from the folded model). Chosen from that
# case, not derived.
MIN_SHIFT_S = 60.0
# A fitted, detrended curve is normalised, so its median is 1 to within noise. Over 48 saved runs the largest deviation of any
# curve in a fit that is a transit was 0.0008, and the smallest, over the fits that are not, of the largest was 0.38
# (ADR 0034): 5% is in the empty range between.
LEVEL_TOLERANCE = 0.05


def _number(value):
    '''`value` as a float, or NaN if it is not a number (a fixed parameter has '-' for its error).'''
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def _sigma(gap, error):
    '''`gap` in units of `error`, or NaN if the error is missing, zero or not a number.'''
    return gap / error if error and math.isfinite(error) and math.isfinite(gap) else math.nan


def fold_alignment(results_folder):
    '''
    How far each filter's own fit is from the ephemeris the curves were folded with.

    `results_folder` is TransitFit's output_parameters folder, holding
    Complete_results.csv (the folded fit) and filter_<n>_parameters/
    filter_<n>_summary.csv (each filter's own fit). Returns a DataFrame with a
    row per filter, in filter order, and columns filter, t0_gap_s (the filter's
    t0 minus the folded t0, in seconds), t0_err_s (the filter's own t0 error),
    t0_sigma, and P_sigma (the same for the period, in units of its error). A
    sigma is NaN where the error is missing, which includes a fixed period; the
    t0 check is still made then. Returns None if a file is missing or not in the
    expected form.
    '''
    try:
        final = read_csv(os.path.join(results_folder, 'Complete_results.csv'),
                         index_col='Parameter')
        folded_P, folded_t0 = float(final.loc['P', 'Best']), float(final.loc['t0', 'Best'])
        found = sorted((int(m.group(1)), name) for name in os.listdir(results_folder)
                       if (m := re.fullmatch(r'filter_(\d+)_parameters', name)))
        rows = []
        for index, name in found:
            summary = read_csv(os.path.join(results_folder, name,
                                            f'filter_{index}_summary.csv'),
                               index_col='Parameter')
            t0, t0_err = (_number(summary.loc['t0', c]) for c in ('Best', 'Error'))
            P, P_err = (_number(summary.loc['P', c]) for c in ('Best', 'Error'))
            rows.append(dict(filter=index,
                             t0_gap_s=(t0 - folded_t0) * SECONDS_PER_DAY,
                             t0_err_s=t0_err * SECONDS_PER_DAY,
                             t0_sigma=_sigma(t0 - folded_t0, t0_err),
                             P_sigma=_sigma(P - folded_P, P_err)))
    except (OSError, KeyError, ValueError, TypeError, IndexError):
        return None
    return DataFrame(rows) if rows else None


def misaligned(table, labels, threshold=THRESHOLD):
    '''
    The warnings a table of fold_alignment() deserves.

    `table` is that DataFrame, `labels` the name of each filter by index, and
    `threshold` the size in sigma beyond which a t0 or period gap is reported.
    Returns a list of strings, empty when every filter agrees.
    '''
    warnings = []
    for _, row in table.iterrows():
        # a NaN (a fixed period, a missing error) never compares as larger
        if not (abs(row.t0_sigma) > threshold or abs(row.P_sigma) > threshold):
            continue
        name = labels[int(row['filter'])] if int(row['filter']) < len(labels) else row['filter']
        warnings.append(
            f"Filter '{name}': its own fit puts t0 {row.t0_gap_s:+.0f} s "
            f'({row.t0_sigma:+.1f} sigma) and the period {row.P_sigma:+.1f} sigma from '
            'the ephemeris the curves were folded with.'
            if math.isfinite(row.P_sigma) else
            f"Filter '{name}': its own fit puts t0 {row.t0_gap_s:+.0f} s "
            f'({row.t0_sigma:+.1f} sigma) from the ephemeris the curves were folded with '
            '(the period is fixed).')
    return warnings


def _model(params, phase, rp, shift):
    '''batman model at `phase` (+ `shift`, in phase), for a filter's folded curve.'''
    import batman
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc = 0., params['P'], rp, params['a'], params['inc']
    p.ecc, p.w, p.u, p.limb_dark = params['ecc'], params['w'], params['u'], 'quadratic'
    return batman.TransitModel(p, (phase + shift) * params['P']).light_curve(p)


def folded_shifts(exo_folder):
    '''
    How far each filter's folded curve is from the folded model, in time.

    `check_fold` compares each filter's own pre-fit t0 and period with the folded ones, in units
    of that fit's errors; a filter with one visit and a wide period prior has loose errors, so a
    gap of hundreds of seconds passes (ADR 0015: NIRISS +476 s in the all-missions fit, against
    errors of 141 s). This asks the folded data instead: the folded model of the run (the shared
    P, a/R*, inclination and the filter's limb darkening, from output_parameters/
    summary_output.csv) is slid in time along each filter's folded, detrended curves
    (fitted_lightcurves/t0_f<filter>_e<epoch>_detrended.csv), with the depth free, by least
    squares. The error is scaled by the square root of the reduced chi-squared above 1.

    Returns a DataFrame with columns filter, shift_s (the time the data transit is later than
    the model, in seconds), shift_err_s, shift_sigma and points, or None if the files are
    missing, the limb darkening is not quadratic or the model cannot be rebuilt.
    '''
    import glob

    import numpy as np
    from pandas import concat
    from scipy.optimize import least_squares
    try:
        table = read_csv(os.path.join(exo_folder, 'output_parameters', 'summary_output.csv'),
                         dtype=str)

        def value(name, filter_idx=None):
            rows = table[table['Parameter'] == name]
            rows = rows[rows['Filter'].isin(['-'] if filter_idx is None else [str(filter_idx)])]
            return float(rows['Best'].iloc[0])

        shared = dict(P=value('P'), a=value('a/r*'), inc=value('inc'), ecc=value('ecc'),
                      w=value('w'))
        rows = []
        filters = sorted({int(re.search(r't0_f(\d+)_e', p).group(1)) for p in glob.glob(
            os.path.join(exo_folder, 'fitted_lightcurves', 't0_f*_e*_detrended.csv'))})
        for f in filters:
            files = glob.glob(os.path.join(exo_folder, 'fitted_lightcurves',
                                           f't0_f{f}_e*_detrended.csv'))
            d = concat([read_csv(p) for p in files])
            phase = d['Phase'].to_numpy(float)
            flux = d['Normalised flux'].to_numpy(float)
            error = d['Flux uncertainty'].to_numpy(float)
            params = dict(shared, u=[value('u0', f), value('u1', f)])
            start = [value('rp/r*', f), 0.]
            fit = least_squares(lambda v: (_model(params, phase, v[0], v[1]) - flux) / error,
                                start, x_scale=[1e-2, 1e-3])
            chi2r = 2 * fit.cost / max(len(phase) - 2, 1)
            cov = np.linalg.inv(fit.jac.T @ fit.jac) * max(1., chi2r)
            to_s = shared['P'] * SECONDS_PER_DAY
            rows.append(dict(filter=f, shift_s=fit.x[1] * to_s,
                             shift_err_s=float(np.sqrt(cov[1, 1])) * to_s,
                             points=len(phase)))
    except (OSError, KeyError, ValueError, TypeError, IndexError, np.linalg.LinAlgError):
        return None
    if not rows:
        return None
    out = DataFrame(rows)
    # the model is evaluated at phase + shift, so its transit is at phase -shift: the data are
    # late by -shift, which is what is reported (negative: the data transit comes earlier)
    out['shift_s'] = -out['shift_s']
    out['shift_sigma'] = out['shift_s'] / out['shift_err_s']
    return out


def late_filters(shifts, labels, threshold=THRESHOLD):
    '''
    The warnings a table of folded_shifts() deserves: one string for each filter whose folded
    curve is more than `threshold` sigma and MIN_SHIFT_S seconds from the folded model in time.
    `labels` is the name of each filter by index. Returns a list of strings, empty when every
    filter agrees.
    '''
    out = []
    for _, row in shifts.iterrows():
        if not (abs(row.shift_sigma) > threshold and abs(row.shift_s) > MIN_SHIFT_S):
            continue
        name = labels[int(row['filter'])] if int(row['filter']) < len(labels) else row['filter']
        out.append(f"Filter '{name}': its folded curve is {row.shift_s:+.0f} +- "
                   f'{row.shift_err_s:.0f} s ({row.shift_sigma:+.1f} sigma) from the folded model.')
    return out


SHARED_BY_BATCH = ('a', 'inc', 'ecc', 'w')     # what every folded batch fits, as TransitFit names them


def folded_batches(exo_folder):
    '''
    The result tables of the batches of a folded fit: plots/posteriors/folded/
    batch_<n>_samples_results_with_asymmetric_errors.csv under `exo_folder`, as a list of
    DataFrames (columns Parameter, Best, Lower_error, Upper_error) in batch order. Returns an
    empty list if there are none (a fit without plots, or not folded).
    '''
    import glob
    paths = sorted(glob.glob(os.path.join(
        exo_folder, 'plots', 'posteriors', 'folded',
        'batch_*_samples_results_with_asymmetric_errors.csv')),
        key=lambda p: int(re.search(r'batch_(\d+)_', os.path.basename(p)).group(1)))
    return [read_csv(p) for p in paths]


def batch_gaps(batches, threshold=THRESHOLD):
    '''
    How far apart the batches of a folded fit put the parameters they all fit.

    TransitFit's folded stage fits the filters in batches (`max_batch_parameters`), each
    with the shared a/R*, inclination, eccentricity and omega, and the results are then
    combined. Batches that disagree about a shared parameter cannot both be right (ADR 0014:
    a/R* 7.06 and 11.14, 8 sigma, in a fit that did not converge), and nothing used to say so.

    `batches` is a list of DataFrames from `folded_batches`. For every pair and every parameter in
    SHARED_BY_BATCH that both fitted with errors, the gap is divided by the errors on the
    sides that face each other (the upper error of the lower value and the lower error of the
    higher one, since the posteriors are skewed). Returns a DataFrame with columns parameter,
    batch_a, batch_b, value_a, value_b, gap_sigma and flagged (above `threshold`).
    '''
    import numpy as np
    rows = []
    for i in range(len(batches)):
        for j in range(i + 1, len(batches)):
            for name in SHARED_BY_BATCH:
                a = batches[i][batches[i]['Parameter'] == name]
                b = batches[j][batches[j]['Parameter'] == name]
                if a.empty or b.empty:
                    continue
                a, b = a.iloc[0], b.iloc[0]
                low, high = (a, b) if a['Best'] <= b['Best'] else (b, a)
                up, down = _number(low['Upper_error']), abs(_number(high['Lower_error']))
                sigma = math.hypot(up, down)
                if not (math.isfinite(sigma) and sigma > 0):
                    continue          # a fixed parameter has no error
                gap = (high['Best'] - low['Best']) / sigma
                rows.append(dict(parameter=name, batch_a=i, batch_b=j, value_a=float(a['Best']),
                                 value_b=float(b['Best']), gap_sigma=float(gap),
                                 flagged=bool(gap > threshold)))
    return DataFrame(rows, columns=['parameter', 'batch_a', 'batch_b', 'value_a', 'value_b',
                                    'gap_sigma', 'flagged'])


def batches_disagree(gaps):
    '''
    The warnings a table of `batch_gaps` deserves: one string for each flagged parameter and
    pair of batches. Returns a list of strings, empty when the batches agree.
    '''
    return [f"The folded batches {int(r.batch_a)} and {int(r.batch_b)} disagree about "
            f"'{r.parameter}': {r.value_a:.4g} and {r.value_b:.4g} ({r.gap_sigma:.1f} sigma)."
            for r in gaps.itertuples() if r.flagged]


def curve_levels(exo_folder):
    '''
    The median normalised flux of every fitted, detrended curve of a run: `exo_folder`/fitted_lightcurves/
    t0_f<filter>_e<epoch>_detrended.csv. Returns a DataFrame with columns filter, epoch, median and points,
    sorted by filter and epoch, or None if there are no such files.
    '''
    import glob

    import numpy as np
    rows = []
    for path in glob.glob(os.path.join(exo_folder, 'fitted_lightcurves', 't0_f*_e*_detrended.csv')):
        found = re.search(r't0_f(\d+)_e(\d+)_detrended\.csv$', path)
        if not found:
            continue
        flux = read_csv(path, usecols=['Normalised flux'])['Normalised flux'].to_numpy(float)
        flux = flux[np.isfinite(flux)]
        if len(flux):
            rows.append(dict(filter=int(found.group(1)), epoch=int(found.group(2)), median=float(np.median(flux)),
                             points=len(flux)))
    if not rows:
        return None
    return DataFrame(rows, columns=['filter', 'epoch', 'median', 'points']).sort_values(
        ['filter', 'epoch']).reset_index(drop=True)


def wrong_level(levels, labels, tolerance=LEVEL_TOLERANCE):
    '''
    The warnings a table of `curve_levels` deserves: one string for each filter with a curve whose median is more than
    `tolerance` from 1, naming the epochs and the range of medians. `labels` is the name of each filter by index.
    Returns a list of strings, empty when every curve is at 1.
    '''
    out = []
    for filter_idx, group in levels.groupby('filter'):
        bad = group[(group['median'] - 1).abs() > tolerance]
        if bad.empty:
            continue
        name = labels[int(filter_idx)] if int(filter_idx) < len(labels) else filter_idx
        out.append(f"Filter '{name}': {len(bad)} of {len(group)} curves have a median normalised flux more than "
                   f"{tolerance:.0%} from 1 (epochs {ranges(bad['epoch'].tolist())}; medians {bad['median'].min():.2f} to "
                   f"{bad['median'].max():.2f}): their normalisation did not converge, so the fitted geometry and depth are "
                   'not to be trusted (ADR 0034).')
    return out
