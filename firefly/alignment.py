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

SECONDS_PER_DAY = 86400.0
THRESHOLD = 3.0        # sigma of the filter's own fit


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
