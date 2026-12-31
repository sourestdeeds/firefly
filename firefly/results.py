"""
Reading TransitFit's results and keeping the summary tables.
"""
import os

import numpy as np
import pandas as pd
from astropy.stats.funcs import mad_std
from astropy.stats.sigma_clipping import sigma_clip
from natsort import natsorted
from pandas import DataFrame, read_csv, Categorical, concat

from .analysis.posterior import read_orbit, read_posterior
from .utils.slots import locked


def append_summary(path, row):
    '''
    Add one planet's row (a dict with a 'pl_name' key) to the summary csv at
    `path`, creating it if needed, kept sorted by name. A planet that is run
    again gets another row and nothing is replaced, so the table is also the
    history of the fits (within a name the rows stay in run order; `Date` says when).
    '''
    df = DataFrame(row, index=[0])
    with locked(f'{path}.lock'):            # planets of a queue can end at the same time (ADR 0069)
        if not os.path.exists(path):
            df.to_csv(path, index=False)
            return
        add = concat([read_csv(path), df], ignore_index=True)
        add['pl_name'] = \
            Categorical(add['pl_name'],
                        ordered=True,
                        categories=natsorted(add['pl_name'].unique()))
        add.sort_values('pl_name', kind='stable').to_csv(path, index=False)


# Columns of TransitFit's results_with_asymmetric_errors.csv that Firefly keeps,
# as (name in that file, name used in the summary tables). pl_radj holds Rp/R*,
# as in the rest of the tables.
ASYMMETRIC = [('P', 'pl_orbper'), ('t0', 'pl_tranmid'), ('a/r*', 'a_rs'),
              ('rp/r*', 'pl_radj'), ('inc', 'pl_orbincl')]


def read_asymmetric_errors(path):
    '''
    Lower and upper errors of the main parameters of a single-filter fit.

    `path` is TransitFit's results_with_asymmetric_errors.csv. Returns a dict
    with `<name>_lower` (negative, as in the file) and `<name>_upper` for each
    of ASYMMETRIC, in that order, or NaN for those it cannot read: all of them if
    the file is missing (it is only written in folded mode), one if that parameter
    is not in it. With one
    value per epoch (TTV fits) the first is used.
    '''
    out = {f'{name}_{side}': np.nan
           for _, name in ASYMMETRIC for side in ('lower', 'upper')}
    try:
        table = read_csv(path)
    except (OSError, ValueError):
        return out
    if not {'Parameter', 'Lower_error', 'Upper_error'} <= set(table.columns):
        return out
    for parameter, name in ASYMMETRIC:
        row = table[table['Parameter'] == parameter]
        if len(row):                    # each parameter is independent
            try:
                out[f'{name}_lower'] = float(row['Lower_error'].iloc[0])
                out[f'{name}_upper'] = float(row['Upper_error'].iloc[0])
            except ValueError:
                pass
    return out


class FitResults:
    '''
    The values and errors of a single-filter (TESS) fit, read from TransitFit's Complete_results.csv, and its asymmetric errors if written.
    Rp/R*, a and the inclination are the medians of the posterior where `posterior.csv` is beside it (ADR 0065), with half the width of their
    central 68% as the error; the rest are TransitFit's highest-likelihood values.
    '''

    def __init__(self, path, fit_ttv=False):
        '''
        Read the results file. `path` is TransitFit's Complete_results.csv.
        With fit_ttv there is one t0 per epoch and the first is used. An error
        that is not a number (fixed parameter, shown as '-') is stored as 0.0
        for ecc and w, and the period error is 0.0 if it cannot be read.
        '''
        self.asymmetric = read_asymmetric_errors(
            os.path.join(os.path.dirname(path), 'results_with_asymmetric_errors.csv'))
        master = read_csv(path, index_col='Parameter')[['Best', 'Error']]
        best, error = master['Best'], master['Error']
        self.P = best['P']
        self.q0, self.q0err = best['q0'], error['q0']
        self.q1, self.q1err = best['q1'], error['q1']
        self.u0, self.u0err = best['u0'], error['u0']
        self.u1, self.u1err = best['u1'], error['u1']
        try:
            # .iloc[0]: newer pandas refuses float() on a one-element Series
            self.Perr = float(error.filter(like='P', axis=0).iloc[0])
        except (ValueError, IndexError, TypeError):
            self.Perr = float()
        if fit_ttv == True:
            # one row per epoch (a single value if there is only one)
            self.t0 = np.atleast_1d(best['t0'])[0]
            self.t0err = float(np.atleast_1d(error['t0'])[0])
        else:
            self.t0 = best['t0']
            self.t0err = float(error['t0'])
        self.a, self.aerr = best['a/AU'], float(error['a/AU'])
        self.ar, self.arerr = best['a/r*'], float(error['a/r*'])
        self.rp, self.rperr = best['rp/r*'], float(error['rp/r*'])
        self.inc, self.incerr = best['inc'], float(error['inc'])
        self.use_middle(read_posterior(os.path.dirname(path)))
        self.ecc = best['ecc']
        self.eccerr = self._float_or_zero(error, 'ecc')
        self.w = best['w']
        self.werr = self._float_or_zero(error, 'w')
        orbit = read_orbit(os.path.dirname(path))
        if orbit:                       # a circle was fitted and its result converted to this orbit (ADR 0066)
            self.ecc, self.eccerr, self.w, self.werr = orbit['ecc'], orbit['ecc_err'], orbit['w'], orbit['w_err']

    def use_middle(self, posterior):
        '''Take Rp/R*, a/R* (and a in AU with it) and the inclination from `posterior` (what `read_posterior` returns), with their lower and upper errors. What it lacks stays.'''
        for key, name, column in ((('a/r*', '-'), 'ar', 'a_rs'), (('rp/r*', '0'), 'rp', 'pl_radj'), (('inc', '-'), 'inc', 'pl_orbincl')):
            if key not in posterior:
                continue
            middle, lower, upper = posterior[key]
            if name == 'ar':
                self.a, self.aerr = self.a * middle / self.ar, self.aerr * middle / self.ar          # the same star; its radius is most of the error
            setattr(self, name, middle)
            setattr(self, f'{name}err', (lower + upper) / 2)
            self.asymmetric.update({f'{column}_lower': -lower, f'{column}_upper': upper})

    @staticmethod
    def _float_or_zero(error, name):
        '''
        The error of parameter `name` from the `error` Series, as a float.
        Fixed parameters have '-' as their error, which gives 0.0.
        '''
        try:
            return float(error[name])
        except ValueError:
            return float()

    def parameters(self):
        '''
        Returns the fitted values and errors under the archive's column names,
        in table order, as a dict of name to float. Note that pl_radj holds the
        fitted Rp/R*, not a radius in Jupiter radii, and pl_orbsmax the
        semi-major axis in AU. The asymmetric errors are separate, in
        `self.asymmetric`, so that they can go at the end of a summary row.
        '''
        return {
            'pl_orbper': self.P, 'pl_orbpererr1': self.Perr,
            'pl_tranmid': self.t0, 'pl_tranmiderr1': self.t0err,
            'pl_orbsmax': self.a, 'pl_orbsmaxerr1': self.aerr, 'pl_radj': self.rp,
            'pl_radjerr1': self.rperr, 'pl_orbincl': self.inc,
            'pl_orbinclerr1': self.incerr, 'pl_orbeccen': self.ecc,
            'pl_orbeccenerr1': self.eccerr,
            'pl_orblper': self.w, 'pl_orblpererr1': self.werr,
            'q0': self.q0, 'q0err': self.q0err,
            'q1': self.q1, 'q1err': self.q1err, 'u0': self.u0, 'u0err': self.u0err,
            'u1': self.u1, 'u1err': self.u1err}


def near_transit(df, margin=2.5):
    '''
    Keep the points within a symmetric phase window around the transit.

    `df` is a DataFrame with 'Phase' and 'Best fit curve' columns. The window
    is centred on the middle of the fitted transit (the first to last phase at
    which the model is below 1) and extends `margin` transit durations beyond
    each end, or as far as the data reach on both sides if that is less, so
    the transit is always in the middle of the frame. A frame of the old kind,
    cut by number of points, was off-centre whenever the points were unevenly
    spread in phase. All the points are returned if the model never leaves 1,
    is never 1, or the data do not reach one transit width either side of
    the middle. Returns a DataFrame.
    '''
    in_transit = ~np.isclose(df['Best fit curve'], 1., rtol=1e-5, atol=1e-8)
    if not in_transit.any() or in_transit.all():
        return df
    first, last = df['Phase'][in_transit].min(), df['Phase'][in_transit].max()
    width, middle = last - first, (first + last) / 2
    reach = min(middle - df['Phase'].min(), df['Phase'].max() - middle)
    if reach < width:
        return df
    half = min(width / 2 + margin * width, reach)
    return df[(df['Phase'] - middle).abs() <= half]


def read_fitted_lc(exoplanet, transits, filter_idx=0, epochs=None, with_epoch=False):
    '''
    Reads in the fitted, detrended light curves of one filter and cleans them.

    By default reads epochs 0..transits-1 of filter 0 (the TESS pipeline).
    For multi-filter fits pass filter_idx and the list of epoch numbers
    that belong to that filter. The curves are merged and sorted by phase. The
    points are kept if they lie in the transit or within a margin of 2.5 times
    the number of in-transit points either side of it (everything is kept when
    that leaves under 5% of the points, or no transit is found); residuals from
    the best fit are then sigma clipped (4, 5 or 6 sigma, chosen by the depth of
    the fit, using the MAD standard deviation).

    Parameters
    ----------
    exoplanet : str
        Planet name; files are read from firefly_runs/<exoplanet>/fitted_lightcurves/.
    transits : int
        Number of epochs to read when `epochs` is None.
    filter_idx : int, optional
        TransitFit filter index. The default is 0.
    epochs : sequence of int, optional
        Epoch numbers to read. The default is None, meaning 0..transits-1.
    with_epoch : bool, optional
        Also return the epoch number of each retained point. The default is False.

    Returns
    -------
    tuple of numpy arrays
        (phase, normalised flux, flux uncertainty, phase again, best-fit
        curve value), the last two being the model at the retained points,
        after the masking and sigma clipping described above; with `with_epoch`,
        the epoch number of each point is a sixth array.

    Raises
    ------
    FileNotFoundError
        If a fitted light curve csv is missing.
    '''
    epoch_no = transits
    epoch_list = list(range(0, epoch_no)) if epochs is None else list(epochs)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Read in lc's
    # Concatenate once: starting from an empty DataFrame(columns=...) leaves
    # every column as object dtype in newer pandas, which breaks sigma_clip.
    frames = []
    for i in epoch_list:
        file = f'firefly_runs/{exoplanet}/fitted_lightcurves/t0_f{filter_idx}_e{i}_detrended.csv'
        frames.append(pd.read_csv(file)[['Phase', 'Normalised flux',
                                         'Flux uncertainty','Best fit curve']].assign(Epoch=i))
    df = pd.concat(frames, ignore_index=True)
    
    df = df.sort_values('Phase').reset_index(drop=True)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Zoom in on transits, symmetrically in phase (ADR 0006)
    fit_combined = df['Best fit curve']
    df_transit_mask = near_transit(df).copy()      # a copy: a column is added to it below
    # Check if the data masked leaves a significant transit
    if len(df_transit_mask) < int(0.05*len(fit_combined)):
        df_transit_mask = df
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Sigma clipping
    fluxdiff = np.max(df['Best fit curve']) - np.min(df['Best fit curve'])
    if fluxdiff < 0.001:
        sigma = 4
    elif 0.001 <= fluxdiff <= 0.005:
        sigma = 5
    else:
        sigma = 6
    df_transit_mask['Residual'] = df_transit_mask['Normalised flux'] \
                                  - df_transit_mask['Best fit curve']
    clip = sigma_clip(df_transit_mask['Residual'], sigma=sigma, 
                      stdfunc=mad_std).mask
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Apply Mask
    df_clipped_mask = df_transit_mask[~clip]
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Assign numpy arrays
    time_all = df_clipped_mask['Phase'].values
    flux_all = df_clipped_mask['Normalised flux'].values
    flux_err_all = df_clipped_mask['Flux uncertainty'].values
    fit_xall = df_clipped_mask['Phase'].values
    fit_yall = df_clipped_mask['Best fit curve'].values
    if with_epoch:
        return (time_all, flux_all, flux_err_all, fit_xall, fit_yall,
                df_clipped_mask['Epoch'].values)
    return time_all, flux_all, flux_err_all, fit_xall, fit_yall


# The tolerance, in normalised flux, with which the rebuilt model has to reproduce the
# model column of the fitted curves before it is drawn instead of them
MODEL_TOLERANCE = 1e-5
MODEL_POINTS = 2000


def read_model_curve(exoplanet, filter_idx, phase, model, n=MODEL_POINTS):
    '''
    The fitted transit model on a fine grid of phase, to draw as the model line.

    The fitted curves hold the model only at the phases of the data, so a line drawn
    through them joins points with straight segments across any gap: the occultation gaps
    and sparse ingress and egress of HST visits, as against TransitFit's own plot, which
    evaluates the model on a fine grid. This rebuilds the model with batman from the
    quadratic limb-darkening fit in firefly_runs/<exoplanet>/output_parameters/summary_output.csv
    (P, a/R*, inclination, eccentricity, w, and the filter's Rp/R*, u0 and u1) and checks
    it against `model`, the model column at `phase`, before using it.

    Parameters
    ----------
    exoplanet : str
        Planet name.
    filter_idx : int
        TransitFit filter index.
    phase, model : array
        The phases of the plotted data and the fitted model's value at them.
    n : int
        Points in the grid, spread over the range of `phase`.

    Returns
    -------
    (phase grid, model) as arrays, or None if the parameters cannot be read, are not a
    quadratic fit, or do not reproduce `model` to MODEL_TOLERANCE (then the caller draws
    the model through the data phases, as before).
    '''
    import batman
    try:
        table = read_csv(f'firefly_runs/{exoplanet}/output_parameters/summary_output.csv',
                         dtype=str)
        rows = table[table['Filter'].isin(['-', str(filter_idx)])]
        value = lambda name: float(rows[rows['Parameter'] == name]['Best'].iloc[0])
        params = batman.TransitParams()
        params.t0, params.per = 0., value('P')
        params.rp, params.a, params.inc = value('rp/r*'), value('a/r*'), value('inc')
        params.ecc, params.w = value('ecc'), value('w')
        params.u, params.limb_dark = [value('u0'), value('u1')], 'quadratic'
        phase, model = np.asarray(phase, float), np.asarray(model, float)
        rebuilt = batman.TransitModel(params, phase * params.per).light_curve(params)
        if not np.all(np.abs(rebuilt - model) <= MODEL_TOLERANCE):
            return None
        grid = np.linspace(phase.min(), phase.max(), n)
        return grid, batman.TransitModel(params, grid * params.per).light_curve(params)
    except (OSError, IndexError, KeyError, ValueError):
        return None
