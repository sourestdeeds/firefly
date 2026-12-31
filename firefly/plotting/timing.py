"""
Observed minus calculated (O-C) transit timing plots.
"""
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from matplotlib import gridspec
from matplotlib import pyplot as plt


def oc(t0, t0_err, file='Complete_Results.csv', exoplanet=None):
    '''
    Observed minus calculated mid-transit times with a Lomb-Scargle
    periodogram, from a TransitFit results file with one t0 per epoch.

    Parameters
    ----------
    t0 : float
        Observed mid-transit time (BJD, days), compared with each epoch's
        fitted t0 in `file`.
    t0_err : float
        Uncertainty on `t0`, in days.
    file : str, optional
        TransitFit results csv with one t0 row per epoch. The default is
        'Complete_Results.csv'.
    exoplanet : str, optional
        Planet name. If given, the figure is saved under firefly_runs/<exoplanet>/,
        otherwise to 'O-C.jpg' in the current directory. The default is None.

    Writes the figure and returns nothing. The O-C values are the fitted t0 of
    each epoch minus `t0`, in minutes, with the two errors added in quadrature;
    the x axis is the epoch number.
    '''
    path_ttv = file
    data_ttv = pd.read_csv(path_ttv).set_index('Parameter') \
                .filter(like = 't0', axis=0).drop(['Telescope', 'Filter'], axis=1)
    
    t0_o = t0 # data['Best'] .values
    t0_oerr = t0_err # data['Error'].astype(float) .values
    t0_c = data_ttv['Best'] .values
    t0_cerr = data_ttv['Error'].astype(float) .values
    epoch_no = (data_ttv['Epoch'].astype(int) + 1) . values
    
    ominusc = (t0_c - t0_o) * (24 * 60)
    ominuscerr = np.hypot(t0_cerr, t0_oerr) * (24 * 60)

    
    # Generalised Lomb Scargle Floating Mean
    ls = LombScargle(epoch_no, ominusc, ominuscerr)
    frequency, power = ls.autopower(nyquist_factor=1, samples_per_peak=100)
    
    # False Alarm Probability
    fap = ls.false_alarm_probability(power.max())
    levels = [0.99, 0.5, 0.05, 0.01]
    false_alarm_levels = ls.false_alarm_level(levels)
    pack = {'FAP':false_alarm_levels, 'Percentage':levels}
    period = 1/frequency[np.argmax(power)]
    # Get the best frequency for plotting??
    fit_x = np.linspace(epoch_no.min(), epoch_no.max(), 1000)
    fit_y = ls.model(fit_x, frequency[np.argmax(power)])
    
    
    # Make figure and axes
    fig = plt.figure(figsize=(12,8))
    gs = gridspec.GridSpec(2, 1)

    oc_ax = fig.add_subplot(gs[0])
    ls_ax = fig.add_subplot(gs[1])

    #Plot data
    oc_ax.errorbar(epoch_no, ominusc, ominuscerr, marker='.',
                   elinewidth=0.8, color='dimgrey', linestyle='',
                   capsize=2, alpha=0.8, zorder=1)
    oc_ax.scatter(epoch_no, ominusc, marker='.', color='dimgrey', zorder=2)
    oc_ax.axhline(0, color='black', linestyle='--', linewidth=1)
    oc_ax.plot(fit_x, fit_y, color='red', alpha=0.8)
    
    #ls_ax.scatter(1/frequency, power, color='dimgrey', alpha=0.1, zorder=1, s=10)
    ls_ax.plot(1/frequency, power, linestyle='-', linewidth=0.75, zorder=2,
               marker='', color='k')
    pos = period * 1.97
    for (level, i) in zip(false_alarm_levels, levels):
        ls_ax.axhline(level, color='r', linestyle='--', alpha=0.8)
        ls_ax.annotate(f'{str(int(i*100))}'+'$\\%$',
                       (pos, level*1.018), color='k', ha='center')
    ls_ax.annotate(f'Period: {int(period)}\n{fap*100:.2f}$\\%$',
                        (period, power.max()*1.03), color='k', weight='bold', ha='center')
    # Sort out labels etc
    oc_ax.set_xlabel('Epoch')
    oc_ax.set_ylabel('O-C (minutes)')

    ls_ax.set_xlabel('Period (Epochs)')
    ls_ax.set_ylabel('Power')

    oc_ax.tick_params('both', which='both', direction='in', bottom=True, left=True)
    ls_ax.tick_params('both', which='both', direction='in', bottom=True, left=True)

    ls_ax.set_xscale('linear')
    ls_ax.set_xlim([0, period * 2])
    upper_y_fap = false_alarm_levels[2] * 1.5
    upper_y_pow = max(power) * 1.2
    upper_y = np.max([upper_y_fap, upper_y_pow])
    ls_ax.set_ylim([-0.01, upper_y])
    fig.tight_layout()
    if exoplanet==None:
        fig.savefig('O-C.jpg', bbox_inches='tight')
    else:
        fig.savefig(f"firefly_runs/{exoplanet}/{exoplanet.lower().replace(' ', '')}_o-c.jpg",
                    bbox_inches='tight')
    plt.close(fig)

    
def oc_limits(values):
    '''
    The y limits of an O-C panel that hold every one of `values` (minutes). Mixed signs get 1.5 times the lowest and twice the
    highest, as before; when all the values lie on one side of zero, scaling them would cut some off (all between 4 and 6 gave
    limits of 6 and 12), so half the range is added beyond the end instead. Returns (low, high).
    '''
    low, high = float(np.nanmin(values)), float(np.nanmax(values))
    span = (high - low) or abs(high) or 1.
    return (low * 1.5 if low < 0 else low - span / 2), (high * 2 if high > 0 else high + span / 2)


def make_epoch_converter(exoplanet):
    '''
    Converts between the epoch idx used in TF and the epoch idx used in
    file naming (they don't match because we removed some things)

    `exoplanet` is the planet name; firefly_runs/<exoplanet>/data_paths.csv is read.
    Returns a dict {epoch index: curve csv path}, from the Epochs and Path
    columns of that file.
    '''
    data = pd.read_csv(f'firefly_runs/{exoplanet}/data_paths.csv')
    #print(data.columns)
    converter = {}

    for i, row in data.iterrows():
        #print(row[' Epoch'])
        converter[row['Epochs']] = row['Path']#[15:]

    return converter

def find_epoch_no(epoch_idx, t0, P, epoch_converter):
    '''
    Given an epoch idx from TransitFit, finds the number of orbits that have
    passed to get to this epoch - Useful for things like O-C plots!

    Parameters
    ----------
    epoch_idx : int
        TransitFit epoch index, a key of `epoch_converter`.
    t0 : float
        Reference mid-transit time (BJD, days).
    P : float
        Orbital period in days.
    epoch_converter : dict
        {epoch index: curve csv path}, from make_epoch_converter.

    Returns
    -------
    float
        Number of whole periods (floor of the elapsed time over `P`, as a
        float) between `t0` and the last time in that epoch's curve.

    Raises
    ------
    KeyError
        If `epoch_idx` is not in `epoch_converter`.
    FileNotFoundError
        If the curve csv cannot be read.
    '''
    # Load up the relevant data file
    path = epoch_converter[epoch_idx]

    data = pd.read_csv(path)

    # Get the last time value and calculate how many periods have elapsed between t0 and then.
    return (data['Time'].values[-1] - t0)// P
  
def oc_fold(t0, t0err, P, file='Complete_results.csv', exoplanet=None, longterm=True):
    '''
    O-C diagram, folded on the strongest Lomb-Scargle period.

    Parameters
    ----------
    t0, t0err : float
        Reference mid-transit time (BJD, days) and its uncertainty. The O-C
        values are each epoch's fitted t0 minus this reference (observed minus
        calculated: positive when the transit is late); `t0err` is not used in
        the calculation.
    P : float
        Orbital period in days.
    file : str
        TransitFit results csv with one t0 row per epoch.
    exoplanet : str
        Planet name. Required: firefly_runs/<exoplanet>/data_paths.csv is read to find
        each epoch.
    longterm : bool
        If True, the periodogram is sampled at 75 points per peak over its
        default frequency range. If False it is sampled at 25 points per peak
        and periods longer than P x (number of epochs // 2) days are not
        searched.

    Writes firefly_runs/<exoplanet>/<exoplanet> o-c longterm.jpg, or '... o-c.jpg'
    when longterm is False.

    Returns
    -------
    tuple
        (reduced chi squared of the O-C values about zero, with the number
        of epochs as degrees of freedom; its offset from 1 in units of
        sqrt(2/N), "sigma"; the mean absolute difference between the O-C values
        and their uncertainties, in minutes; the Lomb-Scargle false alarm
        probability of the strongest peak; the period of that peak, in days: the
        time axis is the elapsed whole periods times P, in days, and the
        periodogram panel is drawn against the same period.)
    '''
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Read in TTV Data
    converter = make_epoch_converter(exoplanet)
    path_ttv = file
    data_ttv = pd.read_csv(path_ttv).set_index('Parameter') \
                .filter(like = 't0', axis=0).drop(['Telescope', 'Filter'], axis=1)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Compute o-c
    t0_o = t0
    t0_oerr = t0err
    t0_c = data_ttv['Best'] .values
    t0_cerr = data_ttv['Error'].astype(float) .values
    epoch_no = np.array([find_epoch_no(i, t0_o, P, converter)
                         for i in range(len(t0_c))]) * P
    epoch_no = epoch_no - epoch_no[0]
    # observed (fitted) minus calculated (reference), as in oc(); a new array: pandas 3 hands out read-only views
    ominusc = (t0_c - t0_o) * (24 * 60)
    ominuscerr = t0_cerr * (24 * 60)
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Chi 2
    from sklearn.metrics import mean_absolute_error
    loss = mean_absolute_error(ominusc,ominuscerr)
    dof = len(ominusc)
    chi2_red = np.sum( (ominusc)**2 / (ominuscerr)**2)/dof
    sigma = np.sqrt(2./len(ominusc))
    nsig = (chi2_red-1)/sigma
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Do the Lomb-Scargel stuff.
    ls = LombScargle(epoch_no, ominusc, ominuscerr)
                
    max_p = P * len(ominusc)//2
    if longterm==True:
        frequency, power = ls.autopower(nyquist_factor=1, samples_per_peak=75)
    else:
        frequency, power = ls.autopower(nyquist_factor=1, samples_per_peak=25,
                                    minimum_frequency=1/max_p)
    best_f = frequency[np.argmax(power)]
    best_P = 1/frequency[np.argmax(power)]
    epoch_phase = (epoch_no - (epoch_no //best_P) * best_P)/best_P
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # FAP
    fap = ls.false_alarm_probability(power.max())
    levels = [0.5, 0.05, 0.01]
    false_alarm_levels = ls.false_alarm_level(levels)
    pack = {'FAP':false_alarm_levels, 'Percentage':levels}
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Fold and Fits
    epoch_phase = (epoch_no  - (epoch_no //best_P) * best_P)/best_P
    fit_x = np.linspace(epoch_no.min(), epoch_no.max(), 10000)
    fit_y = ls.model(fit_x, frequency[np.argmax(power)])
    fit_x_phase = (fit_x - (fit_x //best_P) * best_P)/best_P
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Begin Plots
    fig = plt.figure(figsize=(12,8))
    gs = gridspec.GridSpec(3, 1)
    plt.set_cmap('plasma')
    
    oc_ax = fig.add_subplot(gs[0])
    phase_ax = fig.add_subplot(gs[1])
    ls_ax = fig.add_subplot(gs[2])
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # o-c Plot
    oc_ax.errorbar(epoch_no, ominusc, ominuscerr, marker='.',
                   elinewidth=0.8, color='dimgrey', linestyle='',
                   capsize=2, alpha=0.8, zorder=1)
    oc_ax.scatter(epoch_no, ominusc, marker='.', zorder=2,
                  c=epoch_no)
    oc_ax.axhline(0, color='black', linestyle='--', linewidth=1)
    oc_ax.plot(fit_x, fit_y, color='red', alpha=0.8)
    red = 'dof'
    from matplotlib.offsetbox import AnchoredText
    txt = AnchoredText(f'$\\chi^2_{{{red}}} = {chi2_red:.2f}\\, ({nsig:.2f}\\sigma)$' +\
                        f'\n$\\mu_{{error}}= {loss:.2f}$',
                        loc='upper right', frameon=False,
                        prop=dict(fontweight="bold"))
    oc_ax.add_artist(txt)
    oc_ax.set_ylim(oc_limits(ominusc))
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Phase Plot
    phase_ax.errorbar(epoch_phase, ominusc, ominuscerr, marker='.',
                      elinewidth=0.8, color='dimgrey', linestyle='', capsize=2,
                      alpha=0.8, zorder=1)
    phase_ax.scatter(epoch_phase, ominusc, c=epoch_no,
                     marker='.',  zorder=2, alpha=0.5)
    phase_ax.axhline(0, color='black', linestyle='--', linewidth=1)
    phase_ax.plot(fit_x_phase[np.argsort(fit_x_phase)],
               fit_y[np.argsort(fit_x_phase)], color='red', alpha=0.8)
    
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # LS Plot
    ls_ax.plot(1/frequency, power, linestyle='-', linewidth=0.75, zorder=2,
               marker='', color='k')
    
    pos = best_P * 1.97
    for (level, i) in zip(false_alarm_levels, levels):
            ls_ax.axhline(level, color='r', linestyle='--', alpha=0.8)
            ls_ax.annotate(f'{str(int(i*100))}'+'$\\%$',
                           (pos, level*1.018), color='k', ha='center')
    ls_ax.annotate(f'Peak: {best_P:.2f} d\n{fap*100:.2f}$\\%$',
                        (best_P, power.max()*1.03), color='k', weight='bold', ha='center')
    #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#
    # Labels
    oc_ax.set_xlabel('Time since the first epoch (days)')
    oc_ax.set_ylabel('O-C (Minutes)')
    phase_ax.set_xlabel('Phase')
    phase_ax.set_ylabel('O-C (Minutes)')

    ls_ax.set_xlabel('Period (Days)')
    ls_ax.set_ylabel('Power')

    oc_ax.tick_params('both', which='both', direction='in', bottom=True, left=True)
    phase_ax.tick_params('both', which='both', direction='in', bottom=True, left=True)
    ls_ax.tick_params('both', which='both', direction='in', bottom=True, left=True)
    
    ls_ax.set_xlim([0, best_P * 2])
    
    upper_y_fap = false_alarm_levels[2] * 1.5
    upper_y_pow = max(power) * 1.2
    upper_y = np.nanmax([upper_y_fap, upper_y_pow])
    ls_ax.set_ylim([-0.01, upper_y])
    ls_ax.set_xscale('linear')

    fig.tight_layout()
    if exoplanet==None:
        fig.savefig('O-C_fold.jpg', bbox_inches='tight')
    else:
        if longterm==True:
            fig.savefig(f"firefly_runs/{exoplanet}/{exoplanet} o-c longterm.jpg",
                    bbox_inches='tight')
        else:
            fig.savefig(f"firefly_runs/{exoplanet}/{exoplanet} o-c.jpg",
                    bbox_inches='tight')
    plt.close(fig)
    return chi2_red, nsig, loss, fap, best_P
