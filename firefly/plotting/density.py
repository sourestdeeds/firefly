"""
Folded light curve plots coloured by point density.

DensityData does the numbers; the draw functions make the four figures. Each
figure sets its own seaborn style and colormap first: the order matters.
"""
import numpy as np
import seaborn as sns
from matplotlib import colors, gridspec
from matplotlib import pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.offsetbox import AnchoredText
from scipy.interpolate import interpn
from transitfit.lightcurve import LightCurve

from ..results import read_fitted_lc


class DensityData:
    '''
    One filter's folded curve: residuals, binned values, point density and the
    scatter statistics. cadence is in seconds, P in days.
    '''

    def __init__(self, exoplanet, transits, P, cadence, filter_idx=0, epochs=None):
        '''Read the fitted curves and compute everything the figures need.'''
        x, y, yerr, fit_x, fit_y = read_fitted_lc(exoplanet, transits,
                                                  filter_idx, epochs)
        diff = y - fit_y
        self.mad = np.std(diff)
        cad_bin = (cadence / 60) / (P * 60 * 24)
        lc = LightCurve(x, y, yerr)
        n_bins = int((x.max() - x.min())/cad_bin)
        (self.binned_phase, self.binned_flux, _,
         self.binned_residuals) = lc.bin(cad_bin, diff)
        self.madbin = np.std(self.binned_residuals)
        self.obs_depth = 1 - np.min(fit_y)

        data, x_e, y_e = np.histogram2d(x, y, bins=[n_bins, n_bins], density=True)
        z = interpn((0.5*(x_e[1:] + x_e[:-1]), 0.5*(y_e[1:]+y_e[:-1])),
                    data, np.vstack([x, y]).T, method="splinef2d",
                    bounds_error=False)
        # To be sure to plot all data
        z[np.where(np.isnan(z))] = 0.0
        # Sort the points by density, so that the densest points are plotted
        # last. yerr and the fitted curve keep their original order.
        idx = z.argsort()
        self.x, self.y, self.z, self.diff = x[idx], y[idx], z[idx], diff[idx]
        self.yerr, self.fit_x, self.fit_y = yerr, fit_x, fit_y
        self.cadences = len(self.y)

        # Residual histograms, the binned one scaled to the unbinned peak
        self.unbinned_counts, self.bins = np.histogram(self.diff, bins=30)
        binned_counts, _ = np.histogram(self.binned_residuals, self.bins)
        self.weighted_binned_counts = (binned_counts * self.unbinned_counts.max()
                                       / binned_counts.max())


def _style(theme):
    '''Apply a seaborn theme before a figure is made.'''
    sns.set_theme(style=theme)
    sns.set_context('paper')
    sns.set_palette('deep')


def _sigma_box(d):
    '''The text box with the binned and unbinned residual scatter.'''
    return AnchoredText(f'$\\sigma_{{unbinned}}={d.mad:.6f}$\n$' +
                        f'\\sigma_{{binned}}={d.madbin:.6f}$',
                        frameon=False, loc='lower right',
                        prop=dict(fontweight="bold"))


def _residual_layout():
    '''Light curve above residuals, with a colour bar and histogram beside.'''
    fig = plt.figure(figsize=(12, 8))
    gs = gridspec.GridSpec(2, 2, height_ratios=[3, 1], width_ratios=[10, 1])
    ax = fig.add_subplot(gs[0])
    cb_ax = fig.add_subplot(gs[1])
    res_ax = fig.add_subplot(gs[2])
    hist_ax = fig.add_subplot(gs[3], sharey=res_ax)
    return fig, ax, cb_ax, res_ax, hist_ax


def _histogram(hist_ax, bins, counts, colour, **kwargs):
    '''
    One horizontal, translucent residual histogram drawn on `hist_ax`, from
    bin edges `bins` and per-bin `counts`, in matplotlib colour `colour`.
    Extra keyword arguments (e.g. alpha) go to hist.
    '''
    rgba = colors.to_rgba(colour)
    facecolor = (rgba[0], rgba[1], rgba[2], 0.6)
    hist_ax.hist(bins[:-1], bins, weights=counts,
                 orientation='horizontal', color=facecolor,
                 edgecolor=colors.to_hex(rgba, keep_alpha=True),
                 histtype='stepfilled', **kwargs)


def _histograms(d, hist_ax):
    '''
    Unbinned and binned residual histograms of DensityData `d`, with a zero
    line, drawn on `hist_ax`.
    '''
    _histogram(hist_ax, d.bins, d.unbinned_counts, 'dimgrey')
    hist_ax.axhline(y=0, linestyle='--', color='k', zorder=3, lw=0.75)
    _histogram(hist_ax, d.bins, d.weighted_binned_counts, 'red', alpha=0.5)


def _finish(fig, ax, cb_ax, res_ax, hist_ax, path):
    '''
    Labels and colour bar of the residual layout, then save. `fig` and the
    axes `ax`, `cb_ax`, `res_ax`, `hist_ax` come from _residual_layout; the
    figure is saved to `path`.
    '''
    ax.xaxis.set_ticklabels([])
    cb_ax.axis('off')
    position = cb_ax.inset_axes([0.1, 0.1, 0.2, 0.8])
    hist_ax.tick_params('both', which='both', direction='in',
                        labelleft=False, labelbottom=False,
                        right=False, top=False)
    res_ax.set_xlabel('Phase')
    ax.set_ylabel('Normalised Flux')
    res_ax.set_ylabel('Residual')
    cbar = plt.colorbar(ScalarMappable(cmap='hot'), ax=cb_ax, shrink=0.3, cax=position)
    cbar.set_label('Normalised Flux Density')
    plt.subplots_adjust(hspace=.0)
    plt.subplots_adjust(wspace=.0)
    fig.savefig(path, bbox_inches='tight')


def _with_errorbars(d, path):
    '''
    Light curve and residuals with error bars, from DensityData `d`, saved
    to `path`.
    '''
    _style("whitegrid")
    txt = _sigma_box(d)
    fig, ax, cb_ax, res_ax, hist_ax = _residual_layout()
    plt.set_cmap('hot')
    # Residuals
    res_ax.errorbar(d.x, d.diff, d.yerr, color='dimgrey',
                    alpha=0.1, zorder=1, capsize=2, ls='none')
    res_ax.scatter(d.x, d.diff, s=5, c=d.z, edgecolor='none', zorder=2)
    res_ax.scatter(d.binned_phase, d.binned_residuals,
                   s=5, alpha=1, color='white', zorder=4, edgecolor='none')
    res_ax.axhline(y=0, linestyle='--', color='k', zorder=5, lw=0.75)
    plt.set_cmap('hot')
    # Light curve
    ax.errorbar(d.x, d.y, d.yerr, color='dimgrey',
                alpha=0.1, zorder=1, capsize=2, ls='none')
    ax.scatter(d.x, d.y, c=d.z, zorder=2, s=5, edgecolor='none')
    ax.add_artist(txt)
    ax.scatter(d.binned_phase, d.binned_flux, zorder=4, s=5,
               color='white', edgecolor='none', alpha=0.9)
    ax.plot(d.fit_x, d.fit_y, marker='', color='k', zorder=5, lw=1)
    _histograms(d, hist_ax)
    _finish(fig, ax, cb_ax, res_ax, hist_ax, path)


def _without_errorbars(d, path):
    '''
    Light curve and residuals without error bars, from DensityData `d`, saved
    to `path`.
    '''
    _style("darkgrid")
    txt = _sigma_box(d)
    fig, ax, cb_ax, res_ax, hist_ax = _residual_layout()
    plt.set_cmap('hot')
    res_ax.scatter(d.x, d.diff, s=5, alpha=0.8, c=d.z, edgecolor='none', zorder=1)
    res_ax.scatter(d.binned_phase, d.binned_residuals,
                   s=5, alpha=0.8, edgecolor='none', color='white', zorder=2)
    res_ax.axhline(y=0, color='k', linestyle='--', zorder=3, lw=0.75)
    # Light curve
    plt.set_cmap('hot')
    ax.xaxis.set_ticklabels([])
    ax.scatter(d.x, d.y, c=d.z, zorder=2, s=5, edgecolor='none')
    ax.plot(d.fit_x, d.fit_y, marker='', color='k', zorder=4, lw=1)
    ax.scatter(d.binned_phase, d.binned_flux, zorder=3, s=5, color='white',
               edgecolor='none')
    ax.add_artist(txt)
    _histograms(d, hist_ax)
    _finish(fig, ax, cb_ax, res_ax, hist_ax, path)


def _curve_layout():
    '''A single light curve panel.'''
    fig = plt.figure(figsize=(12, 6))
    ax = fig.add_subplot(gridspec.GridSpec(1, 1)[0])
    plt.set_cmap('hot')
    return fig, ax


def _label_and_save(fig, ax, path):
    '''Axis labels for the single panel `ax` of `fig`, then save to `path`.'''
    plt.xlabel('Phase')
    ax.set_ylabel('Normalised Flux')
    fig.savefig(path, bbox_inches='tight')


def _without_residuals_or_errorbars(d, path):
    '''Light curve only, from DensityData `d`, saved to `path`.'''
    _style("darkgrid")
    txt = _sigma_box(d)
    fig, ax = _curve_layout()
    ax.scatter(d.x, d.y, c=d.z, zorder=2, s=5, edgecolor='none')
    ax.scatter(d.binned_phase, d.binned_flux, zorder=3, s=5, color='white',
               edgecolor='none')
    ax.plot(d.fit_x, d.fit_y, marker='', color='k', zorder=3, lw=1)
    ax.add_artist(txt)
    _label_and_save(fig, ax, path)


def _without_residuals(d, path):
    '''
    Light curve with error bars, no residuals, from DensityData `d`, saved to
    `path`.
    '''
    _style("whitegrid")
    txt = _sigma_box(d)
    fig, ax = _curve_layout()
    ax.errorbar(d.x, d.y, d.yerr, color='dimgrey',
                alpha=0.1, zorder=1, capsize=2, ls='none')
    ax.scatter(d.x, d.y, c=d.z, zorder=2, s=5, edgecolor='none')
    ax.scatter(d.binned_phase, d.binned_flux, zorder=4, s=5, color='white',
               edgecolor='none')
    ax.plot(d.fit_x, d.fit_y, marker='', color='k', zorder=3, lw=1)
    ax.add_artist(txt)
    _label_and_save(fig, ax, path)


def density_scatter(exoplanet, transits, P, cadence, filter_idx=0,
                    epochs=None, suffix=''):
    """
    Folded light curve coloured by point density. Writes four figures to
    firefly/<exoplanet>/ (named '<exoplanet> density<suffix>.png' and the
    'noerr', 'noresiderr' and 'noresid' variants) and returns four numbers.

    Parameters
    ----------
    exoplanet : str
        Planet name; the fitted curves are read from firefly/<exoplanet>/.
    transits : int
        Number of fitted transit curves to read (see read_fitted_lc).
    P : float
        Orbital period in days.
    cadence : float
        Exposure time in seconds. It is converted to a fraction of the orbital
        phase (using `P`) and used as the bin width.
    filter_idx : int, optional
        TransitFit filter index to plot. The default is 0.
    epochs : sequence of int, optional
        Epoch indices of that filter's curves to read. The default is None,
        which reads the first `transits` curves (see read_fitted_lc).
    suffix : str, optional
        Appended to each figure's file name. The default is ''.

    Returns
    -------
    tuple
        (standard deviation of the residuals, standard deviation of the binned
        residuals, observed depth as 1 minus the minimum of the fitted curve,
        number of points plotted), all in normalised flux except the count.
    """
    d = DensityData(exoplanet, transits, P, cadence, filter_idx, epochs)
    prefix = f'firefly/{exoplanet}/{exoplanet} density'
    _with_errorbars(d, f'{prefix}{suffix}.png')
    _without_errorbars(d, f'{prefix} noerr{suffix}.png')
    _without_residuals_or_errorbars(d, f'{prefix} noresiderr{suffix}.png')
    _without_residuals(d, f'{prefix} noresid{suffix}.png')
    return d.mad, d.madbin, d.obs_depth, d.cadences
