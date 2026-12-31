"""
Folded light curve plots, coloured by point density or, when there are too few points for
a density to mean anything, by epoch (ADR 0013).

DensityData does the numbers; the draw functions make the four figures. Each
figure sets its own seaborn style and colormap first: the order matters.
"""
import numpy as np
import seaborn as sns
from matplotlib import colors, gridspec
from matplotlib import pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnchoredText
from scipy.interpolate import interpn

from ..utils.binning import bin_curve, red_noise_beta
from ..results import read_fitted_lc, read_model_curve
from .orbit import sky_points
from .system import planet_class, pm, radius_look, system_info
from .textures import earth_image, planet_image, star_image

# The residuals are binned to a fixed width, whatever the instrument's cadence, so that the
# binned scatter means the same thing for every mission
BIN_MINUTES = 10
# Below this many points, or with more epochs than a legend can hold, the density of points is
# not meaningful (a cell of the density grid holds one point) and points are coloured by epoch
DENSITY_MIN_POINTS = 1000
MAX_LEGEND_EPOCHS = 12
# A model point more than this below 1 is in transit (the contact lines)
CONTACT_DEPTH = 2e-5
MUTED = '#808080'
# The least a point is drawn where the points are coloured by density, and the most of an error bar: both fade with the density (ADR 0013)
FAINTEST, BAR = 0.05, 0.22
# The inset (ADR 0036): its box in axes fractions, tried in these places, first without a point under it
INSET_BOX = (0.52, 0.50)
INSET_SPOTS = ((0.02, 0.03), (0.02, 0.46), (0.52, 0.46), (0.22, 0.03))
INSET_SCALES = (1.0, 0.75, 0.55)


class DensityData:
    '''
    One filter's folded curve: residuals, binned values, point density and the
    scatter statistics. cadence is in seconds, P in days.
    '''

    def __init__(self, exoplanet, transits, P, cadence, filter_idx=0, epochs=None, system=None):
        '''Read the fitted curves and compute everything the figures need. `system` is a SystemInfo for the inset, or None.'''
        self.system = system
        self.name = exoplanet
        x, y, yerr, fit_x, fit_y, epoch = read_fitted_lc(exoplanet, transits, filter_idx,
                                                         epochs, with_epoch=True)
        diff = y - fit_y
        self.mad = np.std(diff)
        cad_bin = (cadence / 60) / (P * 60 * 24)
        n_bins = int((x.max() - x.min())/cad_bin)
        # Residuals binned to a fixed width. beta compares their scatter with what white
        # noise would give for the bins' mean count, in the form of Winn et al. (2008)
        self.bin_minutes = BIN_MINUTES
        (self.binned_phase, self.binned_flux, self.binned_residuals,
         counts) = bin_curve(x, y, diff, yerr, BIN_MINUTES / (P * 60 * 24))
        self.madbin = np.std(self.binned_residuals)
        self.beta = red_noise_beta(x, diff, yerr, BIN_MINUTES / (P * 60 * 24))
        self.obs_depth = 1 - np.min(fit_y)

        data, x_e, y_e = np.histogram2d(x, y, bins=[n_bins, n_bins], density=True)
        z = interpn((0.5*(x_e[1:] + x_e[:-1]), 0.5*(y_e[1:]+y_e[:-1])),
                    data, np.vstack([x, y]).T, method="splinef2d",
                    bounds_error=False)
        # To be sure to plot all data
        z[np.where(np.isnan(z))] = 0.0
        labels = np.unique(epoch)
        self.colour_by = ('density' if len(x) >= DENSITY_MIN_POINTS
                          or len(labels) > MAX_LEGEND_EPOCHS else 'epoch')
        # Sort the points by density, so that the densest points are plotted last
        idx = z.argsort() if self.colour_by == 'density' else np.arange(len(x))
        # the error bars follow their points; the fitted curve keeps its own order
        self.x, self.y, self.z, self.diff = x[idx], y[idx], z[idx], diff[idx]
        self.yerr, self.fit_x, self.fit_y = yerr[idx], fit_x, fit_y
        # The line to draw: the fitted model on a fine grid, as TransitFit plots it, so
        # that gaps in the data (HST orbits) are not crossed by straight segments
        curve = read_model_curve(exoplanet, filter_idx, fit_x, fit_y)
        self.model_x, self.model_y = curve if curve is not None else (fit_x, fit_y)
        self.cadences = len(self.y)
        # first and fourth contact: where the fitted model leaves 1
        inside = np.where(self.model_y < 1 - CONTACT_DEPTH)[0]
        self.t1, self.t4 = ((self.model_x[inside].min(), self.model_x[inside].max())
                            if len(inside) else (None, None))
        # How the points are coloured: scatter() keywords, and the epochs for a legend
        if self.colour_by == 'density':
            density = np.clip(self.z, 0, None)                      # the splines dip below 0 beside a dense cell
            self.fade = np.clip(density / density.max(), FAINTEST, 1)
            self.colour, self.legend, self.binned_colour = dict(c=self.z, alpha=self.fade), [], 'white'
        else:
            self.binned_colour = 'black'      # white would vanish on the pale background
            self.fade = np.full(len(x), 0.5)  # few points, each of which counts: none is fainter than another
            palette = sns.color_palette('deep', len(labels))
            lookup = {e: palette[k] for k, e in enumerate(labels)}
            self.colour = dict(c=[lookup[e] for e in epoch[idx]])
            self.legend = [Line2D([], [], marker='o', ls='', color=lookup[e],
                                  label=f'epoch {e}') for e in labels]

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
                        f'\\sigma_{{binned}}={d.madbin:.6f}$ ({d.bin_minutes} min)\n' +
                        f'$\\beta={d.beta:.2f}$',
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


def _finish(fig, ax, cb_ax, res_ax, hist_ax, path, d):
    '''
    Labels and colour bar of the residual layout, then save. `fig` and the
    axes `ax`, `cb_ax`, `res_ax`, `hist_ax` come from _residual_layout; `d` is the
    DensityData (a legend of epochs replaces the colour bar when it has one); the
    figure is saved to `path`.
    '''
    ax.xaxis.set_ticklabels([])
    cb_ax.axis('off')
    position = cb_ax.inset_axes([0.1, 0.1, 0.2, 0.8])
    hist_ax.tick_params('both', which='both', direction='in',
                        labelleft=False, labelbottom=False,
                        right=False, top=False)
    res_ax.set_xlabel('Phase')
    ax.set_ylabel(getattr(d, 'flux_label', 'Normalised Flux'))
    res_ax.set_ylabel('Residual')
    if d.legend:
        cb_ax.axis('on')
        cb_ax.set_axis_off()
        cb_ax.legend(handles=d.legend, loc='center left', frameon=False, title='Epoch')
        position.remove()
    else:
        cbar = plt.colorbar(ScalarMappable(cmap='hot'), ax=cb_ax, shrink=0.3, cax=position)
        cbar.set_label('Normalised Flux Density')
    plt.subplots_adjust(hspace=.0)
    plt.subplots_adjust(wspace=.0)
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)          # many filters make many figures; matplotlib warns after 20 open ones


def _count_under(ax, d, box):
    """How many plotted points lie under `box` = (x0, y0, w, h) in axes fractions."""
    ax.get_xlim(), ax.get_ylim()            # apply the autoscaling first: the transform is wrong until then
    xy = ax.transData.transform(np.column_stack([d.x, d.y]))
    fx, fy = ax.transAxes.inverted().transform(xy).T
    x0, y0, w, h = box
    return int(np.sum((fx >= x0) & (fx <= x0 + w) & (fy >= y0) & (fy <= y0 + h)))


def inset_place(ax, d):
    """(x0, y0, scale) of the inset box with no data under it; if every spot has some, the one with the fewest (always inside the axes)."""
    best = None
    for scale in INSET_SCALES:
        w, h = INSET_BOX[0] * scale, INSET_BOX[1] * scale
        for x0, y0 in INSET_SPOTS:
            if d.legend and x0 < 0.2 and y0 > 0.3:        # the legend of epochs is there
                continue
            n = _count_under(ax, d, (x0, y0, w, h))
            if best is None or n < best[0]:
                best = (n, x0, y0, scale)
            if n == 0:
                return x0, y0, scale
    return best[1:] if best else None


def _star_planet_inset(ax, d):
    """
    The host star and the planet at mid-transit, with the orbit as Earth sees it, to scale, in the least crowded corner (ADR 0036).
    FROM THE FIT: the disc, limb darkening, Rp/R*, b and a/R* with their errors, the orbit. FROM THE ARCHIVE: R*, Teff, mass, the
    inclination it is compared with. ESTIMATES: the class and the colours. Earth is drawn at its size against the planet's.
    """
    i = d.system
    place = inset_place(ax, d)
    if i is None or place is None:
        return
    x0, y0, sc = place
    ss = max(sc, 0.75)               # text does not shrink below this, nor does its line spacing
    xr = float(np.clip(i.a * 1.1, 1.5, 3.0)) if np.isfinite(i.a) else 1.5      # how far out the orbit is shown
    ins = ax.inset_axes([x0, y0 + 0.14 * sc, 0.30 * sc, 0.38 * sc])
    ins.axis('off')
    ins.set_anchor('SW')
    ins.imshow(star_image(i, 600, d.name), extent=[-1.5, 1.5, -1.5, 1.5], origin='lower', zorder=2)
    b, k, b_err = i.b, i.k, i.b_err
    if np.isfinite(b_err):                     # the chord's uncertainty (the fit's errors on a/R* and i)
        ins.axhspan(b - b_err, b + b_err, xmin=0, xmax=1, color=MUTED, alpha=0.18, lw=0, zorder=0)
    if np.isfinite(i.a) and i.a > 1:           # the orbit as Earth sees it (fit): the far side dashed behind the star, the near side in front
        X, Y, depth = sky_points(i.a, i.inc, i.ecc, i.w)
        near, far = np.where(depth > 0, 1.0, np.nan), np.where(depth > 0, np.nan, 1.0)
        ins.plot(X * far, Y * far, color=MUTED, lw=0.9, ls='--', zorder=1)
        ins.plot(X * near, Y * near, color='#444444', lw=1.0, zorder=6)
    dx = np.sqrt(max((1 + k) ** 2 - b ** 2, 0))
    ins.plot([-xr, xr], [b, b], color=MUTED, lw=0.6, ls=':', zorder=1)
    for xc in (-dx, dx):
        ins.add_patch(plt.Circle((xc, b), k, fill=False, ec=MUTED, lw=0.8, ls='--', zorder=5))
    ins.add_patch(plt.Circle((0, b), k, fc='#16100a', ec='#6b4b2b', lw=0.7, zorder=7))
    ins.set_xlim(-xr, xr)
    ins.set_ylim(-1.5, 1.5)
    ins.set_aspect('equal')
    text = dict(transform=ax.transAxes, fontsize=9 * ss, color='#333333', va='bottom', zorder=8)
    sizes = np.isfinite(i.rstar)
    label, how = planet_class(i.rp_earth, i.mass, i.rp_earth_err)
    # Earth beside the planet's portrait, at the ratio of their radii (never smaller than a visible dot)
    chip_w, chip_h = 0.05 * sc, 0.09 * sc
    cx = x0 + 0.04 * sc
    if sizes:
        f = float(np.clip(1.0 / i.rp_earth, 0.1, 1.0))
        earth = ax.inset_axes([x0, y0, chip_w * f, chip_h * f])
        earth.imshow(earth_image(40), extent=[-1, 1, -1, 1], origin='lower')
        earth.set_aspect('equal')
        earth.axis('off')
        ax.text(x0 - 0.002, y0 - 0.004 * ss, 'Earth', **{**text, 'fontsize': 8 * ss, 'va': 'top', 'color': '#444444'})
    chip = ax.inset_axes([cx, y0, chip_w, chip_h])
    look = radius_look(label, i.rp_earth, i.mass, i.rp_earth_err) if how == 'mass' else label
    chip.imshow(planet_image(look, i.teq, 160, d.name), extent=[-1, 1, -1, 1], origin='lower')
    chip.set_aspect('equal')
    chip.axis('off')
    tx = cx + 0.088 * ss             # room for the planet's name above its picture
    ax.text(cx, y0 + chip_h + 0.006 * ss, d.name, **{**text, 'fontsize': 9 * ss, 'va': 'bottom', 'color': '#222222'})   # the planet's name above its picture
    # three short rows, the source of each in the grey word at the left: an estimate, the archive's values, the fit's
    basis = {'mass': 'mass', 'radius': 'radius'}.get(how)
    eq = f'  $T_{{\\rm eq}} = {i.teq:.0f}$ K' if np.isfinite(i.teq) else ''
    rows = [('Estimate', (f'{label} (from {basis})' if basis else 'class unknown') + eq)]
    arch = []
    if sizes:
        arch.append(f'$R_p = {pm(i.rp_jup, i.rp_jup_err, True)}\\,R_{{\\rm Jup}}$')
        arch.append(f'$R_\\star = {i.rstar:.2f}\\,R_\\odot$')
    if np.isfinite(i.teff):
        arch.append(f'{i.teff:.0f} K')
    rows.append(('Archive', '   '.join(arch) if arch else 'no values'))
    first = f'$a/R_\\star = {pm(i.a, i.a_err, True)}$' if i.shared_only else f'$R_p/R_\\star = {pm(k, i.k_err, True)}$'
    rows.append(('Fit', f'{first}   $b = {pm(b, b_err, True)}$'))
    for n, (name, value) in enumerate(rows):
        yy = y0 + 0.032 * n * ss
        ax.text(tx, yy + 0.004 * ss, name, **{**text, 'fontsize': 7 * ss, 'color': '#999999'})
        ax.text(tx + 0.05 * ss, yy, value, **{**text, 'fontsize': 8 * ss})
    diff, flagged = i.inclination_mismatch()
    if flagged:                                  # the one thing worth a line of its own
        ax.text(tx, y0 + 0.032 * len(rows) * ss,
                f'inclination: fit ${min(i.inc, 180 - i.inc):.1f}^\\circ$, archive ${i.inc_archive:.1f}^\\circ$',
                **{**text, 'fontsize': 7.5 * ss, 'color': '#b36b00'})


def _annotate(ax, d, theme_ink='k'):
    """The model's contact lines (labelled t1 and t4) and the inset, on the light curve panel `ax`."""
    if d.t1 is not None:
        for t, name, side in ((d.t1, '$t_1$', 'right'), (d.t4, '$t_4$', 'left')):
            ax.axvline(t, color=MUTED, lw=1.4, ls=':', alpha=0.9, zorder=1.5)
            ax.text(t, 0.975, (' ' + name) if side == 'right' else (name + ' '), transform=ax.get_xaxis_transform(),
                    ha='left' if side == 'left' else 'right', va='top', color=MUTED, fontsize=11)
    try:
        _star_planet_inset(ax, d)
    except Exception as e:            # a drawing problem must never lose the plot
        print(f'Unable to draw the star and planet: {e}')


def _centre(d, *axes):
    """Put phase 0, the middle of the transit, in the middle of the panels: as wide on both sides as the data reach on the longer one. Before _annotate, which looks for room for the inset."""
    half = 1.05 * max(np.abs(d.x).max(), np.abs(d.model_x).max())
    for ax in axes:
        ax.set_xlim(-half, half)


def _error_bars(ax, d, values):
    '''The error bars of DensityData `d` round `values` on `ax`, each as faint as its point.'''
    colour = np.tile(colors.to_rgba('dimgrey'), (len(d.x), 1))
    colour[:, 3] = BAR * d.fade
    ax.vlines(d.x, values - d.yerr, values + d.yerr, colors=colour, lw=1.2, zorder=1)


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
    _error_bars(res_ax, d, d.diff)
    res_ax.scatter(d.x, d.diff, s=5, **d.colour, edgecolor='none', zorder=2)
    res_ax.scatter(d.binned_phase, d.binned_residuals,
                   s=5, alpha=1, color=d.binned_colour, zorder=4, edgecolor='none')
    res_ax.axhline(y=0, linestyle='--', color='k', zorder=5, lw=0.75)
    plt.set_cmap('hot')
    # Light curve
    _error_bars(ax, d, d.y)
    ax.scatter(d.x, d.y, **d.colour, zorder=2, s=5, edgecolor='none')
    ax.add_artist(txt)
    ax.scatter(d.binned_phase, d.binned_flux, zorder=4, s=5,
               color=d.binned_colour, edgecolor='none', alpha=0.9)
    ax.plot(d.model_x, d.model_y, marker='', color='k', zorder=5, lw=1)
    _centre(d, ax, res_ax)
    _annotate(ax, d)
    _histograms(d, hist_ax)
    _finish(fig, ax, cb_ax, res_ax, hist_ax, path, d)


def _without_errorbars(d, path):
    '''
    Light curve and residuals without error bars, from DensityData `d`, saved
    to `path`.
    '''
    _style("darkgrid")
    txt = _sigma_box(d)
    fig, ax, cb_ax, res_ax, hist_ax = _residual_layout()
    plt.set_cmap('hot')
    res_ax.scatter(d.x, d.diff, s=5, **d.colour, edgecolor='none', zorder=1)
    res_ax.scatter(d.binned_phase, d.binned_residuals,
                   s=5, alpha=0.8, edgecolor='none', color=d.binned_colour, zorder=2)
    res_ax.axhline(y=0, color='k', linestyle='--', zorder=3, lw=0.75)
    # Light curve
    plt.set_cmap('hot')
    ax.xaxis.set_ticklabels([])
    ax.scatter(d.x, d.y, **d.colour, zorder=2, s=5, edgecolor='none')
    ax.plot(d.model_x, d.model_y, marker='', color='k', zorder=4, lw=1)
    ax.scatter(d.binned_phase, d.binned_flux, zorder=3, s=5, color=d.binned_colour,
               edgecolor='none')
    ax.add_artist(txt)
    _centre(d, ax, res_ax)
    _annotate(ax, d)
    _histograms(d, hist_ax)
    _finish(fig, ax, cb_ax, res_ax, hist_ax, path, d)


def _curve_layout():
    '''A single light curve panel.'''
    fig = plt.figure(figsize=(12, 6))
    ax = fig.add_subplot(gridspec.GridSpec(1, 1)[0])
    plt.set_cmap('hot')
    return fig, ax


def _label_and_save(fig, ax, path, d):
    '''
    Axis labels for the single panel `ax` of `fig` (and a legend of epochs if DensityData
    `d` colours by epoch), then save to `path`.
    '''
    if d.legend:
        ax.legend(handles=d.legend, loc='upper left', title='Epoch')
    plt.xlabel('Phase')
    ax.set_ylabel('Normalised Flux')
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)          # many filters make many figures; matplotlib warns after 20 open ones


def _without_residuals_or_errorbars(d, path):
    '''Light curve only, from DensityData `d`, saved to `path`.'''
    _style("darkgrid")
    txt = _sigma_box(d)
    fig, ax = _curve_layout()
    ax.scatter(d.x, d.y, **d.colour, zorder=2, s=5, edgecolor='none')
    ax.scatter(d.binned_phase, d.binned_flux, zorder=3, s=5, color=d.binned_colour,
               edgecolor='none')
    ax.plot(d.model_x, d.model_y, marker='', color='k', zorder=3, lw=1)
    ax.add_artist(txt)
    _centre(d, ax)
    _annotate(ax, d)
    _label_and_save(fig, ax, path, d)


def _without_residuals(d, path):
    '''
    Light curve with error bars, no residuals, from DensityData `d`, saved to
    `path`.
    '''
    _style("whitegrid")
    txt = _sigma_box(d)
    fig, ax = _curve_layout()
    _error_bars(ax, d, d.y)
    ax.scatter(d.x, d.y, **d.colour, zorder=2, s=5, edgecolor='none')
    ax.scatter(d.binned_phase, d.binned_flux, zorder=4, s=5, color=d.binned_colour,
               edgecolor='none')
    ax.plot(d.model_x, d.model_y, marker='', color='k', zorder=3, lw=1)
    ax.add_artist(txt)
    _centre(d, ax)
    _annotate(ax, d)
    _label_and_save(fig, ax, path, d)


def density_scatter(exoplanet, transits, P, cadence, filter_idx=0,
                    epochs=None, suffix=''):
    """
    Folded light curve coloured by point density. Writes four figures to
    firefly_runs/<exoplanet>/ (named '<exoplanet> density<suffix>.png' and the
    'noerr', 'noresiderr' and 'noresid' variants) and returns four numbers.

    Parameters
    ----------
    exoplanet : str
        Planet name; the fitted curves are read from firefly_runs/<exoplanet>/.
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
    d = DensityData(exoplanet, transits, P, cadence, filter_idx, epochs,
                    system_info(exoplanet, filter_idx))
    prefix = f'firefly_runs/{exoplanet}/{exoplanet} density'
    _with_errorbars(d, f'{prefix}{suffix}.png')
    _without_errorbars(d, f'{prefix} noerr{suffix}.png')
    _without_residuals_or_errorbars(d, f'{prefix} noresiderr{suffix}.png')
    _without_residuals(d, f'{prefix} noresid{suffix}.png')
    return d.mad, d.madbin, d.obs_depth, d.cadences
