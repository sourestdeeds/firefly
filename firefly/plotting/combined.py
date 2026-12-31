"""
Every filter of a fit in one plot (ADR 0076).

The depth, limb darkening and scatter differ between filters, so their points cannot be put together as they are. The dip of each filter is multiplied by one number that gives its model the
average depth, and a filter weighs as the inverse variance of its own noise. Two figures: all of the points coloured by density with their average, and the same by mission, with the residuals
of each mission in a panel of its own.
"""
from dataclasses import dataclass

import numpy as np
import seaborn as sns
from matplotlib import gridspec
from matplotlib import pyplot as plt
from matplotlib.offsetbox import AnchoredText
from pandas import DataFrame
from scipy.interpolate import interpn

from ..results import read_fitted_lc, read_model_curve
from .density import BIN_MINUTES, CONTACT_DEPTH, _annotate, _finish, _histogram, _residual_layout, _style
from .system import system_info

GRID = 2001             # points of the grid of phase on which the models are compared
CELLS = 120             # cells of the density along each axis
MOST, BASELINE = 0.98, 1.6      # the axis reaches as far as this share of the weight, and at least this many times half the transit
ROOM, SPREAD = 0.4, 6.  # above and below the transit the axis has this share of the depth, or this many times the scatter of the data that carry the weight, whichever is more


@dataclass
class OneFilter:
    '''One filter's folded curve. `scale` and `weight` (of each point) are set by CombinedData.'''
    index: int
    label: str
    mission: str
    phase: np.ndarray
    flux: np.ndarray
    model: np.ndarray
    grid: np.ndarray        # its model on a fine grid
    line: np.ndarray
    scale: float = 1.
    weight: float = 1.

    @property
    def scatter(self):
        '''The noise of a point, from the differences of neighbours in phase: what the model misses is slow, and must not make its filter look noisy and so lose the weight that would show it.'''
        residual = (self.flux - self.model)[np.argsort(self.phase, kind='stable')]
        return float(np.std(np.diff(residual)) / 2 ** 0.5)


def average(phase, values, weights, width):
    '''
    Weighted means in bins of `width` in phase, with a bin centred on phase 0. `values` is a list of arrays. Returns (phase, [means], error, points in the bin): the phase is the weighted mean of the
    points' own, and the error what their weights, the inverse variances, give.
    '''
    index = np.round(phase / width).astype(int)
    _, where, counts = np.unique(index, return_inverse=True, return_counts=True)
    total = np.bincount(where, weights=weights)
    mean = lambda v: np.bincount(where, weights=weights * v) / total  # noqa: E731
    return mean(phase), [mean(v) for v in values], total ** -0.5, counts


def times_expected(residual, error):
    '''How large the averaged residuals are in units of their errors: 1 for white noise that the model leaves nothing of.'''
    return float(np.sqrt(np.mean((residual / error) ** 2)))


class CombinedData:
    '''
    The filters of a fit on one scale. `filters` is a list of OneFilter, `P` the period in days, `system` a SystemInfo for the inset or None. Raises ValueError if fewer than two of them have
    a transit in their model.
    '''
    flux_label = 'Flux, scaled to one depth'

    def __init__(self, name, filters, P, system=None, bin_minutes=BIN_MINUTES):
        self.name, self.system, self.bin_minutes, self.width = name, system, bin_minutes, bin_minutes / (P * 1440)
        reach = max(np.abs(f.phase).max() for f in filters)
        self.model_x = np.linspace(-reach, reach, GRID)
        lines = {f.index: np.interp(self.model_x, f.grid, f.line, left=1., right=1.) for f in filters}
        depth = {f.index: float(np.mean(1 - lines[f.index])) for f in filters}
        self.filters = [f for f in filters if depth[f.index] > 0 and f.scatter > 0]
        if len(self.filters) < 2:
            raise ValueError('fewer than two filters have a transit in their model')
        precision = np.array([len(f.phase) * (depth[f.index] / f.scatter) ** 2 for f in self.filters])
        self.share = precision / precision.sum()
        common = float(np.sum(self.share * [depth[f.index] for f in self.filters]))
        for f in self.filters:
            f.scale = common / depth[f.index]
            f.weight = 1 / (f.scale * f.scatter) ** 2
        self.model_y = 1 - np.sum([s * f.scale * (1 - lines[f.index]) for s, f in zip(self.share, self.filters)], axis=0)
        inside = np.flatnonzero(self.model_y < 1 - CONTACT_DEPTH)
        self.t1, self.t4 = self.model_x[inside[0]], self.model_x[inside[-1]]

        join = lambda what: np.concatenate([what(f) for f in self.filters])  # noqa: E731
        self.x, self.y = join(lambda f: f.phase), join(lambda f: 1 - f.scale * (1 - f.flux))
        self.diff, self.weight = join(lambda f: f.scale * (f.flux - f.model)), join(lambda f: np.full(len(f.phase), f.weight))
        self.mission = np.array(join(lambda f: np.full(len(f.phase), f.mission, dtype=object)), dtype=str)
        self.binned_phase, (self.binned_flux, self.binned_residuals), self.binned_error, self.binned_count = average(self.x, (self.y, self.diff), self.weight, self.width)
        # both weighted: the bins at the ends, with a few points of the noisiest filter, would otherwise decide them
        weight = self.binned_error ** -2
        self.madbin = float(np.sqrt(np.average(self.binned_residuals ** 2, weights=weight)))
        self.expected = float(np.sqrt(len(weight) / weight.sum()))
        self.ratio = times_expected(self.binned_residuals, self.binned_error)

        # the axis follows the points that carry the weight: the scatter under which half of it lies
        order = np.argsort([f.weight for f in self.filters])[::-1]
        typical = self.filters[order[np.searchsorted(np.cumsum(self.share[order]), 0.5)]].weight ** -0.5
        deepest = 1 - self.model_y.min()
        room = max(ROOM * deepest, SPREAD * typical)
        self.low, self.high = 1 - deepest - room, 1 + room
        far = np.argsort(np.abs(self.x))
        self.half = 1.05 * max(np.abs(self.x[far])[np.searchsorted(np.cumsum(self.weight[far]), MOST * self.weight.sum())], BASELINE * self.t4)
        self.shown = (self.y > self.low) & (self.y < self.high) & (np.abs(self.x) < self.half)
        self.outside = int((~self.shown).sum())
        self.legend = []                    # no epochs here: the inset may use every corner

    def density(self):
        '''The density of the points that are shown, each counted by its weight, from 0 to 1.'''
        x, y, w = self.x[self.shown], self.y[self.shown], self.weight[self.shown]
        data, xe, ye = np.histogram2d(x, y, bins=CELLS, weights=w)
        z = interpn(((xe[1:] + xe[:-1]) / 2, (ye[1:] + ye[:-1]) / 2), data, np.column_stack([x, y]), method='linear', bounds_error=False, fill_value=0.)
        return z / z.max()

    def missions(self):
        '''{mission: (share of the weight, where its points are)}, the one with most weight first.'''
        share = {}
        for s, f in zip(self.share, self.filters):
            share[f.mission] = share.get(f.mission, 0.) + float(s)
        return {m: (share[m], self.mission == m) for m in sorted(share, key=share.get, reverse=True)}

    def of_mission(self, mask):
        '''(phase, averaged flux, averaged residual, error) of the points in `mask`, in the same bins.'''
        phase, (flux, residual), error, _ = average(self.x[mask], (self.y[mask], self.diff[mask]), self.weight[mask], self.width)
        return phase, flux, residual, error

    def tables(self):
        '''(the averaged curve, the filters) as DataFrames.'''
        curve = DataFrame({'Phase': self.binned_phase, 'Flux': self.binned_flux, 'Residual': self.binned_residuals, 'Error': self.binned_error, 'Points': self.binned_count})
        filters = DataFrame([dict(Filter=f.index, Label=f.label, Mission=f.mission, Points=len(f.phase), Scatter=f.scatter, Scale=f.scale, Share=s) for s, f in zip(self.share, self.filters)])
        return curve, filters


def percent(share):
    '''A share as text: a whole number of percent, `<1%` for a little.'''
    return f'{100 * share:.0f}%' if share >= 0.01 else '<1%'


def _notes(ax, d, words):
    '''The scatter, and what lies outside the axis, in the lower right corner of `ax`.'''
    outside = f'\n{d.outside:,} of {len(d.x):,} points are outside the axis' if d.outside else ''
    ax.add_artist(AnchoredText(f'$\\sigma_{{binned}}$ = {1e6 * d.madbin:.0f} ppm ({d.bin_minutes} min), {d.ratio:.2f} times that expected\n{words}{outside}', frameon=False, loc='lower right',
                               prop=dict(fontsize=9, multialignment='right')))


def _averages(ax, x, y, error, colour='white', edge='k', **more):
    ax.errorbar(x, y, error, fmt='o', ms=4, mfc=colour, mec=edge, mew=0.6, ecolor=edge, elinewidth=0.8, zorder=6, **more)


def by_density(d, path):
    '''Every point coloured by density, the average of all filters and its residuals, saved to `path`.'''
    _style('whitegrid')
    fig, ax, cb_ax, res_ax, hist_ax = _residual_layout()
    z, x, y, diff = d.density(), d.x[d.shown], d.y[d.shown], d.diff[d.shown]
    order = z.argsort()
    faint = np.clip((d.weight[d.shown] / d.weight.max()) ** 0.5, 0.12, 1)[order]          # a point that weighs little is hardly drawn
    for panel, values in ((ax, y), (res_ax, diff)):
        panel.scatter(x[order], values[order], c=z[order], cmap='hot', vmin=0, vmax=1.1, s=6, alpha=faint, edgecolor='none', zorder=2)          # white is left to the averages
    _averages(ax, d.binned_phase, d.binned_flux, d.binned_error)
    ax.plot(d.model_x, d.model_y, color='k', lw=1, zorder=5)
    _averages(res_ax, d.binned_phase, d.binned_residuals, d.binned_error)
    res_ax.axhline(0, color='k', ls='--', lw=0.75, zorder=5)
    ax.set_ylim(d.low, d.high)
    reach = min(d.high - 1, 8 * d.expected)
    res_ax.set_ylim(-reach, reach)
    ax.set_xlim(-d.half, d.half), res_ax.set_xlim(-d.half, d.half)
    _notes(ax, d, 'weight: ' + ', '.join(f'{m} {percent(s)}' for m, (s, _) in d.missions().items()))
    _annotate(ax, d)
    bins = np.linspace(-reach, reach, 31)
    points, _ = np.histogram(diff, bins, weights=d.weight[d.shown])
    binned, _ = np.histogram(d.binned_residuals, bins)
    _histogram(hist_ax, bins, points / points.max(), 'dimgrey')
    _histogram(hist_ax, bins, binned / max(binned.max(), 1), 'red', alpha=0.5)
    _finish(fig, ax, cb_ax, res_ax, hist_ax, path, d)


def by_mission(d, path):
    '''The points and averages of each mission in a colour of its own, over a panel of residuals for each, saved to `path`.'''
    _style('whitegrid')
    missions = d.missions()
    fig = plt.figure(figsize=(12, 6 + 1.3 * len(missions)))
    rows = gridspec.GridSpec(1 + len(missions), 1, height_ratios=[4.5] + [1] * len(missions), hspace=0.06)
    ax = fig.add_subplot(rows[0])
    panels = [fig.add_subplot(rows[i + 1], sharex=ax) for i in range(len(missions))]
    for (name, (share, mask)), colour, panel in zip(missions.items(), sns.color_palette('deep'), panels):
        here = mask & d.shown
        ax.scatter(d.x[here], d.y[here], color=colour, s=4, alpha=0.25, edgecolor='none', zorder=2)
        phase, flux, residual, error = d.of_mission(mask)
        good = error < d.high - 1                          # an average that is itself wider than the axis only covers the rest
        _averages(ax, phase[good], flux[good], error[good], colour, label=f'{name}, {percent(share)} of the weight')
        _averages(panel, phase, 1e6 * residual, 1e6 * error, colour)
        panel.axhline(0, color='k', ls='--', lw=0.75)
        reach = 5e6 * float(np.median(error))
        panel.set_ylim(-reach, reach)
        panel.set_ylabel(f'{name}\n(ppm)')
        panel.text(0.995, 0.93, f'{times_expected(residual, error):.2f} times that expected', transform=panel.transAxes, ha='right', va='top', fontsize=9)
    ax.plot(d.model_x, d.model_y, color='k', lw=1, zorder=5)
    ax.set_ylim(d.low, d.high)
    ax.set_xlim(-d.half, d.half)
    ax.legend(loc='lower left', frameon=False)
    if d.outside:
        ax.text(0.995, 0.02, f'{d.outside:,} of {len(d.x):,} points are outside the axis', transform=ax.transAxes, ha='right', va='bottom', fontsize=9)
    ax.set_ylabel(d.flux_label)
    for panel in [ax, *panels[:-1]]:
        panel.tick_params(labelbottom=False)
    panels[-1].set_xlabel('Phase')
    fig.savefig(path, bbox_inches='tight')
    plt.close(fig)


def read_filter(exoplanet, index, epochs, label, mission):
    '''One filter of a finished fit below firefly_runs/<exoplanet>/, as the plot of that filter shows it.'''
    phase, flux, _, _, model = read_fitted_lc(exoplanet, len(epochs), index, epochs)
    fine = read_model_curve(exoplanet, index, phase, model)
    order = np.argsort(phase)
    grid, line = fine if fine is not None else (phase[order], model[order])
    return OneFilter(index, label, mission, phase, flux, model, grid, line)


def combined_plots(exoplanet, filters, P):
    '''
    Make both figures and both tables of the OneFilters `filters` in firefly_runs/<exoplanet>/ and return the CombinedData, or None if fewer than two filters have a transit.
    '''
    try:
        d = CombinedData(exoplanet, filters, P)
    except ValueError:
        return None
    d.system = system_info(exoplanet, d.filters[int(np.argmax(d.share))].index)
    if d.system is not None:
        d.system.shared_only = True
    curve, table = d.tables()
    curve.to_csv(f'firefly_runs/{exoplanet}/combined_curve.csv', index=False)
    table.to_csv(f'firefly_runs/{exoplanet}/combined_filters.csv', index=False)
    by_density(d, f'firefly_runs/{exoplanet}/{exoplanet} density combined.png')
    by_mission(d, f'firefly_runs/{exoplanet}/{exoplanet} density missions.png')
    return d
