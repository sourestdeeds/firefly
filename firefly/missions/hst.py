"""
HST WFC3/IR G141 spatial-scan transits as a mission (ADR 0032).

The visits come from MAST, are reduced with Iraclis (ADR 0012) and are fitted with the WFC3 systematics model of the
TransitFit paper (Hayes et al., arXiv:2103.12139, Eq. 29; ADR 0011). Before ADR 0032 this was an `external` entry with
`systematics: 'wfc3'` that the user wrote with `reduce_hst`.
"""
import json
import os

from pandas import DataFrame

from .base import Mission, scatter
from .external import JD_RANGE
from .hst_reduction import GRISM, MAX_ORBITS, iraclis_version, read_visits, reduce_visits
from .hst_systematics import WFC3_LIMITS, WFC3_SHARING, Wfc3Systematics, orbit_index, trim_visit

DOCS = 'docs/adr/0032-hst-as-a-mission.md'


class HstMission(Mission):
    '''
    A planet's WFC3/IR G141 transit visits, one white-light curve each.

    Each visit is one TransitFit filter's curve (all visits share Iraclis' white-light band) and is fitted with Eq. 29,
    its own five coefficients per visit. A visit is never cut at the ephemeris: its orbit structure is needed whole, so
    the curves are `presplit`. They are not timed for the data ephemeris (their ramps bias a time), and the limb-darkening
    uncertainty is inflated by 10 as the paper does for HST.

    The downloads and reductions are cached outside the run folder, under firefly/data/hst/<planet>/iraclis-<version>.
    '''

    name = 'hst'
    ldtk_multiplier = 10.0
    timed = False

    def __init__(self, exoplanet, exo_folder, visits=None, archive='nasa'):
        '''
        `visits` names the visits to use (for example ['iccz30']); None chooses the dedicated transit visits on MAST
        (at most five orbits). `archive` gives the ephemeris that chooses them.
        '''
        super().__init__(exoplanet, exo_folder)
        self.visits, self.archive = visits, archive
        self._info = {}         # csv path -> keyword arguments for CurveSet.add
        # one callable for every visit: it holds their scan tables, filled as the visits are read, before the
        # fit pickles it
        self.wfc3 = Wfc3Systematics()
        self.extra_detrending = {'wfc3': (['custom', self.wfc3, *WFC3_SHARING], list(WFC3_LIMITS))}

    @classmethod
    def from_config(cls, exoplanet, exo_folder, config):
        '''Take the visits from `config.hst_visits` and the archive from `config.archive`.'''
        return cls(exoplanet, exo_folder, config.hst_visits, config.archive)

    def curve_info(self, csv):
        '''The detrending model and visit number recorded for `csv`, a path presplit() yielded.'''
        return self._info.get(csv, {})

    def fetch(self, filters):
        '''Nothing: a visit is one curve that must not be cut (ADR 0032), so it comes from presplit().'''
        return iter(())

    def presplit(self, filters):
        '''
        Yield (filter index, csv path) for each visit, after finding, downloading and reducing it (or finding it in
        the cache). The csv in the run folder holds the exposures the paper kept; the scan directions and orbit
        structure of the whole visit are recorded with the model first.

        Raises
        ------
        ValueError
            If MAST holds no G141 visit with a whole transit, Iraclis fails, a visit has no second orbit or the
            times are not Julian dates.
        '''
        from rich import print
        name, folder, names, _ = reduce_visits(self.exoplanet, archive=self.archive, visits=self.visits)
        visits = read_visits(folder, names)
        (low, high), = {v['band'] for v in visits}
        idx = filters.add(('hst', (low, high)), low, high, f'HST WFC3 {GRISM} ({low:g}-{high:g} nm)', self)
        out = os.path.join(self.exo_folder, 'hst')
        os.makedirs(out, exist_ok=True)
        # written here and not by settings(), which the run calls before the visits are known; and before the first visit is
        # yielded, so that a fit which stops on a visit still says which visits and which Iraclis it was given
        with open(os.path.join(self.exo_folder, 'hst_settings.json'), 'w') as f:
            json.dump(dict(planet=name, visits=names, requested=self.visits, band_nm=[low, high],
                           iraclis=iraclis_version(), cache=folder), f, indent=1)
        rows = []
        for epoch, v in enumerate(visits):
            data = v['data'].dropna(subset=['Time', 'Flux', 'Flux_err']).sort_values('Time', kind='stable')
            where = f"HST visit {v['visit']}"
            time = data['Time'].to_numpy(float)
            if not JD_RANGE[0] < time.min() < time.max() < JD_RANGE[1]:
                raise ValueError(f'{where}: the times run from {time.min():.5f} to {time.max():.5f}, which are not '
                                 'BJD_TDB Julian dates.')
            orbits = int(orbit_index(time).max()) + 1
            if orbits > MAX_ORBITS:
                print(f'{where} has {orbits} orbits: Eq. 29 was validated on four-orbit transit visits ({DOCS}); a '
                      'phase-curve slope has no term in it.')
            arrays, dropped = trim_visit(self.wfc3, time, data['Flux'].to_numpy(float),
                                         data['Flux_err'].to_numpy(float), data['ScanDirection'].to_numpy(float), where)
            path = os.path.join(out, f"{v['visit']}.csv")
            DataFrame({'Time': arrays['time'], 'Flux': arrays['flux'], 'Flux_err': arrays['error']}).to_csv(
                path, index=False)
            self._info[path] = dict(detrending='wfc3', source_epoch=epoch)
            rows.append(dict(visit=v['visit'], orbits=orbits, points=len(arrays['time']), dropped=dropped,
                             scatter=scatter(path)))
            yield idx, path
        for line in summary(rows):
            print(line)


def summary(rows):
    '''
    The console lines for the visits read: `rows` is a list of dicts with visit, orbits, points, dropped and scatter.
    Returns a list of str.
    '''
    total = sum(r['points'] for r in rows)
    lines = [f'HST curves: {len(rows)} WFC3 {GRISM} visits, {total} points.']
    for r in rows:
        lines.append(f"  {r['visit']}: {r['orbits']} orbits, {r['points']} points ({r['dropped']} dropped: the first "
                     f"orbit and the first exposure of each other), scatter {r['scatter']:.2e}")
    return lines
