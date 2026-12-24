"""
What TransitFit is given besides the ephemeris: the light curves and filters of the chosen missions, the detrending limits, the fitting mode and the priors on the shape (ADR 0078).
"""
import json
import math
import os
from contextlib import nullcontext

import numpy as np
from pandas import read_csv
from rich import print

from ..analysis import fast_fit, noise
from ..analysis.ephemeris import GENERIC_LD, shape_from_priors
from ..config import TESS_LIMIT
from ..console import curve_table, progress, say, sector_of, waiting
from ..curves import CurveSet
from ..missions import FilterSet, MISSIONS
from ..supersample import FALLBACK, required_factor
from ..utils.constants import AU_IN_SOLAR_RADII
from ..utils.jsonable import finite


class Inputs:
    '''What a Retrieval does to prepare the light curves and the settings of the fit.'''

    def chosen_missions(self):
        '''
        Returns the requested missions, in registry order, as a list of Mission
        instances built from the run settings.
        '''
        return [mission.from_config(self.exoplanet, self.exo_folder, self.config)
                for name, mission in MISSIONS.items() if name in self.missions]

    def prepare_curves(self):
        '''
        Download, split, normalise and sample every mission's curves. Returns
        (CurveSet, filter rows, labels, owners) after compacting the filters.
        With TESS alone the curves stay in raw flux (`as_before`), the epochs are cut from a
        list of the files with a line for each, and the curves are sampled as one set.

        Raises
        ------
        RuntimeError
            If no usable light curves are found.
        '''
        filter_set = FilterSet()
        curves = None if self.as_before else self.curve_set()
        for mission in self.chosen_missions():
            if mission.settings() is not None:
                os.makedirs(self.exo_folder, exist_ok=True)
                with open(f'{self.exo_folder}/{mission.name}_settings.json', 'w') as f:
                    json.dump(mission.settings(), f, indent=1, default=str)
            pairs = mission.fetch(filter_set)
            if self.as_before:
                pairs = list(pairs)                 # the download says what it found before the window note, as it always did
                self.find_transit([csv for _, csv in pairs])
                curves = self.curve_set()
                self.cut_curves(curves, pairs, normalised=bool(self.config.level_bound), title='Cutting the light curves into epochs')
            else:
                self.cut_curves(curves, pairs, normalised=True,
                                info=lambda csv, mission=mission: self.curve_info(mission, csv))
            for idx, csv in mission.presplit(filter_set):
                curves.add(csv, idx, normalised=True, **self.curve_info(mission, csv))
        if curves.cut_summary():
            say(curves.cut_summary())
        if not len(curves):
            raise RuntimeError(f'No transits of {self.exoplanet} were found in the lightcurves. Check the ephemeris, cutoff and window.'
                               if self.as_before else
                               f'No usable lightcurves were found for {self.exoplanet} (missions={self.missions}).')
        n = len(curves)
        if self.as_before:
            curves.sample_each_filter(self.config.curve_sample)
            say(f'Light curves: {n} generated' + (f', {len(curves)} used (curve_sample {self.config.curve_sample:g}).'
                                                   if len(curves) != n else ', all used.'))
            self.bound_levels(curves)
            say()
        else:
            for line in curve_table(curves.by_filter(filter_set.labels), len(filter_set.rows)):
                say(line)
            say()
            curves.sample_each_filter(self.config.curve_sample)
            if len(curves) != n:
                say(f'curve_sample {self.config.curve_sample:g} keeps {len(curves)} of {n} curves.')
        rows, labels, owners, self.own_exposures = curves.compact_filters(
            filter_set.rows, filter_set.labels, filter_set.owners, filter_set.exposures)
        self.limit_trends(curves, labels, owners)
        return curves, rows, labels, owners

    def curve_set(self):
        '''Returns an empty CurveSet using this run's ephemeris and window.'''
        curves = CurveSet(self.t0, self.P, self.t14,
                          self.config.cutoff, self.config.window,
                          seed=self.config.seed, window_phase=self.config.window_phase)
        if curves.window_note():
            say(curves.window_note())
        return curves

    def cut_curves(self, curves, pairs, normalised, info=None, title=None):
        '''
        Cut light curve files into single epochs and add them to `curves`: the step that
        TESS-only and multi-mission runs share (ADR 0029, step 1).

        `pairs` is an iterable of (filter index, csv path), a list or a generator that
        downloads as it goes. `normalised` divides each epoch by its median (the
        multi-mission path does; the TESS-only path leaves that to TransitFit). `info` is
        None or a function of the csv path giving the extra facts of its curve, as
        Mission.curve_info does. With a `title`, one line shows the file being cut.
        Returns nothing.
        '''
        total = len(pairs) if hasattr(pairs, '__len__') else None
        with progress(title) if title else nullcontext(lambda text: None) as tick:
            for i, (idx, csv) in enumerate(pairs):
                label = sector_of(csv)
                curves.split(csv, idx, normalised=normalised, label=label, **(info(csv) if info else {}))
                if title:
                    tick(f'{i + 1}' + (f' of {total}' if total else '') +
                         f', {label or os.path.basename(csv)}: {len(curves)} epochs so far')

    def curve_info(self, mission, csv):
        '''
        The facts a mission records about one curve, for CurveSet, with its
        detrending key turned into an index in TransitFit's list. `mission` is
        the Mission and `csv` the path it yielded. Returns a dict.
        '''
        info = dict(mission.curve_info(csv))
        if not mission.timed:
            info['timed'] = False
        key = info.pop('detrending', None)
        if key is not None:
            if key not in self.extra_models:
                model, limits = mission.extra_detrending[key]
                index = len(self.config.detrending_list) + len(self.extra_models)
                self.extra_models[key] = (index, model, limits)
            info['detrending'] = self.extra_models[key][0]
        return info

    def smearing_factors(self, owners, curves):
        '''
        {filter index: (exposure in days, supersample factor)} for the filters whose mission names an exposure that matters, for all of its curves or for that filter
        (ADR 0028, 0062). The factor is chosen by Kipping's criterion (supersample.required_factor) from the transit the priors
        describe and from the noise of the filter's curves, which is read here, so it follows the planet. If the transit
        cannot be set up the fallback factor is used and the run says so. `owners` is the list of Missions per filter
        and `curves` the CurveSet.
        '''
        out = {}
        for i, mission in enumerate(owners):
            exposure = mission.exposure or (self.own_exposures[i] if i < len(self.own_exposures) else None)
            if not exposure:
                continue
            try:
                pr = read_csv(self.priors_csv).set_index('Parameter')
                rp = pr[(pr.index == 'rp') & (pr['Filter'].astype(float) == i)].iloc[0]
                k = (float(rp['Input_A']) + float(rp['Input_B'])) / 2
                a_rs = float(pr.loc['a', 'Input_A']) * AU_IN_SOLAR_RADII / self.host_r[0]
                files = [path for path, f in curves.curves if f == i]
                rel = np.concatenate([(lambda d: d.iloc[:, 2] / d.iloc[:, 1])(read_csv(path)) for path in files[:20]])
                step = float(np.median(np.diff(np.sort(np.concatenate([read_csv(path).iloc[:, 0] for path in files[:20]])))))
                n = required_factor(exposure, step, float(pr.loc['P', 'Input_A']), k,
                                    a_rs, float(pr.loc['inc', 'Input_A']), float(np.median(rel)))
            except Exception as e:
                n = FALLBACK
                say(f'Unable to choose the number of steps for the long exposures ({e!r}), so {n} are used.')
            out[i] = (exposure, n)
        return out

    def measure_noise(self, curves, labels, owners):
        '''
        With correlated_noise=True, the strength of the slow noise in each curve of a mission that can have it (`Mission.slow_noise`), for firefly/correlated.py (ADR 0081): a list with a dict for each
        curve that has any, which also goes to noise.json. A curve that cannot be measured is fitted with independent points, and the run says so. [] without the option.
        '''
        if not self.config.correlated_noise:
            return []
        out, said = [], []
        for i, mission in enumerate(owners):
            if not getattr(mission, 'slow_noise', False):
                continue
            paths = [path for path, f in curves.curves if f == i]
            for path in paths:
                try:
                    pr = read_csv(self.priors_csv)
                    rp, a, inc = shape_from_priors(pr, self.host_r[0])
                    P, t0 = (float(pr[pr['Parameter'] == name].iloc[0]['Input_A']) for name in ('P', 't0'))
                    d = read_csv(path)
                    amplitude, steepness, white = noise.in_curve(d['Time'], d['Flux'], P, t0, rp, a, a * math.cos(math.radians(inc)))
                except Exception as e:
                    say(f'Unable to measure the noise of {os.path.basename(path)}, so its points are taken as independent ({type(e).__name__}: {e}).')
                    continue
                if not amplitude:
                    continue
                spread = amplitude * math.sqrt((np.unique(noise.waves(d['Time'])[1]) ** -steepness).sum())
                out.append(dict(filter=i, label=str(labels[i]), start=float(d['Time'].min()), end=float(d['Time'].max()), points=len(d), alone=len(paths) == 1, amplitude=amplitude, steepness=steepness, white=white, spread=spread))
                said.append(f'{labels[i]} {1e6 * spread:.0f} ppm (beside {1e6 * white:.0f} ppm for each point)')
        say(f"Correlated noise: {'; '.join(said)}." if said else 'Correlated noise: none was found, so the points are taken as independent.')
        if any(not c['alone'] for c in out) and self.fitting_mode() == 'folded':
            say('Filters with several lightcurves are folded, after which their correlated noise can no longer be allowed for. To include it, use fitting_mode=\'all\'.')
        with open(f'{self.exo_folder}/noise.json', 'w') as f:
            json.dump(finite(out), f, indent=1)
        return out

    def bound_levels(self, curves):
        '''
        With `level_bound`, set the detrending limits, unless the user gave them, to TESS's limit in raw flux as a fraction of the star's flux, and say how the levels
        are held (ADR 0055). `curves` is the CurveSet, each curve divided by its median. Returns nothing.
        '''
        c = self.config
        if not c.level_bound:
            return
        if c.detrending_limits is None:
            limit = TESS_LIMIT / curves.median_level()
            c.detrending_limits = [[-limit, limit]]
        say(f'Levels: each lightcurve is divided by its median and kept within {100 * c.level_bound:g}% of 1, with detrending limits of '
                f'+-{max(abs(v) for v in c.detrending_limits[0]):.3g} of the flux per day.')

    def limit_trends(self, curves, labels, owners):
        '''
        With `level_bound` in a fit that is not of TESS alone, give each filter its own detrending limits, unless the user gave some, and say how the levels are held (ADR 0062).
        TransitFit's limits belong to a detrending model and not to a curve, so each filter gets the run's model once more under its own index, with the limit its mission's
        `trend_limit` gives. Curves with another model (WFC3's) or none keep it. `labels` and `owners` are the names and the Missions of the filters. Returns nothing.
        '''
        c = self.config
        if self.as_before or not c.level_bound:
            return
        words = f'Levels: each lightcurve is kept within {100 * c.level_bound:g}% of 1'
        if c.detrending_limits is not None:
            say(f'{words}, with the detrending limits given by the user, +-{max(abs(v) for v in c.detrending_limits[0]):.3g} of the flux per day.')
            return
        c.detrending_limits = [[-1, 1] for _ in c.detrending_list]
        model, said = c.detrending_list[0], []
        for i, label in enumerate(labels):
            mine = [path for path, f in curves.curves if f == i and not curves.meta[path]['detrending']]
            if not mine:
                continue
            # a model of the user's own is no polynomial in time: nothing is known of its coefficients, and today's limit stays
            limit = owners[i].trend_limit(curves.half_length(i), curves.median_level(i), int(model[1])) if model[0] == 'nth order' else 1.
            index = len(c.detrending_list) + len(self.extra_models)
            self.extra_models['limits', i] = (index, model, [-limit, limit])
            for path in mine:
                curves.meta[path]['detrending'] = index
            self.trend_limits[index] = self.limits_by_filter[f'filter {i}, {label}'] = limit
            said.append(f'{label} +-{limit:.3g}')
        say(words + (f", with detrending limits, as a fraction of the flux per day, of {', '.join(said)}" if said else '') + '.')

    def choose_fitting_mode(self, curves):
        '''
        Decide the fitting mode from the curves, and say so if it is changed.
        `curves` is the CurveSet. Returns nothing; fitting_mode() then answers.

        TransitFit's 'folded' mode fits every filter alone first and folds the
        curves with the weighted average of those periods and times. If no
        filter has at least 3 curves, none of those fits can measure the period,
        it stays at its prior, and the curves are folded with it. With one
        filter there is nothing to disagree: its curves are folded with its own
        fit. Two JWST
        visits about 1,400 days (350 orbits) apart were left about 200 s out of
        line in opposite directions, which bent a/R* from 11.4 to 11.0 (ADR
        0010). TransitFit's own 'auto' also falls back from 'folded' when no
        filter has 3 curves, to 'all' or 'batched' by size. Firefly uses 'all',
        every curve in one fit, because 'batched' has not been shown to avoid
        the bias. A mode other than 'folded' is left as the user set it.
        '''
        self._fitting_mode = self.config.fitting_mode
        counts = curves.curves_per_filter()
        if (self._fitting_mode == 'folded' and len(counts) >= 2
                and max(counts.values()) < 3):
            self._fitting_mode = 'all'
            print(f"The period cannot be measured by folding, as no filter has at least 3 lightcurves. All {len(curves)} lightcurves will be fitted together instead "
                  "(fitting_mode='all').")

    def write_fitting_mode(self):
        '''
        Record the fitting mode that was asked for and the one used in
        fitting_mode.json in the run folder, so that the zip shows a switch that
        otherwise appears only in the log. Returns nothing.
        '''
        os.makedirs(self.exo_folder, exist_ok=True)
        with open(f'{self.exo_folder}/fitting_mode.json', 'w') as f:
            json.dump({'requested': self.config.fitting_mode,
                       'used': self.fitting_mode()}, f)

    def start_from_fit(self, curves):
        '''
        With prior_start='fit', centre the priors on a and the inclination on a fast fit of the folded curves (ADR 0045) and rewrite the priors csv; the
        fit goes to fast_fit.json in the run folder. The priors are left as they are, and the run says why, if the fit is not to be trusted, if
        the priors are the user's or if anything goes wrong. TESS alone: the limb darkening it holds fixed is TESS's. Returns True if they were changed.
        '''
        if self.config.prior_start != 'fit':
            return False
        if not self.as_before or self.priors_locked():
            say("prior_start='fit' only applies to TESS alone, with priors generated by Firefly. The archive priors are used instead.")
            return False
        try:
            pr = read_csv(self.priors_csv)
            row = lambda name: pr.index[pr['Parameter'] == name][0]
            value = lambda name, column: float(pr.loc[row(name), column])
            per_au = AU_IN_SOLAR_RADII / self.host_r[0]             # a in AU to a/R*
            archive = (value('a', 'Input_A') * per_au, value('a', 'Input_B') * per_au, value('inc', 'Input_A'), value('inc', 'Input_B'))
            data = []
            for path in curves.paths:
                d = read_csv(path)
                data.append(tuple(d.iloc[:, i].to_numpy(float) for i in range(3)))
            with waiting('Fitting the folded curve for the priors'):
                fold = fast_fit.Fold(data, value('P', 'Input_A'), value('t0', 'Input_A'), GENERIC_LD, u_width=0.1)
                found = fast_fit.fit_folded(fold, archive[0], (value('rp', 'Input_A') + value('rp', 'Input_B')) / 2)
            trusted, reasons = fast_fit.trust(found, *archive)
            best = found['modes'][0]
            words = f"a/R* {best['a']:.2f} +- {best['a_err']:.2f}, inclination {best['inc']:.1f} +- {best['inc_err']:.1f} degrees, in {found['seconds']:.0f} s"
            os.makedirs(self.exo_folder, exist_ok=True)
            with open(f'{self.exo_folder}/fast_fit.json', 'w') as f:
                json.dump(finite({**found, 'trusted': trusted, 'reasons': reasons}), f, indent=1, default=float)
            if not trusted:
                say(f"The fast fit of the folded curve ({words}) is not used: {'; '.join(reasons)}. The archive priors are kept.")
                return False
            prior = fast_fit.proposed_prior(best, *archive)
            for name, (centre, width), unit in (('a', prior['a'], per_au), ('inc', prior['inc'], 1.)):
                pr.loc[row(name), ['Input_A', 'Input_B']] = centre / unit, width / unit
            pr.to_csv(self.priors_csv, index=False)
            say(f"Priors from a fast fit of the folded curve ({words}): a/R* {prior['a'][0]:.2f} +- {prior['a'][1]:.2f}, inclination {prior['inc'][0]:.1f} +- {prior['inc'][1]:.1f} degrees "
                f'(archive: {archive[0]:.2f} +- {archive[1]:.2f}, {archive[2]:.1f} +- {archive[3]:.1f}).')
            return True
        except Exception as e:                  # a new step must never turn a fit that worked into a failed run
            print(f'Unable to make a fast fit for the priors ({e!r}). The archive priors are used.')
            return False
