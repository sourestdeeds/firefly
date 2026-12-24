"""
The period and the mid-time of a run: whose ephemeris the priors start from, what the light curves say of it, and the priors on P and t0 (ADR 0004, 0015, 0025, 0058, 0060, 0078).
"""
import os
from dataclasses import replace

import numpy as np
from pandas import concat, DataFrame, read_csv
from rich import print

from ..prior import archive as archives
from ..analysis import find, preflight
from ..analysis.ephemeris import data_ephemeris, fit_midtime, shape_from_priors, transit_shape
from ..analysis.period_change import CONSTANT, period_change
from ..console import say, waiting
from ..prior import ephemeris_source


class Ephemeris:
    '''What a Retrieval does about P and t0.'''

    def adapt_priors(self, curves, n_filters=1):
        '''
        Centre the t0 and P priors on the data (ADR 0004, see centre_ephemeris) and give every
        filter its own Rp/R*, then rewrite the priors csv. `curves` is the CurveSet and
        `n_filters` the number of filters. When priors_locked() says the file is the user's, the t0 and P
        priors are left as they are, and only a filter that has no Rp/R* row of its own is given a copy of the
        first one, which TransitFit needs; with one filter nothing is touched. Returns nothing.
        '''
        locked = self.priors_locked()
        if locked and n_filters == 1:
            return
        pr = read_csv(self.priors_csv)
        if not locked:
            pr = self.centre_ephemeris(pr, curves)
        rows = pr[pr['Parameter'] == 'rp']
        given = {int(r['Filter']): r for _, r in rows.iterrows() if str(r['Filter']) not in ('', 'nan')} if locked else {}
        pr = pr[pr['Parameter'] != 'rp']
        extra = []
        for i in range(n_filters):
            r = given.get(i, rows.iloc[0]).copy()
            r['Filter'] = i
            extra.append(r)
        concat([pr, DataFrame(extra)], ignore_index=True
               ).to_csv(self.priors_csv, index=False)

    def find_transit(self, csvs):
        '''
        When the ephemeris is too uncertain at the data to say when the transit is, look for it in the uncut light curves `csvs`, all epochs together, and move the ephemeris to where it is
        found (ADR 0060). Nothing is done for a TTV fit, for priors that are the user's, or without an ephemeris that states its errors, and a failure keeps the ephemeris.
        Returns the `find.Found`, or None if nothing was searched.
        '''
        try:
            eph = (getattr(self, 'ephemerides', None) or (None,))[0]
            if eph is None or self.priors_locked() or not csvs:
                return None
            series = [tuple(d.iloc[:, i].to_numpy(float) for i in range(3)) for d in map(read_csv, csvs)]
            middle = float(np.median(np.concatenate([time[np.isfinite(time)] for time, *_ in series])))
            uncertain = ephemeris_source.measured_error(eph, middle)
            if not np.isfinite(uncertain):
                return None
            pr = read_csv(self.priors_csv)
            value = lambda name, column: float(pr[pr['Parameter'] == name].iloc[0][column])
            shape = shape_from_priors(pr, self.host_r[0])
            low, high = ((value('rp', column) / shape[0]) ** 2 for column in ('Input_A', 'Input_B'))
            t0 = eph.nearest(middle)[0]
            with waiting('Looking for the transit'):
                found = find.look(series, t0, eph.P, uncertain, *shape, low, high)
            if found is None:
                return None
            words = f'The predicted time of the transit is uncertain by {uncertain:.0f} min.'
            if not found.accepted:
                say(f'{words} No clearer transit was found within {found.reach / 60:.1f} h of the predicted time (S/N {found.snr:.1f} at best, and {found.before:.1f} at the predicted time), so the ephemeris is unchanged.')
                return found
            width = max(find.STEP * preflight.contacts(transit_shape(eph.P, *shape)), 5 * found.error) / 1440
            # the epoch moves to the data as well: from there the error of the period no longer adds up
            self.ephemerides = (replace(eph, t0=t0 + found.offset / 1440, t0_err=found.error / 1440), None)
            self.t0 = t0 + found.offset / 1440
            pr['Input_B'] = pr['Input_B'].astype(object)
            pr.loc[pr['Parameter'] == 't0', ['Input_A', 'Input_B']] = [self.t0, width]
            pr.to_csv(self.priors_csv, index=False)
            say(f"{words} The transit was found {abs(found.offset):.0f} min {'later' if found.offset > 0 else 'earlier'} than predicted (S/N {found.snr:.0f}, and {found.before:.1f} at the predicted time), so t0 has been moved.")
            return found
        except Exception as e:
            say(f'Unable to search for the transit ({type(e).__name__}: {e}), so the ephemeris is unchanged.')
            return None

    def centre_ephemeris(self, pr, curves):
        '''
        Centre the t0 and P priors on the data and narrow P.

        `pr` is the priors DataFrame and `curves` the CurveSet; `pr` is
        changed in place and returned. The archive t0 can be years before the
        data, and with a loose P prior the two are degenerate, so the model can
        land at the wrong phase (ADR 0004; Hayes et al., arXiv:2103.12139,
        also shift t0 to the span of the data). The period prior is narrowed to
        the archive uncertainty, or fixed if there is none.

        When the curves can measure the ephemeris better than that (ADR 0015: a
        mid-time each and a linear fit, see `measure_ephemeris`) its period and
        t0 are the centres of the priors instead, with five times its errors as
        their widths, and a disagreement with the archive is reported. The
        archive's values are used as before when `data_ephemeris` is False or the
        curves cannot measure it.
        '''
        tmean = np.mean([read_csv(path).Time.mean() for path in curves.paths])
        chosen = self.choose_ephemeris(pr, curves, tmean)
        self._chosen_ephemeris = chosen
        if chosen is not None and (chosen.t0, chosen.P) != (self.t0, self.P):
            self.t0, self.P = chosen.t0, chosen.P
            pr.loc[pr['Parameter'] == 'P', 'Input_A'] = chosen.P
        orbits = round((tmean - self.t0) / self.P)
        t0_ref = self.t0 + orbits * self.P
        pr.loc[pr['Parameter'] == 't0', 'Input_A'] = t0_ref
        self._period_note = 'P unchanged'
        sigma_P = self._constrain_period(pr)
        say(f'Ephemeris priors: {self._period_note}; t0 moved by {orbits} epochs, from {self.t0:.4f} to {t0_ref:.4f}, to the transit closest to the data.')
        if sigma_P is not None:
            # the period error accumulates over the epochs the prior was moved
            row = pr['Parameter'] == 't0'
            try:
                current = float(pr.loc[row, 'Input_B'].iloc[0])
            except (TypeError, ValueError):
                current = np.nan                    # a fixed t0 has no width
            width = max(current, abs(orbits) * sigma_P)
            if np.isfinite(current) and width > current:
                print(f'Widened the prior on t0 to {width:.2e} d, to allow for the error in the period over {abs(orbits)} epochs.')
                pr.loc[row, 'Input_B'] = width
        measured = self.measure_ephemeris(pr, curves) if self.config.data_ephemeris else None
        if measured is not None:
            t0_ref, sigma_P = self.use_measured_ephemeris(pr, measured, sigma_P, t0_ref, orbits)
        if sigma_P is not None and not self.config.tess_only:
            self.warn_if_period_can_drift(curves, t0_ref, sigma_P)
        return pr

    def choose_ephemeris(self, pr, curves, tmean):
        '''
        The ephemeris the priors start from (ADR 0025): ExoClock's, or NASA's if the two disagree beyond 3
        (inflated) sigma at the data and the timings of the planet's own curves favour NASA by the margin.
        `tmean` is the mean time of the curves. Returns an Ephemeris, or None when the archive is not NASA's or has
        no ephemeris. Never raises: a failure keeps the default and says so.
        '''
        ephemerides = getattr(self, 'ephemerides', None)
        if not ephemerides or ephemerides[0] is None:
            return None
        default, other = ephemerides
        if other is None:
            return default
        try:
            differ, gap, sigma = ephemeris_source.disagree(default, other, tmean)
            if not differ:
                say(f'{other.source} predicts the transit {gap:.1f} min from {default.source} at the time of the data ({sigma:.1f} sigma, after increasing the errors). {default.source} is used.')
                return default
            timings = self.guard_timings(pr, curves, default, other)
            chosen, info = ephemeris_source.choose(default, other, timings)
            offsets = (f"offsets of the data from {default.source} {info['offset_default_min']:+.1f} and from "
                       f"{other.source} {info['offset_other_min']:+.1f} min (+-{info['se_min']:.1f})") \
                if 'se_min' in info else ''
            say(f"{other.source} and {default.source} differ by {gap:.0f} min at the time of the data ({sigma:.1f} sigma, after increasing the errors), so both were compared with {info['timed']} lightcurves. "
            f"{info['branch'].capitalize()}{': ' + offsets if offsets else ''}. {chosen.source} is used.")
            return chosen
        except Exception as e:
            print(f'Unable to compare the ephemerides ({e!r}). {default.source} is used.')
            return default

    def guard_timings(self, pr, curves, default, other):
        '''
        The mid-time of each curve, timed with a scan wide enough to find the transit near either archive's
        prediction (as the forward test of ADR 0025 did), as a list of (mid-time, error). Curves that cannot be
        timed are left out, and so are those of a mission that says its curves are not timed (`timed = False`, HST).
        '''
        rp, a, inc = shape_from_priors(pr, self.host_r[0])
        timings = []
        for path in curves.paths:
            if not curves.meta.get(path, {}).get('timed', True):      # a mission whose curves cannot be timed (HST)
                continue
            d = read_csv(path)
            err = [c for c in d.columns if c.lower().startswith('flux') and 'err' in c.lower()][0]
            t, f, e = d.Time.values, d.Flux.values, d[err].values
            mid = float(np.median(t))
            pa, pb = default.nearest(mid)[0], other.nearest(mid)[0]
            gap = abs(pa - pb) * 1440
            if gap > ephemeris_source.MAX_GAP_DAYS * 1440:
                continue
            centre = 0.5 * (pa + pb)
            w = np.abs(t - centre) < (2.5 * self.t14 + gap / 2) / 1440
            if w.sum() < 50:
                continue
            first = fit_midtime(t[w], f[w], e[w], centre, max(self.t14, gap / 2 + self.t14), default.P, rp, a, inc)
            if isinstance(first, str):
                continue
            w2 = np.abs(t - first.time) < 2.5 * self.t14 / 1440
            second = fit_midtime(t[w2], f[w2], e[w2], first.time, self.t14, default.P, rp, a, inc)
            if not isinstance(second, str):
                timings.append((second.time, second.error))
        return timings

    def measure_ephemeris(self, pr, curves):
        '''
        The ephemeris of the curves themselves (ADR 0015), printed. `pr` is the priors table
        (its rp, a and inclination give the shape) and `curves` the CurveSet. WFC3 curves are
        not timed (their ramps bias a time). Returns the DataEphemeris, or None if the shape
        cannot be read from the priors or anything goes wrong: the reason is printed and the
        archive's priors are used.
        '''
        try:        # a new step must never turn a fit that worked into a failed run
            return self._measure_ephemeris(pr, curves)
        except Exception as e:
            print(f'No data ephemeris ({e!r}). The archive values are used.')
            return None

    def _measure_ephemeris(self, pr, curves):
        '''See measure_ephemeris; may raise.'''
        try:
            shape = shape_from_priors(pr, self.host_r[0])
        except (IndexError, KeyError, ValueError, TypeError, AttributeError):
            return None
        data = []
        for path in curves.paths:
            d = read_csv(path)
            err = [c for c in d.columns if c.lower().startswith('flux') and 'err' in c.lower()][0]
            data.append((os.path.basename(path), d.Time.values, d.Flux.values, d[err].values,
                         curves.meta.get(path, {}).get('timed', True)))
        result = data_ephemeris(data, self.t0, self.P, self.t14, *shape)
        timed = sum(r['time'] is not None for r in result.rows)
        if result.ok:
            f = result.fit
            say(f'Ephemeris from the data ({int(f.kept.sum())} of {len(data)} curves): '
                f'P = {f.P:.8f} +- {f.P_error:.1e} d (archive {self.P:.8f}), '
                f'T0 = {f.T0:.5f} +- {f.T0_error:.1e}.')
            dropped = [r['label'] for r in result.rows if r['time'] is not None and not r['kept']]
            if dropped:
                say(f'Left out, as their times do not fit a constant period: {", ".join(dropped)}')
        else:
            print(f'No data ephemeris: {result.reason} ({timed} of {len(data)} lightcurves could be timed). The archive values are used.')
        self.keep_mid_times(result)
        return result

    def keep_mid_times(self, measured):
        '''
        Write the mid-time of each curve to mid_times.csv in the run folder, and say so if they show a changing period (ADR 0053); nothing is
        said of a constant one or of too few times. `measured` is the DataEphemeris. No prior or fit uses it, and it never stops a run.
        '''
        try:
            rows = [r for r in measured.rows if r['time'] is not None]
            if not rows:
                return
            os.makedirs(self.exo_folder, exist_ok=True)
            DataFrame(rows).to_csv(f'{self.exo_folder}/mid_times.csv', index=False)
            kept = [r for r in rows if r['kept']]
            found = period_change(*([r[k] for r in kept] for k in ('epoch', 'time', 'error')))
            if found.grade != CONSTANT:
                say(found.sentence())
        except ValueError:
            pass                                    # too few times to tell
        except Exception as e:
            print(f'Unable to test the transit times for a changing period ({e!r}).')

    def use_measured_ephemeris(self, pr, measured, archive_width, t0_ref, orbits):
        '''
        Use a measured ephemeris (`measured`, a DataEphemeris) as the centre of the P and t0
        priors in `pr` when it is ok and its period error is below `archive_width` (the width
        of the archive's period prior, or None if the archive gave no error), with five times
        its errors as the widths (at least 1e-7 d for P and 1e-4 d for t0): the width is not
        the error itself, because the curves would then count twice, in the prior and in the
        likelihood.

        A period more than 3 sigma from the archive's, with both errors, is reported. If the
        archive's prior is then kept (the data are no better than it), it is widened about
        its centre to half the gap, so that the value the data give is not excluded by
        hundreds of its sigma, and the t0 width grows to cover `orbits` epochs of it. `t0_ref`
        is the t0 prior's centre so far. Returns the (t0 centre, period width) now in the
        priors.
        '''
        if not measured.ok:
            return t0_ref, archive_width
        f = measured.fit
        better = (archive_width is None or f.P_error < archive_width
                  or ephemeris_source.DATA_PERIOD_RULE == 'always')
        if archive_width is not None:
            gap = f.P - self.P
            sigma = np.hypot(f.P_error, archive_width)
            if abs(gap) > 3 * sigma:
                print(f'Warning: the period measured from the data differs from that of the archive by {gap:.2e} d ({abs(gap) / sigma:.1f} sigma).')
                if not better and abs(gap) / 2 > archive_width:
                    archive_width = abs(gap) / 2
                    pr.loc[pr['Parameter'] == 'P', 'Input_B'] = archive_width
                    row = pr['Parameter'] == 't0'
                    width = max(float(pr.loc[row, 'Input_B'].iloc[0]), abs(orbits) * archive_width)
                    pr.loc[row, 'Input_B'] = width
                    print(f'Widened the prior on the period to {archive_width:.1e} d, and on t0 to {width:.1e} d, so that the values measured from the data are not excluded.')
        if not better:
            print('The period measured from the data is no more precise than that of the archive, so the archive is used.')
            return t0_ref, archive_width
        width_P = max(5 * f.P_error, 1e-7)
        width_t0 = max(5 * f.T0_error, 1e-4)
        pr.loc[pr['Parameter'] == 'P', ['Distribution', 'Input_A', 'Input_B']] = \
            ['gaussian', f.P, width_P]
        pr.loc[pr['Parameter'] == 't0', ['Distribution', 'Input_A', 'Input_B']] = \
            ['gaussian', f.T0, width_t0]
        say(f'Priors on P and t0 centred on the ephemeris from the data, with widths of {width_P:.1e} d and {width_t0:.1e} d (5 times its errors, or a minimum value).')
        return f.T0, width_P

    def warn_if_period_can_drift(self, curves, t0_ref, sigma_P):
        '''
        Print a warning if the period prior lets the furthest curve land more than a quarter
        of the transit duration from the ephemeris (ADR 0014, 0015): curves years apart on a
        shared period that nothing in the fit pins down end up at the wrong phase. `curves`
        is the CurveSet, `t0_ref` the t0 prior's centre and `sigma_P` the period prior's
        width, in days. Returns the drift in days.
        '''
        epochs = max(abs(round((read_csv(path).Time.mean() - t0_ref) / self.P))
                     for path in curves.paths)
        drift = epochs * sigma_P
        if drift > self.t14 / 1440 / 4:
            print(f'Warning: the prior on the period is wide enough to move the furthest transit ({epochs} epochs from t0) by up to {drift * 1440:.0f} minutes, '
                  f'compared with a transit duration of {self.t14:.0f} minutes. Check the folded plots, and fold_alignment.csv if there is more than one filter.')
        return drift

    def _constrain_period(self, pr):
        '''
        Narrow the period prior in `pr`, or fix it without an uncertainty.

        The width is the NASA archive's period uncertainty, widened to the
        difference between the chosen archive's period and NASA's, so that a
        prior centred on another archive's value is not pinned away from the
        NASA value it was sized for. Returns the width in days, or None if the
        period was fixed.
        '''
        chosen = getattr(self, '_chosen_ephemeris', None)
        row = pr['Parameter'] == 'P'
        if chosen is not None and chosen.source == 'ExoClock':
            # ExoClock's stated error, inflated by what the forward test measured (ADR 0025); no widening to NASA's
            # period, which is the less accurate of the two
            sigma_P = max(chosen.period_width(), 1e-7)
            pr['Input_B'] = pr['Input_B'].astype(object)
            pr.loc[row, ['Distribution', 'Input_B']] = ['gaussian', sigma_P]
            self._period_note = (f'P sigma {sigma_P:.2e} d (the ExoClock error increased by a factor of {chosen.inflation:.2f})')
            return sigma_P
        # The TESS-style P prior (sigma = P * 1e-3) allows ~0.5 d of phase drift
        # over a multi-year baseline, so a joint fit lands each dataset at a
        # different phase. Constrain P with the archive's own uncertainty, or fix
        # it when there is none (the TransitFit TTV recipe also fixes P).
        perr = np.nan
        try:
            nasa = archives.catalog.nasa
            planet = nasa.loc[nasa['pl_name'] == self.exoplanet]
            perr = abs(float(planet['pl_orbpererr1'].iloc[0]))
            disagreement = abs(float(planet['pl_orbper'].iloc[0]) - self.P)
            if np.isfinite(disagreement):
                perr = max(perr, disagreement)
        except Exception:
            pass
        row = pr['Parameter'] == 'P'
        pr['Input_B'] = pr['Input_B'].astype(object)    # '' marks a fixed prior
        if np.isfinite(perr) and perr > 0:
            sigma_P = max(perr, 1e-7)
            pr.loc[row, ['Distribution', 'Input_B']] = ['gaussian', sigma_P]
            self._period_note = f'P sigma {sigma_P:.2e} d (archive uncertainty)'
            return sigma_P
        pr.loc[row, ['Distribution', 'Input_B']] = ['fixed', '']
        self._period_note = 'P fixed at the archive value, as no error is given'
        return None

    def fitted_period(self):
        '''
        Returns the fitted period in days as a float, or the prior one if it
        cannot be read from the results file.
        '''
        try:
            return float(read_csv(f'{self.results_folder}/Complete_results.csv',
                                  index_col='Parameter')['Best']['P'])
        except Exception:
            return self.P
