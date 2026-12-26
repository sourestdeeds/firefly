"""
The checks of a run, before the fit and after it: each says something, some write a file, and none changes the fit or stops the run (ADR 0078).
`check_priors` alone may wait, for the user to edit the priors.
"""
import json
import math
import os
import sys

import numpy as np
from pandas import concat, read_csv
from rich import print

from ..prior import archive as archives
from ..analysis import atmosphere, duration, jumps, outliers, orbit_check, preflight, stars, verdict
from ..analysis.alignment import batch_gaps, batches_disagree, curve_levels, fold_alignment, folded_batches, folded_shifts, late_filters, misaligned, wrong_level
from ..analysis.ephemeris import shape_from_priors, transit_shape
from ..console import pinned_paused, plural, say, say_parts
from ..prior.builder import inclination_warning
from ..utils.jsonable import finite

ORBITS_SEEN = {}         # what velocities() found in this session, by planet (ADR 0071)


class Checks:
    '''What a Retrieval checks and says, and its verdict.'''

    def check_priors(self, repack):
        '''
        Let the user edit the priors file if asked to, or if values are missing.

        `repack` is the priors summary DataFrame; any missing value in it (or
        edit_priors=True) makes this wait for input, until 'y' is entered ('q' exits).
        The message names the parameters whose values are missing. With no
        terminal to ask (end of input) the run stops with a message that says
        so, not with a bare EOFError. Returns nothing.
        '''
        missing = repack.loc[repack.isnull().any(axis=1), 'Parameter'].astype(str).tolist() \
            if 'Parameter' in repack else []
        if self.config.edit_priors or missing or repack.isnull().values.any():
            self.priors_edited = True
            answer = ''
            while answer != 'y':
                if missing:
                    print(f"\nMissing values detected in the priors for {', '.join(missing)}, located at:")
                else:
                    print('\nPriors located at:')
                print(f'{os.getcwd()}/{self.exo_folder}')
                try:
                    with pinned_paused():            # a live line over the prompt would hide it
                        answer = input('\nModify your priors file, then enter y to proceed. ')
                except EOFError:
                    sys.exit('The priors must be edited before the fit can continue' + (f" (missing: {', '.join(missing)})" if missing else '') +
                             ', but there is no terminal to ask from. Add the values to the priors file above and run again from a terminal, or provide y as standard input.')
                if answer == 'q':
                    sys.exit('Exiting..')

    def read_stars(self):
        '''
        a/R* from the star's mass and radius in each archive (ADR 0071), for the verdict: what `stars.ratios` returns, [] if none can be made. Says so if the archive's own a/R* is far from all of
        them. The priors are not touched, and it never stops a run.
        '''
        try:
            c = archives.catalog
            found = stars.ratios(self.exoplanet, float(self.P[0] if np.ndim(self.P) else self.P), {'NASA': c.nasa, 'EU': c.eu, 'OEC': c.oec})
            given = self.archive_values.get('a/R*', (math.nan,))[0]
            if self.archive != 'spearnet' and stars.questioned(given, found):
                say(f"The archive gives an a/R* of {given:.2f}, whereas the mass and radius of the star give {stars.in_words(found)}. One of these values is likely to be wrong.")
            return found
        except Exception as e:
            say(f'Unable to compare a/R* with the star ({type(e).__name__}: {e}).')
            return []

    def check_orbit(self):
        '''
        With cross_check=True and a planet whose result is converted to the archive's eccentric orbit, compare that orbit with the star's radial velocities (ADR 0071): what `orbit_check.compare`
        returns, or None. A planet is asked for once, also if its fit is repaired. It changes nothing and never stops a run.
        '''
        orbit = getattr(self, 'orbit', None)
        if not self.config.cross_check:
            return None
        if not orbit:
            say('cross_check=True has no effect for this planet, as its result is not converted to an eccentric orbit.')
            return None
        try:
            if self.exoplanet not in ORBITS_SEEN:
                from ..radial.velocities import velocities
                ORBITS_SEEN[self.exoplanet] = velocities(self.exoplanet)
            found = orbit_check.compare(orbit, ORBITS_SEEN[self.exoplanet])
        except Exception as e:
            say(f'Unable to compare the eccentricity with the radial velocities ({type(e).__name__}: {e}).')
            return None
        if found is None:
            say('The radial velocities are not sufficient to check the eccentricity in the archive.')
        elif orbit_check.disagree(*found):
            print(f'Warning: the eccentricity in the archive changes a/R* by a factor of {found[0]:.3f} +- {found[1]:.3f}, whereas the radial velocities give {found[2]:.3f} +- {found[3]:.3f}. '
                  'One of the two is likely to be wrong, so the converted a/R* and inclination should be checked.')
        else:
            say(f'The eccentricity in the archive agrees with the radial velocities (a factor of {found[0]:.3f} +- {found[1]:.3f} in a/R*, compared with {found[2]:.3f} +- {found[3]:.3f}). '
                'Both may be based on the same data.')
        return found

    def check_points(self, curves, labels, owners):
        '''
        Look for points far from their neighbours in the curves of missions that can have them (`Mission.outliers`), say how many each filter has and warn if they are many (ADR 0080). With
        remove_outliers=True they are taken out of the curves' files and listed in bad_points.csv. `curves` is the CurveSet, `labels` and `owners` the names and the Missions of the filters. It never
        stops a run, and a curve that cannot be read is left whole.
        '''
        remove, listed = self.config.remove_outliers, []
        for i, mission in enumerate(owners):
            if not getattr(mission, 'outliers', False):
                continue
            total = found = 0
            for path in (path for path, f in curves.curves if f == i):
                try:
                    d = read_csv(path)
                    bad = outliers.bad_points(d['Time'], d['Flux'], self.t14)
                    if remove and bad.any():
                        d[~bad].to_csv(path, index=False)
                        listed.append(d[bad].assign(filter=labels[i]))
                except Exception as e:
                    say(f'Unable to look for bad points in {os.path.basename(path)} ({type(e).__name__}: {e}).')
                    continue
                total, found = total + len(d), found + int(bad.sum())
            if not found:
                continue
            done = 'They have been left out.' if remove else 'They can be left out with remove_outliers=True.'
            if found > outliers.MANY * total:
                print(f'Warning: {labels[i]} has {found} points far from their neighbours, which is {found / total:.0%} of the lightcurve. Its depth should not be relied upon. {done}')
            else:
                say(f'{labels[i]} has {plural(found, "point")} of {total} far from {"its" if found == 1 else "their"} neighbours. ' + (done if found > 1 else done.replace('They have', 'It has').replace('They', 'It')))
        if listed:
            os.makedirs(self.exo_folder, exist_ok=True)
            concat(listed).to_csv(f'{self.exo_folder}/bad_points.csv', index=False)

    def check_placement(self, curves):
        '''
        Warn about each supplied curve whose time span does not contain the
        archive's predicted transit, which means a wrong epoch, a time offset or
        an out-of-date ephemeris. `curves` is the CurveSet; only the curves that are
        kept and came with an epoch of their own are checked. Returns nothing.
        '''
        for path in curves.paths:
            meta = curves.meta.get(path, {})
            if meta.get('source_epoch') is None:
                continue
            t = read_csv(path).Time
            centre = self.t0 + round((t.median() - self.t0) / self.P) * self.P
            half = self.t14 / 2 / 1440
            if not t.min() - half <= centre <= t.max() + half:
                print(f'Warning: {os.path.basename(path)} (epoch {meta["source_epoch"]}) covers {t.min():.4f} to {t.max():.4f}, but the nearest predicted transit is at {centre:.4f}. '
                      'Check the epoch, the time system and the planet.')

    def check_transit(self, curves, labels):
        '''
        Say for each filter how clearly the transit stands out in the curves at the predicted times, before the fit (ADR 0054), and write it to
        preflight.json in the run folder, which the verdict reads. `curves` is the CurveSet and `labels` the name of each filter. Filters whose curves are not
        to be timed (the HST ramps) are left out. It changes nothing and never stops a run. Returns the results, a list of dicts.
        '''
        try:
            pr = read_csv(self.priors_csv)
            value = lambda name, column: float(pr[pr['Parameter'] == name].iloc[0][column])
            shape = shape_from_priors(pr, self.host_r[0])
            low, high = ((value('rp', column) / shape[0]) ** 2 for column in ('Input_A', 'Input_B'))
            out = []
            for f, label in enumerate(labels):
                paths = [path for path, i in curves.curves if i == f and curves.meta.get(path, {}).get('timed', True)]
                found = preflight.measure(preflight.read_curves(paths), value('t0', 'Input_A'), value('P', 'Input_A'), *shape) if paths else None
                if found is None:
                    continue
                warning = preflight.judge(found, low, high)
                lasts = self.measure_duration(preflight.read_curves(paths), value('P', 'Input_A'), value('t0', 'Input_A'), preflight.contacts(transit_shape(value('P', 'Input_A'), *shape))) if found['snr'] >= preflight.MIN_SNR else None
                out.append({'filter': f, 'label': label, **found, 'warning': warning, **({'duration': lasts['duration'], 'duration_error': lasts['error']} if lasts else {})})
                if warning:
                    print(f'Warning: {label}: {warning}')
                else:
                    say(f"Transit in the data: {label}, depth {found['depth']:.2f} +- {found['error']:.2g} of the expected, S/N {found['snr']:.0f} "
                        f"from {plural(found['curves'], 'curve')}" + (f", lasting {lasts['duration'] / 60:.2f} h." if lasts else '.'))
                stated = value('t14', 'Input_A') if 't14' in set(pr['Parameter']) else math.nan
                if lasts and math.isfinite(stated) and duration.differs(stated, lasts, duration.STATED):
                    say(f"The archive gives a duration of {stated / 60:.2f} h, which is not that of the transits in the data ({label}, {lasts['duration'] / 60:.2f} +- {lasts['error'] / 60:.2f} h). "
                        'Its other values for this planet may be wrong as well.')
            os.makedirs(self.exo_folder, exist_ok=True)
            with open(f'{self.exo_folder}/preflight.json', 'w') as f:
                json.dump(finite(out), f, indent=1)
            return out
        except Exception as e:                  # a check must never stop a fit that could run
            say(f'Unable to check whether the transit is in the data ({type(e).__name__}: {e}).')
            return []

    def measure_duration(self, curves, P, t0, guess):
        '''
        How long the transits in `curves` last, from the curves alone (ADR 0071): what `duration.measure` returns, or None if it cannot be told. `guess` is a first idea in minutes.
        It never stops a run.
        '''
        try:
            return duration.measure(curves, P, t0, guess)
        except Exception as e:
            say(f'Unable to measure the duration of the transit ({type(e).__name__}: {e}).')
            return None

    def check_fold(self, labels, n_curves):
        '''
        After a folded fit, say which filters disagree with the ephemeris they
        were folded with, and write the comparison to fold_alignment.csv in the
        run folder (so that it reaches the zip). `labels` is the name of each
        filter and `n_curves` the number of curves fitted. Does nothing for
        another mode or a single filter, and never stops the run. Returns nothing.
        '''
        if self.fitting_mode() != 'folded' or len(labels) < 2:
            return
        try:        # a check must never turn a finished fit into a failed run
            table = fold_alignment(self.results_folder)
            shifts = folded_shifts(self.exo_folder)
            if table is None:
                print('Unable to compare each filter with the ephemeris used to fold it, as TransitFit did not save separate results for each filter.')
            else:
                table['label'] = [labels[i] if i < len(labels) else '' for i in table['filter']]
                if shifts is not None:
                    table = table.merge(shifts[['filter', 'shift_s', 'shift_err_s',
                                                'shift_sigma']], on='filter', how='left')
                os.makedirs(self.exo_folder, exist_ok=True)
                table.to_csv(f'{self.exo_folder}/fold_alignment.csv', index=False)
            warnings = (misaligned(table, labels) if table is not None else []) \
                + (late_filters(shifts, labels) if shifts is not None else [])
            self.out_of_line = bool(warnings)
            for line in warnings:
                print(f'Warning: {line}')
            if warnings:
                print(f"These filters were not aligned when they were folded. To avoid folding, fit all {n_curves} lightcurves together with fitting_mode='all'.")
                self.say_uneven(labels)
            batches = folded_batches(self.exo_folder)
            if not batches and not self.config.plot:
                print('The batches were not compared with each other, as their results are only saved when plot=True.')
            if len(batches) > 1:
                gaps = batch_gaps(batches)
                os.makedirs(self.exo_folder, exist_ok=True)
                gaps.to_csv(f'{self.exo_folder}/batch_consistency.csv', index=False)
                disagreement = batches_disagree(gaps)
                for line in disagreement:
                    print(f'Warning: {line}')
                if disagreement:
                    print("The batches found different geometries, so their combined result does not describe a single solution. Use a single batch, by setting max_batch_parameters "
                          f"above the number of parameters, or fit all {n_curves} lightcurves together with fitting_mode='all'.")
        except Exception as e:
            print(f'Unable to compare the filters with the ephemeris used to fold them: {e!r}')

    def check_inclination(self):
        '''
        With inclination_prior='scatter' (ADR 0026, criterion 3), say if the fitted inclination ends more than two
        prior widths from the prior's centre, which means the prior was too narrow for this planet. Reads the
        prior from the run's priors file and the fit from Complete_results.csv, and never stops the run.
        Returns the sentence, or None.
        '''
        if self.config.inclination_prior != 'scatter':
            return None
        try:
            prior = read_csv(self.priors_csv).set_index('Parameter').loc['inc']
            fitted = read_csv(f'{self.results_folder}/Complete_results.csv', index_col='Parameter')['Best']['inc']
            note = inclination_warning(float(fitted), float(prior['Input_A']), float(prior['Input_B']))
        except Exception:
            return None
        if note:
            say(note)
        return note

    def check_curve_levels(self, labels):
        '''
        Warn if a fitted curve's median normalised flux is more than 5% from 1 (ADR 0034): the normalisation of that curve did not
        converge, as in every run that has fitted no transit (ADR 0031). `labels` is the name of each filter by index. Writes
        curve_levels.csv to the run folder, changes no result and never stops the run. Returns the list of warnings.
        '''
        try:
            levels = curve_levels(self.exo_folder)
            if levels is None:
                return []
            os.makedirs(self.exo_folder, exist_ok=True)
            levels.to_csv(f'{self.exo_folder}/curve_levels.csv', index=False)
            lines = wrong_level(levels, labels)
        except Exception as e:                  # a check must never turn a finished fit into a failed run
            print(f'Unable to check the levels of the fitted lightcurves: {e!r}')
            return []
        for line in lines:
            print(f'Warning: {line}')
        if lines:
            print("The likely cause is that TransitFit allows the level of each lightcurve to vary widely, so that a flat line can score better than the transit. "
                  + ("" if self.config.level_bound else "To prevent this, repeat the fit with level_bound=0.05. ")
                  + "The level of each lightcurve is listed in curve_levels.csv.")
        return lines

    def check_jumps(self, labels, owners):
        '''
        Look for sudden jumps in what the fit leaves of the curves of missions that can have them (`Mission.jumps`), warn of each filter that has any and write jumps.csv (ADR 0077). `labels` and
        `owners` are the names and the Missions of the filters. It changes no result and never stops a run.
        '''
        searched = [i for i, mission in enumerate(owners) if getattr(mission, 'jumps', False)]
        if not searched:
            return
        try:
            found = jumps.in_fit(self.exo_folder, searched, self.fitted_period())
            if found.empty:
                return
            found.to_csv(f'{self.exo_folder}/jumps.csv', index=False)
            def where(rows):
                return ', '.join(f'{1e6 * size:+.0f} ppm at {hours:+.2f} h' for size, hours in zip(rows['size'], rows['hours']))
            for i, rows in found.groupby('filter'):
                inside, edge = rows[~rows.edge], rows[rows.edge]
                if len(inside):
                    print(f'Warning: {labels[i]} has {plural(len(inside), "sudden jump")} in its residuals ({where(inside)} from the middle of the transit). The baseline cannot follow a jump, '
                          'so the depth of this filter may be wrong. The cause may be the telescope, a spot on the star or a flare. Look at its density plot.')
                if len(edge):
                    print(f'Warning: {labels[i]} does not follow the model at the start or end of the transit ({where(edge)} from the middle). The fitted time or shape is likely to be wrong for this filter.')
        except Exception as e:
            say(f'Unable to look for jumps in the lightcurves ({type(e).__name__}: {e}).')

    def fitted_radii(self, labels):
        '''
        What the checks of the atmosphere need of a finished fit: {label: (Rp/R*, error)} for each filter, a/R*, the inclination and the scale height in units of the star's radius, NaN if the archive
        lacks a number for it.
        '''
        table = read_csv(f'{self.results_folder}/Complete_results.csv', dtype=str)
        shared = {name: float(table.loc[table['Parameter'] == name, 'Best'].iloc[0]) for name in ('a/r*', 'inc')}
        rows = table[(table['Parameter'] == 'rp/r*') & table['Filter'].astype(str).str.isdigit()]
        labels = [label if labels.count(label) == 1 else f'{label} (filter {i})' for i, label in enumerate(labels)]
        radii = {labels[int(f)]: (float(best), float(error)) for f, best, error in zip(rows['Filter'], rows['Best'], rows['Error']) if error not in ('-', '', None)}
        nasa = archives.catalog.nasa
        planet = nasa[nasa['pl_name'] == self.exoplanet] if nasa is not None else []
        return radii, shared['a/r*'], shared['inc'], atmosphere.of_planet(planet.iloc[0], shared['a/r*']) if len(planet) else math.nan

    def say_uneven(self, labels):
        '''After a warning about the time of a filter: how far an atmosphere that is larger on one side could move it (ADR 0079). Silent if the archive has no mass or temperature for it.'''
        try:
            radii, a, inc, height = self.fitted_radii(labels)
            late = atmosphere.late_by(height, self.fitted_period(), a, a * math.cos(math.radians(inc)), float(np.median([v for v, _ in radii.values()])))
        except Exception:                       # it only adds to a warning
            return
        if math.isfinite(late):
            say(f'An atmosphere which is larger on one side of the planet can also move the time of a transit, but by no more than about {late:.1f} s for this planet.')

    def check_radii(self, labels):
        '''
        For a fit of two filters or more, warn of a filter whose Rp/R* differs from that of the best measured one by more than an atmosphere can explain, and write the numbers to atmosphere.json
        (ADR 0079, on trial). `labels` is the name of each filter. It changes no result, the verdict does not read it, and it never stops a run.
        '''
        if len(labels) < 2:
            return
        try:
            radii, _, _, height = self.fitted_radii(labels)
            found = atmosphere.compare(radii, height)
            if not found:
                return
            odd = atmosphere.odd_one(found)
            with open(f'{self.exo_folder}/atmosphere.json', 'w') as f:
                json.dump(finite(dict(scale_height=height, limit=atmosphere.MOST, named=[odd] if odd else [c['filter'] for c in found if c['far']], filters=found)), f, indent=1)
            why = 'An atmosphere cannot explain this, so the lightcurves of this filter should be checked.'
            if odd:
                gaps = [abs(c['heights']) for c in found if c['far']]
                print(f'Warning: the Rp/R* of {odd} differs from that of {len(gaps)} of the {len(found)} other filters by {min(gaps):.0f} scale heights or more. {why}')
                return
            for c in found:
                if c['far']:
                    print(f"Warning: the Rp/R* of {c['filter']} is {abs(c['share']):.1%} {'larger' if c['share'] > 0 else 'smaller'} than that of {c['with']}, which is {abs(c['heights']):.0f} scale heights. {why}"
                          + (' With two filters, it may also be the other one that is wrong.' if len(found) == 1 else ''))
        except Exception as e:
            say(f'Unable to compare the radii of the filters ({type(e).__name__}: {e}).')

    def warn_of_lost(self):
        '''
        Warn of the observations that were found but could not be downloaded, so that the fit is without them. It is said before the fit and again beside the verdict: a fit asked of TESS and JWST once
        ran for two hours on TESS alone, since MAST gave nothing, and ended with "no inconsistency found".
        '''
        for mission, names in getattr(self, 'lost', {}).items():
            print(f'Warning: {plural(len(names), f"{mission} observation")} could not be downloaded and {"is" if len(names) == 1 else "are"} not included in this fit ({", ".join(names)}). '
                  'This is usually temporary, so repeat the fit later to include the missing data.')

    def show_verdict(self):
        '''
        Say in one of three grades what the run's own files say about the fit, with the reasons (ADR 0049), and write it to verdict.json in the
        run folder. It changes nothing and never stops a run. Returns the verdict, a dict, or None if it could not be made.
        '''
        try:
            limits = self.config.detrending_limits
            facts = verdict.gather(self.exo_folder, detrending_limit=getattr(self, 'trend_limits', None) or (limits[0][1] if limits else None),
                                   jitter=bool(self.transitfit_options().get('error_scaling')),
                                   out_of_line=getattr(self, 'out_of_line', False), star_prior=self.config.a_prior_width == 'star',
                                   stars=getattr(self, 'stars', None), orbit=getattr(self, 'orbit', None), orbit_seen=getattr(self, 'orbit_check', None))
            found = verdict.judge(facts)
            with open(f'{self.exo_folder}/verdict.json', 'w') as f:
                json.dump(finite({**found, 'facts': facts, 'not_downloaded': getattr(self, 'lost', {})}), f, indent=1)
        except Exception as e:                  # a check must never turn a finished fit into a failed run
            say(f'Unable to give a verdict on the fit ({type(e).__name__}: {e}).')
            return None
        role = {verdict.FAILED: 'error', verdict.CAUTION: 'warn', verdict.CLEAR: 'good'}[found['grade']]
        say()
        say_parts([('Verdict: ', 'bold'), (f"{found['grade']}.", role)])
        for reason in found['reasons']:
            say_parts([(f'- {reason}', '')])
        say_parts([(f"Not tested: {'; '.join(found['unchecked'])}.", 'dim')])
        self.warn_of_lost()
        return {**found, 'facts': facts}
