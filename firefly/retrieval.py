"""
One planet's retrieval: priors, light curves, TransitFit, then post-processing.

MultiRetrieval is the one pipeline (ADR 0029): any missions, TESS alone included. Where TESS alone keeps the settings and the
output of the earlier TESS-only pipeline it asks `self.as_before`, which the missions answer (`Mission.alone_as_before`).
run() returns the name of the zip written to firefly/.
"""
import glob
import json
from contextlib import nullcontext
import math
import os
import re
import sys
from abc import ABC, abstractmethod
from dataclasses import replace
from datetime import datetime
from shutil import rmtree, make_archive, copy

import numpy as np
from pandas import read_csv, concat, DataFrame
from rich import print
from transitfit import run_retrieval
from transitfit.lightcurve import LightCurve
import matplotlib.pyplot as plt
from transitfit.plotting import quick_plot

from . import archive as archives
from .plotting import oc_fold, density_scatter
from .plotting.combined import combined_plots, percent, read_filter
from .console import (curve_table, pinned_paused, plural, progress, say, say_parts, sector_of, stage, transitfit_figures, waiting,
                      transitfit_output)
from .analysis.alignment import (batch_gaps, batches_disagree, curve_levels, fold_alignment, folded_batches, folded_shifts,
                                 late_filters, misaligned, wrong_level)
from .config import TESS_LIMIT
from .console.workers import defined_in_main
from .curves import CurveSet
from . import ephemeris_source
from .analysis.posterior import drop_batch_plots, read_orbit, read_posterior, save_samples, write_posterior
from .console import results_block
from .analysis import duration, fast_fit, find, jumps, orbit_check, preflight, stars, verdict
from .analysis.period_change import CONSTANT, period_change
from .analysis.ephemeris import GENERIC_LD, data_ephemeris, fit_midtime, shape_from_priors, transit_shape
from .missions import MISSIONS, FilterSet
from .supersample import FALLBACK, required_factor, supersampled
from .utils.jsonable import finite
from .utils.paths import DATA_DIR
from .utils.rng import seeded_random
from .prior_builder import inclination_warning, priors
from .results import FitResults, append_summary

AU_IN_SOLAR_RADII = 215.032       # 1 AU in solar radii (IAU nominal, 1.495978707e11 m / 6.957e8 m)

LDTK_CACHE = 'firefly/data/ldtk'


def _clean_ldtk_cache(path=LDTK_CACHE):
    '''
    Remove empty or truncated spectra from the LDTk cache. A transient network
    failure leaves a zero-byte file there, which LDTk then fails to open
    ("Empty or corrupt FITS file") on every later run instead of downloading
    it again.

    `path` is the cache folder; every .fits file under it smaller than 2048
    bytes is deleted. Returns nothing.
    '''
    removed = 0
    for root, _, files in os.walk(path):
        for f in files:
            fp = os.path.join(root, f)
            if f.endswith('.fits') and os.path.getsize(fp) < 2048:
                os.remove(fp)
                removed += 1
    if removed:
        print(f'Removed {removed} empty/truncated LDTk cache file(s); '
              'they will be downloaded again.')


def write_variables(path, variables):
    '''
    Record the settings of a run in the text file `path`. `variables` is a
    list of (name, value).
    '''
    lines = '\n'.join(f'{name}={value}' for name, value in variables)
    with open(path, 'w') as f:
        print('Variables used:\n\n' + lines, file=f)


def zip_target(archive_name, exoplanet):
    '''
    Zip the folder firefly/<exoplanet> to <archive_name>.zip, where
    `archive_name` is a path without the extension.
    '''
    make_archive(archive_name, format='zip',
                 root_dir=f'{os.getcwd()}/firefly/',
                 base_dir=exoplanet)


ORBITS_SEEN = {}         # what velocities() found in this session, by planet (ADR 0071)


def timestamp():
    '''
    Returns the current date and time as a str in the format used in archive
    names, e.g. '06-Dec-2026 14:30:00'.
    '''
    return datetime.now().strftime('%d-%b-%Y %H:%M:%S')


class Retrieval(ABC):

    '''
    The base of the pipeline (MultiRetrieval): the run folder layout, priors and the
    TransitFit call.
    '''
    def __init__(self, exoplanet, config):
        '''config is a resolved FitConfig.'''
        self.exoplanet = exoplanet
        self.config = config
        self.exo_folder = f'firefly/{exoplanet}'
        self.results_folder = f'{self.exo_folder}/output_parameters'
        self.lightcurve_folder = f'{self.exo_folder}/fitted_lightcurves'
        self.plot_folder = f'{self.exo_folder}/plots'
        self.priors_csv = f'{self.exo_folder}/{exoplanet} Priors.csv'
        self.data_paths = f'{self.exo_folder}/data_paths.csv'

    @abstractmethod
    def run(self):
        '''Fit the planet and return the zip's path under firefly/ without the extension (str).'''

    def load_priors(self, archive, fit_eccentricity=True, transit_only=False):
        '''
        Build and save the priors. Sets the host star and ephemeris.

        `archive` is the archive name passed to priors(), and
        `fit_eccentricity` is passed on too (ADR 0020; True, the default, keeps
        the archive's eccentricity), and `transit_only` (ADR 0039; a TESS-only run: circular unless fit_eccentricity is True). Sets host_T, host_z,
        host_r, host_logg, t0, P and t14 on self and returns the summary table
        of the priors, a DataFrame.
        '''
        result = priors(self.exoplanet, archive=archive, save=True, user=False,
                        fit_ttv=self.config.fit_ttv,
                        fit_eccentricity=fit_eccentricity, transit_only=transit_only, ephemeris=self.config.ephemeris_source,
                        inclination_prior=self.config.inclination_prior,
                        a_prior_width=self.config.a_prior_width)
        (self.host_T, self.host_z, self.host_r, self.host_logg,
         self.t0, self.P, self.t14, repack) = result[:8]
        # the ephemerides the priors may start from (ADR 0025); None where the archive is not NASA's
        self.ephemerides = None
        if archive == 'nasa' and not self.config.fit_ttv:
            self.ephemerides = ephemeris_source.candidates(
                self.exoplanet, archives.catalog, self.config.ephemeris_source)[:2]
        self._chosen_ephemeris = None
        attrs = getattr(repack, 'attrs', {})
        self.archive_values = attrs.get('archive_values', {})
        self.archive_label = attrs.get('archive_name', 'archive')
        self.orbit = attrs.get('orbit')
        return repack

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
                from .radial.velocities import velocities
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

    def summarise_posterior(self):
        '''
        Write the median and the 16th and 84th percentiles of Rp/R*, a/R*, the inclination and b to posterior.csv, from the samples TransitFit left (ADR 0065). They are what
        the run reports. It never stops a run: without the samples the highest-likelihood values are reported, as before 0.52.0, and the run says so.
        '''
        orbit = getattr(self, 'orbit', None)
        try:
            write_posterior(self.results_folder, orbit)
            if orbit and read_orbit(self.results_folder):
                say(f"The values of a/R* and the inclination have been converted from a circular orbit to that of the archive (e = {orbit['ecc']:.3g}, w = {orbit['w']:.0f} degrees), which divides a/R* by {orbit['g']:.3f}.")
        except Exception as e:
            say(f'Unable to read the posterior ({type(e).__name__}: {e}), so the values below are the single best sample' + (', and assume a circular orbit.' if orbit else '.'))

    def show_results(self, labels):
        '''
        Print the fit beside the archive's values (ADR 0038): Rp/R*, a/R*, the inclination, b and P with their errors and the difference in
        sigma, coloured only where the archive gives an error. `labels` names the filters in order. It reads summary_output.csv and posterior.csv and never
        stops a run: if anything is missing it says so in one line.
        '''
        try:
            for parts in results_block.block(f'{self.results_folder}/summary_output.csv', getattr(self, 'archive_values', {}),
                                             labels=labels, posterior=read_posterior(self.results_folder), archive_name=f'archive ({getattr(self, "archive_label", "")})'
                                             if getattr(self, 'archive_label', '') not in ('', 'archive') else 'archive'):
                say_parts(parts)
        except Exception as e:
            say(f'Unable to display the results ({type(e).__name__}: {e}). The values are saved in {self.results_folder}/summary_output.csv.')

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
                json.dump(finite({**found, 'facts': facts}), f, indent=1)
        except Exception as e:                  # a check must never turn a finished fit into a failed run
            say(f'Unable to give a verdict on the fit ({type(e).__name__}: {e}).')
            return None
        role = {verdict.FAILED: 'error', verdict.CAUTION: 'warn', verdict.CLEAR: 'good'}[found['grade']]
        say()
        say_parts([('Verdict: ', 'bold'), (f"{found['grade']}.", role)])
        for reason in found['reasons']:
            say_parts([(f'- {reason}', '')])
        say_parts([(f"Not tested: {'; '.join(found['unchecked'])}.", 'dim')])
        return {**found, 'facts': facts}

    def write_variables(self):
        '''
        Record every setting of the run in variables.txt in the run folder (the FitConfig as the run resolved it, and
        the archive used), so that the zip says what the run was given.
        '''
        write_variables(f'{self.exo_folder}/variables.txt',
                        [('target', self.exoplanet), ('archive', getattr(self, 'archive', self.config.archive))]
                        + [(n, v) for n, v in self.config.record() if n != 'archive']
                        + ([('detrending_limits_by_filter', self.limits_by_filter)] if getattr(self, 'limits_by_filter', None) else []))

    def post_process(self, labels, owners, transits):
        '''
        The end of a finished fit, the same steps for every pipeline (ADR 0029, step 3): plots (`make_plots`), the variables file,
        the archive's name and where it goes (`archive_name`), the quicksaves cleared if `clean`, the summaries (`summarise`), the zip and
        the run folder removed (`remove_run_folder`). `labels` names the filters, `owners` is the Mission of each and `transits` the
        number of curves fitted. An error in the plots or the summaries is printed and the fit is still zipped. Returns the archive's name below firefly/ without the extension (a str).
        '''
        self.write_variables()
        try:                        # hours of sampling are done by now: nothing after it may keep the fit from its zip
            made = self.make_plots(labels, owners, transits)
        except Exception as e:
            print(f'Unable to create the plots ({type(e).__name__}: {e}). The fit itself is not affected.')
            made = None
        now = timestamp()
        group, name = self.archive_name(now)
        self.keep_posteriors()
        self.clear_quicksaves()
        try:
            self.summarise(made, transits, now)
        except Exception as e:
            print(f'Unable to add the fit to the summary table ({type(e).__name__}: {e}). Its values are saved in the zip file.')
        if group:
            os.makedirs(f'firefly/{group}', exist_ok=True)
        archive = f'{group}/{name}' if group else name
        zip_target(f'firefly/{archive}', self.exoplanet)
        self.remove_run_folder()
        return archive

    def make_plots(self, labels, owners, transits):
        '''The pipeline's own plots and files before the zip. Returns what `summarise` needs (anything).'''
        return None

    def archive_name(self, now):
        '''(group, name): the folder below firefly/ the zip goes in ('' for none) and its file name without the extension.'''
        raise NotImplementedError

    def keep_posteriors(self):
        '''
        Keep the samples of the final fit. If the run was asked to `clean`, the corner plots of the batches, most of a zip, are deleted; if not, the samples of every batch are kept too
        (ADR 0075). It never stops a run.
        '''
        try:
            save_samples(self.results_folder, every=not self.config.clean)
            if self.config.clean:
                drop_batch_plots(self.plot_folder)
        except Exception as e:
            say(f'Unable to save the posterior samples ({type(e).__name__}: {e}). The fit itself is not affected.')

    def clear_quicksaves(self):
        '''Delete TransitFit's quicksave folders if the run was asked to `clean`.'''
        if self.config.clean:
            rmtree(f'{self.results_folder}/quicksaves', ignore_errors=True)

    def summarise(self, made, transits, now):
        '''The summary tables the pipeline appends a row to. None by default.'''

    def remove_run_folder(self):
        '''The run folder is not kept once it is in the zip if the run was asked to `clean`.'''
        if self.config.clean:
            rmtree(self.exo_folder)

    def priors_locked(self):
        '''
        Whether the priors file is the user's and must be kept as it is. Never here; MultiRetrieval says when (ADR 0052).
        '''
        return False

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

    def fitting_mode(self):
        '''
        Returns the TransitFit fitting mode to use: the run's setting here.
        MultiRetrieval can change a 'folded' request that cannot work.
        '''
        return self.config.fitting_mode

    def detrending_models(self):
        '''
        Returns (models, limits) for TransitFit: the run's detrending list and
        the limits of each model's coefficients, matched by position. A mission
        can add models (see MultiRetrieval); here they are the config's.
        '''
        return self.config.detrending_list, self.config.detrending_limits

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

    def curve_set(self):
        '''Returns an empty CurveSet using this run's ephemeris and window.'''
        curves = CurveSet(self.t0, self.P, self.t14,
                          self.config.cutoff, self.config.window,
                          seed=self.config.seed, window_phase=self.config.window_phase)
        if curves.window_note():
            say(curves.window_note())
        return curves

    def transitfit_options(self):
        '''
        Returns the run_retrieval arguments that differ between pipelines, as a
        dict of keyword arguments. Empty here.
        '''
        return {}

    def fit_plan(self, curves):
        '''
        The line that says what is about to be fitted: curves, filters, nlive and processes. The number of
        batches is not given because TransitFit chooses it.
        '''
        c = self.config
        filters = len({f for _, f in curves.curves})
        return (f'Passing {plural(len(curves), "curve")} in {plural(filters, "filter")} to TransitFit: '
                f'nlive {c.nlive}, {plural(c.nprocs, "process", "processes")}.')

    def fit(self, filter_file):
        '''
        Run TransitFit on the written data, priors and filter files.

        `filter_file` is the path of the filter csv (the TESS transmission file
        or the per-run filters.csv). The other arguments come from the run
        settings. TransitFit writes its output under the run folder; nothing is
        returned.
        '''
        c = self.config
        keep_main = defined_in_main(self.detrending_models()[0])
        with seeded_random(c.seed), transitfit_figures(), transitfit_output(os.path.join(self.exo_folder, 'transitfit_priors.txt'), keep_main):
            run_retrieval(
                self.data_paths,
                self.priors_csv,
                filter_file,
                host_T=self.host_T,
                host_logg=self.host_logg,
                host_z=self.host_z,
                host_r=self.host_r,
                cadence=c.cadence/60,
                walks=c.walks,
                slices=c.slices,
                nlive=c.nlive,
                detrending_list=self.detrending_models()[0],
                dynesty_sample=c.dynesty_sample,
                fitting_mode=self.fitting_mode(),
                limb_darkening_model=c.limb_darkening_model,
                ld_fit_method=c.ld_fit_method,
                ldtk_cache=LDTK_CACHE,
                max_batch_parameters=c.max_batch_parameters,
                batch_overlap=c.batch_overlap,
                dlogz=c.dlogz,
                maxiter=c.maxiter,
                maxcall=c.maxcall,
                dynesty_bounding=c.dynesty_bounding,
                normalise=c.normalise,
                detrend=c.detrend,
                detrending_limits=self.detrending_models()[1],
                results_output_folder=self.results_folder,
                final_lightcurve_folder=self.lightcurve_folder,
                plot_folder=self.plot_folder,
                plot=c.plot,
                marker_color=c.marker_color,
                line_color=c.line_color,
                bin_data=c.bin_data,
                binned_color=c.binned_color,
                n_procs=c.nprocs,
                **self.transitfit_options())


class MultiRetrieval(Retrieval):
    '''
    Fit TESS and/or JWST light curves of one planet in a single TransitFit
    run. Every distinct instrument mode is its own TransitFit filter, so the
    orbital parameters (P, t0, a, inc) are shared and Rp/R* is fitted per
    filter.

    ldtk_uncertainty_multiplier inflates the LDTk limb-darkening
    uncertainties (the TransitFit paper uses 10 for JWST/HST, as the
    theoretical profiles are not instrument specific). error_scaling fits an
    extra error per light curve, added in quadrature as a fraction of the
    flux (a jitter term), which matters here because the JWST flux errors
    are estimated rather than provided. It adds one parameter per curve, so
    use a larger nlive. Its prior is log-uniform, and the limits are kept tight
    (TransitFit's default range of 1e-7 to 10 is far too wide).

    With TESS alone (`as_before`) the settings and the output of the earlier TESS-only pipeline hold (ADR 0029, step 5): raw flux,
    the user may be asked to edit the priors, a quick plot of every split curve, the sensitivity numbers, the row of spear.csv, the zip
    under firefly/<fitting mode>/ and the TTV fit.
    '''

    def __init__(self, exoplanet, config):
        '''Also names the per-run filter file. fit_ttv forces the SPEARNET archive (TESS alone).'''
        super().__init__(exoplanet, config)
        self.missions = config.missions
        self.as_before = config.as_before
        self.archive = 'spearnet' if config.fit_ttv == True else config.archive
        self.priors_edited = False      # set when the user is asked to edit them
        self.verdict = None         # what show_verdict said, with its numbers
        self.repaired = None        # for the second fit of a planet whose first failed: what was changed and why (ADR 0057)
        self.filter_csv = f'{self.exo_folder}/filters.csv'
        self.extra_models = {}      # key -> (index, TransitFit model, limits)
        self.filter_exposures = {}  # final filter index -> exposure (days) of the filters to smear
        self.own_exposures = []     # the exposure (days) or None of each final filter, for a mission whose filters differ (ADR 0062)
        self.trend_limits = {}      # index of a detrending model -> its limit, where `level_bound` gives each filter its own (ADR 0062)
        self.limits_by_filter = {}  # the same by the filter's name, for variables.txt

    def transitfit_options(self):
        '''
        Returns the run_retrieval keyword arguments as a dict: whether to fit TTVs, the
        limb darkening uncertainty multiplier, and error scaling with limits
        [1e-7, 1e-2] when it is on (None otherwise). TESS alone gives only the TTV
        setting: the other two do not apply to it (TransitFit's own defaults hold); and, with
        `level_bound`, the bounds of each curve's normalisation constant (ADR 0055, 0062).
        '''
        if self.as_before:
            options = dict(allow_ttv=self.config.fit_ttv)
        else:
            scale = self.config.error_scaling
            options = dict(
                allow_ttv=False,
                ldtk_uncertainty_multiplier=self.config.ldtk_uncertainty_multiplier,
                error_scaling=scale,
                error_scaling_limits=[1e-7, 1e-2] if scale else None)
        if self.config.level_bound is not None:
            options['normalise_limits'] = [1 - self.config.level_bound, 1 + self.config.level_bound]
        return options

    def fit(self, filter_file):
        '''
        Run TransitFit as the base class does. The long cadence curves of Kepler and K2, and curves of the user's own
        that state a long exposure, are modelled as integrated over it (firefly/supersample.py, ADR 0028 and 0062).
        '''
        if not self.filter_exposures:
            return super().fit(filter_file)
        with supersampled(self.filter_exposures) as patched:
            say('The model is averaged over the length of each exposure: ' +
                '; '.join(f'filter {i}, {e * 1440:.1f} min in {n} steps'
                          for i, (e, n) in self.filter_exposures.items()) + '.')
            return super().fit(filter_file)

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

    def run(self):
        '''
        Do the whole fit and return the zip's path under firefly/ without the extension (str).

        Raises
        ------
        ValueError
            If fit_ttv is set for more than TESS alone, which is not supported.
        RuntimeError
            From prepare_curves, if no usable curves are found.
        '''
        if self.config.fit_ttv and not self.as_before:
            raise ValueError('fit_ttv is not supported for JWST / multi-mission fits.')
        os.makedirs(self.exo_folder, exist_ok=True)
        if self.repaired:
            with open(f'{self.exo_folder}/repair.json', 'w') as f:
                json.dump(self.repaired, f, indent=1)
        stage('Priors')
        repack = self.load_priors(self.archive, self.config.fit_eccentricity, transit_only=self.as_before)
        self.stars = self.read_stars()
        self.orbit_check = self.check_orbit()
        self.check_priors(repack)
        stage('Light curves')
        curves, filters, labels, owners = self.prepare_curves()
        self.check_placement(curves)
        self.choose_fitting_mode(curves)
        self.write_fitting_mode()
        curves.write_data_paths(self.data_paths)
        DataFrame(filters, columns=['filter_idx', 'low_wl', 'high_wl']
                  ).to_csv(self.filter_csv, index=False)
        self.adapt_priors(curves, len(filters))
        self.check_transit(curves, labels)
        self.start_from_fit(curves)
        self.filter_exposures = self.smearing_factors(owners, curves)
        if self.as_before:
            self.quick_plots(curves)
        os.makedirs(LDTK_CACHE, exist_ok=True)
        _clean_ldtk_cache(LDTK_CACHE)
        stage('Fitting')
        say(self.fit_plan(curves))
        self.fit(self.filter_csv)
        stage('Results')
        self.check_fold(labels, len(curves))
        self.check_inclination()
        self.check_curve_levels(labels)
        self.check_jumps(labels, owners)
        self.summarise_posterior()
        self.show_results(labels)
        self.verdict = self.show_verdict()
        return self.post_process(labels, owners, len(curves))

    def priors_locked(self):
        '''
        True for TESS-alone TTV fits, which fix P at the SPEARNET value and measure the O-C against the archive
        t0, and for every choice of missions whenever the user was asked to edit the priors (edit_priors=True, or missing
        values), so that their edits are kept (ADR 0052).
        '''
        return bool((self.as_before and self.config.fit_ttv) or self.config.edit_priors or self.priors_edited)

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
                self.cut_curves(curves, pairs, normalised=self.config.level_bound is not None, title='Cutting the light curves into epochs')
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

    def bound_levels(self, curves):
        '''
        With `level_bound`, set the detrending limits, unless the user gave them, to TESS's limit in raw flux as a fraction of the star's flux, and say how the levels
        are held (ADR 0055). `curves` is the CurveSet, each curve divided by its median. Returns nothing.
        '''
        c = self.config
        if c.level_bound is None:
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
        if self.as_before or c.level_bound is None:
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

    def quick_plots(self, curves):
        '''
        Plot every split curve so the transit window can be checked (TESS alone). `curves`
        is the CurveSet; the plots go to <run folder>/quick_plots. Returns
        nothing.
        '''
        folder = f'{self.exo_folder}/quick_plots'
        print(f'\nGenerating quick plots for {len(curves)}',
              'lightcurves.' if len(curves) > 1 else 'lightcurve.')
        os.makedirs(folder, exist_ok=True)
        with progress('Plotting the split curves') as tick:
            for i, path in enumerate(curves.paths):
                split = read_csv(path)
                light_curve = LightCurve(split.Time, split.Flux, split.Flux_err)
                quick_plot(light_curve, fname=f'split_curve_{i}', folder_path=folder)
                plt.close('all')        # quick_plot leaves its figure open: 20 curves would pass matplotlib's warning
                tick(f'{i + 1} of {len(curves.paths)}')
        print('\nSplit curve quick plots to check the transit window are located at:')
        print(f'{os.getcwd()}/{folder}')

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

    def fitting_mode(self):
        '''
        Returns the mode choose_fitting_mode picked, or the run's setting if it
        has not been called.
        '''
        return getattr(self, '_fitting_mode', self.config.fitting_mode)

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

    def detrending_models(self):
        '''
        Returns (models, limits) for TransitFit: the config's list followed by
        the models the missions asked for, each with its own limits entry, in the
        order that curve_info numbered them.
        '''
        models = list(self.config.detrending_list)
        limits = [list(l) for l in self.config.detrending_limits]
        for _, model, lim in sorted(self.extra_models.values(), key=lambda m: m[0]):
            models.append(model)
            limits.append(list(lim))
        return models, limits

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

    def make_plots(self, labels, owners, transits):
        '''
        The filter labels, a density plot per filter and the folded plots of each. TESS alone (`as_before`) makes its single
        density plot, the folded plot and the sensitivity numbers instead, and returns them for `summarise`.
        '''
        if self.as_before:
            return self.make_plots_as_before(transits)
        DataFrame({'filter_idx': range(len(labels)), 'label': labels}
                  ).to_csv(f'{self.exo_folder}/filter_labels.csv', index=False)
        self.density_plots(owners)
        self.combined_plot(labels, owners)
        self.collect_folded_plots(len(labels))

    def make_plots_as_before(self, transits):
        '''
        TESS alone: the folded and density plots copied below firefly/plots, and the sensitivity numbers of the density plot. Returns
        (FitResults, the sensitivity dict).
        '''
        c = self.config
        exoplanet, exo_folder = self.exoplanet, self.exo_folder
        for kind in ['', '/folded', '/density', '/densitynoerr', '/oc']:
            os.makedirs(f'firefly/plots{kind}', exist_ok=True)
        try:
            copy(f'{self.plot_folder}/folded_curves/with_errorbars/filter_0.png',
                 f'firefly/plots/folded/{exoplanet}.png')
        except OSError as e:
            print(f'Unable to copy the folded plot of {exoplanet}: {e}')
        results = FitResults(f'{self.results_folder}/Complete_results.csv', c.fit_ttv)
        try:
            mad, madbin, obs_depth, cadences = density_scatter(
                exoplanet=exoplanet, transits=int(transits), P=results.P,
                cadence=c.cadence)
            copy(f'{exo_folder}/{exoplanet} density.png',
                 f'firefly/plots/density/{exoplanet}.png')
            copy(f'{exo_folder}/{exoplanet} density noerr.png',
                 f'firefly/plots/densitynoerr/{exoplanet}.png')
        except Exception as e:                  # as in density_plots: the row of the summary is still written, without these numbers
            print(f'Unable to make the density plot of {exoplanet}: {type(e).__name__}: {e}')
            mad = madbin = obs_depth = cadences = np.nan
        t_depth = results.rp**2
        sensitivity = {
            'Unbinned Sigma': mad,
            'Binned Sigma': madbin,
            'Transit Depth': t_depth, 'Sensitivity': t_depth/mad,
            'Binned Sensitivity': t_depth/madbin,
            'Observation Depth': obs_depth, 'Observation Sensitivity': obs_depth/mad,
            'Binned Observation Sensitivity': obs_depth/madbin,
            'Total Cadences': cadences}
        return results, sensitivity

    def archive_name(self, now):
        '''
        The zip goes in firefly/, named for the planet and the missions. TESS alone: in firefly/<fitting mode>/
        (firefly/ttv/<mode>/ for a TTV fit), named for the archive and the HLSP.
        '''
        if self.as_before:
            c = self.config
            name = f"{self.exoplanet} {self.archive.upper()} {' '.join(c.hlsp)} {now}"
            return (f'ttv/{c.fitting_mode}' if c.fit_ttv == True else c.fitting_mode), name
        return '', f"{self.exoplanet} {'+'.join(m.upper() for m in self.missions)} {now}"

    def clear_quicksaves(self):
        '''Delete TransitFit's quicksave folders if the run was asked to `clean`; TESS alone also its filter's.'''
        if self.as_before:
            if self.config.clean == True:
                try:
                    rmtree(f'{self.results_folder}/quicksaves')
                    rmtree(f'{self.results_folder}/filter_0_parameters/quicksaves')
                except Exception:
                    pass
            return
        super().clear_quicksaves()

    def summarise(self, made, transits, now):
        '''TESS alone: one row in firefly/data/spear.csv, or the O-C plots and firefly/data/spear_ttv.csv for a TTV fit. None otherwise.'''
        if not self.as_before or made is None:          # None: the plots failed before the results were read
            return
        results, sensitivity = made
        row = {**results.parameters(), 'Transits': int(transits),
               'Date': now, 'Archive': self.archive.upper(), **sensitivity,
               **results.asymmetric}        # last, so older files keep their order
        if self.config.fit_ttv == True:
            self.summarise_ttv(results, row)
            os.makedirs('firefly/ttv', exist_ok=True)
        else:
            append_summary('firefly/data/spear.csv', {'pl_name': self.exoplanet, **row})

    def remove_run_folder(self):
        '''The run folder goes always for TESS alone, as it has always done, and otherwise only when `clean`.'''
        if self.as_before:
            rmtree(self.exo_folder)
        else:
            super().remove_run_folder()

    def summarise_ttv(self, results, row):
        '''
        O-C plots and the TTV summary. `results` is the FitResults, whose P is
        used, and `row` the summary dict that is extended. Failures are written
        to a file, not raised.
        '''
        exoplanet, exo_folder = self.exoplanet, self.exo_folder
        try:
            spearnet = read_csv(f'{DATA_DIR}/spear.csv').set_index('pl_name')
            s = spearnet.loc[[exoplanet]]
            t0ttv = s['pl_tranmid'].iloc[0]
            t0errttv = s['pl_tranmiderr1'].iloc[0]
            file = f'{self.results_folder}/Complete_results.csv'
            _, _, _, faplong, periodlong = oc_fold(
                t0ttv, t0errttv, file=file, P=results.P, exoplanet=exoplanet)
            try:
                chi2_red, nsig, loss, fap, period = oc_fold(
                    t0ttv, t0errttv, file=file, P=results.P,
                    exoplanet=exoplanet, longterm=False)
            except Exception as e:
                # e.g. curves spread over years leave the periodogram no
                # frequencies; record "no result" rather than a value of 0
                print(f'Unable to calculate the short-term O-C: {type(e).__name__}: {e}')
                chi2_red, nsig, loss, fap, period = (float('nan'),) * 5
            copy(f'{exo_folder}/{exoplanet} o-c longterm.jpg',
                 f'firefly/plots/oc/{exoplanet} long.jpg')
            # absent if the short-term O-C failed
            if os.path.exists(f'{exo_folder}/{exoplanet} o-c.jpg'):
                copy(f'{exo_folder}/{exoplanet} o-c.jpg',
                     f'firefly/plots/oc/{exoplanet}.jpg')
            append_summary('firefly/data/spear_ttv.csv', {
                'pl_name': exoplanet, 'red_chi2': chi2_red, 'sigma': nsig,
                'mean_avg_err': loss,
                'fap': fap, 'o-c_period': period,
                'faplong': faplong, 'o-c_periodlong': periodlong, **row})
        except Exception as e:
            print(e, file=open(exo_folder+'/ttv_traceback.txt', 'w'))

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

    def density_plots(self, owners):
        '''
        One density plot per filter. Scatter and cadence differ a lot between
        missions, so they are never pooled. `owners` is the list of Missions,
        one per filter index, used to get each filter's cadence. A failure in
        one filter is printed, not raised. Returns nothing.
        '''
        exoplanet, exo_folder = self.exoplanet, self.exo_folder
        os.makedirs('firefly/plots/density', exist_ok=True)
        os.makedirs('firefly/plots/densitynoerr', exist_ok=True)
        P = self.fitted_period()
        for i, mission in enumerate(owners):
            files = glob.glob(f'{self.lightcurve_folder}/t0_f{i}_e*_detrended.csv')
            epochs = sorted(int(re.search(r'_e(\d+)_detrended', f).group(1))
                            for f in files)
            if not epochs:
                continue
            cadence = mission.density_cadence(files)
            try:
                density_scatter(exoplanet=exoplanet, transits=len(epochs), P=P,
                                cadence=cadence, filter_idx=i, epochs=epochs,
                                suffix=f' filter_{i}')
                copy(f'{exo_folder}/{exoplanet} density filter_{i}.png',
                     f'firefly/plots/density/{exoplanet} filter_{i}.png')
                copy(f'{exo_folder}/{exoplanet} density noerr filter_{i}.png',
                     f'firefly/plots/densitynoerr/{exoplanet} filter_{i}.png')
            except Exception as e:
                print(f'Unable to make the density plot for filter {i}: {e}')

    def combined_plot(self, labels, owners):
        '''
        For two or more filters, all of them in one plot, once coloured by density and once by mission, and how well one orbit fits them together (ADR 0076). `labels` and `owners` are the names and
        the Missions of the filters. It never stops a run. Returns nothing.
        '''
        if len(owners) < 2:
            return
        exoplanet, filters = self.exoplanet, []
        try:
            for i, (label, mission) in enumerate(zip(labels, owners)):
                epochs = sorted(int(re.search(r'_e(\d+)_detrended', f).group(1)) for f in glob.glob(f'{self.lightcurve_folder}/t0_f{i}_e*_detrended.csv'))
                if epochs:
                    filters.append(read_filter(exoplanet, i, epochs, label, mission.name.upper()))
            d = combined_plots(exoplanet, filters, self.fitted_period()) if filters else None
            if d is None:
                return
            for kind in ('combined', 'missions'):
                copy(f'{self.exo_folder}/{exoplanet} density {kind}.png', f'firefly/plots/density/{exoplanet} {kind}.png')
            say(f'All {len(d.filters)} filters together: the residuals scatter by {1e6 * d.madbin:.0f} ppm in {d.bin_minutes} minute bins, {d.ratio:.2f} times that expected. '
                'Weight: ' + ', '.join(f'{m} {percent(s)}' for m, (s, _) in d.missions().items()) + '.')
        except Exception as e:
            print(f'Unable to make the plot of every filter ({type(e).__name__}: {e}). The fit itself is not affected.')

    def collect_folded_plots(self, n_filters):
        '''
        Copy each filter's folded plot to firefly/plots/folded. `n_filters` is
        the number of filters, indexed from 0. Returns nothing.
        '''
        os.makedirs('firefly/plots/folded', exist_ok=True)
        for i in range(n_filters):
            try:
                copy(f'{self.plot_folder}/folded_curves/with_errorbars/filter_{i}.png',
                     f'firefly/plots/folded/{self.exoplanet} filter_{i}.png')
            except Exception:
                print(f'Unable to copy folded plot for filter {i}.')
