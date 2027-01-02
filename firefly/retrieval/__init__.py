"""
One planet's retrieval: priors, light curves, TransitFit, then post-processing.

Retrieval is the one pipeline (ADR 0029): any missions, TESS alone included. Where TESS alone keeps the settings and the
output of the earlier TESS-only pipeline it asks `self.as_before`, which the missions answer (`Mission.alone_as_before`).
run() returns the name of the zip written to firefly_runs/.
"""
import json
import os

from pandas import DataFrame
from rich import print
from ..transitfit import run_retrieval

from ..prior import archive as archives
from ..prior import ephemeris_source
from ..chains import chained
from ..console import plural, say, stage, transitfit_figures, transitfit_output
from ..console.workers import defined_in_main
from ..prior.builder import priors
from ..supersample import supersampled
from ..utils import cache
from ..utils.rng import seeded_random
from .checks import Checks
from .ephemeris import Ephemeris
from .inputs import Inputs
from .output import Output

LDTK_CACHE = 'firefly_runs/data/ldtk'


def ldtk_cache():
    '''The folder of LDTk's files: the shared one (ADR 0094), else LDTK_CACHE in the run folder.'''
    return cache.usable_dir('ldtk', LDTK_CACHE)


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


class Retrieval(Inputs, Ephemeris, Checks, Output):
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
    under firefly_runs/<fitting mode>/ and the TTV fit.
    '''

    def __init__(self, exoplanet, config):
        '''config is a resolved FitConfig. fit_ttv forces the SPEARNET archive (TESS alone).'''
        self.exoplanet = exoplanet
        self.config = config
        self.exo_folder = f'firefly_runs/{exoplanet}'
        self.results_folder = f'{self.exo_folder}/output_parameters'
        self.lightcurve_folder = f'{self.exo_folder}/fitted_lightcurves'
        self.plot_folder = f'{self.exo_folder}/plots'
        self.priors_csv = f'{self.exo_folder}/{exoplanet} Priors.csv'
        self.data_paths = f'{self.exo_folder}/data_paths.csv'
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

    def run(self):
        '''
        Do the whole fit and return the zip's path under firefly_runs/ without the extension (str).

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
        self.check_points(curves, labels, owners)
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
        os.makedirs(ldtk_cache(), exist_ok=True)
        _clean_ldtk_cache(ldtk_cache())
        stage('Fitting')
        say(self.fit_plan(curves))
        self.fit(self.filter_csv)
        stage('Results')
        self.check_fold(labels, len(curves))
        self.check_inclination()
        self.check_curve_levels(labels)
        self.check_jumps(labels, owners)
        self.check_radii(labels)
        self.summarise_posterior()
        self.show_results(labels)
        self.verdict = self.show_verdict()
        return self.post_process(labels, owners, len(curves))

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

    def priors_locked(self):
        '''
        True for TESS-alone TTV fits, which fix P at the SPEARNET value and measure the O-C against the archive
        t0, and for every choice of missions whenever the user was asked to edit the priors (edit_priors=True, or missing
        values), so that their edits are kept (ADR 0052).
        '''
        return bool((self.as_before and self.config.fit_ttv) or self.config.edit_priors or self.priors_edited)

    def fitting_mode(self):
        '''
        Returns the mode choose_fitting_mode picked, or the run's setting if it
        has not been called.
        '''
        return getattr(self, '_fitting_mode', self.config.fitting_mode)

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

    def transitfit_options(self):
        '''
        Returns the run_retrieval keyword arguments as a dict: whether to fit TTVs, the
        limb darkening uncertainty multiplier, and error scaling with limits
        [1e-7, 1e-2] when it is on (None otherwise). TESS alone gives only the TTV
        setting, and the error scaling (ADR 0084) and the limb darkening multiplier (0087) if the user asks for them: TransitFit's own defaults hold for the rest; and, with
        `level_bound`, the bounds of each curve's normalisation constant (ADR 0055, 0062).
        '''
        if self.as_before:
            options = dict(allow_ttv=self.config.fit_ttv)
            if self.config.error_scaling:
                options.update(error_scaling=True, error_scaling_limits=[1e-7, 1e-2])
            if self.config.ldtk_uncertainty_multiplier is not None:
                options.update(ldtk_uncertainty_multiplier=self.config.ldtk_uncertainty_multiplier)
        else:
            scale = self.config.error_scaling
            options = dict(
                allow_ttv=False,
                ldtk_uncertainty_multiplier=self.config.ldtk_uncertainty_multiplier,
                error_scaling=scale,
                error_scaling_limits=[1e-7, 1e-2] if scale else None)
        if self.config.level_bound:
            options['normalise_limits'] = [1 - self.config.level_bound, 1 + self.config.level_bound]
        return options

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
        Run TransitFit (`run_transitfit`). The long cadence curves of Kepler and K2, and curves of the user's own
        that state a long exposure, are modelled as integrated over it (firefly/supersample.py, ADR 0028 and 0062).
        '''
        if not self.filter_exposures:
            return self.run_transitfit(filter_file)
        with supersampled(self.filter_exposures) as patched:
            say('The model is averaged over the length of each exposure: ' +
                '; '.join(f'filter {i}, {e * 1440:.1f} min in {n} steps'
                          for i, (e, n) in self.filter_exposures.items()) + '.')
            return self.run_transitfit(filter_file)

    def run_transitfit(self, filter_file):
        '''
        Run TransitFit on the written data, priors and filter files.

        `filter_file` is the path of the filter csv (the TESS transmission file
        or the per-run filters.csv). The other arguments come from the run
        settings. TransitFit writes its output under the run folder; nothing is
        returned.
        '''
        c = self.config
        keep_main = defined_in_main(self.detrending_models()[0])
        with seeded_random(c.seed), chained(c.sampler == 'chains'), transitfit_figures(), transitfit_output(os.path.join(self.exo_folder, 'transitfit_priors.txt'), keep_main):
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
                ldtk_cache=ldtk_cache(),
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
