"""
Run one target: choose the pipeline and make sure the output is archived
however the run ends.
"""
import os
from shutil import rmtree
from traceback import format_exc

from rich import print

from .missions import MISSIONS, ExternalMission
from .retrieval import (MultiRetrieval, TessRetrieval, timestamp,
                        write_variables, zip_target)

# Settings recorded when a run fails
FAILURE_VARIABLES = [
    'curve_sample', 'seed', 'clean', 'cache', 'auto', 'hlsp', 'cadence', 'walks',
    'slices', 'cutoff', 'window', 'nlive', 'fit_ttv', 'detrending_list',
    'dynesty_sample', 'fitting_mode', 'limb_darkening_model', 'ld_fit_method',
    'max_batch_parameters', 'batch_overlap', 'dlogz', 'maxiter', 'maxcall',
    'dynesty_bounding', 'normalise', 'detrend']


class FireflyRun:

    '''One target from start to finish, including what happens on failure.'''
    def __init__(self, exoplanet, config):
        '''exoplanet is the resolved planet name, config a FitConfig.'''
        self.exoplanet = exoplanet
        self.config = config
        self.exo_folder = f'firefly/{exoplanet}'

    def pipeline(self):
        '''
        Returns the Retrieval for the chosen missions: a TessRetrieval for TESS
        alone, otherwise a MultiRetrieval. Also resolves the config's defaults.

        Raises
        ------
        SystemExit
            If no mission is requested or one is not in MISSIONS, or 'external'
            is not matched by `external_curves` (given without it, or the other
            way round).
        ValueError
            If an entry of `external_curves` is not valid (see ExternalMission).
        '''
        missions = self.config.missions
        bad = [m for m in missions if m not in MISSIONS]
        if bad or not missions:
            known = ' and/or '.join(f"'{m}'" for m in MISSIONS)
            raise SystemExit(f"Unknown mission {bad or missions}; use {known}.")
        wants = 'external' in missions
        has = bool(self.config.external_curves)
        if wants != has:
            raise SystemExit(
                "external_curves were given but mission does not include 'external'; "
                "use for example mission=['tess', 'external']." if has else
                "mission includes 'external' but no external_curves were given.")
        if wants:
            # check the entries now, so that a mistake is raised before any download
            ExternalMission('', '', self.config.external_curves)
        self.config.resolve()
        kind = TessRetrieval if self.config.tess_only else MultiRetrieval
        return kind(self.exoplanet, self.config)

    def run(self):
        '''
        Run the pipeline and zip the result.

        A missing or unknown mission raises SystemExit from pipeline(), before
        the try block, so it is raised and nothing is archived. Anything raised
        while fitting (including SystemExit from inside the retrieval) is
        archived to firefly/Exception/ and its traceback printed, not raised.
        A keyboard interrupt is archived to firefly/KeyboardInterrupt/ and
        re-raised. Returns nothing.
        '''
        retrieval = self.pipeline()
        self.seed_sampling()
        try:
            self.report_success(retrieval.run())
        except KeyboardInterrupt:
            self.archive_failure('KeyboardInterrupt')
            raise
        except BaseException:
            self.record_exception()

    def seed_sampling(self):
        '''
        Say that the choice of curves is seeded, if the run has a `seed`. The
        seeding itself is done where the random draws are made (CurveSet, and
        Retrieval.fit for TransitFit's batch trimming), so no process-wide state
        is changed here. Returns nothing.
        '''
        if self.config.seed is not None:
            print(f'Curve sampling seeded with {self.config.seed}.')

    def report_success(self, archive_name):
        '''
        Print where the zip is. `archive_name` is what the retrieval returned:
        the zip's path under firefly/ without the extension (a TESS-only run
        zips into a fitting-mode subfolder).
        '''
        success = f'{os.getcwd()}/firefly/{archive_name}.zip'
        data = 'TESS Sectors.' if self.config.tess_only \
            else f"{'/'.join(m.upper() for m in self.config.missions)} data."
        print(f'\nData location: {success}\n'
              'A new target has been fully retrieved across ' +
              'all available ' + data)

    def archive_failure(self, kind):
        '''Zip what there is into firefly/<kind>/ and remove the folder.'''
        os.makedirs(self.exo_folder, exist_ok=True)
        zip_target(f'firefly/{kind}/{self.exoplanet} {timestamp()} {kind}',
                   self.exoplanet)
        rmtree(self.exo_folder)

    def record_exception(self):
        '''Call from an except block.'''
        trace_back = format_exc()
        # the run may have failed before, or after removing, its folder
        os.makedirs(self.exo_folder, exist_ok=True)
        print(trace_back, file=open(self.exo_folder+'/traceback.txt', 'w'))
        write_variables(f'{self.exo_folder}/variables.txt', [
            ('target', self.exoplanet), ('archive', self.config.archive),
            *[(name, getattr(self.config, name)) for name in FAILURE_VARIABLES]])
        self.archive_failure('Exception')
        print(trace_back)
