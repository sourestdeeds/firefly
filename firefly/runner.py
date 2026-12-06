"""
Run one target: choose the pipeline and make sure the output is archived
however the run ends.
"""
import os
from shutil import rmtree
from traceback import format_exc

from rich import print

from .missions import MISSIONS
from .retrieval import (MultiRetrieval, TessRetrieval, timestamp,
                        write_variables, zip_target)

# Settings recorded when a run fails
FAILURE_VARIABLES = [
    'curve_sample', 'clean', 'cache', 'auto', 'hlsp', 'cadence', 'walks',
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
        The Retrieval for the chosen missions.

        Raises
        ------
        SystemExit
            If no mission is requested or one is not in MISSIONS.
        '''
        missions = self.config.missions
        bad = [m for m in missions if m not in MISSIONS]
        if bad or not missions:
            known = ' and/or '.join(f"'{m}'" for m in MISSIONS)
            raise SystemExit(f"Unknown mission {bad or missions}; use {known}.")
        self.config.resolve()
        kind = TessRetrieval if self.config.tess_only else MultiRetrieval
        return kind(self.exoplanet, self.config)

    def run(self):
        '''
        Run the pipeline. An error is archived and printed, not raised; a
        keyboard interrupt is archived and raised.
        '''
        retrieval = self.pipeline()
        try:
            self.report_success(retrieval.run())
        except KeyboardInterrupt:
            self.archive_failure('KeyboardInterrupt')
            raise
        except BaseException:
            self.record_exception()

    def report_success(self, archive_name):
        '''Tell the user where the zip is.'''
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
