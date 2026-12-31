"""
Run one target: choose the pipeline and make sure the output is archived
however the run ends.
"""
import json
import os
from dataclasses import replace
from shutil import rmtree
from traceback import format_exc

from rich import print

from .analysis.repair import remedy
from .analysis.verdict import FAILED
from .console import say, stage
from .missions import MISSIONS, ExternalMission
from .retrieval import Retrieval
from .retrieval.output import timestamp, write_variables, zip_target
from .utils.jsonable import finite

# Where a run writes, as JSON, how it ended: set by a Queue for the process it starts (ADR 0069)
OUTCOME = 'FIREFLY_OUTCOME'


class FireflyRun:

    '''One target from start to finish, including what happens on failure.'''
    def __init__(self, exoplanet, config):
        '''exoplanet is the resolved planet name, config a FitConfig.'''
        self.exoplanet = exoplanet
        self.config = config
        self.exo_folder = f'firefly_runs/{exoplanet}'

    def pipeline(self):
        '''
        Returns the Retrieval for the chosen missions: always the one class (ADR 0029; TESS alone is the one-mission
        case and keeps the earlier TESS-only settings through `Mission.alone_as_before`). Also resolves the config's defaults.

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
        return Retrieval(self.exoplanet, self.config)

    def run(self):
        '''
        Run the pipeline and zip the result.

        A missing or unknown mission raises SystemExit from pipeline(), before
        the try block, so it is raised and nothing is archived. Anything raised
        while fitting (including SystemExit from inside the retrieval) is
        archived to firefly_runs/Exception/ and its traceback printed, not raised.
        A keyboard interrupt is archived to firefly_runs/KeyboardInterrupt/ and
        re-raised. Returns nothing.
        '''
        given = replace(self.config)            # as the user gave it: pipeline() fills in the defaults
        retrieval = self.pipeline()
        self.seed_sampling()
        try:
            archive = retrieval.run()
            repair = remedy(retrieval.verdict, self.config, given, retrieval.priors_edited)
            if repair is None:
                self.report_success(archive)
                self.tell(archive, retrieval.verdict)
            else:
                self.fit_again(archive, retrieval.verdict, given, *repair)
        except KeyboardInterrupt:
            self.archive_failure('KeyboardInterrupt')
            raise
        except BaseException:
            self.record_exception()

    def fit_again(self, archive, verdict, given, changes, why):
        '''
        Fit the planet once more with `changes` ({setting: value}) because its fit failed (ADR 0057), and say which of the two is the result. `archive` is the failed fit's zip below
        firefly_runs/ without the extension, which is kept and named as failed, `verdict` what was said of it, `given` the settings as the user gave them and `why` the sentence that
        announces it. There is never a third fit. An error in the second is archived like any other; the first fit's zip is not touched by it.
        '''
        failed = f'{archive} failed'
        os.replace(f'firefly_runs/{archive}.zip', f'firefly_runs/{failed}.zip')
        stage('Fitting again')
        say(why)
        say(f'The failed fit has been kept: firefly_runs/{failed}.zip')
        self.config = replace(given, **changes)
        again = self.pipeline()
        again.repaired = dict(failed_fit=f'{failed}.zip', reasons=verdict['reasons'], changed=changes, why=why)
        archive = again.run()
        self.report_success(archive)
        if again.verdict and again.verdict['grade'] != FAILED:
            say(f"This is a repaired fit. The first fit failed, and was repeated with {', '.join(f'{k}={v}' for k, v in changes.items())}. Its verdict: {again.verdict['grade']}.")
        else:
            say('The second fit also failed to find a valid solution. Both zip files have been kept.')
        self.tell(archive, again.verdict, repaired=True)

    def tell(self, archive, verdict=None, **more):
        '''
        Write how the run ended to the file that the environment variable FIREFLY_OUTCOME names, for the Queue that started this process (ADR 0069); nothing without it. `archive` is the
        zip below firefly_runs/ without the extension, `verdict` the run's verdict or None, and `more` is added as it is. It never stops a run.
        '''
        path = os.environ.get(OUTCOME)
        if not path:
            return
        try:
            told = dict(planet=self.exoplanet, zip=f'{os.getcwd()}/firefly_runs/{archive}.zip', verdict=verdict['grade'] if verdict else None, reasons=verdict['reasons'] if verdict else [], **more)
            with open(path, 'w', encoding='utf-8') as f:
                json.dump(finite(told), f, indent=2, allow_nan=False)
        except Exception as e:
            print(f'Unable to tell the queue how the fit ended ({type(e).__name__}: {e}).')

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
        the zip's path under firefly_runs/ without the extension (a TESS-only run
        zips into a fitting-mode subfolder).
        '''
        success = f'{os.getcwd()}/firefly_runs/{archive_name}.zip'
        data = 'TESS Sectors.' if self.config.tess_only \
            else f"{'/'.join(m.upper() for m in self.config.missions)} data."
        print(f'\nData location: {success}\n'
              'A new target has been fully retrieved across ' +
              'all available ' + data)

    def archive_failure(self, kind):
        '''Zip what there is into firefly_runs/<kind>/ and remove the folder. Returns the zip below firefly_runs/ without the extension.'''
        os.makedirs(self.exo_folder, exist_ok=True)
        archive = f'{kind}/{self.exoplanet} {timestamp()} {kind}'
        zip_target(f'firefly_runs/{archive}', self.exoplanet)
        rmtree(self.exo_folder)
        return archive

    def record_exception(self):
        '''Call from an except block.'''
        trace_back = format_exc()
        # the run may have failed before, or after removing, its folder
        os.makedirs(self.exo_folder, exist_ok=True)
        with open(self.exo_folder + '/traceback.txt', 'w') as f:
            print(trace_back, file=f)
        write_variables(f'{self.exo_folder}/variables.txt',
                        [('target', self.exoplanet)] + self.config.record())
        archive = self.archive_failure('Exception')
        print(trace_back)
        self.tell(archive, error=trace_back.strip().splitlines()[-1])
