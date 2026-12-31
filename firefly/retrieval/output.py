"""
What a run leaves: the results on the console, the plots, the summary tables, the posterior samples and the zip (ADR 0078).
"""
import glob
import os
import re
from datetime import datetime
from shutil import copy, make_archive, rmtree

import matplotlib.pyplot as plt
import numpy as np
from pandas import DataFrame, read_csv
from rich import print
from ..transitfit.lightcurve import LightCurve
from ..transitfit.plotting import quick_plot

from ..analysis.posterior import drop_batch_plots, read_orbit, read_posterior, save_samples, write_posterior
from ..console import progress, results_block, say, say_parts
from ..plotting import density_scatter, oc_fold
from ..plotting.combined import combined_plots, percent, read_filter
from ..results import append_summary, FitResults
from ..utils.paths import DATA_DIR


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
    Zip the folder firefly_runs/<exoplanet> to <archive_name>.zip, where
    `archive_name` is a path without the extension.
    '''
    make_archive(archive_name, format='zip',
                 root_dir=f'{os.getcwd()}/firefly_runs/',
                 base_dir=exoplanet)


def timestamp():
    '''
    Returns the current date and time as a str in the format used in archive
    names, e.g. '06-Dec-2026 14:30:00'.
    '''
    return datetime.now().strftime('%d-%b-%Y %H:%M:%S')


class Output:
    '''What a Retrieval shows and writes.'''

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

    def write_variables(self):
        '''
        Record every setting of the run in variables.txt in the run folder (the FitConfig as the run resolved it, and
        the archive used), so that the zip says what the run was given.
        '''
        write_variables(f'{self.exo_folder}/variables.txt',
                        [('target', self.exoplanet), ('archive', getattr(self, 'archive', self.config.archive))]
                        + [(n, v) for n, v in self.config.record() if n != 'archive']
                        + ([('detrending_limits_by_filter', self.limits_by_filter)] if getattr(self, 'limits_by_filter', None) else []))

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

    def post_process(self, labels, owners, transits):
        '''
        The end of a finished fit, the same steps for every pipeline (ADR 0029, step 3): plots (`make_plots`), the variables file,
        the archive's name and where it goes (`archive_name`), the quicksaves cleared if `clean`, the summaries (`summarise`), the zip and
        the run folder removed (`remove_run_folder`). `labels` names the filters, `owners` is the Mission of each and `transits` the
        number of curves fitted. An error in the plots or the summaries is printed and the fit is still zipped. Returns the archive's name below firefly_runs/ without the extension (a str).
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
            os.makedirs(f'firefly_runs/{group}', exist_ok=True)
        archive = f'{group}/{name}' if group else name
        zip_target(f'firefly_runs/{archive}', self.exoplanet)
        self.remove_run_folder()
        return archive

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
        TESS alone: the folded and density plots copied below firefly_runs/plots, and the sensitivity numbers of the density plot. Returns
        (FitResults, the sensitivity dict).
        '''
        c = self.config
        exoplanet, exo_folder = self.exoplanet, self.exo_folder
        for kind in ['', '/folded', '/density', '/densitynoerr', '/oc']:
            os.makedirs(f'firefly_runs/plots{kind}', exist_ok=True)
        try:
            copy(f'{self.plot_folder}/folded_curves/with_errorbars/filter_0.png',
                 f'firefly_runs/plots/folded/{exoplanet}.png')
        except OSError as e:
            print(f'Unable to copy the folded plot of {exoplanet}: {e}')
        results = FitResults(f'{self.results_folder}/Complete_results.csv', c.fit_ttv)
        try:
            mad, madbin, obs_depth, cadences = density_scatter(
                exoplanet=exoplanet, transits=int(transits), P=results.P,
                cadence=c.cadence)
            copy(f'{exo_folder}/{exoplanet} density.png',
                 f'firefly_runs/plots/density/{exoplanet}.png')
            copy(f'{exo_folder}/{exoplanet} density noerr.png',
                 f'firefly_runs/plots/densitynoerr/{exoplanet}.png')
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

    def density_plots(self, owners):
        '''
        One density plot per filter. Scatter and cadence differ a lot between
        missions, so they are never pooled. `owners` is the list of Missions,
        one per filter index, used to get each filter's cadence. A failure in
        one filter is printed, not raised. Returns nothing.
        '''
        exoplanet, exo_folder = self.exoplanet, self.exo_folder
        os.makedirs('firefly_runs/plots/density', exist_ok=True)
        os.makedirs('firefly_runs/plots/densitynoerr', exist_ok=True)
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
                     f'firefly_runs/plots/density/{exoplanet} filter_{i}.png')
                copy(f'{exo_folder}/{exoplanet} density noerr filter_{i}.png',
                     f'firefly_runs/plots/densitynoerr/{exoplanet} filter_{i}.png')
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
                copy(f'{self.exo_folder}/{exoplanet} density {kind}.png', f'firefly_runs/plots/density/{exoplanet} {kind}.png')
            say(f'All {len(d.filters)} filters together: the residuals scatter by {1e6 * d.madbin:.0f} ppm in {d.bin_minutes} minute bins, {d.ratio:.2f} times that expected. '
                'Weight: ' + ', '.join(f'{m} {percent(s)}' for m, (s, _) in d.missions().items()) + '.')
        except Exception as e:
            print(f'Unable to make the plot of every filter ({type(e).__name__}: {e}). The fit itself is not affected.')

    def collect_folded_plots(self, n_filters):
        '''
        Copy each filter's folded plot to firefly_runs/plots/folded. `n_filters` is
        the number of filters, indexed from 0. Returns nothing.
        '''
        os.makedirs('firefly_runs/plots/folded', exist_ok=True)
        for i in range(n_filters):
            try:
                copy(f'{self.plot_folder}/folded_curves/with_errorbars/filter_{i}.png',
                     f'firefly_runs/plots/folded/{self.exoplanet} filter_{i}.png')
            except Exception:
                print(f'Unable to copy folded plot for filter {i}.')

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
        '''Delete TransitFit's quicksave folders if the run was asked to `clean`; TESS alone also its filter's.'''
        if self.as_before:
            if self.config.clean == True:
                try:
                    rmtree(f'{self.results_folder}/quicksaves')
                    rmtree(f'{self.results_folder}/filter_0_parameters/quicksaves')
                except Exception:
                    pass
            return
        if self.config.clean:
            rmtree(f'{self.results_folder}/quicksaves', ignore_errors=True)

    def archive_name(self, now):
        '''
        The zip goes in firefly_runs/, named for the planet and the missions. TESS alone: in firefly_runs/<fitting mode>/
        (firefly_runs/ttv/<mode>/ for a TTV fit), named for the archive and the HLSP.
        '''
        if self.as_before:
            c = self.config
            name = f"{self.exoplanet} {self.archive.upper()} {' '.join(c.hlsp)} {now}"
            return (f'ttv/{c.fitting_mode}' if c.fit_ttv == True else c.fitting_mode), name
        return '', f"{self.exoplanet} {'+'.join(m.upper() for m in self.missions)} {now}"

    def summarise(self, made, transits, now):
        '''TESS alone: one row in firefly_runs/data/spear.csv, or the O-C plots and firefly_runs/data/spear_ttv.csv for a TTV fit. None otherwise.'''
        if not self.as_before or made is None:          # None: the plots failed before the results were read
            return
        results, sensitivity = made
        row = {**results.parameters(), 'Transits': int(transits),
               'Date': now, 'Archive': self.archive.upper(), **sensitivity,
               **results.asymmetric}        # last, so older files keep their order
        if self.config.fit_ttv == True:
            self.summarise_ttv(results, row)
            os.makedirs('firefly_runs/ttv', exist_ok=True)
        else:
            append_summary('firefly_runs/data/spear.csv', {'pl_name': self.exoplanet, **row})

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
                 f'firefly_runs/plots/oc/{exoplanet} long.jpg')
            # absent if the short-term O-C failed
            if os.path.exists(f'{exo_folder}/{exoplanet} o-c.jpg'):
                copy(f'{exo_folder}/{exoplanet} o-c.jpg',
                     f'firefly_runs/plots/oc/{exoplanet}.jpg')
            append_summary('firefly_runs/data/spear_ttv.csv', {
                'pl_name': exoplanet, 'red_chi2': chi2_red, 'sigma': nsig,
                'mean_avg_err': loss,
                'fap': fap, 'o-c_period': period,
                'faplong': faplong, 'o-c_periodlong': periodlong, **row})
        except Exception as e:
            print(e, file=open(exo_folder+'/ttv_traceback.txt', 'w'))

    def remove_run_folder(self):
        '''The run folder goes always for TESS alone, as it has always done, and otherwise only when `clean`.'''
        if self.as_before:
            rmtree(self.exo_folder)
        elif self.config.clean:
            rmtree(self.exo_folder)
