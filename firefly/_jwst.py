#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PROTOTYPE: JWST white-light curve retrieval via MAST.

Not wired into firefly() yet. Produces the same 'Time, Flux, Flux err' csv
layout as the TESS path so the downstream epoch splitting / TransitFit code
can consume it, but the JWST-specific pieces (per-instrument filter files,
detrending, target resolution without TIC IDs) are still to do.

Notes from probing MAST (WASP-39 b, programs 1366 / 2783 / 5634 / 8017):
  * Stage-3 TSO observations ('..._t001_...', calib_level 3) carry a small
    '*_whtlt.ecsv' white-light curve next to the huge '*_x1dints.fits'.
  * whtlt columns: MJD_UTC, BJD_TDB (both MJD-style, i.e. JD - 2400000.5) and
    whitelight_flux (NIRISS/SOSS has one column per spectral order).
  * There are NO flux uncertainties in the file, so they are estimated here.
  * Target names are inconsistent ('WASP-39' vs 'WASP-39b').
"""

import os
import re
import numpy as np
from astropy.table import Table
from astropy.time import Time
from astroquery.mast import Observations as obs
from pandas import DataFrame


def _host_name(exoplanet):
    '''WASP-39 b -> WASP-39 (drop a trailing planet letter).'''
    return re.sub(r'\s*[b-z]$', '', exoplanet.strip())


def jwst_search(exoplanet):
    '''
    List public stage-3 JWST time-series observations for a target.

    Returns a DataFrame with a boolean `public` column; proprietary
    observations (t_obs_release in the future) cannot be downloaded.
    '''
    host = _host_name(exoplanet)
    res = obs.query_criteria(obs_collection='JWST', target_name=f'{host}*',
                             dataproduct_type='timeseries',
                             calib_level=3).to_pandas()
    if res.empty:
        return res
    now = Time.now().mjd
    res['public'] = res['t_obs_release'] <= now
    cols = ['obs_id', 'target_name', 'instrument_name', 'filters',
            't_exptime', 't_obs_release', 'proposal_id', 'public']
    return res[cols].sort_values('obs_id').reset_index(drop=True)


def jwst_whitelight(obs_id, out_dir='firefly/jwst', order=1):
    '''
    Download one observation's white-light curve and write
    {out_dir}/{obs_id}/{obs_id}.csv with columns Time, Flux, Flux err.

    Time is BJD_TDB (JD). Flux is divided by its median. Flux err is ESTIMATED from the point-to-point
    scatter, since MAST does not provide one. `order` selects the NIRISS/SOSS
    spectral order (ignored for single-column files).
    '''
    o = obs.query_criteria(obs_collection='JWST', obs_id=obs_id)
    products = obs.get_product_list(o)
    keep = [f.endswith('_whtlt.ecsv') for f in products['productFilename']]
    if not any(keep):
        raise FileNotFoundError(f'No white-light product for {obs_id}')
    dl = obs.download_products(products[keep], download_dir=out_dir)
    path = dl['Local Path'][0]
    t = Table.read(path)
    fcol = f'whitelight_flux_order_{order}'
    fcol = fcol if fcol in t.colnames else 'whitelight_flux'
    time = np.asarray(t['BJD_TDB'], dtype=float) + 2400000.5
    flux = np.asarray(t[fcol], dtype=float)
    good = np.isfinite(time) & np.isfinite(flux)
    time, flux = time[good], flux[good]
    # Normalise by the median so the flux is ~1 like the TESS curves.
    flux = flux / np.median(flux)
    # sigma ~ MAD of successive differences / sqrt(2) (robust to the transit)
    sigma = 1.4826 * np.median(np.abs(np.diff(flux) -
                                      np.median(np.diff(flux)))) / np.sqrt(2)
    df = DataFrame({'Time': time, 'Flux': flux,
                    'Flux err': np.full_like(flux, sigma)})
    csv = f'{out_dir}/{obs_id}/{obs_id}.csv'
    os.makedirs(os.path.dirname(csv), exist_ok=True)
    df.to_csv(csv, index=False, na_rep='nan')
    return csv


# Approximate bandpasses (nm) per JWST time-series mode, used as boxcar
# filters for TransitFit's limb darkening. (instrument substring,
# filters substring, low, high)
_JWST_BANDPASS = [
    ('NIRISS', 'GR700XD', 600, 2800),
    ('NIRCAM', 'F322W2', 2400, 4000),
    ('NIRCAM', 'F444W', 3880, 4990),
    ('NIRSPEC', 'PRISM', 600, 5300),
    ('NIRSPEC', 'G395H', 2900, 5200),
    ('NIRSPEC', 'G235H', 1700, 3100),
    ('NIRSPEC', 'G140H', 1000, 1800),
    ('MIRI', 'P750L', 5000, 12000),
]


def _bandpass(instrument, filters):
    for inst, filt, lo, hi in _JWST_BANDPASS:
        if inst in str(instrument).upper() and filt in str(filters).upper():
            return lo, hi
    return None


def _retrieval_multi(
        exoplanet, missions=('tess', 'jwst'), jwst_instruments=None,
        archive='nasa', curve_sample=1, clean=False, cache=False, auto=True,
        hlsp=['SPOC'], cadence=120, bitmask='default',
        walks=25, slices=5, cutoff=0.25, window=12, nlive=300,
        detrending_list=[['nth order', 2]], dynesty_sample='rslice',
        fitting_mode='folded', limb_darkening_model='quadratic',
        ld_fit_method='coupled', max_batch_parameters=25, batch_overlap=2,
        dlogz=None, maxiter=None, maxcall=None, dynesty_bounding='multi',
        normalise=True, detrend=True, detrending_limits=[[-1, 1]],
        plot=True, marker_color='dimgray', line_color='black',
        bin_data=True, binned_color='red', nprocs=1, fit_ttv=False):
    '''
    Fit TESS and/or JWST light curves of one planet in a single TransitFit
    run. Every distinct instrument mode is its own TransitFit filter, so the
    orbital parameters (P, t0, a, inc) are shared and Rp/R* is fitted per
    filter. Used by firefly() whenever mission is not just 'tess'.
    Returns the name of the zip archive written to firefly/.
    '''
    # Imported here: _utils / _archive import heavy deps and this keeps
    # _jwst importable on its own.
    import random
    from datetime import datetime
    from math import ceil
    from shutil import copy, make_archive, rmtree
    from natsort import natsorted
    from pandas import concat, read_csv
    from transitfit import run_retrieval, split_lightcurve_file
    from ._archive import priors
    from ._utils import _fits, _TESS_filter

    if fit_ttv:
        raise ValueError('fit_ttv is not supported for JWST / multi-mission fits.')
    missions = [m.lower() for m in missions]
    exo_folder = f'firefly/{exoplanet}'
    os.makedirs(exo_folder, exist_ok=True)
    # priors() returns extra columns for the nasa archive; the first 8 match.
    pri = priors(exoplanet, archive=archive, save=True, user=False, auto=auto)
    host_T, host_z, host_r, host_logg, t0, P, t14, repack = pri[:8]

    curves = []     # (split csv path, filter index)
    filters = []    # rows for the TransitFit filter file
    labels = []     # human readable name per filter index

    def _split(csv):
        out = split_lightcurve_file(csv, t0=t0, P=P, t14=t14,
                                    cutoff=cutoff, window=window)
        out = [s + '.csv' for s in out]
        # Median-normalise every curve to ~1 so TESS (e-/s) and JWST share a
        # scale and one set of detrending limits. Done here because
        # TransitFit 3.4.1's median_normalisation crashes on the sparse
        # (telescope, filter, epoch) array that several filters produce.
        for f in out:
            d = read_csv(f)
            med = d['Flux'].median()
            d['Flux'] = d['Flux'] / med
            d['Flux_err'] = d['Flux_err'] / med
            d.to_csv(f, index=False)
        return out

    if 'tess' in missions:
        _TESS_filter()
        tess_filter = read_csv('firefly/data/TESS_filter_path.csv')
        idx = len(filters)
        filters.append([idx, tess_filter['low_wl'][0], ''])
        labels.append('TESS')
        csvs, _ = _fits(exoplanet, exo_folder=exo_folder, cache=cache,
                        hlsp=hlsp, cadence=cadence, bitmask=bitmask)
        for c in csvs:
            curves += [(s, idx) for s in _split(c)]

    if 'jwst' in missions:
        found = jwst_search(exoplanet)
        if found.empty:
            print(f'No JWST time-series observations found for {exoplanet}.')
        else:
            hidden = found[~found['public']]
            if len(hidden):
                print(f'Skipping {len(hidden)} proprietary JWST observation(s).')
            found = found[found['public']]
            if jwst_instruments:
                wanted = [w.upper() for w in jwst_instruments]
                found = found[found['instrument_name'].str.upper().apply(
                    lambda n: any(w in n for w in wanted))]
            modes = {}
            for _, row in found.iterrows():
                band = _bandpass(row['instrument_name'], row['filters'])
                if band is None:
                    print(f"No bandpass known for {row['instrument_name']} "
                          f"{row['filters']}; skipping {row['obs_id']}.")
                    continue
                key = (row['instrument_name'], row['filters'])
                if key not in modes:
                    modes[key] = len(filters)
                    filters.append([len(filters), band[0], band[1]])
                    labels.append(f'JWST {key[0]} {key[1]}')
                try:
                    csv = jwst_whitelight(row['obs_id'],
                                          out_dir=f'{exo_folder}/jwst')
                except Exception as e:
                    print(f"Could not retrieve {row['obs_id']}: {e}")
                    continue
                curves += [(s, modes[key]) for s in _split(csv)]

    if not curves:
        raise RuntimeError(f'No usable light curves found for {exoplanet} '
                           f'(missions={missions}).')
    print(f'\nA total of {len(curves)} lightcurves across '
          f'{len(filters)} filter(s): {labels}')
    n = ceil(curve_sample * len(curves))
    curves = natsorted(random.sample(curves, k=n), key=lambda c: c[0])
    # TransitFit needs every filter index 0..max to have data
    used = sorted({f for _, f in curves})
    remap = {old: new for new, old in enumerate(used)}
    filters = [[remap[f[0]], f[1], f[2]] for f in filters if f[0] in remap]
    labels = [labels[o] for o in used]

    data_path = f'{exo_folder}/data_paths.csv'
    DataFrame({'Path': [c for c, _ in curves], 'Telescope': 0,
               'Filter': [remap[f] for _, f in curves],
               'Epochs': range(len(curves)), 'Detrending': 0}
              ).to_csv(data_path, index=False)
    filter_csv = f'{exo_folder}/filters.csv'
    DataFrame(filters, columns=['filter_idx', 'low_wl', 'high_wl']
              ).to_csv(filter_csv, index=False)
    # One Rp/R* prior per filter
    priors_csv = f'{exo_folder}/{exoplanet} Priors.csv'
    pr = read_csv(priors_csv)
    # The archive t0 can be years before the data. With few transits P and t0
    # are then degenerate and the model lands at the wrong phase, so move the
    # t0 prior to the transit epoch nearest the data.
    tmean = np.mean([read_csv(c).Time.mean() for c, _ in curves])
    t0_ref = t0 + round((tmean - t0) / P) * P
    pr.loc[pr['Parameter'] == 't0', 'Input_A'] = t0_ref
    # The TESS-style P prior (sigma = P * 1e-3) allows ~0.5 d of phase drift
    # over a multi-year baseline, so a joint fit lands each dataset at a
    # different phase. Constrain P with the archive's own uncertainty, or fix
    # it when there is none (the TransitFit TTV recipe also fixes P).
    from . import _archive
    perr = np.nan
    try:
        nasa = _archive.exo_nasa
        perr = abs(float(nasa.loc[nasa['pl_name'] == exoplanet,
                                  'pl_orbpererr1'].iloc[0]))
    except Exception:
        pass
    if np.isfinite(perr) and perr > 0:
        sigma_P = max(perr, 1e-7)
        pr.loc[pr['Parameter'] == 'P', ['Distribution', 'Input_B']] = \
            ['gaussian', sigma_P]
        print(f'Constrained the P prior to sigma = {sigma_P:.2e} d '
              '(archive uncertainty).')
    else:
        pr.loc[pr['Parameter'] == 'P', ['Distribution', 'Input_B']] = \
            ['fixed', '']
        print('No archive period uncertainty; fixing P at the archive value.')
    print(f'Moved the t0 prior from {t0:.4f} to {t0_ref:.4f} '
          f'({round((tmean - t0) / P)} epochs) to sit on the data.')
    rp_row = pr[pr['Parameter'] == 'rp'].iloc[0]
    pr = pr[pr['Parameter'] != 'rp']
    extra = []
    for i in range(len(filters)):
        r = rp_row.copy(); r['Filter'] = i; extra.append(r)
    pr = concat([pr, DataFrame(extra)], ignore_index=True)
    pr.to_csv(priors_csv, index=False)

    os.makedirs('firefly/data/ldtk', exist_ok=True)
    run_retrieval(
        data_path, priors_csv, filter_csv,
        host_T=host_T, host_logg=host_logg, host_z=host_z, host_r=host_r,
        cadence=cadence / 60, walks=walks, slices=slices, nlive=nlive,
        allow_ttv=False, detrending_list=detrending_list,
        dynesty_sample=dynesty_sample, fitting_mode=fitting_mode,
        limb_darkening_model=limb_darkening_model,
        ld_fit_method=ld_fit_method, ldtk_cache='firefly/data/ldtk',
        max_batch_parameters=max_batch_parameters,
        batch_overlap=batch_overlap, dlogz=dlogz, maxiter=maxiter,
        maxcall=maxcall, dynesty_bounding=dynesty_bounding,
        normalise=normalise, detrend=detrend,
        detrending_limits=detrending_limits,
        results_output_folder=f'{exo_folder}/output_parameters',
        final_lightcurve_folder=f'{exo_folder}/fitted_lightcurves',
        plot_folder=f'{exo_folder}/plots', plot=plot,
        marker_color=marker_color, line_color=line_color,
        bin_data=bin_data, binned_color=binned_color, n_procs=nprocs)

    DataFrame({'filter_idx': range(len(labels)), 'label': labels}
              ).to_csv(f'{exo_folder}/filter_labels.csv', index=False)
    # One density plot per filter. Scatter and cadence differ a lot between
    # missions, so they are never pooled.
    import glob, re
    from ._plot import density_scatter
    os.makedirs('firefly/plots/density', exist_ok=True)
    os.makedirs('firefly/plots/densitynoerr', exist_ok=True)
    try:
        fit_P = read_csv(f'{exo_folder}/output_parameters/Complete_results.csv',
                         index_col='Parameter')['Best']['P']
        fit_P = float(fit_P)
    except Exception:
        fit_P = P
    for i in range(len(labels)):
        files = glob.glob(f'{exo_folder}/fitted_lightcurves/t0_f{i}_e*_detrended.csv')
        epochs = sorted(int(re.search(r'_e(\d+)_detrended', f).group(1))
                        for f in files)
        if not epochs:
            continue
        if labels[i] == 'TESS':
            cad = cadence
        else:   # median exposure time of this filter's data, in seconds
            t = np.concatenate([read_csv(f)['Time'].values for f in files])
            cad = float(np.median(np.diff(np.sort(t)))) * 86400
        try:
            density_scatter(exoplanet=exoplanet, transits=len(epochs), P=fit_P,
                            cadence=cad, filter_idx=i, epochs=epochs,
                            suffix=f' filter_{i}')
            copy(f'{exo_folder}/{exoplanet} density filter_{i}.png',
                 f'firefly/plots/density/{exoplanet} filter_{i}.png')
            copy(f'{exo_folder}/{exoplanet} density noerr filter_{i}.png',
                 f'firefly/plots/densitynoerr/{exoplanet} filter_{i}.png')
        except Exception as e:
            print(f'Unable to make the density plot for filter {i}: {e}')
    os.makedirs('firefly/plots/folded', exist_ok=True)
    for i in range(len(labels)):
        try:
            copy(f'{exo_folder}/plots/folded_curves/with_errorbars/filter_{i}.png',
                 f'firefly/plots/folded/{exoplanet} filter_{i}.png')
        except Exception:
            print(f'Unable to copy folded plot for filter {i}.')
    if clean:
        rmtree(f'{exo_folder}/output_parameters/quicksaves', ignore_errors=True)
    now = datetime.now().strftime('%d-%b-%Y %H:%M:%S')
    archive_name = f"{exoplanet} {'+'.join(m.upper() for m in missions)} {now}"
    make_archive(f'firefly/{archive_name}', format='zip',
                 root_dir=f'{os.getcwd()}/firefly/', base_dir=exoplanet)
    if clean:
        rmtree(exo_folder)
    return archive_name
