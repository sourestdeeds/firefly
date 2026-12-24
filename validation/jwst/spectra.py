"""
The acceptance test of ADR 0061: white-light curves summed from the JWST spectra against MAST's own. Nothing is fitted.

    python -I spectra.py <work folder> <audit folder> [<audit folder> ...] [--only good|g395m]

The audit folders are the work folders of audit.py (audit_*.csv, and firefly/data with the archive tables in the first). Writes good.csv (the ready-made
curves that are good, ours beside them), g395m.csv (every G395M observation; a second call goes on where the first stopped) and the curves to the work folder.
"""
import glob
import os
import resource
import shutil
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..'))
import audit  # noqa: E402
from firefly.prior import archive  # noqa: E402
from firefly.missions import jwst, jwst_spectra  # noqa: E402
from firefly.missions.targets import host_name  # noqa: E402

# (name, text in the filters, how many planets, whether it decides)
MODES = [('NIRISS', 'GR700XD', 3, True), ('NIRCam', 'GRISMR', 2, True), ('G395H NRS2', 'G395H', 2, True), ('G235H', 'G235H', 1, False), ('G140H', 'G140H', 1, False), ('PRISM', 'PRISM', 1, False)]


def chosen(rows):
    '''The good curves by the rule of the ADR: (mode, decides, row).'''
    good = rows[(rows.state == 'read') & (rows.holds == 'transit') & (rows.snr >= 100) & rows.depth.between(0.9, 1.1) & (rows.hours < 10)].sort_values('obs_id').drop_duplicates('obs_id')
    for mode, text, number, decides in MODES:
        for row in good[good['filters'].str.contains(text)].drop_duplicates('planet').head(number).itertuples():
            yield mode, decides, row


def measured(csv, planet):
    '''(what it holds, depth, S/N, scatter) with the scatter as the error of every point, so that two curves are weighted alike.'''
    d = pd.read_csv(csv)
    d['Flux err'] = scatter = jwst_spectra.noise(d['Flux'].to_numpy())
    d.to_csv('measured.csv', index=False)
    holds, snr, depth = audit.transit_in('measured.csv', planet)
    return holds, depth, snr, scatter


def read(o, order=1):
    '''The spectra of an observation and what reading them took.'''
    start = time.time()
    remote = jwst_spectra.RemoteFile(jwst_spectra.MAST_FILE, {'uri': f'mast:JWST/product/{o.obs_id}_x1dints.fits'})
    spectra = jwst_spectra.read_spectra(remote, order)
    return spectra, dict(file_MB=remote.size / 1e6, read_MB=remote.fetched / 1e6, seconds=time.time() - start)


def built(spectra, bands):
    '''The curve (time, flux, stated error) summed over the detectors in `bands` {detector: band}, and the channels used and left out.'''
    made = [jwst_spectra.white_light(spectra[d], band) for d, band in bands.items()]
    weight = [np.nanmedian(np.nansum(spectra[d].flux, axis=1)) if len(made) > 1 else 1. for d in bands]
    if len(made) > 1:           # two detectors: weighted by their light, as a sum is
        weight = [np.nanmedian(spectra[d].flux[:, jwst_spectra.good_channels(spectra[d], band)[0]], axis=0).sum() for d, band in bands.items()]
    total = sum(weight)
    flux = sum(w * m.flux for w, m in zip(weight, made)) / total
    error = np.sqrt(sum((w * m.error) ** 2 for w, m in zip(weight, made))) / total
    ok = np.isfinite(flux)
    middle = np.median(flux[ok])
    return pd.DataFrame({'Time': made[0].time[ok] + 2400000.5, 'Flux': flux[ok] / middle, 'Flux err': error[ok] / middle}), sum(m.channels for m in made), sum(m.left_out for m in made)


def score_good(rows, folders):
    out = []
    for mode, decides, o in chosen(rows):
        mast = next(f for folder in folders for f in glob.glob(os.path.join(folder, 'curves', o.obs_id, o.obs_id + '.csv')))
        spectra, cost = read(o)
        whole = jwst._bandpass(o.instrument, o.filters)
        if mode == 'G395H NRS2':
            parts = {mode: {'NRS2': jwst._detector_band('G395H', ['NRS2'])}, 'G395H NRS1': {'NRS1': jwst._detector_band('G395H', ['NRS1'])}}
        else:
            parts = {mode: dict.fromkeys(spectra, whole)}
        _, depth0, snr0, scatter0 = measured(mast, o.planet)
        for name, bands in parts.items():
            curve, used, left = built(spectra, bands)
            csv = f'curves/{o.obs_id}_{name.replace(" ", "_")}.csv'
            curve.to_csv(csv, index=False)
            _, depth, snr, scatter = measured(csv, o.planet)
            out.append(dict(mode=name, decides=decides and name == mode, obs_id=o.obs_id, planet=o.planet, channels=used, left_out=left, depth_mast=depth0, depth=depth, ratio=depth / depth0, snr_mast=snr0, snr=snr,
                            scatter_mast=scatter0, scatter=scatter, noisier=scatter / scatter0, over_stated=scatter / curve['Flux err'].median(), points=len(curve), **cost, peak_MB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
            print({k: round(v, 5) if isinstance(v, float) else v for k, v in out[-1].items()}, flush=True)
        pd.DataFrame(out).to_csv('good.csv', index=False)


def score_g395m(rows):
    out = pd.read_csv('g395m.csv').to_dict('records') if os.path.exists('g395m.csv') else []
    done = {row['obs_id'] for row in out}
    for o in rows[rows['filters'].astype(str).str.contains('G395M') & rows.state.str.startswith('not read')].drop_duplicates('obs_id').sort_values('obs_id').itertuples():
        if o.obs_id in done:
            continue
        row = dict(obs_id=o.obs_id, host=o.host)
        start = time.time()
        try:
            curve, = jwst.jwst_curves(o.obs_id, o.instrument, o.filters, out_dir='package')
        except Exception as e:
            out.append({**row, 'state': f'{type(e).__name__}: {e}'})
            print(out[-1], flush=True)
            continue
        row.update(state='read', seconds=time.time() - start, note=curve.note, over_stated=jwst_spectra.noise(pd.read_csv(curve.csv)['Flux'].to_numpy()) / pd.read_csv(curve.csv)['Flux err'].median())
        nasa = archive.catalog.nasa.drop_duplicates('pl_name')
        for planet in [p for p in nasa.pl_name if host_name(p) == o.host]:
            holds, depth, snr, scatter = measured(curve.csv, planet)
            out.append({**row, 'planet': planet, 'holds': holds, 'depth': depth, 'snr': snr, 'scatter': scatter})
            print({k: round(v, 5) if isinstance(v, float) else v for k, v in out[-1].items()}, flush=True)
        pd.DataFrame(out).to_csv('g395m.csv', index=False)
    pd.DataFrame(out).to_csv('g395m.csv', index=False)


if __name__ == '__main__':
    only = sys.argv[sys.argv.index('--only') + 1] if '--only' in sys.argv else None
    work, *folders = (os.path.abspath(os.path.expanduser(p)) for p in sys.argv[1:] if p not in ('--only', only))
    os.makedirs(os.path.join(work, 'firefly', 'data'), exist_ok=True)
    os.makedirs(os.path.join(work, 'curves'), exist_ok=True)
    os.chdir(work)
    for f in glob.glob(os.path.join(folders[0], 'firefly', 'data', '*')):
        if os.path.isfile(f) and not os.path.exists(os.path.join('firefly', 'data', os.path.basename(f))):
            shutil.copy(f, os.path.join('firefly', 'data'))
    archive.catalog.load()
    rows = pd.concat([pd.read_csv(f) for folder in folders for f in sorted(glob.glob(os.path.join(folder, 'audit_*.csv')))])
    if only in (None, 'good'):
        score_good(rows, folders)
    if only in (None, 'g395m'):
        score_g395m(rows)
