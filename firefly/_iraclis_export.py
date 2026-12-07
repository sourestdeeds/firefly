"""
Run by the interpreter that has Iraclis, not by Firefly (ADR 0012): turn one visit's
extracted light curves into a csv, so that Firefly never unpickles Iraclis output.

    python -I _iraclis_export.py <visit folder> <csv> <json>

Writes Time (BJD_TDB), Flux, Flux_err and ScanDirection (1 or -1) of the white-light curve,
one row per exposure, and the band in angstrom.
"""
import csv
import json
import os
import pickle
import sys

import numpy as np


def main(folder, out_csv, out_json):
    with open(os.path.join(folder, 'results', 'extracted_light_curves.pickle'), 'rb') as f:
        data = pickle.load(f)
    white = data['white']
    time = np.asarray(data['bjd_tdb_array'], float)
    scan = np.asarray(data['spectrum_direction_array']).astype(int)
    flux, error = np.asarray(white['flux'], float), np.asarray(white['error'], float)
    if not (len(time) == len(scan) == len(flux) == len(error)):
        raise ValueError('the extracted arrays differ in length')
    with open(out_csv, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Time', 'Flux', 'Flux_err', 'ScanDirection'])
        for row in zip(time, flux, error, scan):
            writer.writerow([repr(float(row[0])), repr(float(row[1])), repr(float(row[2])),
                             int(row[3])])
    with open(out_json, 'w') as f:
        json.dump(dict(lower=float(white['lower_wavelength']),
                       upper=float(white['upper_wavelength'])), f)


if __name__ == '__main__':
    main(*sys.argv[1:4])
