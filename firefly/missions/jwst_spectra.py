"""
A JWST white-light curve summed from the stage 3 spectra (ADR 0061), for the observations whose ready-made one is unusable.

MAST's `_whtlt` flux is the plain sum over all wavelengths. For NIRSpec detector NRS1 a few channels at the red end, with almost no light, are larger than
the rest of the sum. Here the `_x1dints` spectra are summed without them.

The files are 0.1 to several GB, of which the time, wavelength, flux and error are about a sixth: only those bytes are asked for, they are held in memory,
and nothing of the spectra is written to disk.
"""
import io
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from astropy.io import fits

MAST_FILE = 'https://mast.stsci.edu/api/v0.1/Download/file'

# The rule of ADR 0061: which channels and which samples go into the sum
MIN_FINITE = 0.9            # share of the integrations in which a channel must have a value
MAX_NOISE = 5.              # times the median scatter of the channels
OUTLIER = 10.               # times the channel's own scatter, from the level of the integration
MIN_LIGHT = 0.5             # share of the light an integration must have left
STATED_ERROR = (0.9, 2.)    # scatter over stated error for which the stated errors are used

# Reading over the network
THREADS = 8
GAP = 1 << 16               # unwanted bytes read to save a request: 64 kB, about what comes in while one is answered
CHUNK = 1 << 23             # the most one request asks for
COLUMNS = ('TDB-MID', 'WAVELENGTH', 'FLUX', 'FLUX_ERROR')

Spectra = namedtuple('Spectra', 'time wavelength flux error')                    # (integration), (channel), (integration, channel) twice
WhiteLight = namedtuple('WhiteLight', 'time flux error channels left_out')       # the curve, and how many channels of the band it is made of and without


class RemoteFile(io.RawIOBase):
    '''
    A file on a web server that answers HTTP range requests, as astropy can open it. `fetched` counts the bytes received. Small reads (headers) are
    served from the last block of 64 kB asked for.
    '''

    def __init__(self, url, params=None):
        '''Ask how large the file is, by reading its first block. Raises OSError (requests' errors are) if the server does not answer or ignores the range.'''
        super().__init__()
        self.url, self.params, self.fetched, self.at = url, params, 0, 0
        self.session = requests.Session()
        retry = requests.adapters.Retry(total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))
        self.session.mount('https://', requests.adapters.HTTPAdapter(pool_maxsize=THREADS, max_retries=retry))
        self.size = None
        self.start, self.block = 0, self.get(0, GAP)

    def get(self, start, stop):
        '''The bytes from `start` up to `stop`.'''
        with self.session.get(self.url, params=self.params, headers={'Range': f'bytes={start}-{stop - 1}'}, timeout=(10, 120), stream=True) as answer:
            answer.raise_for_status()
            if answer.status_code != 206:       # stream=True: a server that would send the whole file is noticed before it does
                raise OSError('the server does not send parts of a file')
            if self.size is None:
                self.size = int(answer.headers['Content-Range'].split('/')[1])
            data = answer.content
        if len(data) != min(stop, self.size) - start:
            raise OSError(f'{len(data)} bytes came of the {min(stop, self.size) - start} asked for')
        self.fetched += len(data)
        return data

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.at

    def seek(self, offset, whence=0):
        self.at = offset + {0: 0, 1: self.at, 2: self.size}[whence]
        return self.at

    def read(self, size=-1):
        stop = self.size if size is None or size < 0 else min(self.at + size, self.size)
        if stop <= self.at:
            return b''
        if not (self.start <= self.at and stop <= self.start + len(self.block)):
            self.start, self.block = self.at, self.get(self.at, min(max(stop, self.at + GAP), self.size))
        data = self.block[self.at - self.start:stop - self.start]
        self.at = stop
        return data

    def pieces(self, spans):
        '''The bytes of each (start, stop) in `spans`, which are in order. Neighbours less than GAP apart are asked for together, THREADS requests at a time.'''
        joined = []
        for start, stop in spans:
            if joined and start - joined[-1][1] < GAP and stop - joined[-1][0] <= CHUNK:
                joined[-1][1] = stop
            else:
                joined.append([start, stop])
        out, spans, i = [], list(spans), 0
        with ThreadPoolExecutor(THREADS) as pool:
            for (start, stop), data in zip(joined, pool.map(lambda span: self.get(*span), joined)):
                while i < len(spans) and spans[i][1] <= stop:
                    out.append(data[spans[i][0] - start:spans[i][1] - start])
                    i += 1
        return out


def _table(remote, hdu):
    '''The COLUMNS of an EXTRACT1D table, one row for each integration, reading only their bytes from `remote`.'''
    dtype = hdu.columns.dtype
    if not all(name in (dtype.names or ()) for name in COLUMNS):
        raise ValueError(f'the spectra have a layout that is not known (columns {", ".join((dtype.names or ())[:5])}, ...)')
    where = {name: (dtype.fields[name][1], dtype.fields[name][1] + dtype.fields[name][0].itemsize) for name in COLUMNS}
    first, width, rows = hdu.fileinfo()['datLoc'], hdu.header['NAXIS1'], hdu.header['NAXIS2']
    order = sorted(COLUMNS, key=lambda name: where[name])
    data = remote.pieces([(first + r * width + where[name][0], first + r * width + where[name][1]) for r in range(rows) for name in order])
    return {name: np.frombuffer(b''.join(data[i::len(order)]), dtype=dtype.fields[name][0].base.newbyteorder('>')).reshape(rows, -1).astype(float) for i, name in enumerate(order)}


def read_spectra(remote, order=1, detectors=None):
    '''
    The spectra in a stage 3 `_x1dints` file: {detector: Spectra}, the integrations in the order of time.

    `remote` is the open RemoteFile. A visit is in several EXTRACT1D tables (segments), one series for each detector and spectral order; where a file has more
    than one order (NIRISS/SOSS), `order` is the one read; `detectors` limits what is read to those named. Time is BJD_TDB - 2400000.5, as in the `_whtlt` file.

    Raises ValueError if the file has no such table, or one with other columns or with a wavelength grid that changes during the visit.
    '''
    with fits.open(remote, mode='readonly', memmap=False, lazy_load_hdus=True) as hdus:
        tables = [hdu for hdu in hdus if hdu.name == 'EXTRACT1D']
        orders = {hdu.header.get('SPORDER') for hdu in tables}
        parts = {}
        for hdu in tables:
            detector = hdu.header.get('DETECTOR', '')
            if (len(orders) == 1 or hdu.header.get('SPORDER') == order) and (detectors is None or detector in detectors):
                parts.setdefault(detector, []).append(_table(remote, hdu))
    if not parts:
        raise ValueError('the file has no such spectra')
    out = {}
    for detector, tables in parts.items():
        grids = [row for table in tables for row in table['WAVELENGTH']]
        if any(len(row) != len(grids[0]) or not np.array_equal(row, grids[0], equal_nan=True) for row in grids):
            raise ValueError(f'the wavelengths of {detector} change during the visit')
        time, flux, error = (np.concatenate([table[name] for table in tables]) for name in ('TDB-MID', 'FLUX', 'FLUX_ERROR'))
        in_time = np.argsort(time[:, 0], kind='stable')
        out[detector] = Spectra(time[in_time, 0], grids[0], flux[in_time], error[in_time])
    return out


def noise(values):
    '''The scatter from one integration to the next along the first axis (1.4826 MAD of the differences over the square root of 2): a transit, being smooth, does not enter it.'''
    step = np.diff(values, axis=0)
    return 1.4826 * np.nanmedian(np.abs(step - np.nanmedian(step, axis=0)), axis=0) / np.sqrt(2)


def good_channels(spectra, band):
    '''
    Which channels of `spectra` go into the sum, and which are in `band` (nm) at all: two boolean arrays. A channel is kept if it has a value in MIN_FINITE of
    the integrations, a positive median, and a scatter relative to it of under MAX_NOISE times the median one.
    '''
    inside = (spectra.wavelength * 1000 >= band[0]) & (spectra.wavelength * 1000 <= band[1])
    keep = inside & (np.isfinite(spectra.flux).mean(axis=0) >= MIN_FINITE)
    keep[keep] = np.nanmedian(spectra.flux[:, keep], axis=0) > 0
    if keep.any():
        relative = noise(spectra.flux[:, keep]) / np.nanmedian(spectra.flux[:, keep], axis=0)
        keep[keep] = relative < MAX_NOISE * np.median(relative)
    return keep, inside


def white_light(spectra, band):
    '''
    The white-light curve of `spectra` in `band` (nm) by the rule of ADR 0061, as a WhiteLight: the flux is 1 at the median spectrum, the error the pipeline's own.
    A sample that is missing or an outlier is left out of the sum and of what the sum is divided by, so it makes no dip. An integration with too little left is NaN.
    Raises ValueError if no channel is good.
    '''
    keep, inside = good_channels(spectra, band)
    if not keep.any():
        raise ValueError(f'none of the {inside.sum()} channels between {band[0]} and {band[1]} nm has a usable signal')
    flux, error = spectra.flux[:, keep], spectra.error[:, keep]
    typical = np.nanmedian(flux, axis=0)
    relative = flux / typical
    level = np.nanmedian(np.where(np.isfinite(relative).any(axis=1)[:, None], relative, 0.), axis=1)
    with np.errstate(invalid='ignore'):
        used = np.abs(relative - level[:, None]) <= OUTLIER * noise(flux) / typical        # False where the flux is not finite
    light = np.where(used, typical, 0.).sum(axis=1)
    light[light < MIN_LIGHT * typical.sum()] = np.nan
    return WhiteLight(spectra.time, np.where(used, flux, 0.).sum(axis=1) / light, np.sqrt(np.where(used, error, 0.) ** 2 @ np.ones(keep.sum())) / light,
                      int(keep.sum()), int(inside.sum() - keep.sum()))


def flux_error(flux, stated):
    '''
    (the error of each point, whether it is the stated one). The stated errors are used where the scatter of `flux` is STATED_ERROR times their median; otherwise it
    is the scatter, one number for all, as for a ready-made curve, which has no errors.
    '''
    scatter = noise(flux)
    if np.all(np.isfinite(stated) & (stated > 0)) and STATED_ERROR[0] <= scatter / np.median(stated) <= STATED_ERROR[1]:
        return stated, True
    return np.full_like(flux, scatter), False
