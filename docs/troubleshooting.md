# Troubleshooting

This page lists the problems which are most likely to occur, along with their causes and how to resolve them. If a fit has
finished but the result looks wrong, begin with [checking a fit](checking-a-fit.md).

## The fit is slow or appears to have stopped

### The first stage takes a long time

This is normal for planets with a large number of transits. For WASP-4 b, with 126 lightcurves, the first stage took 1 hour
and 41 minutes using 8 processes. To reduce this, fit a random fraction of the lightcurves, for example with
`curve_sample=0.1`.

### `WorkerDied`

One of the processes was ended by the system, most often because it ran out of memory. The message includes the signal
received, and the location of the logs. To use less memory, reduce `nprocs` or `curve_sample`.

### The processes use no CPU

In early versions, the processes were seen to do nothing for 20 to 35 minutes after the message `TransitFit is spawning`. The
likely cause was a conflict with the threads used by the numerical libraries, which Firefly has limited since version 0.35.
It has not been seen since. Should it occur again, look in `firefly_runs/<planet>/worker_logs/`.

### The whole script runs again in each process

This can occur if the script defines its own detrending function, as each process must then import the script to find it. To
prevent this, place the call to `firefly()` within `if __name__ == '__main__':`.

## There is no result, or the result is wrong

### The script finished but there is no result

Errors are saved rather than raised. Search the output for `Traceback`, and look for the saved files in
`firefly_runs/Exception/`.

### `The curve sample must be in the range 0 < curve_sample <= 1.`

`curve_sample` is the fraction of lightcurves to fit, rather than the number. The script will also stop if the mission is not
recognised, or if `'external'` is used without providing `external_curves`.

### The wrong planet was fitted

The name is matched to the closest name in the NASA archive. The first line of the output shows which planet was chosen, along
with the closest alternatives. To avoid any ambiguity, use the exact name, for example `'WASP-43 b'`.

### The impact parameter is above 1 + Rp/R\*, or the levels are wrong

The fit did not find the transit. If it includes any mission other than TESS, or uses `fit_ttv`, repeat it with
`level_bound=0.05`. For fits which include TESS this is already the default, and so the cause is likely to be different. The cause is explained in
[checking a fit](checking-a-fit.md#a-fit-without-a-transit).

### `Warning: TESS: no transit can be seen at the predicted times`

Either the transit is too shallow to be seen in the data, or the predicted times are wrong. The fit continues and will still
produce values, but these should not be relied upon.

### The result changes between runs

The sampler is random, and is not affected by `seed`, which only controls the choice of lightcurves. Small differences are
therefore expected. Larger differences were common for small planets before version 0.52.0, as explained in
[checking a fit](checking-a-fit.md#results-which-change-between-runs).

### `No data ephemeris (...)`

The period could not be measured from the lightcurves, so the archive values are used. This is not an error. At least 3
different epochs are required, and HST data is never used for this purpose.

## Downloading data

### An archive is unavailable

If an archive cannot be reached, Firefly continues with the others and prints, for example,
`Archives: EU unavailable, continuing without it (TimeoutError)`. The first download from exoplanet.eu can take some time, as
the server is slow (about 7 KB/s).

### MAST returned an HTTP error

MAST is occasionally unavailable. The request is repeated five times before the fit is stopped, in which case it is best to
try again later.

### A JWST observation was skipped

This occurs when the observation is not yet public, or was taken in a mode which Firefly does not support. For the NIRSpec
detector NRS1, the lightcurve provided by MAST is rarely usable, so Firefly creates one
[from the spectra](guide/jwst.md#curves-summed-from-the-spectra) instead. If the spectra cannot be read, that lightcurve is
left out and the reason is printed. If the cause was the network, running the fit again may help. The table in the output
shows which observations were used.

### A Hubble visit was left out

The reason is given in the output, for example `no whole transit after the first orbit` or `fewer than two orbits`. To choose
the visits yourself, use `hst_visits`.

### The wrong `firefly` is imported

If the current directory contains a folder named `firefly`, such as the root of the repository, Python will import it in place
of the installed package. Run the script from a different directory.

## The console

- If the colours are difficult to read on a light background, set the environment variable `FIREFLY_THEME=light`.
- To turn off the colours and the status line, set `NO_COLOR=1` or `FIREFLY_PLAIN=1`. This is done automatically when the
  output is saved to a file.
- Three warnings from other packages are hidden, as they are harmless. These are listed in [the console](guide/console.md).

Every warning printed by Firefly is described in [the warnings](reference/warnings.md).
