# Troubleshooting

## A run that appears to stall

**Worker processes at 0% CPU right after "TransitFit is spawning" (with `nprocs` above 1).** Forked TransitFit workers once sat at 0% CPU for
20 to 35 minutes when BLAS threads were left on. Since 0.35 Firefly sets the BLAS thread variables to 1 for its workers itself, so nothing
needs to be set. The hang has not been reproduced since, and its cause (BLAS threads plus fork) was assumed, not isolated; if it recurs,
the worker logs in `firefly/<planet>/worker_logs/` are the place to look.

**The whole pipeline runs again in each worker (a second "lightcurves were generated"), or a worker exits with code 1.** This happened on macOS and
Windows when the script that called `firefly()` had no `if __name__ == '__main__':` guard. Since 0.35 Firefly does not let its workers import the
script, so it should not happen. It can still happen if the script defines its own detrending model, which a worker must import to find: put the
call under the guard.

**A worker was killed (out of memory, a signal).** Since 0.34.1 this raises `WorkerDied` naming the signal and the `worker_logs/` folder, instead
of waiting for ever. Use fewer processes or a smaller `curve_sample`.

**A very long first stage.** A planet with 126 curves took 1 h 41 min for the batches on 8 processes. A smaller `curve_sample`, such as 0.1, shortens it.

## No result, or a wrong result

**The exit code was 0 but there is no result.** `firefly()` catches exceptions. Look in `firefly/Exception/` for the archived run and the
`Traceback` in the printed output.

**`The curve sample must be in the range 0 < curve_sample <= 1.`** `curve_sample` is a fraction. The same stop happens for an unknown mission
or `'external'` without `external_curves`.

**The wrong planet.** The name is matched to the closest NASA name and the first line shows the match and the close alternatives. The exact
name, for example `'WASP-43 b'`, avoids any ambiguity.

**The fit has b above 1 + Rp/R\*, or curves at the wrong level.** See [checking a fit](checking-a-fit.md): this is the no-transit failure. For TESS alone the run
fits once more by itself when the transit is in the data; if it did not (`repair=False`, edited priors, limits of your own), fit again with `level_bound=0.05`. A fit with other missions or your own curves is not
repeated by itself; the same option can be tried there.

**`Warning: TESS: no transit stands out at the predicted times`.** The planet is too shallow for these curves, or the ephemeris is wrong. The fit goes on and gives numbers all the same.

**The fit changes between runs.** Nested sampling is not seeded by `seed` (which only fixes the choice of curves). Since 0.52.0 the reported
values are medians of the posterior, which move by a small part of their error. Before, they were its highest-likelihood sample, which for a shallow planet can be anywhere along a long flat posterior ([ADR 0063](adr/0063-does-another-solution-fit.md)): read the asymmetric errors of such a run.

**`No data ephemeris (...)`.** The curves could not be timed (HST curves never are, and at least 3 distinct epochs are needed). The archive's values are used.
This is a note, not an error.

## Data and downloads

**An archive was not reachable** (`Archives: EU unavailable, continuing without it (TimeoutError)`): the run continues with the others. exoplanet.eu streams
slowly (about 7 KB/s), so the first refresh without a cached copy waits for it.

**MAST returned an HTTP error.** MAST has had outages; the query is retried five times, and a longer outage fails with the real error in `firefly/Exception/`.
Run again later.

**JWST: an observation is skipped.** Observations still within their proprietary period, or of a mode with no known bandpass, are skipped. When the
white-light flux fails a sanity check (NIRSpec's NRS1, nearly always) the curve is [summed from the spectra](guide/jwst.md#curves-summed-from-the-spectra); if they cannot be read either, that curve is left out and the run says why. Running again helps if the network was the reason. The printed table lists what was used.

**Hubble: a visit was left out.** The run lists each with its reason (`no whole transit after the first orbit`, `fewer than two orbits`). Name the visits you want
with `hst_visits`.

**A folder called `firefly` shadows the package.** Do not run from the repository root, or from a folder that holds a directory named `firefly`.

## The console

- **Colours or the firefly look wrong on a light terminal.** Set `FIREFLY_THEME=light` (or `dark`). With neither, the `COLORFGBG` hint is used, else dark.
- **No colour, plain lines.** `NO_COLOR=1` or `FIREFLY_PLAIN=1` turns the colour and the status line off; a log file or pipe is always plain text.
- Three harmless third-party warnings are hidden (see [the console](guide/console.md)); every other warning is shown.

See [the warnings reference](reference/warnings.md) for every message Firefly prints as a warning.
