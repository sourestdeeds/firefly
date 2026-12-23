# Warnings and notes

This page lists everything that Firefly prints that calls for attention, with where it comes from, what it means and what to do about it. A line starting
`Warning:` is drawn in bold yellow on a terminal and the rest of its paragraph in yellow; lines that begin with one of the stems in the
second table are also yellow. Quoted text below is the beginning of the real message; the numbers in it vary.

```{note}
This list was made by searching the code for what it prints (`Warning:` and the yellow stems). A warning from TransitFit, dynesty or numpy
that is not on it is shown as it is, except the three hidden ones in [the console page](../guide/console.md).
```

## `Warning:` messages

| Message begins | Meaning | What to do |
|---|---|---|
| `Warning: Filter '<name>': N of M curves have a median normalised flux more than 5% from 1 (epochs ...)` | Those curves came out of the first stage at the wrong level: the fit found no transit in them, so the geometry and depth are not to be trusted ([ADR 0034](../adr/0034-wrong-level-curve-check.md)). Followed by the likely cause, the wide prior on each curve's normalisation constant ([ADR 0040](../adr/0040-bound-the-normalisation-constant.md)), and a note that a narrower geometry prior rescued one planet (WASP-127 b) and did not help two others | Read `curve_levels.csv`, check b against 1 + Rp/R\*, and see [checking a fit](../checking-a-fit.md). Repeat the run |
| `Warning: <filter>: no transit stands out at the predicted times (S/N ..., under 7.1)` | Before the fit, the transit was not seen in the curves at the times the ephemeris predicts ([ADR 0054](../adr/0054-is-the-transit-in-the-data.md)). The fit goes on and gives numbers all the same | Check the ephemeris and whether the planet is deep enough for the data; do not use the depth without looking at the folded plot |
| `Warning: <filter>: the transit is X +- Y times as deep as expected, and the prior on Rp/R* reaches only from ... to ...` | The depth in the data is one the fit cannot arrive at with its prior on Rp/R\* | Check the archive's planet and star radius, and light from other stars in the aperture; widen the prior with `edit_priors=True` |
| `Warning: the periods of the data and the archive differ by X d (N sigma).` | The period measured from the curves is more than 3 sigma from the archive's ([ADR 0015](../adr/0015-data-driven-ephemeris.md)). If the data do not measure it better, the next line `Widened the period prior ...` widens the prior so the data's value is not excluded | Check the archive's source; for WASP-39 b the NASA period is several sigma above recent ephemerides |
| `Warning: the period prior lets the furthest curve (N epochs from t0) land up to X minutes from the ephemeris, against a transit duration of Y minutes.` | Curves years apart on a shared period that nothing in the fit pins down can end up at the wrong phase ([ADR 0014](../adr/0014-hst-in-a-joint-fit.md)) | Read the fold-alignment report and the folded plots |
| `Warning: Filter '<name>': its own fit puts t0 ... s (... sigma) ... from the ephemeris the curves were folded with` | After a folded fit, that filter's own fit disagrees with the shared ephemeris by more than 3 sigma and 60 s ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)). Followed by "The curves of those filters were folded out of line. Fitting them all together (fitting_mode='all', ...) avoids the folding step" | Try `fitting_mode='all'` and compare |
| `Warning: Filter '<name>': its folded curve is ... s (... sigma) from the folded model.` | The folded curve of that filter sits off the folded model in time | The same |
| `Warning: The folded batches A and B disagree about '<parameter>': x and y (N sigma).` | The batches of the folded stage gave different geometries, so the joint value is not one fit ([ADR 0016](../adr/0016-folded-batch-consistency.md)). Followed by the suggestion to try one batch (`max_batch_parameters` above the number of parameters) or `fitting_mode='all'` | Do that, and compare |
| `Warning: <file> (epoch N) spans ... to ..., but the nearest predicted transit is at ...` | A curve of your own data does not contain the transit the ephemeris predicts | Check its epoch, its time system and the planet |
| `Warning: several JWST observations are fitted together with one set of orbital parameters.` | Their white-light products differ in quality; a poor one can give a depth that disagrees with the others (for WASP-39 b the PRISM curve's scatter is about 50 times NIRISS's and its Rp/R\* about 10% lower) | Check each filter's Rp/R\* and restrict the modes with `jwst_instruments` |

## Yellow notes

| Message begins | Meaning |
|---|---|
| `Could not check the levels of the fitted curves`, `Could not compare the ephemerides`, `Could not compare the filters with the folded ephemeris`, `Could not compare the filters' own fits ...` | A check failed; **it never stops or changes a run**. The reason is printed |
| `The middle of the posterior could not be read (...)` | TransitFit's samples are missing, or the sampler was stopped too early for their median to mean anything; the run reports TransitFit's highest-likelihood values, as before 0.52.0 ([ADR 0065](../adr/0065-report-the-middle-of-the-posterior.md)) |
| `Could not check that the transit is in the data (...)` | The check before the fit failed; the fit goes on |
| `Could not look for the transit (...)` | The search failed; the archive's ephemeris is used |
| `Unable to copy the folded plot`, `Unable to make the density plot for filter N`, `Unable to make the plots (...)`, `Unable to add the fit to the summary table (...)` | A plot could not be made; the fit's results are unaffected |
| `No data ephemeris (...)` | The curves could not be timed (too few, or HST); the archive's values are used |
| `The data measure the period no better than the archive, which is kept.` | The ephemeris from the data is not tighter than the archive's, so it does not replace it |
| `Widened the t0 prior ...` / `Widened the period prior ...` | A prior was widened to cover the data's value |
| `Missing values detected in the priors for ...` | A prior is missing and the run waits for you to edit the priors file ([priors](../guide/priors.md#missing-values)) |
| `Archives: EU unavailable, continuing without it (...)` | An archive could not be reached; the others are used |
| `The fitted inclination X is N prior widths from the archive value ...: the prior was too narrow for this planet.` | Only with `inclination_prior='scatter'` ([ADR 0026](../adr/0026-inclination-prior.md)) |
| `HST visit <name> has N orbits: Eq. 29 was validated on four-orbit transit visits ...` | A named visit with more than five orbits is fitted anyway; its phase-curve slope has no term in the model |
| `K2 is experimental: this is the Kepler team's PDCSAP product ...` | K2's pointing systematics need more than the PDC correction (Aigrain et al. 2016, arXiv:1603.09167) |

## Lines of `velocities()`

Printed by [`velocities()`](../guide/radial-velocities.md) alone, never by a transit fit:

| Message begins | Meaning |
|---|---|
| `No public radial velocities of <star> were found`, `N velocities of <star> can be used, too few to fit an orbit` | Nothing was fitted, and `None` is returned. If a source could not be asked, the line names it |
| `The archive has no transit time and period for <planet>` | The orbit needs both; nothing was fitted |
| `<source> could not be used (...). Continuing without it.` | The source did not answer, or not with velocities |
| `The fit of the velocities failed: ...` | The process of the fit ended without a result; the reason follows. `None` is returned |
| `Not used: ...`, `Left out ...` | A set or some velocities were left out, with the reason ([the list](../guide/radial-velocities.md#what-is-left-out-and-why)) |
| `Skipping <file> of the NASA Exoplanet Archive: ...` | One file could not be read |
| `No transit geometry from the NASA archive (...), so no gravity.` | The published a/R\* could not be fetched |
| `Unable to make the plot of the velocities (...)` | The result is unaffected |

## Notes that change what is fitted (cyan)

These are not warnings, but each says that Firefly changed something for you:

| Message begins | Meaning |
|---|---|
| `Window: +-X h (0.15 of the orbit) around each transit, not +-Y h` | The window cap ([ADR 0037](../adr/0037-window-cap-for-short-periods.md)) |
| `Levels: each curve divided by its median, its normalisation held within X% of 1, detrending limits +-Y of the flux per day` | `level_bound` is on ([ADR 0055](../adr/0055-bound-each-curves-level.md)) |
| `Levels: the normalisation of each curve is held within X% of 1; detrending limits, of the flux per day: TESS +-Y, JWST ... +-Z` or `... the detrending limits are the ones you gave` | The same in a fit that is not of TESS alone: each filter has its own limits ([ADR 0062](../adr/0062-level-bound-for-every-mission.md)) |
| `The ephemeris is uncertain by X min at the data. The transit is Y min later than predicted ...: t0 moved` or `... the ephemeris is kept` | The transit was looked for because the archive no longer says when it is ([ADR 0060](../adr/0060-find-the-transit-when-the-time-is-not-known.md)) |
| `Ephemeris from NASA: ExoClock's is uncertain by X min today, NASA's by Y min` | ExoClock's ephemeris is too old to say when the transit is, so NASA's is used ([ADR 0058](../adr/0058-when-exoclock-no-longer-knows-the-time.md)) |
| `The fit lost a transit that is present in the data (S/N ...). Fitting once more with level_bound=0.05` | The fit failed for a reason whose remedy is known, and is made once more ([a failed fit is repaired](../reading-results.md#a-failed-fit-is-repaired-once)) |
| `NASA predicts the transit X min from ExoClock at the data (...): ExoClock kept.` | The ephemeris guard compared the two sources ([ADR 0025](../adr/0025-exoclock-ephemeris.md)) |
| `Ephemeris priors: ...`, `Ephemeris from the data (...)`, `Gaussian priors on P and t0 set at the data ephemeris` | The three ephemeris steps ([priors](../guide/priors.md#the-ephemeris)) |
| `Eccentric orbit: the archive's e = ... would make the a/R* of a circle ...` and `a/R* and the inclination are those of the archive's orbit ...` | TESS alone: the archive's eccentricity is significant and matters, so a circle is fitted and its result converted. Check the source of e and w: published w can differ by 180 degrees between codes ([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)) |
| `Eccentricity fixed at 0 because ...` | The orbit was fixed circular, with the reason ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md), [0039](../adr/0039-eccentricity-in-tess-only-fits.md)) |
| `No filter has 3 curves, so fitting_mode='folded' could not measure the period` | Firefly changed to `fitting_mode='all'` ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)) |
| `Curve sampling ...`, `curve_sample ...` | Which curves `curve_sample` kept |
| `Light curves: N generated, all used.` (green) | Every curve cut was passed to the fit |

In a JWST run, each observation whose ready-made white-light flux is unusable has a plain line, `<observation>: NRS1 white-light flux summed from the spectra, MAST's own being unusable: ...`: that curve was made by Firefly
([curves summed from the spectra](../guide/jwst.md#curves-summed-from-the-spectra)). `<observation>: only NRS2 has usable white-light flux; its curve is used ... The other could not be made from the spectra: ...` means that half of a G395H observation is missing, with the reason,
and `Could not retrieve <observation>: ... Its spectra do not help: ...` that neither gave a curve; the run goes on with the others.
