# Changelog

The changes which affect the user are listed here, with the most recent first. The reasons behind each can be found in the
[design decisions](https://sourestdeeds.github.io/firefly/design-decisions.html).

Until version 1.0, a new feature or a change to existing behaviour increases the middle number, and a correction the last. A change
which may require a script to be edited is marked **Breaking**.

## Unreleased

Nothing yet.

## 0.80.0 (2 January 2027)

- Fits with TESS alone now allow the limb darkening to move further from the stellar models, with `ldtk_uncertainty_multiplier=10` by default as for JWST and HST. Across 14 well studied planets, the radius, distance and inclination came closer to the
  published values, above all the radius. Errors are a little larger. Set `ldtk_uncertainty_multiplier=1` for the earlier behaviour.

## 0.79.0 (1 January 2027)

- The status line looks as it did before 0.78.0 by default. The colours which go from white through yellow and orange to red are now chosen with `FIREFLY_COLOURS=warm`, and the words still flash bold with them. The stars of the banner keep
  the new colours.

## 0.78.0 (1 January 2027)

- The colours of the status line now go slowly round from white through yellow and orange to red, moving from left to right, in place of pulsing bold and dim with the firefly. The stars of the banner go through the same colours.

## 0.77.1 (1 January 2027)

- The shared downloads of 0.77.0 are kept in `.firefly` in the home folder, the same on every system.

## 0.77.0 (1 January 2027)

- The exoplanet archives and the limb darkening files are now shared between the folders which fits are run from, so that a fit in a new folder does not download them again. `FIREFLY_CACHE` names another folder, or turns this off with `off`. Limb darkening files which are already in a run folder are no longer used.

## 0.76.0 (1 January 2027)

- Fits are faster and use much less memory. In two planets timed with 8 processes, HD 3167 b took 14% less time and KELT-11 b 18% less, with about a third of the memory, and the results agree. The changes are those proposed to
  TransitFit in SPEARNET's pull requests 11, 12 and 13: less work in each likelihood, the data given to each process once, and batches and filters sampled side by side.
- `psutil` is now installed with Firefly, as it is used to limit the number of processes to the memory which is free.

## 0.75.2 (1 January 2027)

- TransitFit's `full_output.csv` gave an error for the semi-major axis in AU which was about the size of the value itself. It is now correct, and the medians in that table take account of the weights of the samples. The values
  which Firefly reports were not affected.

## 0.75.1 (1 January 2027)

- Fits are somewhat faster, as a check made in each likelihood of TransitFit now takes less time. The results are the same.

## 0.75.0 (31 December 2026)

- **Breaking:** the folder which a run writes to is named `firefly_runs/` in place of `firefly/`, so that it is not confused with the package. The old folder is no longer
  read. To keep the downloaded data and reductions, rename it with `mv firefly firefly_runs` in the directory from which fits are run (not in a clone of the repository,
  where `firefly/` is the code). Scripts which read results from `firefly/` will need the new name.

## 0.74.0 (30 December 2026)

- The uncertainty on the limb darkening can be increased for fits which use only TESS, with `ldtk_uncertainty_multiplier`. It was previously ignored for these
  fits. The default is unchanged.

## 0.73.0 (27 December 2026)

- The level of each lightcurve is now kept within 5% of its median by default for fits of TESS with another mission, as it already was for TESS alone. This
  prevents a flat line from being fitted instead of the transit. In a test on five planets the results were the same, and the fits took slightly less time. To
  turn it off, set `level_bound=False`.

## 0.72.1 (26 December 2026)

- A warning is given if any JWST observations could not be downloaded, both before the fit and next to the verdict. Previously, a fit of TESS and JWST could
  continue with only the TESS data, with little to indicate this at the end.

## 0.72.0 (26 December 2026)

- An additional scatter term can be fitted for each TESS lightcurve with `error_scaling=True`, for stars which scatter by more than their errors allow. It was
  previously ignored for fits which use only TESS. The default is unchanged.

## 0.71.1 (25 December 2026)

- The NASA archive is downloaded again if the saved copy is from an older version of Firefly and lacks values which are now needed. Previously,
  the check for a radius which cannot be explained by an atmosphere could be skipped without a message for up to a week after upgrading.

## 0.71.0 (25 December 2026)

- TransitFit is now included with Firefly, as `firefly.transitfit`, so that Firefly can be installed with `pip` alone. The results of
  a fit are the same.
- **Breaking:** the distribution is named `firefly-transitfit` in place of `firefly-tess`. The older package should be removed first,
  with `pip uninstall firefly-tess`. The import is still `firefly`.
- **Breaking:** a script which imports `transitfit` directly should import `firefly.transitfit` instead.
- Firefly can be used in a new environment with Python 3.12 or newer, where it previously failed to import.

## 0.61 to 0.70 (24 and 25 December 2026)

- For fits which use only TESS, the level of each lightcurve is kept within 5% of its median by default (`level_bound`). Without this, a
  fit of a very bright star could miss the transit entirely.
- The duration of the transit is measured from the lightcurves, and the fit is questioned if it differs by more than 5%. The a/R\* of the fit is
  also compared with that expected from the mass and radius of the star.
- When several filters are fitted together, two further plots show all of them at once.
- The samples of the final fit are saved, so that the posterior can be used in further calculations.
- A warning is given for sudden jumps in JWST lightcurves, for a filter whose radius cannot be explained by an atmosphere, and for JWST and CHEOPS
  lightcurves with many points far from their neighbours. These points can be left out with `remove_outliers=True`.
- A failed search for JWST or HST data is repeated, rather than ending the fit.
- The console states how much TESS data was removed, separately from that which was already empty.
- **Breaking:** `firefly.archive`, `firefly.prior_builder` and `firefly.ephemeris_source` have moved to `firefly.prior`, and `MultiRetrieval` is named
  `Retrieval`.

## 0.51 to 0.60 (22 and 23 December 2026)

- A list of planets can be fitted with `Queue`, which shares the cores of the machine between them and can be stopped and resumed.
- The results are given as the median of the posterior, with separate upper and lower errors, in place of the single best sample.
- The mass, gravity and eccentricity of a planet can be found from public radial velocities with `velocities()`.
- JWST white-light curves are summed from the spectra where those provided by MAST cannot be used, which includes the first detector of NIRSpec G395H.
- For planets with a significant eccentricity in the archive, a fit which uses only TESS is converted to that orbit.
- The exposure of the user's own lightcurves can be given, so that long exposures are modelled correctly.
- The messages in the console were rewritten.

## 0.36 to 0.50 (21 and 22 December 2026)

- Each fit ends with a verdict, which states whether any sign of a problem was found.
- Before a fit, Firefly checks that the transit can be seen in the data. If the published ephemeris is too uncertain, the transit is first searched for.
- A TESS fit which misses a transit that is present in the data is repeated once, with a different setting.
- The transit times are tested for a changing period.
- JWST and HST data are found using the position of the star as well as its name. The name alone missed around half of the targets.
- The estimated time remaining is shown while a fit is running.
- **Breaking:** `edit_priors=True` replaces `auto=False`.

## 0.22 to 0.35 (11 to 20 December 2026)

- Added Hubble (WFC3 G141), Kepler, K2 and CHEOPS. Hubble data are reduced by Firefly using Iraclis.
- The period and t0 are taken from ExoClock where available, which is more accurate for recent TESS data.
- The period and t0 are combined together when the lightcurves are folded. Previously a single, precisely timed visit could be placed minutes away from
  the others.
- No more than 0.15 of the orbit is kept on either side of each transit, so that the secondary eclipse is not included.
- The eccentricity is fixed at 0 unless there is evidence for it, as it cannot be measured from transits alone.
- The density plot includes the star and planet to scale.
- A script no longer requires `if __name__ == '__main__':` to make use of several cores.

## 0.10 to 0.21 (29 November to 8 December 2026)

- The code was rewritten. The differences are listed in
  [what differs from the pre-rewrite code](https://sourestdeeds.github.io/firefly/legacy-differences.html).
- Added the public JWST white-light curves, and lightcurves supplied by the user. These can be fitted alone, or together with TESS.
- The period and t0 are measured from the lightcurves themselves where this is more precise.
- The random choice of lightcurves can be repeated with `seed`.

## 0.9.3 (13 June 2025) and earlier

The original pipeline for TESS, which remains on PyPI as `firefly-tess`. It is no longer updated.
