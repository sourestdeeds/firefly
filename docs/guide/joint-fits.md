# Fitting several missions together

Observations of the same planet from different telescopes share the same orbit. By fitting them together, we can combine the large
number of transits from TESS, for example, with the precision of JWST. To do so, provide `mission` with a list, such as
`['tess', 'jwst']`, `['tess', 'external']` or `['tess', 'jwst', 'hst']`.

Each instrument is treated as a separate filter. The period, t0, a and the inclination are shared by all filters, whereas Rp/R\* and
the limb darkening are fitted for each.

```{important}
Fitting several missions in a single TransitFit run goes beyond how it has been used in published work. The TransitFit paper shares
the orbital parameters between JWST and HST data from a single epoch, and the SPEARNET analysis of WASP-43 b (A-thano et al.,
arXiv:2604.05907) fitted each mission separately and combined the results. There is a published example using a different program,
where Carter et al. (arXiv:2407.13893, Methods, "White Light Curve Analysis") fitted seven JWST white-light curves, six NGTS
lightcurves, one TESS lightcurve and radial velocities together.

The result should always be compared with separate fits of each mission.
```

## Changes to the defaults

As the data from each mission differ in units and precision, several defaults change when more than one is used.

| Setting | Value | Reason |
|---|---|---|
| Lightcurves | Each is divided by its median | The flux from each mission is in different units |
| `level_bound` | 0.05 if TESS is included | Prevents a flat line from being fitted instead of the transit, as described [below](#holding-the-levels) |
| `detrending_limits` | A value for each filter if `level_bound` is used, and `[[-1, 1]]` otherwise | With wider limits the baseline becomes unstable for flux normalised to 1 |
| `error_scaling` | Enabled, within `[1e-7, 1e-2]` | Allows for additional scatter in each lightcurve |
| `ldtk_uncertainty_multiplier` | 10 if JWST or HST is included | The TransitFit paper uses this for all five of its systems. Applying it only with JWST or HST is a choice made by Firefly |
| Eccentricity | Fixed at 0, unless the archive value is at least 2.45 times its error | It cannot be measured from transits ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)) |
| `curve_sample` | Applied to each filter separately, keeping at least one lightcurve in each | Ensures that no filter is lost |
| Plots | One density plot for each filter, and two of [every filter together](../reading-results.md#every-filter-in-one-plot) | The scatter and cadence can differ by a factor of 10 |

## Holding the levels

For very precise data, a flat line can fit better than the transit, as explained in
[the sampler](sampler.md#detrending-and-normalisation). To prevent this, `level_bound` keeps the level of each lightcurve within 5% of its
median. It is used by default if TESS is one of the missions, and can be turned off with `level_bound=False`. For a joint fit without TESS it must be set by
the user, with `level_bound=0.05`. In a test with JWST or CHEOPS on five planets, the results with and without it were the same
([ADR 0062](../adr/0062-level-bound-for-every-mission.md)).

The detrending limits are then calculated for each filter. For TESS these are equivalent to 1000 electrons per second, and for all
others they allow the flux to change by around 2% by the end of a lightcurve, up to a maximum of 1. The values are shown in the
output, for example for WASP-39 b with TESS and NIRISS:

```text
Levels: each lightcurve is kept within 5% of 1, with detrending limits, as a fraction of the flux per day, of TESS +-0.222, JWST NIRISS/SOSS CLEAR;GR700XD +-0.552.
```

It has not yet been tested in a fit of TESS with HST, Kepler, K2 or lightcurves provided by the user.

## Checks made on the fit

When several missions are combined, there are more ways for a fit to go wrong. Firefly gives a warning in each of the following
cases:

- A filter does not agree with the ephemeris used to fold it, by more than 3 sigma and 60 seconds. The comparison is saved to
  `fold_alignment.csv` ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)).
- The period measured from the data differs from the archive by more than 3 sigma, or the prior is wide enough to move a transit by
  more than a quarter of its duration.
- The batches found different solutions. The comparison is saved to `batch_consistency.csv`
  ([ADR 0016](../adr/0016-folded-batch-consistency.md)).
- The level of a lightcurve is more than 5% from 1 ([ADR 0034](../adr/0034-wrong-level-curve-check.md)).

In addition, if no filter has at least three lightcurves, then `fitting_mode='all'` is used in place of `'folded'`. Folding is not
reliable in this case, as shown by a fit of NIRISS and G235H, which gave an a/R\* of 11.02 when folded and 11.41 when fitted together.

## The radii of the filters

Rp/R\* is fitted separately for each filter, as the atmosphere of a planet absorbs more light at some wavelengths than others. The difference this makes is limited by the size of the atmosphere, which
can be estimated from the scale height (the distance over which the pressure falls by a factor of e). For this reason, a filter whose radius differs from the others by much more than this is more
likely to have a problem in its data than to have found something in the atmosphere.

After a fit with two or more filters, Firefly compares the Rp/R\* of each filter with that of the filter with the smallest error. A warning is given where the difference is above all three of the following:

- 6 scale heights of the planet
- 3 times the error of the difference
- 3% of the radius

The scale height is calculated for an atmosphere of hydrogen and helium, using the mass of the planet in the archive. In instances where the archive has no measured mass, the check is not made. The
result of the fit is never changed.

It should be noted that no published limit exists for this comparison. The value of 6 was chosen from our own fits and published spectra, and the check is on trial while more fits are collected. It
can find a filter with poor data, yet it does not reliably show that the geometry of the fit is wrong, since all of the filters are then affected together. The method is described in
[ADR 0079](../adr/0079-radii-no-atmosphere-can-explain.md).

An atmosphere which is larger on one side of the planet can also move the time of a transit by a few seconds (Murphy et al. 2024). When a filter disagrees with the ephemeris used to fold it, the
largest shift which could be caused in this way is given below the warning. Any difference beyond this is likely to have another cause.

## A single ephemeris

A single period and t0 are used for all of the data, which may have been taken years apart. The TransitFit paper warns that this is
not accurate if transit timing variations are present, and `fit_ttv` cannot be used with more than one mission.

The fit itself is unable to detect this. However, the time of each transit is measured beforehand and saved to `mid_times.csv`, and
these are tested for a change in the period, as described in
[timing variations](timing-variations.md#is-the-period-changing).

## When a joint fit does not converge

The first fit to combine TESS, JWST, HST and ground-based data was of HAT-P-26 b (`examples/07_every_mission.py`). It did not converge,
and none of the checks above gave a warning. A second fit with the eccentricity fixed, and a later version of Firefly, converged in
78.6 minutes.

For this reason, the shared a/R\* and inclination should be compared with the fits of each individual filter before they are used.

## Number of live points

A joint fit has between 25 and 34 free parameters. The documentation of dynesty suggests around 10 live points for each. With only
50, the TESS and joint fits placed the transit at the wrong phase, and two identical fits gave different results. Fits with 400 to
800 converged. The default is 800.
