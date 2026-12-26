# Warnings and messages

This page explains the messages which Firefly prints when something needs attention, or when it has made a choice on behalf of the user. Only the beginning of each message is
shown, and `...` marks the parts which vary. In a terminal, warnings are shown in yellow and changes made by Firefly in cyan.

Messages from other packages, such as TransitFit and dynesty, are shown unchanged, with the exception of
[three which are hidden](../guide/console.md#hidden-messages).

## Warnings

A line beginning with `Warning:` means that the result may be wrong, and should always be investigated.

| Message | Meaning | What to do |
|---|---|---|
| `Warning: Filter '<name>': N of M lightcurves have a median more than 5% from 1 (epochs ...` | These lightcurves were fitted at the wrong level, usually because a flat line was found instead of a transit. The geometry and depth should not be trusted ([ADR 0034](../adr/0034-wrong-level-curve-check.md), [0040](../adr/0040-bound-the-normalisation-constant.md)) | Repeat the fit with `level_bound=0.05`, as described in [checking a fit](../checking-a-fit.md#a-fit-without-a-transit). The level of each lightcurve is given in `curve_levels.csv` |
| `Warning: <filter>: no transit can be seen at the predicted times (S/N ..., below 7.1)` | The transit was not found in the data before the fit. The fit continues, and will still produce values ([ADR 0054](../adr/0054-is-the-transit-in-the-data.md)) | Check the ephemeris, and whether the planet is large enough to be seen. Do not use the depth without looking at the folded plot |
| `Warning: <filter>: the transit is X +- Y times as deep as expected, which is outside of the range allowed by the prior on Rp/R*` | The depth seen in the data cannot be reached by the fit | Check the radius of the planet and star in the archive, and whether light from another star is included. The prior can be changed with `edit_priors=True` |
| `Warning: the period measured from the data differs from that of the archive by ...` | The two differ by more than 3 sigma ([ADR 0015](../adr/0015-data-driven-ephemeris.md)) | Check the source of the archive value. The NASA period of WASP-39 b, for example, differs from more recent values by several sigma |
| `Warning: the prior on the period is wide enough to move the furthest transit (N epochs from t0) by up to X minutes` | For data taken years apart, a transit could be fitted at the wrong phase ([ADR 0014](../adr/0014-hst-in-a-joint-fit.md)) | Check the folded plots, and `fold_alignment.csv` if there is more than one filter |
| `Warning: Filter '<name>': when fitted separately, t0 differs by ...` | The filter disagrees with the ephemeris used to fold it by more than 3 sigma and 60 seconds ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)) | Repeat the fit with `fitting_mode='all'`, and compare the results |
| `Warning: Filter '<name>': its folded curve is ... s (... sigma) from the folded model` | The folded data are offset in time from the model | As above |
| `Warning: The folded batches A and B disagree about '<parameter>'` | The batches found different solutions, so the combined result does not describe a single one ([ADR 0016](../adr/0016-folded-batch-consistency.md)) | Use a single batch, by setting `max_batch_parameters` above the number of parameters, or use `fitting_mode='all'` |
| `Warning: <file> (epoch N) covers ... to ..., but the nearest predicted transit is at ...` | A lightcurve provided by the user does not contain a transit | Check the epoch, the time system and the planet |
| `Warning: several JWST observations are being fitted together with a shared orbit.` | The quality of the observations may differ, and a poor one can give a depth which disagrees with the others | Compare Rp/R\* for each filter, and use `jwst_instruments` to leave out any which are doubtful |
| `Warning: <filter> has N points far from their neighbours, which is ...% of the lightcurve.` | More than 2% of the points of a JWST or CHEOPS lightcurve are far from the points around them. This is often seen with PRISM, and can make the depth wrong by more than its error | Do not rely on the depth of this filter. Compare the fit with one which uses `remove_outliers=True`, or leave the observation out ([ADR 0080](../adr/0080-leave-out-bad-points.md)) |
| `Warning: <filter> has N sudden jumps in its residuals (...)` | The flux of a JWST lightcurve changes suddenly, which the baseline is unable to follow. This can be caused by a movement of one of the mirrors, or by the star | Look at the density plot of the filter. If the jump is during the transit, do not rely on the depth ([ADR 0077](../adr/0077-sudden-jumps.md)) |
| `Warning: <filter> does not follow the model at the start or end of the transit (...)` | The residuals of a JWST filter change suddenly where the transit begins or ends, as happens when the time or the shape of the model is wrong | Check that the filters agree on the ephemeris ([folding](../guide/joint-fits.md)), or fit the filter separately. A jump in the data at this moment would look the same ([ADR 0077](../adr/0077-sudden-jumps.md)) |
| `Warning: the Rp/R* of <filter> is ...% larger than that of <filter>, which is N scale heights.` | The radii of two filters differ by more than the atmosphere of the planet could explain. The likely causes are a poor lightcurve, the light of another star, spots on the star, or the way in which the lightcurve was detrended. This warning is on trial since version 0.69.0 ([ADR 0079](../adr/0079-radii-no-atmosphere-can-explain.md)) | Look at the density plot of each of the two filters, and compare their Rp/R\* with published values. Repeat the fit without the filter which is in doubt |
| `Warning: the Rp/R* of <filter> differs from that of N of the M other filters by ...` | As above, where one filter disagrees with most of the others | As above |

## Steps which could not be completed

A message beginning with `Unable to` means that a check, a plot or a table could not be made, and gives the reason. These never stop a fit, and do not change its result
unless stated below.

A message beginning with `MAST query attempt` or `DACE query attempt` means that the archive did not answer. Firefly will ask up to three times, and
the fit only stops if all of them fail. In this case the archive is likely to be unavailable, and the fit can be started again later.

| Message | Meaning |
|---|---|
| `Unable to check the levels of the fitted lightcurves`, `Unable to compare each filter ...`, `Unable to compare the filters ...`, `Unable to check whether the transit is in the data`, `Unable to test the transit times ...`, `Unable to measure the duration of the transit`, `Unable to compare a/R* with the star`, `Unable to give a verdict on the fit` | One of the checks on the fit was not made |
| `Unable to create the plots`, `Unable to make the density plot ...`, `Unable to copy the folded plot`, `Unable to draw the star and planet`, `Unable to calculate the short-term O-C` | One of the plots was not made |
| `Unable to add the fit to the summary table`, `Unable to display the results` | The results are still saved in the zip file |
| `Unable to read the posterior (...), so the values below are the single best sample` | The samples from TransitFit are missing, or the sampler was stopped too early. The values are less reliable than the median ([ADR 0065](../adr/0065-report-the-middle-of-the-posterior.md)) |
| `Unable to save the posterior samples (...)` | The samples of the fit could not be added to the zip file, for the reason given. The results are not affected ([ADR 0075](../adr/0075-save-the-posteriors.md)) |
| `All N filters together: the residuals scatter by X ppm ...` | How well a single orbit suits every filter of the fit, where 1 is expected ([every filter in one plot](../reading-results.md#every-filter-in-one-plot)) |
| `Unable to make the plot of every filter (...)` | The plots which combine the filters could not be created, for the reason given. The fit is not affected ([ADR 0076](../adr/0076-every-filter-in-one-plot.md)) |
| `Unable to compare the ephemerides (...)`, `Unable to search for the transit (...)` | The ephemeris is used as given by the archive |
| `Unable to make a fast fit for the priors (...)` | The archive priors are used ([ADR 0045](../adr/0045-a-fast-fit-sets-the-prior.md)) |
| `The batches were not compared with each other, as their results are only saved when plot=True.` | Set `plot=True` to include this check |

## Other notes

| Message | Meaning |
|---|---|
| `Missing values detected in the priors for ...` | A prior is missing, and the fit is waiting for the user to [add it](../guide/priors.md#missing-values) |
| `Archives: EU unavailable, continuing without it (...)` | One of the archives could not be reached, and the others are used |
| `No data ephemeris: ...` | The times of the transits could not be measured, either because there are too few or because only HST was used. The archive values are used |
| `The period measured from the data is no more precise than that of the archive, so the archive is used.` | The ephemeris is unchanged |
| `Widened the prior on t0 ...`, `Widened the prior on the period ...` | A prior was made wider, so that it includes the value measured from the data |
| `The fitted inclination X is N prior widths from the archive value ...` | The prior was too narrow for this planet. This only occurs with `inclination_prior='scatter'` ([ADR 0026](../adr/0026-inclination-prior.md)) |
| `HST visit <name> has N orbits, but the model was only tested on visits with four` | A long visit was named by the user. It is still fitted, but the slope of the phase curve is not included in the model ([ADR 0032](../adr/0032-hst-as-a-mission.md)) |
| `The archive gives a duration of X h, which is not that of the transits in the data` | The duration in the archive differs by more than 10% from that [measured from the lightcurves](../reading-results.md#is-the-transit-in-the-data). Its other values for this planet may also be wrong ([ADR 0071](../adr/0071-independent-checks.md)) |
| `The archive gives an a/R* of X, whereas the mass and radius of the star give ...` | The a/R\* in the archive differs by more than 10% from that calculated from the star, using [every archive available](../reading-results.md#the-verdict). One of the values is likely to be wrong. The priors are not changed, but the prior on a is centred on this value ([ADR 0071](../adr/0071-independent-checks.md)) |
| `K2 is experimental.` | The movement of the telescope is not fully corrected in the data ([ADR 0028](../adr/0028-kepler-k2-cheops.md)) |

## Changes made by Firefly

These messages are not warnings, but describe a choice which affects the fit.

| Message | Meaning |
|---|---|
| `Window: X h (0.15 of the orbit) is kept on either side of each transit` | Less data is kept than requested, to leave out the secondary eclipse and phase curve ([ADR 0037](../adr/0037-window-cap-for-short-periods.md)) |
| `Levels: each lightcurve is divided by its median and kept within 5% of 1` or `Levels: each lightcurve is kept within 5% of 1` | `level_bound` is being used, followed by the detrending limits ([ADR 0055](../adr/0055-bound-each-curves-level.md), [0062](../adr/0062-level-bound-for-every-mission.md)) |
| `NASA predicts the transit X min from ExoClock at the time of the data` | The two archives were compared, followed by the one which is used ([ADR 0025](../adr/0025-exoclock-ephemeris.md)) |
| `Ephemeris from NASA, as the error of ExoClock has grown to X min today` | The ExoClock ephemeris is out of date for this planet ([ADR 0058](../adr/0058-when-exoclock-no-longer-knows-the-time.md)) |
| `The predicted time of the transit is uncertain by X min.` | The transit was searched for in the data, followed by the result ([ADR 0060](../adr/0060-find-the-transit-when-the-time-is-not-known.md)) |
| `Ephemeris priors: ...`, `Ephemeris from the data (...)`, `Priors on P and t0 centred on the ephemeris from the data` | The steps used to choose [the ephemeris](../guide/priors.md#the-ephemeris) |
| `Eccentricity fixed at 0 because ...` | The orbit is assumed to be circular, followed by the reason ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md), [0039](../adr/0039-eccentricity-in-tess-only-fits.md)) |
| `Eccentric orbit: with the archive values of e = ...` and `The values of a/R* and the inclination have been converted ...` | The planet is known to be eccentric, so the result of a circular fit is [converted](../guide/tess.md#eccentricity). It is worth checking the source of ω, as some papers give a value which differs by 180 degrees ([ADR 0066](../adr/0066-the-archives-eccentricity-in-a-tess-fit.md)) |
| `Warning: the eccentricity in the archive changes a/R* by a factor of X, whereas the radial velocities give Y` | With `cross_check=True`, the eccentricity and ω in the archive do not agree with the [radial velocities](../guide/radial-velocities.md). The factors differ by more than 3% and 3 times their error. Either may be wrong, and so the converted a/R\* and inclination should be checked against a published fit. The first thing to compare is ω. For HAT-P-2 b this warning is printed although the archive is likely to be correct ([ADR 0071](../adr/0071-independent-checks.md)) |
| `The eccentricity in the archive agrees with the radial velocities`, `The radial velocities are not sufficient to check the eccentricity`, `Unable to compare the eccentricity with the radial velocities` and `cross_check=True has no effect for this planet` | The other results of `cross_check=True`. None of these affect the fit |
| `a = ... AU, calculated using Kepler's third law`, `Inclination ... degrees, calculated from the transit duration`, `Inclination ... degrees, typical of the planets in the archive` | A value missing from the archive was calculated from the others ([ADR 0035](../adr/0035-missing-archive-values.md)) |
| `Prior on a ...`, `Prior on the inclination ...` | The width of a prior was changed by the user ([ADR 0026](../adr/0026-inclination-prior.md), [0051](../adr/0051-a-prior-on-a-from-the-star.md)) |
| `The period cannot be measured by folding, as no filter has at least 3 lightcurves.` | `fitting_mode='all'` is used instead of `'folded'` ([ADR 0010](../adr/0010-fold-only-when-the-period-can-be-measured.md)) |
| `The fit missed a transit which is present in the data (S/N ...). It will be repeated with level_bound=0.05` | The fit failed for a known reason, and is [repeated once](../reading-results.md#a-failed-fit-is-repaired-once) ([ADR 0057](../adr/0057-a-failed-fit-is-repaired-once.md)) |
| `Curve sampling ...`, `curve_sample ...` | The number of lightcurves kept by `curve_sample` |

## JWST observations

If the white-light curve provided by MAST cannot be used, one of the following is printed next to the name of the observation:

| Message | Meaning |
|---|---|
| `NRS1 white-light flux summed from the spectra, as that of MAST is unusable` | The lightcurve was [created from the spectra](../guide/jwst.md#curves-summed-from-the-spectra) ([ADR 0061](../adr/0061-white-light-from-the-spectra.md)) |
| `only NRS2 has usable white-light flux; its curve is used` | The other detector could not be recovered from the spectra, and is left out |
| `Could not retrieve <observation>: ... Its spectra do not help: ...` | Neither could be used, so the observation is left out |

If MAST itself does not respond, the observation is also left out, and the following is shown before the fit and again after the verdict:

| Message | Meaning |
|---|---|
| `Warning: 4 JWST observations could not be downloaded and are not included in this fit (...)` | The fit continued with the remaining data, which may be from only one of the telescopes requested. Repeat the fit later to include the rest. The names are also saved to `verdict.json`, as `not_downloaded` |

## Radial velocities

The following are only printed by [`velocities()`](../guide/radial-velocities.md).

| Message | Meaning |
|---|---|
| `No public radial velocities of <star> were found`, `Only N velocities of <star> can be used`, `The archive does not have a period and transit time for <planet>` | Nothing was fitted, and `None` is returned |
| `Unable to fit the velocities: ...` | The fit ended without a result, and `None` is returned |
| `Unable to use <source> (...). Continuing without it.` | One of the sources could not be reached |
| `Skipping <file> of the NASA Exoplanet Archive: ...` | A file could not be read |
| `Not used: ...`, `Left out ...` | Some of the velocities were unsuitable, for [one of these reasons](../guide/radial-velocities.md#what-is-left-out-and-why) |
| `Unable to read the transit parameters from the NASA archive (...), so the gravity is not calculated.` | All other values are unaffected |
| `Unable to create the plot of the velocities (...)` | The result is unaffected |
