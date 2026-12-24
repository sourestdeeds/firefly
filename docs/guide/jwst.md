# JWST

The James Webb Space Telescope (JWST) observes transits using four instruments, NIRISS, NIRCam, NIRSpec and MIRI. Each
observation is a series of spectra, and summing each spectrum over wavelength gives a white-light curve, which can be fitted in
the same way as a TESS lightcurve. Firefly downloads these from MAST for every public observation of a planet, and fits them either on
their own or together with other missions.

```python
from firefly import firefly

firefly('wasp39b', mission='jwst')                                       # JWST only
firefly('wasp39b', mission=['tess', 'jwst'])                             # TESS and JWST in one fit
firefly('wasp39b', mission=['tess', 'jwst'], jwst_instruments=['NIRISS'])
```

```{warning}
JWST support is experimental. It is suitable for checking the geometry, ephemeris and broadband depth of a transit, but not for
precise depths or transmission spectra. Only WASP-39 b has been checked in detail, using NIRISS.
```

By default, every public observation is used, provided that Firefly has a bandpass for the mode. The choice can be narrowed
with `jwst_instruments`. Each mode is treated as a separate filter, such that P, t0, a and the inclination are shared between
all of the data, whereas Rp/R\* and the limb darkening are fitted for each.

Observations are found using the position of the star as well as its name, since the same star can be listed under several
names. The data for WASP-76, for example, is listed as BD+01-316 ([ADR 0056](../adr/0056-find-a-star-by-position.md)).

## Example output

The output below is from the last of the three examples above, which fits TESS and NIRISS together. Some of the lines are left out,
and are shown in [a first fit](../first-fit.md).

```
Target: WASP-39 b, the closest match to 'wasp39b' (88%); also close: WASP-139 b (82%), WASP-3 b (80%), WASP-13 b (75%).
...
MAST: 2 TESS light curves for WASP-39 b (TIC 181949561), 120 s cadence, SPOC, sectors 51, 91.
Quality mask 'default': removed 12038 of 37487 cadences (32.1%) in 2 files (from 25.8% in sector 91 to 39.1% in sector 51).
...
MAST: 1 JWST product for WASP-39 b: NIRISS/SOSS CLEAR;GR700XD, proposal 1366.

JWST observations used in the fit (point-to-point scatter):
  jw01366-o001_t001_niriss_clear-gr700xd-substrip256: 2.2e-04
Cut 12 epochs from 3 files: kept 9, discarded 3 with no data within 0.25 x T14 of a predicted transit (sector 51: epochs 0-1, 6).
Light curves: 9 in 2 filters.
  TESS                             8 curves    5824 points
  JWST NIRISS/SOSS CLEAR;GR700XD    1 curve     537 points
NASA predicts the transit 23.8 min from ExoClock at the time of the data (0.8 sigma, after increasing the errors). ExoClock is used.
Ephemeris priors: P sigma 2.87e-07 d (the ExoClock error increased by a factor of 2.05); t0 moved by 161 epochs, from 2459661.8431 to 2460314.7432, to the transit closest to the data.
Ephemeris from the data (8 of 9 curves): P = 4.05527775 +- 1.9e-06 d (archive 4.05528028), T0 = 2459953.82284 +- 1.8e-04.
The period measured from the data is no more precise than that of the archive,
so the archive is used.
Transit in the data: TESS, depth 1.07 +- 0.014 of the expected, S/N 78 from 7 curves, lasting 2.85 h.
Transit in the data: JWST NIRISS/SOSS CLEAR;GR700XD, depth 1.07 +- 0.0037 of the expected, S/N 291 from 1 curve, lasting 2.87 h.
Passing 9 curves in 2 filters to TransitFit: nlive 800, 8 processes.
...
Folding lightcurves...
P and t0 combined jointly from 4 fits
Folding light curves with these parameters:
P = 4.05528001 ± 2.5e-07
t0 = 2460314.74299 ± 3.8e-05
...
Warning: Filter 'TESS': when fitted separately, t0 differs by -40 s (-3.6 sigma)
and the period by +3.8 sigma from the ephemeris used to fold the lightcurves.
These filters were not aligned when they were folded. To avoid folding, fit all
9 lightcurves together with fitting_mode='all'.
Warning: JWST NIRISS/SOSS CLEAR;GR700XD has 1 sudden jump in its residuals (-411
ppm at +1.59 h from the middle of the transit). The baseline cannot follow a
jump, so the depth of this filter may be wrong. The cause may be the telescope,
a spot on the star or a flare. Look at its density plot.
                fit                       archive (NASA)      difference
Rp/R* (TESS)    0.14305 ± 0.00045         0.13997             +6.8 σ
Rp/R* (JWST NIRISS/SOSS CLEAR;GR700XD)
                0.14499 ± 0.00020
a/R*            11.443 ± 0.033            11.056              +11.9 σ
inclination     87.780 +0.040 −0.038 °    87.32 ± 0.17 °      +2.6 σ
b               0.4433 +0.0064 −0.0067
P               4.05528 d
Rp/R*, a/R*, inclination and b: the median of the posterior, with its 16th and 84th percentiles.
σ: both errors are used where the archive provides one (green within 3, amber beyond),
otherwise only that of the fit (dim). The archive gives one published solution, which may be wrong.

Verdict: questionable solution.
- One of the filters does not agree with the ephemeris used to fold it, as shown in the warning above.
Not tested: whether the scatter of the data matches its errors; whether another solution fits equally well (a single run cannot show it).
All 2 filters together: the residuals scatter by 106 ppm in 10 minute bins, 1.64 times that expected. Weight: JWST 98%, TESS 2%.
```

The geometry agrees with Maciejewski et al. (2016, arXiv:1603.03268), who give an a/R\* of 11.37 +0.24 −0.20 and an inclination of
87.75 +0.27 −0.20. We can also see two warnings. The first is that TESS prefers a transit time 40 seconds earlier than that used to
fold the lightcurves, as described in [fitting several missions](joint-fits.md#checks-made-on-the-fit). This is the reason for the verdict of
`questionable solution`, despite the geometry being close to that published. The second is a sudden jump in the NIRISS data, the
cause of which is not known.

## Points far from their neighbours

Some JWST and CHEOPS lightcurves contain points which are far from those around them, caused by cosmic rays or by the detector. As the scatter of each lightcurve is fitted along with the transit, a few
of these are enough to increase the error on the depth, and may also change its value.

Before the fit, Firefly compares each point with the median of the lightcurve over the surrounding 3 minutes, and reports any which differ by more than 8 times the scatter. A warning is given if these
make up more than 2% of the points, in which case the depth should not be relied upon. To leave them out of the fit, use:

```python
firefly('wasp39b', mission='jwst', remove_outliers=True)
```

The points are then listed in `bad_points.csv`. The default is `False`, as we found that leaving them out does not always help. In a test using planets with repeated observations, the depths of
Kepler-12 b and TOI-3757 b agreed far better without these points, whereas those of TOI-4010 b agreed less well. We recommend making the fit both ways and comparing the results.

TESS lightcurves are not searched. Of 534,324 points from 22 planets only 201 were found, using a stricter limit, and leaving them out made no difference to the depth. The method and tests are described
in [ADR 0080](../adr/0080-leave-out-bad-points.md).

## Noise which is correlated in time

By default, a fit treats every point of a lightcurve as independent of the others. This is close to the truth for TESS, whereas the noise of most JWST lightcurves changes slowly over minutes to hours, such that
neighbouring points tend to be high or low together. The errors of the fit are then too small. To allow for this, use:

```python
firefly('wasp39b', mission='jwst', correlated_noise=True)
```

The strength of the noise is measured from each lightcurve before the fit, once the transit and baseline have been accounted for. The slow part is described by a sum of sines and cosines, a method taken from the
timing of pulsars (van Haasteren and Vallisneri 2014, arXiv:1407.1838), and every form it could take is then included in the fit. The errors on Rp/R\* and the time of the transit are usually larger as a
result.

To test this, 60 transits of a known shape were added to the noise of real JWST lightcurves. The table shows how often the true value was within the error given by the fit, which should be 68% of the time:

| | Default | `correlated_noise=True` |
|---|---|---|
| Rp/R\* | 53% | 62% |
| Time of the transit | 42% | 63% |

There are some limitations to be aware of:

- When a filter has several lightcurves, they are folded together after the first stage of the fit, and the noise can no longer be described. To include it throughout, use `fitting_mode='all'`.
- Sudden jumps and [points far from their neighbours](#points-far-from-their-neighbours) are not slow noise, and are not corrected.
- The default is `False`, as few complete fits have been made with it so far.

It applies to JWST and CHEOPS only. The method and tests are described in [ADR 0081](../adr/0081-correlated-noise.md).

## Differences from a TESS fit

The JWST data differ from TESS in both precision and units, so several of the defaults change when JWST is included.

| Setting | With JWST |
|---|---|
| Lightcurves | The white-light curve from MAST, divided by its median. Where this is unusable, one is [created from the spectra](#curves-summed-from-the-spectra) |
| Detrending limits | `[[-1, 1]]`, as the lightcurves are normalised to 1. For TESS alone these are calculated from the flux of the star |
| `error_scaling` | Enabled. An additional scatter term is fitted for each lightcurve, within the limits `[1e-7, 1e-2]` |
| `ldtk_uncertainty_multiplier` | 10, which increases the uncertainty on the limb darkening. The TransitFit paper uses this value for all five of its systems, whereas Firefly only applies it to fits with JWST or HST |
| Eccentricity | Fixed at 0 if the archive value is less than 2.45 times its error ([ADR 0020](../adr/0020-eccentricity-in-joint-fits.md)). This can be changed with `fit_eccentricity` |
| Period and t0 | The prior on the period is narrowed to the error in the archive, or fixed if there is none, and t0 is moved to the transit closest to the data |
| Fitting mode | If no filter has at least three lightcurves, `fitting_mode='all'` is used, as the period cannot be measured by folding |

## Curves summed from the spectra

The white-light curve provided by MAST is a simple sum over all wavelengths. For the NIRSpec detector NRS1, a small number of
channels at the red end receive almost no light, yet their values are larger than those of all the others combined. The result
is dominated by noise, which was the case for every G395M observation, and nearly every G395H observation, checked in December
2026.

To recover these observations, Firefly sums the spectra itself, and leaves out the channels which carry no signal. A channel is
left out if:

- It has no value in more than a tenth of the integrations.
- Its median is not positive.
- Its scatter is more than 5 times that of a typical channel.

Single values which are more than 10 times the scatter of their channel from the rest are also removed. None of these rules
depend on where the transit is. The output states what was done for each observation:

```
jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048: NRS1 white-light flux summed from the spectra, MAST's own being unusable: 1236 channels, 28 left out, 2725 to 3716 nm, errors as the pipeline states them.
jw01281-o002_t001_nirspec_f290lp-g395m-s1600a1-sub2048: NRS1 white-light flux summed from the spectra, MAST's own being unusable: 1264 channels, 6 left out, 2900 to 5200 nm, errors as the pipeline states them.
```

A few points should be noted:

- G395H is fitted as two filters, NRS1 (2725 to 3716 nm, from the spectra) and NRS2 (3829 to 5172 nm, from MAST). This follows
  Alderson et al. (2022, arXiv:2211.10488), who fitted the two separately "to account for differing systematics across the
  two detectors". G395M remains a single filter.
- The errors are those given by the JWST pipeline, provided that the scatter of the lightcurve is between 0.9 and 2 times as
  large. Otherwise, they are estimated from the scatter.
- The spectra are large, at 0.1 to 1 GB or more. Only around a sixth of each file is read, which took between half a minute and
  three minutes for each of the 24 observations tested. Only the lightcurve is saved.
- The spectra are only used where the lightcurve from MAST is unusable, and never for PRISM or MIRI. For PRISM the depth differed
  by 1.7% from that of MAST, and for MIRI no comparison was possible.

The rules, and the tests made of them, are described in [ADR 0061](../adr/0061-white-light-from-the-spectra.md).

## Comparison with published results

### WASP-39 b

To test whether the different modes agree, WASP-39 b was fitted with TESS, with NIRISS, and with both together. Each was fitted
once with 800 live points, using version 0.35.0. The fits took 61, 45 and 82 minutes respectively, with 8 processes.

| Mission | a/R\* | Inclination (deg) | Rp/R\* |
|---|---|---|---|
| TESS | 11.53 ± 0.30 | 87.90 ± 0.34 | 0.1417 ± 0.0010 |
| JWST (NIRISS) | 11.441 ± 0.033 | 87.781 ± 0.039 | 0.14496 ± 0.00020 |
| TESS + JWST | 11.418 ± 0.033 | 87.752 ± 0.038 | 0.14327 ± 0.00045 (TESS), 0.14506 ± 0.00020 (JWST) |

The published values are as follows:

- Maciejewski et al. (2016, arXiv:1603.03268) found an a/R\* of 11.37, an inclination of 87.75° and an Rp/R\* of 0.1457.
- Kirk et al. (2019, arXiv:1908.02358) found 11.5, 87.83° and 0.1446.
- Feinstein et al. (2023, arXiv:2211.10493) fitted the NIRISS white-light curve with six pipelines, and found an a/R\* of 11.37 to
  11.42 and an Rp/R\* of 0.1451 to 0.1460.

We can see that the three fits agree with each other, and lie within the spread of the published values. Note that Rp/R\*
changes with wavelength, and so can only be compared between similar filters. This is encouraging, but does not prove that the
fits are correct, and the errors are probably still too small to quote.

### WASP-43 b

The same comparison was made for WASP-43 b, using a tenth of its 138 TESS transits and the MIRI observation from programme 1366.

| Mission | a/R\* | Inclination (deg) | Rp/R\* |
|---|---|---|---|
| TESS | 4.772 ± 0.045 | 81.84 ± 0.18 | 0.1581 |
| JWST (MIRI) | 4.894 ± 0.035 | 82.29 ± 0.14 | 0.1572 |
| TESS + JWST | 4.857 ± 0.027 | 82.14 ± 0.11 | 0.1578 (TESS), 0.1574 (MIRI) |

The SPEARNET analysis (A-thano et al., arXiv:2604.05907) found an a/R\* of 4.83 and an inclination of 82.03° from TESS, 4.839 and
82.04° from JWST, and a weighted mean of 4.845 and 82.12° over its four datasets. Gillon et al. (2012, arXiv:1201.2789) found
4.918 and 82.33°. The joint fit agrees with the weighted mean of the SPEARNET analysis. The full comparison is given in
[the WASP-43 b report](../wasp43b-report.md).

## Plots

Each filter is given its own folded and density plots, for example `firefly/plots/density/WASP-39 b filter_1.png`, where filter
0 belongs to the first mission in the list. The plots below are from the WASP-39 b fits above.

The first is from TESS alone, using 8 transits from 2 sectors:

![The density plot of WASP-39 b from TESS](../images/density_tess.webp)

The second is from NIRISS alone. The precision is far greater, and as such a pattern can be seen in the residuals at the start
and end of the transit. This is likely due to the limb darkening and the polynomial baseline, both of which are approximate:

![The density plot of WASP-39 b from JWST NIRISS](../images/density_jwst.webp)

The last two are from the joint fit, with TESS as filter 0:

![The density plot of WASP-39 b, TESS filter of the joint fit](../images/density_tess_jwst_filter_0_tess.webp)

and JWST as filter 1:

![The density plot of WASP-39 b, JWST filter of the joint fit](../images/density_tess_jwst_filter_1_jwst.webp)

## Known limits

The full list is given in [the limitations](../limitations.md). Those which matter most for JWST are as follows.

### Joint fits

Fitting TESS and JWST together in a single TransitFit run goes beyond how TransitFit has been used in published work. The
SPEARNET analysis of WASP-43 b fitted each mission separately and combined the results. There is, however, a published example
using a different program, where Carter et al. (arXiv:2407.13893) fitted seven JWST white-light curves, six NGTS lightcurves,
one TESS lightcurve and radial velocities together. It is therefore best to compare a joint fit with separate fits of each
mission.

A single ephemeris is also assumed for all of the data, which may have been taken years apart. The TransitFit paper warns that
this is not accurate if transit timing variations are present. `fit_ttv` cannot be used with JWST.

### Systematics

Only a polynomial baseline is fitted. Published analyses usually also remove the ramp at the start of an observation, and correct
for movement of the spectrum on the detector.

In particular, a small movement of one of the mirrors during an observation causes a sudden step in the flux, which a polynomial
is unable to follow. The G395H observation of WASP-39 b (programme 1366) has such a step in the middle of the transit, of 0.4 to
0.5%. This is corrected in the published analysis (Alderson et al., 2022), but not by Firefly, so the G395H depths from that
observation should not be used.

These movements are not unusual. We searched 192 public observations of transits, and found at least one jump in 48 of them. Some of these
were caused by the star instead, such as a planet crossing a starspot, but many show a clear step. For this reason, the residuals are searched after each
fit, and a warning is given with the size and time of any which are found:

- If the jump is outside the transit, its effect on the depth is likely to be small.
- If it is inside, or close to the start or end, then the depth of that filter should not be relied upon.

A jump smaller than 4.5 times the error is not reported, and neither are those within 10 minutes of the start or end of the data. It is therefore still
important to look at the plot of each filter. The method is described in [ADR 0077](../adr/0077-sudden-jumps.md).

### Uncertainties

The errors are probably too small. MAST does not provide errors with its white-light curves, so these are estimated from the
scatter between neighbouring points, and correlated noise is not included in the model.

The bandpass of each mode is approximated by a simple box, and published analyses warn that relying on theoretical limb darkening
can bias the depth.

### Data

- Only the white-light curves are fitted, and not the individual wavelengths. Whether the products from MAST are suitable for
  scientific use is not documented.
- If the spectra of a G395H observation cannot be read, only the detector NRS2 is used, and this is stated in the output.
- Observations which are not yet public, or were taken in a mode without a known bandpass, are skipped.
- MIRI has only been tested on WASP-43 b.

### Live points

Fits with many lightcurves have a large number of parameters, and require more live points. The documentation of dynesty suggests
around 10 for each parameter. With only 50, the TESS and joint fits placed the transit at the wrong phase, whereas the JWST fit,
with 5 parameters, gave the same result with 50 as with 400. The default is 800.

The literature behind these choices is reviewed in [the JWST research note](../jwst-fitting-research.md).
