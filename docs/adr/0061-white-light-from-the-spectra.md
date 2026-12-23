# 0061: A JWST white-light curve built from the spectra where MAST's own is unusable

- Status: Accepted (criteria 1 to 8 met; of the fits F2 to F4 met and F1 not, for slow noise that is in the data; PRISM, which did not decide, missed the depth and is left out. The rule and the test were written before any curve was scored)
- Date: 2026-12-22

## Feature
MAST's ready-made white-light flux (`_whtlt`) is the plain sum of the stage 3 spectra over all wavelengths. For NIRSpec detector NRS1 a few channels at the red end, with almost no light and no valid calibration, are larger than the rest of the sum: in the audit of
2026-12-22 all 24 G395M observations were unreadable and 115 of 118 G395H observations were left with NRS2 alone. Where the ready-made flux of an observation, or of one of its detectors, is unusable, Firefly now sums the `_x1dints` spectra itself, leaving out the channels that carry no signal.

## Scientific basis
- **Alderson et al. 2022, arXiv:2211.10488** (id checked against the arXiv API; PDF text read: "Light Curve Fitting", "ExoTiC-JEDI pipeline", "Tiberius", "Fitting pipeline 1" and "5"). G395H of WASP-39 b: broadband curves by summing 2.725 to 3.716 microns on NRS1 and 3.829 to 5.172 on NRS2;
  "we treated the NRS1 and NRS2 light curves independently to account for differing systematics across the two detectors". One reduction rejects outliers in time at 20 sigma and in space at 6, another in time at 10 and in space at 3; one discarded 14 pixel columns "due to outlier pixels directly on the trace".
- **The JWST pipeline's description of its `white_light` step** (jwst-pipeline.readthedocs.io, read 2026-12-22): "a simple sum of the flux values over all wavelengths", with optional limits, which only NIRISS has by default.
- **No published support** for the exact rule below (5 times the median scatter, 90% of the integrations, 10 sigma). They were chosen on one observation, G395M of programme 1281 (HAT-P-12), where thresholds of 3, 5, 8 and 20 times leave out the same 24 of 1,299 channels and 2 times leaves out 38.
- Not read: how other published pipelines choose the channels of a white-light curve.

## The rule
Per detector (NIRISS: per spectral order, order 1 as before), with F the flux of an integration and channel:
1. **Channels in the band** of the filter the curve is fitted with, so that the limb darkening and the data cover the same wavelengths.
2. **A channel is kept** if it is finite in at least 90% of the integrations, its median m over the visit is positive, and its scatter s (1.4826 x MAD of the differences of successive integrations, over the square root of 2, over m) is under 5 times the median s of the channels that pass the first two. The scatter is of differences
   between neighbours in time, so a transit, which is smooth, does not enter it; neither does the time of the transit, the planet or its depth.
3. **A sample is left out** if it is not finite or is more than 10 s from the level of its integration, which is the median of F/m over the kept channels. The level contains the transit, so the transit is not an outlier.
4. **The curve** is the sum of the samples kept over the sum of m of the same samples: a plain sum where nothing is missing, and without a dip where something is. An integration with less than half of the kept light gets no value.
5. **The error** is the root of the summed squares of the stated `FLUX_ERROR`, over the same sum of m.
6. The result must pass the check the ready-made flux has to pass (positive, scatter under 5%); otherwise the observation is skipped and the reason said, as before.

**Which error goes into the csv:** the stated one if the curve's own scatter (criterion 4) is 0.9 to 2 times its median, else the estimate from the scatter as for ready-made curves. Below 0.9 the stated errors are larger than the noise and the fitted jitter cannot shrink them; above 2 they are not the errors of this curve.

## Acceptance test (written before the runs)
**The curves:** from `jwst_audit*_1222/audit_*.csv`, rows with state `read`, a whole transit, S/N of at least 100, a depth of 0.9 to 1.1 times the expected and under 10 hours (one visit), in the order of `obs_id`, the first of each planet: the first 3 of NIRISS, 2 of NIRCam and 2 of G395H (NRS2) decide. That gives WASP-127 b, WASP-107 b and WASP-52 b
(programme 1201); WASP-80 b and WASP-107 b (1185); GJ 1214 b (1185) and WASP-107 b (1224). The one of G235H and of G140H (WASP-39 b, 8017) and the first of PRISM (TOI-3757 b, 3171) are reported with the same yardstick; if one misses it, the fallback is not used for that mode. No MIRI curve passes the selection.

1. **The depth agrees:** on each deciding curve `curve_depth`, with the same shape, centre and scatter-based errors, gives a depth within 1.2% of the one from MAST's curve. (1.2% is how far apart six published reductions of one NIRISS visit are: Rp/R\* 0.1451 to 0.1460, Feinstein et al. 2023, arXiv:2211.10493.) The photons are the same, so this is no test against noise.
2. **It is no noisier:** the scatter is at most 1.05 times that of MAST's curve.
3. **G395M is readable:** at least 90% of the G395M observations that were not give a curve. Of those with a whole transit predicted and an expected S/N of at least 7.1, at least 80% show it at S/N 7.1 and with 0.75 to 1.25 times the expected depth.
4. **The stated errors are sane** if the scatter is 0.9 to 2 times the median stated error in at least three quarters of all curves scored. If not, no curve uses them.
5. **G395H NRS1** of the two deciding G395H observations is recovered, with a depth within 5% of NRS2's (the bands differ, and so may the depths).
6. **The rule does not see the transit:** a transit of 2% multiplied into a real file leaves the kept channels unchanged and is recovered to 1%.
7. **Only a small csv reaches the disk**, and the bytes read and the seconds are reported for each way of reading.
8. Mutations of the channel rule, the sample rule, the band, the error and the order of the segments fail a test.

## Results (2026-12-22, `validation/jwst/spectra.py`)

| Curve | Channels (left out) | Depth, MAST's | Depth, ours | Ratio | Scatter, ours over MAST's | Scatter over stated error |
|---|---|---|---|---|---|---|
| NIRISS, WASP-127 b | 2,011 (5) | 0.9447 | 0.9449 | 1.0002 | 0.96 | 1.95 |
| NIRISS, WASP-107 b | 2,010 (5) | 0.9356 | 0.9368 | 1.0013 | 0.95 | 2.26 |
| NIRISS, WASP-52 b | 2,008 (5) | 0.9906 | 0.9912 | 1.0006 | 0.99 | 2.78 |
| NIRCam F322W2, WASP-80 b | 1,645 (0) | 0.9080 | 0.9078 | 0.9998 | 1.03 | 4.45 |
| NIRCam F322W2, WASP-107 b | 1,644 (0) | 0.9111 | 0.9110 | 0.9998 | 1.01 | 4.44 |
| G395H NRS2, GJ 1214 b | 2,024 (0) | 0.9509 | 0.9491 | 0.9981 | 0.92 | 0.82 |
| G395H NRS2, WASP-107 b | 2,025 (0) | 0.9001 | 0.8999 | 0.9998 | 0.96 | 0.86 |
| *G235H, WASP-39 b* | 3,289 (14) | 1.0686 | 1.0689 | 1.0002 | 0.89 | 0.80 |
| *G140H, WASP-39 b* | 3,216 (11) | 1.0761 | 1.0760 | 0.9999 | 0.52 | 1.06 |
| *PRISM, TOI-3757 b* | 405 (3) | 1.0071 | 0.9903 | **0.9834** | 0.98 | 1.03 |

Depths are in units of the archive's; the modes in italics did not decide.

1. **Met:** the largest difference on a deciding curve is 0.19% (limit 1.2%).
2. **Met:** the largest ratio is 1.03 (limit 1.05).
3. **Met:** 24 of 24 G395M observations give a curve, scattering by 142 to 219 ppm but for one (TOI-199, 2,286). Of the 16 transits that are predicted whole, 15 have an expected S/N (the S/N over the depth) of at least 7.1, and 14 of these (93%) are at 0.75 to 1.25 of the expected depth. The one outside is TOI-3884 b at 0.748; its other G395M visit
   gives 0.79, and MAST's NIRISS and NRS2 curves of it 0.77 to 0.82, so the archive's depth is what is off. The sixteenth, TOI-178 b at 3.4, is in the same visit as a transit of TOI-178 g.
4. **Met, but it does not hold for every mode:** 29 of 36 curves (81%). All 24 of G395M (1.03 to 1.75) and both of NRS1 (1.00 and 1.16) are inside, but only 3 of the 10 above. NIRCam's stated errors are 4.4 times too small. The check on each curve is therefore needed.
5. **Met:** NRS1 is 0.8% deeper than NRS2 for GJ 1214 b and for WASP-107 b (limit 5%), and scatters less (131 to 134 ppm against 159 to 162 of MAST's NRS2).
6. **Met:** a transit of 2.3% multiplied into all 816 integrations of the HAT-P-12 b file leaves the channels as they were and comes back at 1.0002 times its depth.
7. **Met:** the csv files are 28 to 50 kB for 465 and 816 integrations, and no spectrum is written. The ways of reading are below.
8. **Met:** 32 mutations, all caught (one only after its test was sharpened).

**PRISM missed the depth, so the fallback is not used for it.** The reason, found afterwards: where the two curves are compared point by point they are the same to 0.001% in each sixteenth of the visit, but MAST's has 31 points more than 5 times the scatter from their neighbours (up to 12%), and ours has one; those points move the least-squares depth of MAST's curve.
The yardstick was poor here and the criterion stands as failed. No PRISM curve of MAST's was unusable in the audit, so nothing is lost today.

**Ways of reading** one file of 149 MB (HAT-P-12 b, one try each, on a line whose speed varied by more than two from hour to hour):

| Way | Bytes | Seconds |
|---|---|---|
| ranges from MAST, 8 at a time (what is used) | 25.8 MB | 13 |
| the whole file from MAST into memory | 148.8 MB | 12, 30 at another time |
| `astropy` on `fsspec`, from MAST | 148.8 MB | 116 |
| ranges from the S3 bucket | 25.8 MB | 16 |
| the whole file from the S3 bucket | 148.8 MB | 12 |

Ranges save bytes and memory rather than time. `astropy` reads a table whole whatever the columns asked for, so `fsspec` saves nothing. A PRISM row is so short (60 kB) that ranges would read nearly everything. The 24 G395M observations took 28 to 175 s each (median 64), MAST's own search included; two observations together peaked at 430 MB of memory, and the scoring, which
holds both detectors of the largest G395H file, at about 800 MB.

## Fits

### WASP-39 b, NIRSpec (2026-12-23, `nlive=800`, 5 curves in 5 filters, 186 min): no evidence for or against NRS1
`firefly('WASP-39 b', mission='jwst', jwst_instruments=['NIRSPEC'])` gives a/R\* 11.400 +- 0.018 and i 87.748 +- 0.021 (Carter et al., arXiv:2407.13893: 11.39 +- 0.012 and 87.7369 +- 0.0024), and Rp/R\* 0.14685 +- 0.00039 on NRS1 and 0.14704 +- 0.00035 on NRS2. **The numbers look right and the G395H curves are not fitted:**
both drop by about 0.4 to 0.5% within a few integrations in the middle of the transit, and the model runs between the two levels (residuals of 841 and 736 ppm where neighbouring points scatter by 162 and 240, beta 2.9 and 2.8 in 10-minute bins). It is the mirror tilt that Alderson et al. describe ("a noticeable step in the flux
time-series", mid-transit). NRS2 is MAST's own curve and has it too, so the sum over the channels did not make it. They corrected it with the positions of the trace, by normalising, or with a step function; Firefly has none of these. The orbit most likely comes from G140H and G235H, whose residuals are flat (beta 1.07 and 1.28), and NRS1
agreeing with NRS2 says little where both carry the same step. The verdict was "questionable solution", for the correlated noise.

### Two visits with one whole transit each (criteria written before the runs)
WASP-107 b (G395H, programme 1224: NRS1 beside MAST's NRS2) and HAT-P-12 b (G395M, programme 1281: unreadable without this), `mission='jwst'`, `jwst_instruments=['NIRSPEC']`, `nlive=800`.

- **F1. The curve is fitted:** beta in 10-minute bins of a summed curve is at most 1.5, or at most 1.2 times that of NRS2 in the same visit, and no step or transit shape is seen in its residuals.
- **F2. The detectors agree:** Rp/R\* of NRS1 is within 2.5% of NRS2's for WASP-107 b (5% in depth, as in criterion 5).
- **F3. The planet is the published one:** a/R\* and i are within 3 combined errors of the archive's (within 5% where it gives no error), and Rp/R\* of HAT-P-12 b is within 3% of the archive's.
- **F4. The run is sound:** no traceback, no coefficient beyond 90% of its limit, no curve at a wrong level.

If F1, F2 or F4 fails for a reason that lies in the summed curve, the feature is not released.

**Results (2026-12-23, from the frozen branch, 41 and 21 min):**

| | WASP-107 b, NRS1 | WASP-107 b, NRS2 (MAST's) | HAT-P-12 b, G395M |
|---|---|---|---|
| Rp/R\* | 0.14346 +- 0.00008 | 0.14387 +- 0.00009 | 0.13713 +- 0.00013 (archive 0.1406) |
| a/R\* | 18.097 +- 0.024 (archive 18.001, no error) | shared | 11.732 +- 0.029 (archive 11.779, no error) |
| i | 89.659 +0.049 -0.041 (archive 89.570 +- 0.030) | shared | 88.960 +0.068 -0.064 (archive 89.00 +- 0.40) |
| Residuals, beta in 10 minutes | 133 ppm, **1.67** | 201 ppm, 0.95 | 151 ppm, 1.16 |

- **F1: not met for WASP-107 b, met for HAT-P-12 b.** No step and no transit shape is seen in either, but NRS1's beta is over 1.5 and over 1.2 times NRS2's: bumps of 39 ppm in 10 minutes where white noise would give 23. **They are not made by the sum** (`validation/jwst/rednoise.py`): with the outliers removed another way, each channel clipped in time at 5, 10 or 20 sigma, the curve has the same
  bumps (39 ppm, correlation with ours 0.999 to 1.000), and a plain sum of the same channels has bumps of 47 ppm that go with ours (0.79) under more white noise (226 ppm). Beta divides by the white noise, so the quieter curve gets the higher beta. The blue and the red half of the detector do not share them (0.14, chance gives 0.16). Alderson et al. also found
  systematics that differ between the detectors.
- **F2: met**, 0.3% apart (limit 2.5%).
- **F3: met:** a/R\* within 0.5 and 0.4% (limit 5%), i within 1.6 and 0.1 combined errors, Rp/R\* of HAT-P-12 b 2.5% low (limit 3%).
- **F4: met.**

F1 failed for a reason that does not lie in the summed curve, so the feature is released. What it leaves: the errors of a fit with NRS1 are somewhat too small, since the slow noise is not in the model.

## Decisions
- **Not for PRISM and MIRI** (`_SUMMED` in `firefly/missions/jwst.py`): the first missed the depth, the second could not be compared. Four MIRI observations of the audit stay unreadable, and a fifth that MAST holds in an older layout. G235M is not in the list either, since no public observation of it was in the audit.
- **Only where the ready-made curve is unusable**, so the fits that work today keep their data. The files are 0.1 to 1 GB or more.
- **G395H is two filters, NRS1 and NRS2**, as Alderson et al. fit it: the detectors have their own systematics, and a sum would tie one baseline and one depth to both. NRS2 stays MAST's curve, so today's fits gain a curve and lose nothing. Gratings whose two detectors are both good (G235H, G140H) stay one summed curve.
- **G395M keeps its band**, 2,900 to 5,200 nm.
- **Read by HTTP ranges with `requests`**, which Firefly already depends on. In a row of the table (one integration) time, wavelength, flux and error are 31 of 182 kB, and they are next to each other, the time of a row being at the end of the one before. `fsspec`, `s3fs` and `boto3` are not needed and not added.
- **MAST and not the public S3 bucket:** MAST's product list names the file; the path in the bucket would have to be guessed.

## Expected behaviour
The run says which observation, or which detector, was rebuilt and how many channels were left out. A failure to read the spectra is reported and the run goes on with what is left.

## Verification
`validation/jwst/spectra.py` scores the criteria on independent data (MAST's own sums, and the archive's depths). `tests/test_jwst_spectra.py` reads a cut of a real file from a small web server. Three fits were made (above). **Not checked:** whether the baseline of NRS1 needs more than
a polynomial (Alderson et al. found its systematics differ) is open.

## What would make this wrong
A channel with a steady but false signal (an uncorrected bias) passes the rule and dilutes the transit. Criterion 5 and the depth of G395M against the archive would show it if it is large.
