# WASP-43 b: Firefly fits in three modes, compared with the SPEARNET paper

WASP-43 b was fitted with `mission='tess'`, `mission='jwst'` and
`mission=['tess', 'jwst']`, and the results compared with the SPEARNET analysis of the
same planet (A-thano et al., arXiv:2604.05907, which also uses TransitFit with TESS and
JWST). This is a single run of each mode, so read it as a consistency check and not as
a measurement. See `docs/jwst-fitting-research.md` for the method review and
`docs/jwst-fitting-research.md#how-our-fits-compare` for the WASP-39 b equivalent.

## Summary

- All three fits completed with no errors, and every folded transit is centred at
  phase 0 with flat residuals.
- The **joint TESS + MIRI fit** gives a/R* = 4.857 ± 0.027 and i = 82.14° ± 0.11, which
  is close to the paper's weighted mean over its four datasets (4.845 ± 0.003 and
  82.12° ± 0.01). The period, 0.81347405 d, matches the paper's linear ephemeris
  (0.81347406 d) to 1e-8 d.
- The two single-mission fits bracket the paper's per-dataset values instead of matching
  them: our TESS-only fit is slightly below the paper's TESS values, and our MIRI-only
  fit is slightly above the paper's JWST values. They differ from each other by about
  2 sigma in a/R* and in inclination (on our own errors).
- The paper's quoted errors are much smaller than ours, and look optimistic next to the
  spread between its own datasets and older published values, so "differs by N sigma of
  the paper" should not be over-read.

## What was run

| | TESS only | MIRI only | TESS + MIRI |
|---|---|---|---|
| Command | `mission='tess'` | `mission='jwst'`, `jwst_instruments=['MIRI']` | `mission=['tess', 'jwst']`, `jwst_instruments=['MIRI']` |
| TESS data | SPOC 120 s, sectors 9, 35, 62, 89, 100 | none | as TESS only |
| TESS curves | 14 of 138 (10% sample, seed 43) | none | 14 of 138 |
| JWST data | none | MIRI LRS P750L, programme 1366, 1 transit curve | same curve |
| nlive | 800 | 800 | 800 |
| Error handling | as before | `error_scaling` on, LDTk uncertainties x10 | same |
| Processes | 8 | 1 | 8 |

Differences from the paper that matter for the comparison:
- The paper used TESS sectors 9, 35, 62 and 89. Sector 100 is included here.
- Only 10% of the TESS transits were fitted, to keep the run feasible (WASP-43 b has a
  0.81 d period, so there are 138 transits).
- The paper used its own Eureka! reductions of the MIRI data. Here the MAST stage 3
  white-light product (`_whtlt`) is used, which sums over all wavelengths and has no
  documented validation.
- The paper fitted each dataset separately with priors of a/R* uniform 4 to 6 and
  i uniform 80 to 84, took a weighted mean, and then fixed those values. Firefly uses
  archive-based priors (a and i Gaussian with 20% widths) and fits TESS and MIRI in one
  TransitFit run in the joint mode.
- NIRSpec was not used. The programme 1224 NIRSpec white-light file has an unusable
  NRS1 detector (negative flux, about 100% scatter), so the observation is skipped.

## Results

| Mode | a/R* | i (deg) | Rp/R* | P (d) |
|---|---|---|---|---|
| TESS only | 4.772 ± 0.045 | 81.84 ± 0.18 | 0.1581 ± 0.0005 | 0.8134741 |
| MIRI only | 4.894 ± 0.035 | 82.29 ± 0.14 | 0.1572 ± 0.0004 | prior-dominated |
| TESS + MIRI | 4.857 ± 0.027 | 82.14 ± 0.11 | 0.1578 ± 0.0008 (TESS), 0.1574 ± 0.0004 (MIRI) | 0.8134740 |

The MIRI-only period is set by the narrow archive-based prior and is not a measurement.
The errors are Firefly's and are probably too small (red noise and ramps are not
modelled).

## Comparison with the paper and other published values

Per-dataset results from A-thano et al. (arXiv:2604.05907). These were read from the
paper's text by a research agent; the arXiv id and title were checked, the numbers were
not independently re-read.

| Source | a/R* | i (deg) |
|---|---|---|
| Paper, TESS | 4.83 ± 0.02 | 82.03 ± 0.06 |
| Paper, JWST (MIRI) | 4.839 ± 0.004 | 82.04 ± 0.02 |
| Paper, HST | 4.896 ± 0.005 | 82.35 ± 0.02 |
| Paper, ground | 4.799 ± 0.005 | 81.89 ± 0.02 |
| **Paper, weighted mean** | **4.845 ± 0.003** | **82.12 ± 0.01** |
| Gillon et al. 2012 (arXiv:1201.2789) | 4.918 +0.053/-0.051 | 82.33 ± 0.20 |
| **This work, TESS only** | 4.772 ± 0.045 | 81.84 ± 0.18 |
| **This work, MIRI only** | 4.894 ± 0.035 | 82.29 ± 0.14 |
| **This work, TESS + MIRI** | 4.857 ± 0.027 | 82.14 ± 0.11 |

Also read from the papers: Hellier et al. 2011 (arXiv:1104.2823) i = 82.6 +1.3/-0.9;
Gillon et al. 2012 Rp/R* = 0.15945 (I+z' and Gunn r bands); the paper's ground-based
Rp/R* of 0.1600, 0.1618 and 0.1613 (I+z', r', g'). The NASA Exoplanet Archive page
lists a/R* = 4.927 and i = 82.345 from Weaver et al. 2020 (not read directly). The paper's
Rp/R* for TESS and JWST was not obtained.

Reading the table:
- Our TESS-only fit sits below the paper's TESS fit (a/R* by 0.06, i by 0.19 degrees),
  and our MIRI-only fit sits above the paper's JWST fit (by 0.06 and 0.25 degrees). The
  paper's own datasets span 4.80 to 4.90 in a/R* and 81.9 to 82.35 in inclination, so
  these offsets are about the size of the spread between datasets.
- The joint fit lands between our two single-mission fits and agrees with the paper's
  weighted mean to 0.01 in a/R* and 0.02 degrees in inclination. The paper's own method
  takes a weighted mean of separate fits. This agreement is encouraging but one planet
  and one run, and the paper's tiny errors make it hard to quote a significance.
- Our Rp/R* (about 0.157 to 0.158) is slightly below the optical-band values (0.160 to
  0.162 for ground, 0.15945 for Gillon). That is plausible for red-optical and
  mid-infrared bands, but band dependence was not tested.
- The period matches the paper's linear ephemeris. The MIRI-only period is set by the
  prior, so only the TESS-only and joint values carry information.

## Plots

For each fit there is a folded plot (the detrended, normalised data folded on the
period, the best-fit model in black, binned data in red, residuals below) and a density
plot (the same points coloured by local density, with the residual histogram). In a good
fit the transit is centred at phase 0, the baseline is flat at 1, and the residuals show
no structure.

### TESS only

![TESS folded](images/wasp43b_tess_folded.webp)
![TESS density](images/wasp43b_tess_density.webp)

Fourteen transits folded together. The residuals are flat and the model follows the
ingress and egress.

### MIRI only

![MIRI folded](images/wasp43b_miri_folded.webp)
![MIRI density](images/wasp43b_miri_density.webp)

A single transit from a long phase-curve visit. A few outlying points (down to about
-4%) are not clipped and sit outside the transit, so they do not drive the fit. The
fitted jitter is 8.4e-4 of the flux, larger than for the NIRISS WASP-39 b curve, which
fits the noisier MIRI data.

### TESS + MIRI, filter 0 (TESS)

![Joint TESS folded](images/wasp43b_joint_tess_folded.webp)
![Joint TESS density](images/wasp43b_joint_tess_density.webp)

### TESS + MIRI, filter 1 (MIRI)

![Joint MIRI folded](images/wasp43b_joint_miri_folded.webp)
![Joint MIRI density](images/wasp43b_joint_miri_density.webp)

In the joint fit both filters share one period, t0, a/R* and inclination and have their
own Rp/R* and limb darkening. Both panels are centred at phase 0, which is the check that
a single ephemeris is adequate across the two datasets for this target. The density
plots are made per filter and never pooled, because the scatter and cadence differ
between missions.

## Caveats and what was not checked

- One run per mode, one random sample of TESS curves (seed 43). Different samples will
  move the TESS-only values by roughly their quoted errors; this was not tested.
- Uncertainties are probably too small. The jitter term and the 10x limb-darkening
  inflation help, but red noise, ramps and tilt events are not modelled.
- The MIRI curve is one transit from a phase-curve visit processed by the MAST
  pipeline. The paper used 11 Eureka! light curves, so the data are not equivalent.
- The 2-sigma tension between our TESS-only and MIRI-only fits is within what the
  unmodelled noise could produce and within the spread of the paper's own datasets, but
  its cause was not investigated.
- Published values were read by research agents, with the limits described in
  `docs/jwst-fitting-research.md`. Bell et al. 2024 (the JWST MIRI paper), Stevenson 2014
  and Scandariato 2022 were not read.
- The joint fit assumes one ephemeris across the TESS and MIRI data. The TESS data span
  2019 to 2026, and no TTV or period-drift test was done here.

## Suggested next steps

1. Repeat the TESS-only and joint fits with different random samples (or all 138
   curves) and report the spread, to separate sampling noise from real differences.
2. Drop sector 100 so the TESS data match the paper's (sectors 9, 35, 62 and 89), and
   compare.
3. Use more than one MIRI transit, and consider the Eureka! light curves the paper used.
4. Support NIRSpec by handling a bad detector with a per-detector bandpass, so
   programme 1224 can be included.
5. Look at the tension between TESS-only and MIRI-only by fitting each with the other's
   a/R* and inclination fixed.
6. Run the TTV-style check from the paper: fit per-epoch mid-times in the joint fit.

## Rerun on TransitFit 4.3.0 with the rewritten code (2026-12-06)

Two runs on WASP-43 b with the object-oriented Firefly and TransitFit 4.3.0
(`6bb8ce9`): `mission='tess'` (normal) and `fit_ttv=True`. Both used SPOC 120 s,
sectors 9, 35, 62, 89 and 100, `curve_sample=0.1` (14 of 138 curves), `nlive=800` and
4 processes. The curve sample is unseeded, so these are different curves from the
table above, and the sampler is unseeded too. The `firefly/Exception/` zips in the
run folders are from attempts that MAST errors and a missing `__main__` guard killed,
not from the final runs.

| | a/R* | i (deg) | Rp/R* | P (d) |
|---|---|---|---|---|
| Normal, rewritten code, 4.3.0 | 5.19 ± 0.91 | 77.9 ± 2.5 | 0.087 ± 0.046 | 0.814265 |
| Normal, old code, 4.3.0 (same settings) | 1.10 ± 0.06 | 0.007 ± 0.56 | 0.175 ± 0.047 | 0.814109 |
| TTV, rewritten code, 4.3.0 | 4.860 ± 0.064 | 82.25 ± 0.26 | 0.1573 ± 0.0007 | 0.8134742 (fixed) |
| Paper, TESS (arXiv:2604.05907) | 4.83 ± 0.02 | 82.03 ± 0.06 | | |
| Paper, linear ephemeris | | | | 0.81347406 ± 1e-8 |

**The normal fit failed, in both the old and the rewritten code.** The folded plot
shows transits scattered over every phase, the periods are 1 sigma of the period prior
away from the right value, and the geometry is nonsense. The two codes wrote
identical prior tables: P Gaussian with sigma 8.1e-4 d, and t0 sigma 0.007 d at the
2010 archive epoch, about 3,000 orbits before sectors 9 to 100. A period error of one
sigma moves the transits by days at the data, so the sampler can land anywhere. The
earlier 3.4.1 run did not fail like this, but one success and two failures on
unseeded samples do not show that 4.3.0 is worse. This is the known weakness of the TESS path
(see CLAUDE.md): the multi-mission path already moves t0 to the data and narrows P.
Do not use the normal-mode numbers above: they are the failed runs, and the section
below has the reruns after the fix (ADR 0004).

**The TTV fit ran end to end.** P is fixed at the SPEARNET value, so a/R* and i are from a
fit with a fixed period, and the comparison with the paper's TESS values (about 0.5
sigma on a/R* and 0.9 sigma on i, from our errors) is an agreement
check, not a measurement. The 14 per-epoch mid-times scatter by 21 s about their mean, with a mean error of
16 s, and the weighted mean is 23 s from the archive t0. A chi-squared about a constant
is 1.8 per degree of freedom (13), so there is mild excess scatter. A weighted linear
fit against epoch (epochs 3712 to 6829) gives a slope of -0.0056 ± 0.0039 s per
orbit, which is -17 ± 12 s over the baseline and not significant, and it lowers
chi-squared per degree of freedom only from 1.78 to 1.76. So the excess scatter is not
a linear drift. P was fixed at 0.8134742 d, 1.7e-7 d longer than the paper's
0.81347406 d; if the paper's period is right, the times should drift by -0.014 s per
orbit (-45 s over the baseline). The data are 2.3 sigma from that, and 1.4 sigma from
no drift, so they cannot tell the two apart. This is not comparable with the paper's reduced
chi-squared of 18.8 (186 degrees of freedom) for a linear fit to 188 times, which
came from different data and a different likelihood. The paper reports no significant orbital
decay (dP/dE = -3 +1/-1 x 10^-11 d per orbit; both statements read from the arXiv
HTML text through a summarising fetch tool, not from the PDF). The short-term O-C
could not be computed (the curves span years, which leaves the periodogram no
frequencies); the long-term O-C plot was written. This run was made before the change that records
a failed short-term O-C as NaN, so its `spear_ttv.csv` row holds 0.0 for those
columns; read them as missing.

What this checks: the TTV path (SPEARNET archive, per-epoch t0, O-C summary and zip)
runs end to end on the rewritten code under pandas 3. What it does not: a per-epoch
timing precision comparison with the paper, which would need all the transits and the
paper's own table.

Both WASP-43 b runs here, and the WASP-39 b runs in ADR 0001, ran on commit `9b1acf5`.
The later commits change only the MAST retry, the no-TIC case, the zip path in the
success message and docstrings, none of which changes a fit.

## Normal mode after the prior fix (ADR 0004, 2026-12-06)

The TESS path now moves the t0 prior to the data and narrows P, as the joint path
does. Two runs of `mission='tess'` (SPOC 120 s, 14 of 138 curves each time, different
curves, `nlive=800`, 4 processes), TransitFit 4.3.0:

| Run | a/R* | i (deg) | Rp/R* |
|---|---|---|---|
| A | 4.868 ± 0.068 | 82.22 ± 0.27 | 0.1573 ± 0.0008 |
| B | 4.824 ± 0.059 | 82.02 ± 0.24 | 0.1586 ± 0.0007 |
| Paper, TESS | 4.83 ± 0.02 | 82.03 ± 0.06 | |

Both agree with the paper's TESS values within their errors (0.6 sigma at most on
a/R* and 0.7 sigma on i, from our errors); folded panels are centred at phase 0.
P comes out at 0.813474 d, but its prior is now 1e-6 d wide, so that is not a
measurement. The two runs differ by 0.5 sigma in a/R*, which is the spread to expect
from different curve samples. Each is a single unseeded run.
