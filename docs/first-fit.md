# Your first fit

```python
from firefly import firefly

firefly('wasp4b')
```

Nothing further is required. The target is corrected for basic user input and matched to the closest NASA Exoplanet
Archive name, so that `wasp4b` is interpreted as `WASP-4 b` (if the match is not exact, the run says which names were
close). For a TESS-only fit the defaults perform every other step.

A planet with many TESS sectors is a long fit. The run below used 126 transit curves, which were sampled in 31 batches
in the first stage and then fitted together in a final folded stage, with 8 processes, and took 2 hours. A planet with
few sectors is considerably quicker, and `curve_sample=0.1` fits a random tenth of the curves, which is suitable for a
first attempt.

## What a run does

The console draws a rule between the stages. Everything below is real output from a fit of
WASP-4 b (a run on 2026-12-19, before 0.38; a current run also prints the lines of section 6; the home folder is replaced by `~`, and lines that repeat are left out and marked `...`).

### 1. The priors

```
Target: WASP-4 b.

Priors generated from the NASA Archive for WASP-4 b (TIC 402026209).

+-------------+----------------+--------------+--------------+----------+
| Parameter   | Distribution   |      Input A |      Input B |   Filter |
|-------------+----------------+--------------+--------------+----------|
| P           | gaussian       |    1.3382313 | 0.0013382313 |          |
| t0          | gaussian       | 2456076.1766 |        0.007 |          |
| a           | gaussian       |      0.02261 |     0.004522 |          |
| inc         | gaussian       |        88.05 |        17.61 |          |
| w           | fixed          |           90 |              |          |
| ecc         | fixed          |            0 |              |          |
| rp          | uniform        |  0.076001569 |   0.22800471 |        0 |
| t14         |                |     129.9888 |              |          |
| host_T      |                |         5436 |        271.8 |          |
| host_z      |                |        -0.05 |         0.04 |          |
| host_r      |                |        0.912 |       0.0456 |          |
| host_logg   |                |        4.472 |       0.2236 |          |
+-------------+----------------+--------------+--------------+----------+
a = 0.02261 AU is a/R* = 5.33 for a host radius of 0.912 solar radii.
Ephemeris from ExoClock (Kokori et al. 2025, arXiv:2511.14407): P = 1.33823133 +- 2.1e-08 d, T0 = 2456076.17664 +- 1.8e-05.
Eccentricity fixed at 0 because a fit of transits alone cannot measure it (ADR 0039). The uncertainties assume a circular orbit. fit_eccentricity=True fits it.
```

The table is what TransitFit is given: each row is a prior (`gaussian` with its mean and width, `uniform` with its
limits, or `fixed`), and the `host_` rows are the star's values, from which limb darkening is computed. How each is
chosen is on [the priors page](guide/priors.md).

### 2. The light curves

```
MAST: 8 TESS light curves for WASP-4 b (TIC 402026209), 120 s cadence, SPOC, sectors 2, 28-29, 69, 96, 103, 105-106.
...
Quality mask 'default': removed 18570 of 153207 cadences (12.1%) in 8 files (from 4.9% in sector 28 to 30.8% in sector 106).

Splitting up the lightcurves into separate epochs:
Window: +-4.8 h (0.15 of the orbit) around each transit, not +-13.0 h: a longer one would hold the secondary eclipse and the phase curve.
Cut 144 epochs from 8 files: kept 126, discarded 18 with no data within 0.25 x T14 of a predicted transit (sector 2: epochs 9-10, 20; ...
Light curves: 126 generated, all used.
```

Each TESS sector is cut into one curve per transit (an "epoch"). The window is capped at 0.15 of the orbital period either
side (ADR 0037), and epochs with no data near the predicted transit are discarded, with the list.

### 3. The ephemeris check

```
NASA predicts the transit 1.6 min from ExoClock at the data (0.8 sigma, errors inflated): ExoClock kept.
Ephemeris priors: P sigma 1.00e-07 d (ExoClock uncertainty x2.05, as measured in ADR 0025); t0 moved 3020 epochs from 2456076.1766 to 2460117.6353 to sit on the data.
Ephemeris from the data (122 of 126 curves): P = 1.33823102 +- 4.5e-08 d (archive 1.33823133), T0 = 2460064.10559 +- 3.7e-05.
Gaussian priors on P and t0 set at the data ephemeris: sigma 2.3e-07 d and 1.9e-04 d (5 x its errors, with a floor).
```

The period and mid-time priors start from ExoClock's ephemeris, are moved to the transit nearest the data, and
are then centred on an ephemeris measured from the curves themselves when that measures the period better than the archive.

### 4. The fit

```
Passing 126 curves in 1 filter to TransitFit: nlive 800, 8 processes.
Starting transitfit
Running pre-folding retrievals:
Filter 1 of 1
Sampling the batches in 8 processes; what they print is in firefly/WASP-4 b/worker_logs.
Sampling batches: 3 of 31 done, 25:27 elapsed, 8 processes.
...
Sampled 31 batches in 1:41:21 (8 processes).
Folding lightcurves...
P and t0 combined jointly from 31 fits
Folding light curves with these parameters:
P = 1.338231 ± 3e-08
t0 = 2460064.105601 ± 2.8e-05
Running folded retrievals...
Running batch 1 of 1
  5 fitting parameters, 1 epoch.
Sampling done: 17,826 iterations in 8:01, logz -16082.874.
TransitFit's own messages (125 lines) are in firefly/WASP-4 b/transitfit.log.
```

TransitFit's default `folded` mode runs in two stages. First each curve is fitted on its own in batches (so many parameters
are never sampled at once), which gives a period and mid-time for the planet. Then every curve is folded on that
ephemeris and fitted together with the geometry shared. The line "combined jointly" confirms that the period and t0 were combined with their correlation;
"averaged separately" means the older method ran ([ADR 0022](adr/0022-joint-folding-ephemeris.md)).

### 5. The result

```
                fit                       archive (NASA)      difference
Rp/R*           0.15220 ± 0.00040         0.15200             +0.5 σ
a/R*            5.442 ± 0.037             5.331               +3.0 σ
inclination     88.35 ± 0.63 °            88.05 ± 0.85 °      +0.3 σ
b               0.157 ± 0.059             
P               1.338231 d                
σ: both errors added where the archive gives one (green within 3, amber beyond);
otherwise the fit's alone, dim. The archive's value is one published solution, not the truth.

Data location: 
~/transits/firefly/folded/WASP-4 b 
NASA SPOC 19-Dec-2026 09:05:47.zip
A new target has been fully retrieved across all available TESS Sectors.
```

The final block puts the fit next to the archive's values. **The archive's value is one published solution, not the
truth**. A difference of a few sigma is therefore a reason to examine the fit ([checking a fit](checking-a-fit.md)), and
is not proof that either the fit or the archive is wrong. `firefly()` returns nothing: the results are in the zip and the
run folder.

```{important}
`firefly()` catches exceptions during the fit and archives them, so an exit code of 0 proves nothing. Look for
`Traceback` in the output and look at the folded plot before calling a fit good.
```

### 6. What a current run adds

Since 0.43 a run says before the fit whether the transit is in the data, since 0.38 it ends with a verdict, and since 0.52 the results block shows the median of the posterior with an error on each side. For WASP-4 b, from later runs:

```
Transit in the data: TESS, depth 1.00 +- 0.0017 of the expected, S/N 586 from 122 curves.
```

```
Verdict: no inconsistency found.
Not tested: whether another solution fits equally well (a single run cannot show it).
```

The results block of a run of 0.52.0 on 32 of the 126 transits, so with wider errors than above:

```
                fit                       archive (NASA)      difference
Rp/R*           0.15173 +0.00076 −0.00062 0.15200             −0.4 σ
a/R*            5.401 +0.060 −0.080       5.331               +0.9 σ
inclination     88.19 +1.08 −0.84 °       88.05 ± 0.85 °      +0.1 σ
b               0.171 +0.076 −0.100       
P               1.3382309 d               
Rp/R*, a/R*, inclination and b: the median of the posterior, with its 16th and 84th percentiles.
σ: both errors added where the archive gives one (green within 3, amber beyond);
otherwise the fit's alone, dim. The archive's value is one published solution, not the truth.
```

What these mean, and what they cannot tell, is in [reading the results](reading-results.md).

The density plot of the same run (`firefly/plots/density/WASP-4 b.png`), in which the 126 transits are stacked on one phase axis:

![The density plot of WASP-4 b from the run above, with the star and the planet inset](images/density_wasp4b.webp)

The files that a run leaves behind are described in [reading the results](reading-results.md).
