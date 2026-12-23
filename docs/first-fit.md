# A first fit

The simplest way to use Firefly is to provide the name of a planet, and leave all other settings at their defaults.

```python
from firefly import firefly

firefly('wasp4b')
```

Targets passed are corrected for basic user input and matched to the closest name in the NASA Exoplanet Archive, such that
'wasp4b' is interpreted as 'WASP-4 b'. If an exact match is not found, the closest alternatives are also printed.

The time taken depends on the number of transits available. The fit shown on this page used 126 transits and took 2 hours
with 8 processes, whereas a planet observed in only a few sectors is considerably quicker. For a first attempt, it may be
useful to fit a random tenth of the lightcurves by setting `curve_sample=0.1`.

## Stages of a fit

The following sections describe each stage of the fit, along with the output printed to the console. The output was
produced by a fit of WASP-4 b on 19 December 2026, with repeated lines removed and marked `...`. Lines which have been added
in later versions are shown [at the end](#output-added-in-later-versions).

### Priors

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
Eccentricity fixed at 0 because a fit of transits alone cannot measure it and the archive has no significant value (ADR 0039, 0066). The uncertainties assume a circular orbit. fit_eccentricity=True fits it.
```

Firefly first generates the priors from the exoplanet archives. The table shows the values passed to TransitFit, where each
prior is either gaussian (with a mean and a standard deviation), uniform (with a lower and an upper limit) or fixed. The
rows beginning with `host_` describe the star, and are used to calculate the limb darkening. How each prior is chosen is
described in [priors](guide/priors.md).

### Lightcurves

```
MAST: 8 TESS light curves for WASP-4 b (TIC 402026209), 120 s cadence, SPOC, sectors 2, 28-29, 69, 96, 103, 105-106.
...
Quality mask 'default': removed 18570 of 153207 cadences (12.1%) in 8 files (from 4.9% in sector 28 to 30.8% in sector 106).

Splitting up the lightcurves into separate epochs:
Window: +-4.8 h (0.15 of the orbit) around each transit, not +-13.0 h: a longer one would hold the secondary eclipse and the phase curve.
Cut 144 epochs from 8 files: kept 126, discarded 18 with no data within 0.25 x T14 of a predicted transit (sector 2: epochs 9-10, 20; ...
Light curves: 126 generated, all used.
```

The lightcurves for each TESS sector are then downloaded from MAST, and split into separate transits, or epochs. Only the
data close to each transit are kept, up to a maximum of 0.15 of the orbital period on either side. Any epochs with no data
near the predicted transit are discarded, and are listed in the output.

### Ephemeris

```
NASA predicts the transit 1.6 min from ExoClock at the data (0.8 sigma, errors inflated): ExoClock kept.
Ephemeris priors: P sigma 1.00e-07 d (ExoClock uncertainty x2.05, as measured in ADR 0025); t0 moved 3020 epochs from 2456076.1766 to 2460117.6353 to sit on the data.
Ephemeris from the data (122 of 126 curves): P = 1.33823102 +- 4.5e-08 d (archive 1.33823133), T0 = 2460064.10559 +- 3.7e-05.
Gaussian priors on P and t0 set at the data ephemeris: sigma 2.3e-07 d and 1.9e-04 d (5 x its errors, with a floor).
```

An error in the published period builds up over time, and can place the predicted transit far from where it is seen in the
data. For this reason, the period and t0 are taken from ExoClock where available, and moved to the transit closest to the
data. The time of each transit is then measured from the lightcurves themselves, and used in place of the archive values if
this provides a more precise period.

### Fitting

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

By default, TransitFit fits the lightcurves in two stages. The lightcurves are first divided into batches, which limits the
number of parameters fitted at once, and each batch is fitted separately to obtain the period and t0. All lightcurves are
then folded using these values, and fitted together to obtain the final parameters.

The line `P and t0 combined jointly` confirms that the results of each batch were combined correctly. If the output reads
`averaged separately` instead, an older method was used, which can be less accurate
([ADR 0022](adr/0022-joint-folding-ephemeris.md)).

### Results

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

Finally, the results are compared with the archive. The archive value is one published solution among several, so a
difference of a few sigma does not mean that the fit is wrong. It is, however, a good reason to look at the fit more
closely, as described in [checking a fit](checking-a-fit.md).

The function itself returns nothing. All results are saved to the zip file shown at the end of the output.

```{important}
If an error occurs during a fit, it is saved and printed rather than raised, so a script will appear to finish normally.
Before relying on a result, check the output for `Traceback` and look at the folded plot.
```

## Output added in later versions

Firefly now checks whether the transit can be seen in the data before the fit begins, and gives a verdict at the end. For
WASP-4 b, these read as follows:

```
Transit in the data: TESS, depth 1.00 +- 0.0017 of the expected, S/N 586 from 122 curves.
```

```
Verdict: no inconsistency found.
Not tested: whether another solution fits equally well (a single run cannot show it).
```

The results are also now given as the median of the posterior, with separate upper and lower errors. The example below used
only 32 of the 126 transits, so the errors are larger than those above.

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

## The density plot

A number of plots are saved with the results. The density plot shows all of the transits folded together, along with the
fitted model. The example below is from the fit of all 126 transits, and was saved as `firefly/plots/density/WASP-4 b.png`.

![The density plot of WASP-4 b from the run above, with the star and the planet inset](images/density_wasp4b.webp)

The plots, and all other files created by a fit, are described in [reading the results](reading-results.md).
