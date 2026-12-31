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
produced by a fit of WASP-4 b on 25 December 2026, with repeated lines removed and marked `...`.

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
Eccentricity fixed at 0 because it cannot be measured from transits alone, and the archive has no significant value. The errors assume a circular orbit. To fit it, use fit_eccentricity=True.
```

Firefly first generates the priors from the exoplanet archives. The table shows the values passed to TransitFit, where each
prior is either gaussian (with a mean and a standard deviation), uniform (with a lower and an upper limit) or fixed. The
rows beginning with `host_` describe the star, and are used to calculate the limb darkening. How each prior is chosen is
described in [priors](guide/priors.md).

### Lightcurves

```
MAST: 8 TESS light curves for WASP-4 b (TIC 402026209), 120 s cadence, SPOC, sectors 2, 28-29, 69, 96, 103, 105-106.
...
Quality mask 'default': removed 2 of the 120605 cadences with a flux in 8 files. The other 32602 of 153207 (21.3%) were already left empty by the pipeline of the mission (from 7.3% in sector 2 to 38.0% in sector 106).

Splitting up the lightcurves into separate epochs:
Window: 4.8 h (0.15 of the orbit) is kept on either side of each transit, rather than 13.0 h, so that the secondary eclipse and phase curve are not included.
Cut 144 epochs from 8 files: kept 126, discarded 18 with no data within 0.25 x T14 of a predicted transit (sector 2: epochs 9-10, 20; sector 28: epochs 7; sector 29: epochs 8, 10; sector 69: epochs 9; sector 96: epochs 8-9, 13; sector 103: epochs 17; sector 105: epochs 9-10; sector 106: epochs 6, 8, 10, 12, 18).
Light curves: 126 generated, all used.
Levels: each lightcurve is divided by its median and kept within 5% of 1, with detrending limits of +-0.333 of the flux per day.
```

The lightcurves for each TESS sector are then downloaded from MAST, and split into separate transits, or epochs. Only the
data close to each transit are kept, up to a maximum of 0.15 of the orbital period on either side. Any epochs with no data
near the predicted transit are discarded, and are listed in the output. Each lightcurve is then divided by its median, and its
level is kept close to 1 during the fit.

### Ephemeris

```
NASA predicts the transit 1.6 min from ExoClock at the time of the data (0.8 sigma, after increasing the errors). ExoClock is used.
Ephemeris priors: P sigma 1.00e-07 d (the ExoClock error increased by a factor of 2.05); t0 moved by 3020 epochs, from 2456076.1766 to 2460117.6353, to the transit closest to the data.
Ephemeris from the data (122 of 126 curves): P = 1.33823102 +- 4.5e-08 d (archive 1.33823133), T0 = 2460064.10559 +- 3.7e-05.
Priors on P and t0 centred on the ephemeris from the data, with widths of 2.3e-07 d and 1.9e-04 d (5 times its errors, or a minimum value).
```

An error in the published period builds up over time, and can place the predicted transit far from where it is seen in the
data. For this reason, the period and t0 are taken from ExoClock where available, and moved to the transit closest to the
data. The time of each transit is then measured from the lightcurves themselves, and used in place of the archive values if
this provides a more precise period.

### Checking for the transit

```
Transit in the data: TESS, depth 1.00 +- 0.0017 of the expected, S/N 586 from 122 curves, lasting 2.16 h.
```

Before the fit begins, Firefly checks that the transit can be seen in the data at the predicted times. The depth is compared with
that expected from the archive, and the signal to noise ratio (S/N) describes how clearly it stands out, as explained in
[reading the results](reading-results.md#is-the-transit-in-the-data).

### Fitting

```
Passing 126 curves in 1 filter to TransitFit: nlive 800, 8 processes.
Starting transitfit
Running pre-folding retrievals:
Filter 1 of 1
Sampling the batches using 8 processes. Their output is saved in firefly_runs/WASP-4 b/worker_logs.
Sampling batches: 0 of 31 done, 4 running (to 60%), 10:00 elapsed, about 1:06:09 left, 8 processes.
Sampling batches: 0 of 31 done, 8 running (to 94%), 20:00 elapsed, about 1:08:28 left, 8 processes.
...
Sampled 31 batches in 1:32:20 (8 processes).
Folding lightcurves...
P and t0 combined jointly from 31 fits
Folding light curves with these parameters:
P = 1.33823101 ± 3e-08
t0 = 2460064.105595 ± 2.7e-05
Running folded retrievals...
Running batch 1 of 1
  5 fitting parameters, 1 epoch.
Folded fit 64%, 12,013 it, 10:00, 5:35 left, dlogz 36.1 → 0.81.
Sampling done: 17,845 iterations in 16:33, logz -16088.102.
The messages from TransitFit (124 lines) are saved in firefly_runs/WASP-4 b/transitfit.log.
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
Rp/R*           0.15195 +0.00042 −0.00038  0.15200             −0.1 σ
a/R*            5.458 +0.035 −0.042       5.331               +3.0 σ
inclination     88.58 +0.79 −0.57 °       88.05 ± 0.85 °      +0.5 σ
b               0.135 +0.053 −0.075       
P               1.338231 d                
Rp/R*, a/R*, inclination and b: the median of the posterior, with its 16th and 84th percentiles.
σ: both errors are used where the archive provides one (green within 3, amber beyond),
otherwise only that of the fit (dim). The archive gives one published solution, which may be wrong.

Verdict: no inconsistency found.
Not tested: whether another solution fits equally well (a single run cannot show it).

Data location: 
~/transits/firefly_runs/folded/WASP-4 b 
NASA SPOC 25-Dec-2026 02:16:50.zip
A new target has been fully retrieved across all available TESS Sectors.
```

The results are given as the median of the posterior, with separate upper and lower errors, and are compared with the archive. The archive value is one published solution among several, so a
difference of a few sigma does not mean that the fit is wrong. It is, however, a good reason to look at the fit more
closely, as described in [checking a fit](checking-a-fit.md). The verdict states whether Firefly found any sign of a problem, and is
described in [reading the results](reading-results.md#the-verdict).

The function itself returns nothing. All results are saved to the zip file shown at the end of the output.

```{important}
If an error occurs during a fit, it is saved and printed rather than raised, so a script will appear to finish normally.
Before relying on a result, check the output for `Traceback` and look at the folded plot.
```

## The density plot

A number of plots are saved with the results. The density plot shows all of the transits folded together, along with the
fitted model. The example below is from the fit of all 126 transits, and was saved as `firefly_runs/plots/density/WASP-4 b.png`.

![The density plot of WASP-4 b from the run above, with the star and the planet inset](images/density_wasp4b.webp)

The plots, and all other files created by a fit, are described in [reading the results](reading-results.md).
