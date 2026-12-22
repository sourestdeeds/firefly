# Transit timing variations

`fit_ttv=True` fits one mid-time (t0) per transit instead of one ephemeris for the planet, so that the times can be compared
with a linear ephemeris (an O-C diagram) to look for timing variations.

```python
from firefly import firefly, oc, oc_fold

firefly('wasp43b', fit_ttv=True, curve_sample=0.1, seed=43, nlive=800, nprocs=8)
```

- **TESS only.** `fit_ttv` is refused with other missions, and a single ephemeris assumed across missions cannot detect timing
  variations in any case.
- **It forces the SPEARNET archive** for the priors, with the period fixed.
- The zip goes to `firefly/ttv/<fitting_mode>/`, and a summary row to `firefly/data/spear_ttv.csv`.
- After the fit Firefly makes the O-C plots itself (`firefly/plots/oc/<planet>.jpg` and `<planet> long.jpg`) and records their
  statistics in `spear_ttv.csv`: a reduced chi-squared, the significance, the false-alarm probability and the best O-C period, for the
  short-term and the long-term series. If the plot step fails the reason is written to `ttv_traceback.txt` in the run folder, and the
  run still finishes.

## The O-C plots by hand

The zip holds `output_parameters/Complete_results.csv` with one t0 per epoch. Unzip it, then give `oc` a reference mid-time and its
error (days), and `oc_fold` also the period and the planet name, which it uses to read `data_paths.csv`:

```python
oc(t0, t0_err, file='.../Complete_results.csv', exoplanet='WASP-43 b')
oc_fold(t0, t0_err, P, file='.../Complete_results.csv', exoplanet='WASP-43 b')
```

The reference t0, t0_err and P are the values you want the times compared with, for example a published linear ephemeris;
**Firefly does not choose them for you**. `oc` also draws a Lomb-Scargle periodogram, and `oc_fold` folds the O-C on the strongest period.

```{warning}
Read an O-C plot with care. The fitted times are only as good as the curves, and a few transits give a periodogram with nothing in it.
```

The functions are on [the functions page](../reference/functions.md).

## Is the period changing?

Every run measures a mid-time for each curve before the fit, writes them to `mid_times.csv`, and says so if they fit a steadily changing period much better
than a constant one. To ask the same of any set of times:

```python
from firefly import period_change

result = period_change(epochs, times, errors)      # orbit numbers; days, BJD in TDB
print(result.grade, result.sentence())
```

With the 146 published times of WASP-12 b (Ivshina and Winn 2022), the one planet whose orbit is securely known to be shrinking, this prints:

```
changing The period is changing: -29.0 +- 2.8 ms per year (Delta BIC 515; 106 with the errors scaled by 2.17, 103 without the time that matters most; ADR 0053).
```

`grade` is `changing`, `possible` or `constant`. It is given after the errors have been scaled up to fit and with any one time left out, because a single wrong
time from the literature is enough to make a false detection. **Do not mix** a published T0, or the time of several transits stacked together, with single transits, nor HJD
in UTC with BJD in TDB (69 seconds apart). A changing period is not by itself orbital decay: over a few years the precession of an eccentric orbit looks the same. The method follows Adams et al.
2024 ([arXiv:2404.07339](https://arxiv.org/abs/2404.07339)); the tests are in [ADR 0053](../adr/0053-is-the-period-changing.md).
