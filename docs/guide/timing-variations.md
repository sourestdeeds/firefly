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
