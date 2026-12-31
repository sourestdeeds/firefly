# Transit timing variations

For a planet on a simple orbit, each transit occurs exactly one period after the last. If another planet is present, its gravity can cause the
transits to arrive slightly early or late, which are known as transit timing variations (TTVs). To search for these, Firefly can fit the time
of each transit separately, and compare them with a constant period.

```python
from firefly import firefly, oc, oc_fold

firefly('wasp43b', fit_ttv=True, curve_sample=0.1, seed=43, nlive=800, nprocs=8)
```

A few points should be noted:

- Only TESS can be used.
- The priors are always taken from the SPEARNET archive, with the period fixed.
- The zip file is saved to `firefly_runs/ttv/<fitting_mode>/`, and a row is added to `firefly_runs/data/spear_ttv.csv`.

## The O-C plots

The difference between the observed and the calculated time of each transit is known as O-C. Once the fit is complete, this is plotted and
saved to `firefly_runs/plots/oc/<planet>.jpg`, with a second plot covering a longer term in `<planet> long.jpg`. The reduced chi-squared, the
significance, the false alarm probability and the strongest period of each are saved to `spear_ttv.csv`.

If the plots cannot be made, the reason is saved to `ttv_traceback.txt`, and the fit still completes.

### Creating the plots by hand

The plots can also be created using a different ephemeris, such as one from a publication. The fitted times are found in
`output_parameters/Complete_results.csv` within the zip file, which should be extracted first.

```python
oc(t0, t0_err, file='.../Complete_results.csv', exoplanet='WASP-43 b')
oc_fold(t0, t0_err, P, file='.../Complete_results.csv', exoplanet='WASP-43 b')
```

Here, `t0`, `t0_err` and `P` are the values to compare with, in days, and must be provided by the user. `oc` also includes a Lomb-Scargle
periodogram, which shows whether the variations repeat, and `oc_fold` folds the data on the strongest period.

Care should be taken when interpreting these plots. The times are only as good as the lightcurves they were measured from, and with only a
few transits, a periodogram has little meaning. All of the arguments are described in [the functions](../reference/functions.md).

## Is the period changing?

A slowly changing period can suggest that the orbit of a planet is shrinking. In every fit, the time of each transit is measured beforehand and
saved to `mid_times.csv`, and a message is printed if a steadily changing period describes them much better than a constant one.

The same test can be applied to any set of transit times:

```python
from firefly import period_change

result = period_change(epochs, times, errors)      # orbit numbers; days, BJD in TDB
print(result.grade, result.sentence())
```

As an example, we can use the 146 published times for WASP-12 b (Ivshina and Winn, 2022), the only planet whose orbit is confidently known to be
shrinking:

```
changing The period is changing: -29.0 +- 2.8 ms per year (Delta BIC 515; 106 with the errors scaled by 2.17, 103 without the time that matters most; ADR 0053).
```

The result is graded as `changing`, `possible` or `constant`. A single incorrect time is enough to produce a false detection, so the errors are first
increased to match the scatter, and the result must hold with any one of the times removed.

For the test to be meaningful, the times must be comparable:

- Use only the times of single transits. A published T0, or a time measured from several transits combined, should not be included.
- Use the same time system throughout. HJD in UTC and BJD in TDB, for example, differ by 69 seconds.

It should also be noted that a changing period does not prove that the orbit is shrinking. Over a few years, the slow rotation of an eccentric orbit
has the same appearance. The method follows Adams et al. (2024, [arXiv:2404.07339](https://arxiv.org/abs/2404.07339)), and the tests made of it are
described in [ADR 0053](../adr/0053-is-the-period-changing.md).
