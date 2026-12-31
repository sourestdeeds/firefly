# Radial velocities

A transit provides the radius of a planet, but not its mass. It is also unable to distinguish between an eccentric orbit and a circular one of a
different size. Both can be determined from the radial velocity of the star, which is its movement towards and away from us as the planet orbits.

With `velocities()`, Firefly will find the public radial velocities for a planet, remove those which are unsuitable, and fit the orbit. This is
separate from the transit fit, and has no effect on it. It can however be used to check the eccentricity in a TESS fit, by setting
[`cross_check=True`](tess.md#eccentricity).

```python
from firefly import velocities

result = velocities('XO-3 b')
```

```
Target: XO-3 b.
Left out 51 velocities within the transit (the Rossiter-McLaughlin effect is not modelled).
Using SOPHIE (33 velocities, NASA Exoplanet Archive: Hebrard et al. 2008 (A&A, 488, 763)).
Using HIRES after August 2004 (11 velocities, NASA Exoplanet Archive: Winn et al. 2009 (ApJ, 700, 302)).
Using HRS (10 velocities, NASA Exoplanet Archive: Johns-Krull et al. 2008 (ApJ, 667, 657)).
Using 2d coude spectrograph (2dCS) (10 velocities, NASA Exoplanet Archive: Johns-Krull et al. 2008 (ApJ, 667, 657)).
Ephemeris from ExoClock (Kokori et al. 2025, arXiv:2511.14407): P = 3.19152416 +- 1.5e-07 d, T0 = 2458691.40475 +- 1.0e-04.
K = 1493.4 ± 9.3 m/s
e = 0.2855 ± 0.0032, w = 346.5 ± 1.3 degrees (the star's; the planet's is 180 away)
A circular transit fit gives 0.9738 ± 0.0065 times the true a/R*
Orbit: eccentric (e is 88.1 times its error and the ln evidence +134.2 (needed: 2.45 and 3.0))
Gravity 191.0 ± 5.2 m/s2, log g 4.281 ± 0.012 (cgs), from K and the transit of Rusznak et al. 2025; the star is not used
Mass 13.42 ± 0.45 Jupiter masses, density 7.24 ± 0.95 g/cm3, with the archive's star
The velocities, the result and a plot are in firefly_runs/velocities/XO-3 b. Please cite: Hebrard et al. 2008 (A&A, 488, 763) (NASA Exoplanet Archive); Johns-Krull et al. 2008 (ApJ, 667, 657) (NASA Exoplanet Archive); Winn et al. 2009 (ApJ, 700, 302) (NASA Exoplanet Archive).
```

```{image} ../images/velocities_xo3b.webp
:alt: The velocities of XO-3 folded on the orbit of its planet, with the residuals against time
:width: 560px
```

The first time it is used, 45 MB of data from HARPS is downloaded. After this, each planet takes around half a minute, or a few minutes for stars
with hundreds of measurements.

## Understanding the output

- `K` is half of the range in the velocity of the star. If this is less than three times its error, it is reported as not detected, and an upper
  limit is given.
- `e` and `w` are the eccentricity and the argument of periastron. The latter is that of the star, as used by batman and TransitFit. Some papers
  give the value for the planet instead, which differs by 180 degrees.
- `A circular transit fit gives ... times the true a/R*` shows how far a/R\* would be wrong if the orbit were assumed to be circular. The factor is
  (1 + e sin w)/sqrt(1 − e²). A fit of the transit alone gives no sign of this, as both orbits fit equally well.
- `Gravity` is the surface gravity of the planet, which depends only on K and the transit, and not on the star. The transit parameters are taken
  from the paper named in the output. As the gravity depends on the square of a/R\*, it is worth checking this value.
- `Mass` and `density` depend on the mass and radius of the star in the archive. The errors on these are assumed to be at least 5% and 4.2%.

## Deciding whether an orbit is eccentric

Noise in the data will always produce a small eccentricity, even where there is none. To avoid false detections, an orbit is only described as
eccentric if all of the following are true:

- The eccentricity is at least 2.45 times its error.
- The evidence favours an eccentric orbit by a factor of 20.
- It cannot be explained by the tide which the planet raises on the star, which has w close to 270 degrees and a similar size to e × K.

If not, then the orbit is described as:

- Circular, if e is below 0.1 with 95% confidence.
- Not determined, if the velocities allow a larger value.
- Not judged, if there are fewer than 30 velocities or 8 nights, or if the other planets in the system could not be removed.

### Reliability

The rule was tested on 61 planets with a published classification, none of which were used to create it. Of these, 19 had enough velocities. None of
the 14 circular orbits were described as eccentric, and four of the 5 eccentric orbits were found, with the other not determined. All 19 values of
K agreed with the published values to within 3 errors.

The errors on e can, however, be too small. For WASP-14 b the result differed from the published value by 4 combined errors, for which no reason was
found, and for HAT-P-2 b w differed by more than 3. It is best to look at the plot, and not to rely on the third digit of e.

## What is left out, and why

Not all velocities are suitable for the fit. The following are removed, with a message printed for each:

- Those measured during a transit, where the planet blocks part of the rotating star and changes the apparent velocity.
- Repeated data, where the same instrument or observations appear more than once. The largest set is kept.
- Instruments with fewer than three velocities, as each requires its own zero point and noise. HARPS is treated as two instruments, before and
  after June 2015.
- Data given in plain Julian dates, if the missing correction for the travel time of light could make a difference.
- Rows which contain a placeholder instead of a velocity.

If the star has other planets which could be seen in the velocities, up to three are removed, assuming circular orbits with the periods in the
archive.

Activity of the star lasting longer than a night is not modelled. For an active star or a small planet, it is best to refer to a dedicated paper.

## Sources

| Source | Data | Terms |
|---|---|---|
| [HARPS RVBank](https://github.com/3fon3fonov/HARPS_RVBank), version 2 | HARPS up to January 2022 (Trifonov et al., 2020, arXiv:2001.05942) | CC0 |
| [HIRES](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/153/208) | Keck up to 2014 (Butler et al., 2017, arXiv:1702.03571), from VizieR | The licence page of VizieR could not be read at the time of writing. Please cite the paper |
| [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/contributed_data.html) | Data from individual papers | Please include their acknowledgement, and cite the paper for each set, as described in [citing](../citing.md) |

DACE is not used, as it could not be reached at the time of writing. If one of the sources is unavailable, this is stated in the output and the others
are used.

## Results

`velocities()` returns a dictionary in which each value is given along with its error. The same values are saved to `firefly_runs/velocities/<planet>/`, as
described in [the output files](../reference/outputs.md). The arguments are described in [the functions](../reference/functions.md#velocities), and
the method in [ADR 0067](../adr/0067-velocities.md).
