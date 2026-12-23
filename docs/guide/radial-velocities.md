# Radial velocities

A transit gives the size of a planet and not its mass, and it cannot tell an eccentric orbit from a circular one of another size.
The velocity of the star does both. `velocities()` finds the public radial velocities of a planet's host, cleans them, fits the orbit
and says what follows. **It stands by itself: no transit fit uses it or is changed by it**
([ADR 0067](../adr/0067-velocities.md)).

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
The velocities, the result and a plot are in firefly/velocities/XO-3 b. Please cite: Hebrard et al. 2008 (A&A, 488, 763) (NASA Exoplanet Archive); Johns-Krull et al. 2008 (ApJ, 667, 657) (NASA Exoplanet Archive); Winn et al. 2009 (ApJ, 700, 302) (NASA Exoplanet Archive).
```

```{image} ../images/velocities_xo3b.webp
:alt: The velocities of XO-3 folded on the orbit of its planet, with the residuals against time
:width: 560px
```

The first call downloads 45 MB of HARPS velocities, once. After that a planet takes about half a minute, and up to a few minutes for a
star with hundreds of velocities.

## What the lines mean

- **K** is half the range of the star's velocity. When it is under three times its error the line says that it is not detected and gives a limit.
- **e and w.** `w` is the argument of periastron **of the star's orbit**, the convention of batman and TransitFit. Some papers give
  the planet's, 180 degrees away.
- **"A circular transit fit gives ... times the true a/R\*"** is g = (1 + e sin w)/sqrt(1 - e²). A TESS-only fit that assumes a circle fits an
  eccentric transit just as well and returns an a/R\* wrong by this factor.
- **Gravity** needs only K and the transit, not the star. The transit is one paper's, which the line names: check that you believe its a/R\*,
  because the gravity goes as its square.
- **Mass and density** rest on the archive's stellar mass and radius, whose errors are not taken as smaller than 5% and 4.2%.

## Is the orbit eccentric?

A small eccentricity is easily found where there is none, so the orbit is called *eccentric* only if `e` is at least 2.45 times its error, the
evidence favours it by a factor of 20, and it does not look like the tide the planet raises on its star (w near 270 degrees and e K about the size of the
tide). It is *circular* if it is not eccentric and `e` is under 0.1 at 95%, *not determined* if the velocities allow more, and *not judged*
with fewer than 30 velocities or 8 nights, or when the star's other planets cannot be removed.

**How far to trust it.** Of 61 planets with a published classification that the rule had not been made on, 19 had enough velocities. None of the 14 circular ones was
called eccentric; of the 5 eccentric ones four were found and one was not determined. All 19 values of K agree with the published ones within 3 errors.
**The errors on `e` can be too small:** WASP-14 b came out 4 combined errors from its published value, for a reason that was not found, and w of
HAT-P-2 b more than 3. Look at the plot, and do not treat a third digit of `e` as known.

## What is left out, and why

Each of these prints a line:

- velocities within the transit, where the planet covers part of the turning star;
- a second set from the same instrument, or the same observations under another name: the largest set is used;
- an instrument with fewer than three velocities, since each has a zero point and a noise of its own (HARPS before and after June 2015 are two);
- a set in plain Julian dates, if the missing light-travel time could matter;
- rows with a filler in place of a velocity.

The star's other planets are removed with circular orbits at the archive's periods if the velocities could show them, up to three. **Activity that lasts longer than a
night is not modelled**: for an active star or a small planet, read the paper that did.

## Where the velocities come from

| Source | What | Terms |
|---|---|---|
| [HARPS RVBank](https://github.com/3fon3fonov/HARPS_RVBank), version 2 | HARPS to January 2022 (Trifonov et al. 2020, arXiv:2001.05942) | CC0 |
| [HIRES](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/AJ/153/208) | Keck to 2014 (Butler et al. 2017, arXiv:1702.03571), through VizieR | VizieR's licence page could not be read when this was written; cite the paper |
| [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/contributed_data.html) | Files from the literature | Its acknowledgement, and the paper each set is from ([citing](../citing.md)) |

DACE was out of reach when this was written and is not used. A source that does not answer is a line, and the others are used.

`velocities()` returns a dict with every number as (value, error) and writes the same to `firefly/velocities/<planet>/`
([output files](../reference/outputs.md)). The arguments are on [the functions page](../reference/functions.md#velocities).
