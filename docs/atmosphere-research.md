# What atmospheres can tell us of a fit

Asked by the owner on 2026-12-24: could the science of exoplanet atmospheres help to find what is wrong with a fit, or make it more accurate? Seven papers were read for it, in the parts named in `docs/literature.md`. Ideas 1 and 2 became ADR 0079, whose test showed that idea 1 does not find a wrong geometry reliably. The numbers marked "ours" are a first look at saved fits (`validation/atmosphere/scale_heights.py`), made without a test written beforehand.

## The size of an atmosphere, in one number
The scale height is H = k T / (mu g) (Alexoudi et al. 2020, Eq. 2). Rp/R\* can differ between filters by a few times H/R\* and no more. H needs the temperature and the gravity of the planet, which the archive or `velocities()` give, and mu, taken as 2.3 for a gas giant. Ours: H/R\* is 0.0015 for WASP-39 b, 0.0014 for HAT-P-26 b, 0.0003 for HAT-P-36 b and 0.0002 for WASP-43 b.

## The ideas, by what they would give us

| | What it finds | Needs | Verdict |
|---|---|---|---|
| **1. Filters whose radii differ by more than an atmosphere can make** | A bad filter, a wrong limb darkening, foreign light, a fit that has not converged | Two filters, T and g | **Worth building, as a check** |
| **2. How far an uneven atmosphere can move the mid-time** | Whether an offset in time between filters can be real | The same | **Worth building**, a line in the timing warning |
| **3. A slope of the radius from blue to red** | A wrong impact parameter | Three filters or more in the optical | Worth a test |
| **4. Spots that the planet does not cross** | A biased radius for M dwarfs | The type of the star | A note for M dwarfs |
| **5. Light of the planet's night side** | A depth too small in the infrared | A phase curve | Too small but for MIRI |
| **6. A prior that ties the radii of the filters together** | More accurate radii for weak filters | 1 to be trusted first | Not now: it would hide what 1 finds |

### 1. Radii that no atmosphere can explain
Features of real atmospheres are small: the water band has a middle size of 1.8 +- 0.3 H in Stevenson 2016, and Brande et al. 2023 speak of attenuation "up to 6 scale heights" for Neptunes. Different instruments can disagree by more: Yip et al. 2020 find over 1,100 ppm between HST and VLT for WASP-96 b, and warn that "compatibility of instruments should not be assumed".

**Ours:** 134 filters of saved joint fits (many of them runs of the same data), each against the best measured one of its fit. Nine differ by over 5 H and 3 errors:

| Filter | Off by | a/R\* of that fit | What is known of it |
|---|---|---|---|
| WASP-39 b, PRISM, three fits | -9.5 to -10.9 H | | Its points scatter by 1.0%, five times as much as MIRI's and 20 times or more as the others' (ADR 0005) |
| HAT-P-26 b, g and R from the ground | +15.7 and +11.0 H | 7.32 | **The geometry is wrong:** 12.51 is published |
| HAT-P-26 b, g | +6.8 H | 9.75 | Wrong as well |
| HAT-P-26 b, R | +6.4 H | 11.77 | Somewhat low |
| HAT-P-26 b, I | +5.5 H | 12.28 | Near the published value |
| HAT-P-26 b, z | +6.0 H | 12.46 | **The geometry is right:** the ground data, or a false alarm |

So it finds a wrong geometry as well as a bad curve, and the worst fit stands out most. One or two of the nine may be false alarms at 5 H.

**On published values:** Janiak et al. 2026 have radii of HAT-P-36 b in Johnson R and Sloan r that differ by 28 H, and their TESS radius is 33 H under that of Sloan i. That planet is heavy and its H is small, so no atmosphere comes near it. The check would have pointed at that fit, as the duration of its transit did (ADR 0071).

**What is not known:** how many H is too many. No paper that was read gives a limit for broad bands. It needs a test on filters that are known to be good.

### 2. Offsets in time
The morning and evening sides of a hot planet can differ in size, and a fit with a round planet then puts the mid-time off. Murphy et al. 2024 derive by how much: 1 to 10 s for a difference of one or two scale heights, and by the relation they print some 25 s for five for WASP-39 b. Our own estimate for WASP-39 b is 4.0 s for each H, a fifth less, since it left out part of their formula (corrected in ADR 0079); 3.7 s for HAT-P-26 b, 0.6 for HAT-P-36 b, 0.4 for WASP-43 b.
- **It tells us what is not an atmosphere.** TESS and JWST differ by 40 s in the joint fit of WASP-39 b of today: 10 H, so something else.
- **It gives a floor** for JWST: an offset of a few seconds may be real, however many errors it is, and should not be called a fault.

### 3. A slope that shows a wrong impact parameter
Alexoudi et al. 2020 fit transits with b held at a wrong value: the radius shifts more in the blue, where the limb darkening is strong, and the spectrum gets a false slope of one scale height and more, steeper for larger b. The sign of the slope is the sign of the error. In a joint fit all filters share b, so a slope from g to z that no atmosphere needs would point at b. Whether our errors are small enough to see it is open, but the table above points that way: HAT-P-26 b's g and R radii come out large in the fits whose geometry is wrong.

### 4. Spots
Rackham et al. 2018: spots and faculae that the planet does not cross change the depth, for M dwarfs by "more than 10x" what the atmosphere of a rocky planet does. Nothing in a light curve shows it. For a host under about 4,000 K the errors of Rp/R\* are too small, and we could say so.

### 5. The night side
Kipping and Tinetti 2010: the light of the planet's own night side makes a transit shallower by about 1e-4 in the middle infrared. In the visible it is nothing: at most 0.8 ppm for HAT-P-7 b, one of the hottest planets. It could matter for MIRI and for nothing else we fit.

## What I would do
Idea 1 first, with 2 beside it, since both need the same number H: a check after a fit of two filters or more, that names a filter whose radius is too far from the others. Its test: injected filters with known radii, the filters of our good fits and of our bad ones, and spectra that were published. The limit is chosen on some of them and tried on others. It says something and changes nothing, as every check here.
