# 0036: The star and the planet on the density figure

- Status: **Proposed** (2026-12-17); built on `feat/density-star-planet`, draft PR
- Date: 2026-12-17

## Feature
Every density figure gets (1) the model's contact lines t1 and t4, muted, and (2) an inset of the host star with the planet on its chord at mid-transit,
to scale, with the dashed contact circles, the sizes in solar and Jupiter units, the star's temperature and an estimate of the planet's class.
(A second figure per filter, `<planet> system.png`, was built and then dropped at the owner's request: see Round 4.)
This is the design the owner accepted on 2026-12-13 (prototype of that date), plus the class label, the temperature colour and the orbit, asked for on 2026-12-17.
Drawing only: no fit changes, nothing is measured that was not.

## What each element is (the rule: every element says which it is)
| Element | Source |
|---|---|
| star disc, limb darkening (u1, u2), planet disc at Rp/R*, chord at b, contact circles, projected orbit, e and w | **the fit** (`summary_output.csv`, fitted values, never priors) |
| b | formula b = a cos i (1-e^2)/(1+e sin w), from the fit's values |
| R*, Teff, M*, planet mass | **the NASA archive** (labelled "(archive)") |
| star colour | **illustrative**: a blackbody at the archive Teff, Planck through the CIE 1931 colour matching functions (analytic fit of Wyman, Sloan & Shirley 2013, JCGT, **not read**; its coefficients were checked against blackbody chromaticities: 6500 K gives x,y 0.313, 0.324 and 3000 K 0.436, 0.405), linear sRGB. The limb is made redder as well as dimmer: decoration |
| planet class and colour | **illustrative**, labelled "estimate from mass" or "from radius" |
| the star's reflex orbit | archive masses; **drawn larger than life by the factor printed on the figure** |

## Planet class (papers read, 2026-12-17, raw PDF text)
- With a mass: **Chen & Kipping 2017, arXiv:1603.08614**, Table 1: Terran to Neptunian at 2.04 (+0.66, -0.59) M_earth, Neptunian to Jovian at 0.414 (+0.057, -0.065) M_Jup. Within the 68% interval of a
  boundary the label is that boundary, not a class. The archive mass of a transiting planet is close to the true mass (sin i near 1).
- Without a mass: **Fulton et al. 2017, arXiv:1703.10375** (abstract and Section 1): a deficit of close-in planets at 1.5 to 2.0 R_earth. Under 1.5 R_earth "rocky", 1.5 to 2.0 "radius-gap", above 2.0 "gas-rich" (no published radius boundary
  between Neptune-like and Jupiter-like was read, so none is drawn).
- Also read for context, **not** used for a rule: Rogers 2015 arXiv:1407.4457 (raw).

## Temperature tint (added 2026-12-17)
T_eq = Teff sqrt(R*/2a) (1-A)^(1/4) with A = 0 and heat shared over the whole planet (the upper end), from the archive Teff and the fit's a/R*; the Earth gives 278 K. Thresholds **from papers read**: Sudarsky et al. 2003 (arXiv:astro-ph/0210216), Class IV above about 900 K (alkali lines dominate the visible spectrum) and Class V above about 1400 K (silicate and iron clouds); Parmentier et al. 2018 (arXiv:1805.00096), ultra hot above a dayside 2200 K. Class IV planets are drawn darker and bluer (Evans et al. 2013, arXiv:1307.3239, found HD 189733b blue, one planet); from 1400 K the picture mixes in the blackbody colour of T_eq, with weight rising from 0 at 1400 K to 1 at 2200 K. **The ends are published, the ramp and the colours are not: illustrative.**

## Natural pictures (added 2026-12-17)
The star has faint granulation on its limb-darkened disc, the planet is a lit sphere with the pattern of its class (bands for a gas giant, soft bands for an ice giant, mottling and craters for rock) and a thin atmosphere at the limb for gaseous planets. The patterns are procedural and seeded by the planet's name, so they are made up: only the disc, limb darkening and the class and temperature colours mean anything.

## The orbit on the density figure (revised 2026-12-17)
A top-down orbit inset was tried at the lower right and **removed at the owner's request**. The orbit now goes in the star inset as Earth sees it (as in the dropped system figure's right panel): the orbit's projected ellipse from the fit (a/R*, i, e, w), the near side solid in front of the star and the far side dashed behind it, with the star, the chord, the contact circles and the planet kept. The view is out to 1.1 a/R*, between 1.5 and 3 stellar radii (a wider orbit is cut at the edge).

## The haze (added 2026-12-17)
A faint glow just outside the star's limb. **Decoration, not more accurate:** a real limb is sharp and the limb darkening already dims the edge; the glow is a camera-like bloom that also keeps a white star visible on a white background.
- Planet radius in the inset comes from Rp/R* times the archive's R*, whose error in the archive is a placeholder, so no error is shown on sizes.

## Placement
The inset's box (0.52 x 0.50 of the axes) is tried at four spots (lower left, upper left, upper right, lower middle) at three sizes (1, 0.75, 0.55); the first spot with no plotted point under it is used, else the one with the fewest points under it (smaller sizes cover fewer, so usually the smallest); it stays inside the axes whatever is under it (an inset above the axes was built and then dropped: Round 5). The upper left is skipped when the figure carries a legend of epochs (**never rendered**).

## Acceptance tests (written before the build)
1. Every number in the inset equals the fit's or the archive's value to its printed precision, and carries its label. (`tests/test_star_planet.py`, on a real fit's summary, WASP-43 b)
2. b matches its formula, including the e/w term. 3. Class boundaries equal the paper's. 4. Star colour is monotone in Teff (red to blue) and white near 6500 K.
5. No plotted point is under the inset on the rendered planets. **Re-checked on the final layout (2026-12-17, v22 renders of WASP-18 b, all four variants, and earlier v21 of WASP-43 b and HAT-P-26 b):** none under it; GJ 3470 b, TrES-3 b and 55 Cnc e were checked on an earlier layout only. 55 Cnc e (the stored baseline fit is a stripe with b 1.21) has no free spot, so its inset overlaps the data.
6. A drawing failure never loses the plot (a printed line, the plot is still written).

## Known limits
Star colour is decoration. One inset per filter (each filter's plot carries its own Rp/R* and u). A planet with no archive mass and no radius is "unknown". Not built: star size reference (Sun, Jupiter outlines), error bars on b.
This changes every density figure: `feat:`, minor version bump.

## Round 2 (2026-12-17): errors, a mismatch flag, Earth, tidier text
- **Errors:** Rp/R*, a/R* and the inclination carry the fit's own errors (`summary_output.csv`, one significant digit); b's error is propagated from a/R* and i **taken as independent, an upper estimate** (they are anticorrelated; no posterior samples are kept), drawn as a faint band on the chord. Rp's error needs **both** the fit's Rp/R* error and the archive's R* error: with either missing no error is shown, never a placeholder.
- **Class and radius error:** with no mass, a radius whose interval reaches into the 1.5 to 2.0 R_earth gap is 'radius-gap'.
- **Mismatch flag:** if the fitted inclination differs from the archive's by more than max(3 combined sigma, 3 degrees) a line in amber says so. The 3 degrees is the width of ADR 0026 (it held 94.9% of independent published values); there is **no flag on a/R***, for which no width has been measured. On the stored baseline fits none is flagged (the largest difference is 55 Cnc e, 13.6 degrees, within 3 sigma of its stripe fit's huge error).
- **Earth for scale:** a small Earth to the left of the planet's portrait, at the ratio of the radii (never below a tenth of the portrait so it stays visible), labelled.
- **Placement:** with no clear spot at any size the inset took a place above the axes (dropped in Round 5).
- **Glow:** the dayside only (Parmentier et al. 2018), the nightside is not lit by it.
- **Text:** three short labelled rows, the source in the grey word at the left (*estimate*, *archive*, *fit*), in mathtext. Cut back after the owner found it cluttered: no a/R*, no R* error, no Sudarsky wording and no orbit-cut note on the figure (they stay in this ADR and the data); the only extra line is the amber inclination flag when it fires.
- **Not done:** an albedo from measurement (no archive column; Evans et al. 2013 give a geometric albedo in a band, not a Bond albedo, so using it for T_eq would be wrong) and the planet's shape (rotation and oblateness are unknown).

## Round 3 (2026-12-17): checking the class rule against the paper
Read again in Chen & Kipping 2017 (arXiv:1603.08614): Section 4.1, the class boundaries "occur in mass"; Section 4.2, Neptune and Uranus are typical Neptunians, Jupiter a typical Jovian, and "Saturn lies close to a transitional point"; Section 2.5 and Eq. 5, the broken power law is continuous. The mass rule is faithful. But each class is a mass-radius relation with a stated scatter (Table 1: Terran 4.0%, Neptunian 14.6%, Jovian 7.4%), and a Saturn-mass planet 14 R_earth across is off the Neptunian relation, so a blue ice giant is a poor picture of it.
- **Rule:** for a planet classed by mass (plain Terran, Neptunian or Jovian, not a boundary), the *look* is the class whose relation (Table 1, extended beyond its own segment: an extrapolation, mine) its radius is closest to, in scatters (the scatter and the radius error combined). A note saying "radius like a Jovian" when that differed from the class by mass was tried and **removed at the owner's request** (the picture still follows the radius, the figure says nothing about it), (a note "radius above (below) the class relation" for a radius more than 2 scatters off its own class was tried and **removed at the owner's request**: the offsets stay in `validation/density_inset/class_relation_2026-12-17.txt`).
- **Result on the 14 scoreboard planets** (`validation/density_inset/class_relation_2026-12-17.txt`): WASP-39 b, KELT-11 b are drawn Jovian; HAT-P-26 b (+2.1 scatters) and WASP-43 b (-3.1) are off their relations but say nothing on the figure; Kepler-7 b is a boundary and untouched; the rest are unchanged.
- **Not changed:** the label itself stays the class by mass (the paper's rule); the picture and the note follow the radius.

## Round 4 (2026-12-17): the system figure dropped
`<planet> system.png` (the orbit from above, with the star's reflex orbit enlarged by a printed factor, and as Earth sees it) was written for every filter. The owner decided to drop it.
Removed: the figure, `draw_from_above`, `reflex_ratio` and the reflex orbit's archive-mass factor. Kept: `sky_points` and `orbit_points` (the orbit as Earth sees it, in the inset) in `firefly/plotting/orbit.py`.
The test of the top-down orientation went with the function; a test of `sky_points` (in front at x = 0 with y = b, behind half an orbit later) replaces it, and a density test checks that no `system` file is written.
A run writes one file fewer per filter: still a `feat:`, minor bump (0.31.0).

## Round 5 (2026-12-17): no inset outside the axes
The owner judged that moving the inset outside the axes when no spot is clear "would look wrong", and that it was probably not necessary. It was never rendered on a real figure, only on a synthetic panel full of points.
Removed: `INSET_ABOVE` and the branch that returned it (the saved figure no longer grows). With every spot crowded the inset is placed where the fewest points are under it, inside the axes, and covers some of them; a test with a full panel checks that.
**Not measured:** how often that happens on real fits. On the 14 baseline planets the earlier check found no point under the inset on the final layout for the six looked at; 55 Cnc e (a stripe fold) is known to overlap.

## Round 6 (2026-12-23): the transit in the middle (0.57.1)
The owner, on the G395H plot of WASP-107 b, a visit with 4.0 h before the middle of the transit and 2.4 h after it: the panels now reach as far on both sides of phase 0 as the data do on the longer side, with nothing drawn where there are none. The histogram of the residuals and the numbers are as before.
