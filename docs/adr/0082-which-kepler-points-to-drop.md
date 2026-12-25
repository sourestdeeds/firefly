# 0082: Which flagged points of a Kepler lightcurve to drop

- Status: Proposed (2026-12-25): the test below was written before any flagged point was looked at
- Date: 2026-12-25

## Feature
Keep the points of a Kepler lightcurve whose flag does not say that the flux is bad. At present every point with any flag is dropped (`SAP_QUALITY == 0`), which ADR 0028 called likely too strict: 9 of the 44 points of the Kepler-7 fixture go. K2 is not touched, since its flags include the firing of the thrusters and Firefly's K2 mode is experimental.

## Scientific basis
- **Kepler Archive Manual, Table 2-3** (MAST; the table read as extracted text, page 19 of the PDF). It marks with an asterisk the flags whose cadences "are gapped by the pipeline": 1, 2, 4, 8, 32, 64, 256, 4096, 16384, 32768 and 65536. Those have no flux to keep. The others are 16 (reaction wheel zero crossing), 128 (cosmic ray "found and corrected in optimal aperture pixel"), 1024 (the last cadence before a sudden drop in sensitivity), 2048 (impulsive outlier), 8192 (cosmic ray on a collateral pixel), 131072 and 262144 (rolling band).
- **Handberg and Lund 2014 (arXiv:1409.1366)**, Table A1 (read as extracted text, page 13): in their filter for asteroseismology 16, 128, 2048 and 8192 are ignored, 1024 is used to correct a jump, and 1, 32, 256 and 4096 are removed. Their use is not ours: they have a filter of their own for outliers.
- No paper read tests these flags for the depth of a transit.

## Acceptance test (written before the runs)
The long cadence files of 40 hosts of confirmed planets, drawn with a fixed seed from the KOI table (depth over 2,000 ppm, S/N over 100, period under 60 d, duration over 1.5 h), all quarters. Each point is compared with a quadratic through its 4 unflagged neighbours on either side (itself left out), in units of the robust scatter of the unflagged points of that quarter measured in the same way. Points within a transit of any planet of the star, or with such a neighbour, are kept apart.

1. **A flag is kept** (its points are used) if, over its points with a flux outside transit, at least 200 of them: no more than 0.1% more of them than of the unflagged points lie over 5 scatters away; their robust scatter is under 1.1 of the unflagged; and their median is within 0.1 scatters of zero. A flag with fewer than 200 points stays dropped.
2. **Within transit** the same flags do no harm: against the middle of the folded transit made from the unflagged points, the points of the flags kept (at least 50 for each) have a median within 0.15 and a robust scatter under 1.15 of the unflagged points at the same place.
3. **It is worth it:** the points within a transit increase by at least 1% over the 40 stars.
4. **The transits do not agree worse:** with the depth of each transit measured with and without these points, the spread of the depths over their errors rises by over 2% in no more planets than it falls by as much.
5. A point that carries both a flag that is kept and one that is not stays dropped, TESS, K2 and all other missions are as before (dry run), and breaks of the code are caught.

**It becomes the default if 1 to 5 are met for at least one flag.** If a flag fails 2 it is dropped like the rest. No run of a whole fit is part of the test, since Kepler-7 b's would only show that nothing breaks; one is made and reported before the release.

## What would make this wrong
- A flag that is harmless for bright, quiet stars and not for others: the 40 hosts are those with deep transits.
- Short cadence: only long cadence is tested. A corrected cosmic ray is a larger share of a one minute exposure. **Short cadence therefore keeps the strict rule** until it is tested.
