# Validation

Scripts that measure something about the pipeline with real data, run by hand, with their dated
output kept beside them. They are not part of the test suite (some need the saved runs or hours of
compute) but `tests/test_validation.py` runs the cheap ones on the fixtures so they stay working.
Every result states whether it is independent data or a regression check, and what it can and cannot
show (`docs/roadmap.md`, Phase 0).

| Script | What it measures | Output |
|---|---|---|
| `timing_audit.py` | Each instrument's mid-times against a line fitted to the other instruments' (roadmap 1.2b) | `timing_audit_2026-12-07.txt` |

## Results so far

**Cross-instrument timing (1.2b, 2026-12-07; the curves are our fixtures, the errors are those of
`fit_midtime`, whose calibration is not yet measured).** WASP-39 b: NIRISS +52 +- 48 s, NIRSpec G235H
+101 +- 55 s and TESS -59 +- 16 s from a line through the other instruments. HAT-P-26 b: NIRISS -169 +-
104 s and TESS +168 +- 80 s, the opposite sign, with single-transit errors of 100 to 140 s. **The sign is
not consistent across the two planets and the errors there are as large as the offsets, so these data do
not support a per-instrument offset parameter and do not rule one out**; they need more planets with
precise JWST and TESS times. The ground curves of HAT-P-26 b (-780 +- 223 s) are compared with a line
through only two instruments that disagree with each other, and mean nothing.

**HST times (1.2a, `tests/test_real_data.py`).** Iraclis's BJD_TDB equals an independent astropy conversion
of the MAST header times at mid-exposure, to 0.00 s over the 75 exposures of `iccz30` (from the geocentre;
the start of the exposure would be 51.6 s off).
