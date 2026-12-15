# 0033: Light-curve splitting: checked, left alone, with one known gap

- Status: **Accepted** (a decision to change nothing; one gap recorded, not fixed)
- Date: 2026-12-15 (written from a check made on 2026-12-06 and kept until then in `docs/future-work.md`, removed on 2026-12-15)

## Feature
Firefly cuts each light curve into one curve per transit with TransitFit's own `split_lightcurve_file`, through
`CurveSet.split`; it has no splitter of its own. This records the check made on 2026-12-06 of whether that needed
changing, so the question is not asked again from scratch. **The numbers below were carried over from the removed
document: they were not re-measured on 2026-12-15, and the scripts that produced them are not in the repository.**

## Scientific basis
None of its own; no paper was read for it. The behaviour checked is TransitFit's (the pinned commit's
`split_lightcurve_file`), not a published method.

## Acceptance test (written before the work)
There was none: these were measurements made to decide whether to change anything. The result that would have
meant a change: a transit kept without usable baseline, a transit wrongly discarded, or a split slow enough to
matter beside a fit.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Keep TransitFit's splitter | **Speed:** 40 ms for a 27-day sector and 0.6 s for 90,000 points, against fits of tens of minutes; a vectorised version gave identical curves in 2 to 18 ms, not worth a change | A Firefly splitter |
| Leave the window and cutoff as they are | **Ephemeris error:** a synthetic planet kept every transit with the predicted mid-time wrong by up to 2 h, because the window is wide (6 transit durations each side) and the cutoff only asks for data near the predicted centre. That is a property, not a bug: a wrong ephemeris still gets its transits cut | Narrowing the window |
| Record, and do not fix, the baseline gap below | None met in real data | A Firefly-side baseline check now |

## Expected behaviour
Unchanged: each sector is cut into curves around the predicted transits, and epochs with no usable data are
discarded.

## Verification
- **Real data (independent of Firefly's own output):** WASP-43 b, 5 sectors, 138 curves. Every curve has at least 33
  points before and 37 after the transit and at least 2.5 h of baseline each side; one curve has under half of the
  in-transit points; 7 empty periods were discarded.
- **Synthetic:** the ephemeris-error case above; and a synthetic test with gaps in the data, below.
- Not checked: any planet other than WASP-43 b, other cadences than 120 s, and the curves of the other missions
  (which of them go through this splitter was not looked up on 2026-12-15).

## Known gap
**The cutoff does not require baseline on both sides of a transit**, so a transit at the start or the end of a data
stretch is accepted. In a synthetic test with such gaps 3 of 33 transits were accepted that way; none were found in
the real data. A curve with a one-sided baseline constrains the detrending polynomial poorly. If a planet shows it,
add a Firefly-side check on the baseline each side, with its own ADR and an acceptance test written first.

## What would make this wrong
A real planet, most likely one with data gaps (TESS sector edges, CHEOPS or ground visits), whose fit has a curve
with baseline on one side only and a detrending coefficient at its limit (see ADR 0030). The test is to count, per
curve, the points before and after the transit on every scoreboard planet; that was not run.
