# 0010: Fold only when a filter can measure the period, and check the fold afterwards

- Status: Accepted
- Date: 2026-12-07

## Feature
Fits of several JWST modes together gave a wrong a/R*: 10.49 for every WASP-39 b
instrument, and 10.97 (a/R* 11.44 and i 87.78 for NIRISS alone) after PRISM was removed. Each
mode alone was fine (11.2 to 11.5). The cause is TransitFit's `folded` mode, not the data
or the joint model. This record fixes the mode choice and adds a check that would have
caught it.

## Scientific basis
No paper reports this failure; the mechanism is read from the TransitFit source
(commit `6bb8ce9`, `retriever.py`: `_run_folded_retrieval`, `_fold_lightcurves`, and the
`auto` rule in `run_retrieval`). Hayes et al., arXiv:2103.12139 (SPEARNET), Sec. 2.5
describes the folded mode (read in full earlier); its handling of one-visit filters is
not discussed there.

TransitFit's folded mode fits **each filter alone first**, takes the weighted average
of the per-filter periods and times, folds every filter with that average, and then fits the
folded curves with the folded P and t0 fixed. With one visit per filter nothing in a
per-filter fit measures the period: it stays at its prior. The per-filter t0 at the
shared reference epoch is then projected with that unmeasured period, and the two
filters disagree.

## What was measured (WASP-39 b, TransitFit 4.3.0, `nlive=800`, single unseeded runs)
Pre-fits of NIRISS (filter 0) and G235H (filter 1), 350 orbits apart, with the archive
priors (P 4.0552941 ± 3.4e-6): per-filter P 4.0552966 and 4.0552909 (on the prior); t0
at the reference epoch 2460497.23351 ± 5.4e-4 and 2460497.22897 ± 4.6e-4, which differ
by 0.0045 d, 390 s. The folded stage then used their average, leaving the curves
+226 s and -166 s (4.9 and 4.2 sigma of their own fits) from the ephemeris they were folded
with. The two visits' own mid-times imply P = 4.0552808 (350 orbits); NASA's value is 4
sigma away and the other archives' 4.055259 are 6 sigma away on the other side.

| Run | a/R* | i (deg) | P (d) |
|---|---|---|---|
| NIRISS alone | 11.440 ± 0.033 | 87.78 ± 0.04 | prior |
| G235H alone | 11.398 ± 0.021 | 87.75 ± 0.02 | prior |
| NIRCam, G140H, MIRI alone | 11.316 ± 0.087, 11.471 ± 0.043, 11.199 ± 0.203 | 87.67, 87.84, 87.55 | |
| NIRISS + G235H, folded, archive priors | **11.022 ± 0.020** | 87.43 | 4.0552933 |
| ...folded, P sigma widened to 3.6e-5 | 10.283 ± 0.017 | 86.74 | 4.0552816 |
| ...folded, prior centred on the right P and t0 | 11.409 ± 0.017 | 87.76 | 4.0552799 |
| ...**`all`, archive priors** | **11.413 ± 0.018** | 87.76 | 4.0552808 |
| 5 modes (no PRISM), folded | 10.969 ± 0.017 | 87.38 | 4.0552930 |
| ...independent limb darkening | 10.915 ± 0.018 | 87.34 | |
| ...no batching (`max_batch_parameters=200`) | 10.853 ± 0.018 | 87.27 | |
| ...folded, P sigma widened to 3.6e-5 | 10.269 ± 0.014 | 86.72 | 4.0553026 |
| ...**`all`** | **11.422 ± 0.016** | 87.77 | 4.0552807 |
| ...`batched` | 11.400 ± 0.014 | 87.75 | 4.0552804 |
| all 7 modes with PRISM, folded (rewritten code) | 10.729 ± 0.017 | 87.15 ± 0.02 | 4.0552932 |
| all 7 modes with PRISM, **`all`** | **11.416 ± 0.016** | 87.76 ± 0.02 | 4.0552808 |

Run times of the five-mode fits (on a machine running several fits at once, so
indicative only): folded 56 min, `all` 96 min, `batched` 125 min.

Ruled out as the cause: limb-darkening coupling, batching of the folded fit, and the
width of the period prior (a wider prior made it worse, so sizing it from the spread between
archives was dropped). PRISM is not the cause: with it, a/R* was 10.49 folded (the first run) and 10.73 (the rerun on the rewritten
code), and 11.42 with `all` (333 min).

PRISM's own depth is a separate matter. In the seven-mode `all` fit its Rp/R\* is 0.1298 ±
0.0008, about 10% below the other five modes (0.1437 to 0.1462) and about 17 sigma of its own error
from them, while the shared geometry is unaffected. The white-light product sums the
flux over every wavelength, and a PRISM curve with a scatter 50 times NIRISS's was already
flagged as unvetted in `docs/jwst-fitting-research.md`; nothing here shows why its depth
differs.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| A multi-mission run with `fitting_mode='folded'` and **two or more filters, none with 3 curves**, is fitted in `all` mode, with a message | None of the per-filter fits can measure the period. TransitFit's own `auto` falls back from `folded` on the same 3-epoch test. With one filter nothing can disagree, so a single mode stays `folded` | Switching every non-TESS run; passing `auto`, which would also pick between `all` and `batched` by size |
| `all` and not `batched` | Both recover the right answer in the five-mode test; `all` was faster there. `batched` has been tested only once | `batched` |
| After a folded multi-filter run, compare each filter's own t0 and P with the folded ones, write `fold_alignment.csv` to the run folder, and warn above 3 sigma of the filter's own error | The count rule does not protect a mixed run: in the joint TESS + NIRISS fit TESS has many curves, so the run stays folded, yet NIRISS sits 134 s (3.6 sigma) from the folded t0 and its period 3.1 sigma. The check reads TransitFit's own files, never stops a run, and gives the number in seconds | Silence; a count threshold alone |
| The TESS-only path is unchanged | One filter with many epochs is folded with its own fit | |

## Expected behaviour
A JWST run with one visit per filter prints `No filter has 3 curves, so fitting_mode='folded'
could not measure the period (N curves in M filters). Fitting every curve together
(fitting_mode='all').` and takes longer. A folded multi-filter run prints one warning per filter
more than 3 sigma off, and writes the comparison for every filter. If TransitFit wrote no
per-filter results the check says so and the run is unaffected.

## Verification
- Tests on the real TransitFit output files of the control run, the joint run and HAT-P-26 b
  (`tests/test_real_data.py`), synthetic cases, a fixed period, a zero error, a
  duplicated row, and parity (the two new lines are ignored with positive checks).
- The check on the three saved runs reproduces the hand calculation: +226 and -166 s;
  NIRISS +134 s (3.6 sigma) with the joint TESS fit; every HAT-P-26 b filter within 1.7 sigma
  (largest 250 s against an error of 318 s), so the folded external-curve fit in ADR 0009 was
  not misaligned. A `fitting_mode='all'` rerun of those 13 curves (345 min against 222 min folded, on a
  loaded machine) gives P 4.2345012 ± 1.0e-6 (the paper's linear ephemeris: 4.234503 ±
  1e-6; folded: 4.2344976 ± 2.8e-6), a/R\* 12.06 ± 0.73 and i 89.5 ± 0.9, and per-band
  Rp/R\* differences from the paper's Table 8 of g' -2.1, r' -1.6, i' +0.2, z' +1.6, R -1.2 and
  I -0.4 sigma (folded: -2.4, -1.8, +0.2, +2.7, -2.0, -0.2). The larger g' and z' offsets of
  ADR 0009 were therefore partly the fold, though the folded fit was not misaligned beyond
  its errors (largest filter gap 1.7 sigma). Still a consistency check, not a like-for-like
  comparison (see ADR 0009).

## Remaining risks
- The joint TESS + JWST fit still warns (NIRISS, +134 s). `all` may not be practical with
  many TESS curves (the geometry of that run, 11.44 and 87.78, still matched NIRISS alone).
- `fitting_mode='auto'` is not checked, even when TransitFit chooses `folded` itself.
- The 3-curve rule counts curves, not the baseline they span; three curves a few days
  apart cannot measure the period either. The alignment check is the safeguard.
- NASA's period for WASP-39 b is wrong by 4 sigma of its own error, so priors built from it
  are off. A data-driven ephemeris would remove that; it is not built.
