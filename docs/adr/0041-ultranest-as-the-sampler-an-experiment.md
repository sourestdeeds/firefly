# 0041: UltraNest as the sampler: an experiment, not a change

- Status: **Proposed** (2026-12-19): an experiment written before it was run; nothing in Firefly changes
- Date: 2026-12-19

## Feature
TransitFit can sample with UltraNest instead of dynesty (`use_ultranest=True`); Firefly does not offer it. The question is whether it removes two failures that dynesty shows in our runs, at an acceptable cost:
1. **HD 3167 b lands in one of two modes from run to run** (a/R\* 4.6 or 2.75, i 88 or 72, b 0.16 or 0.83; three unbounded runs of the same code, two in the wrong mode; ADR 0040). A sampler that finds both modes and weighs them by their evidence would not give a different answer each time.
2. **The flat-model plateau** (ADR 0040), which the +-5% bound on the normalisation constant already removes at its source. A sampler that did not need the bound would be a second, independent fix; one that did better with the bound than without would say something about the mechanism.

## What TransitFit does with it (read from the installed 4.3.0, `retriever.py`)
`ReactiveNestedSampler` with TransitFit's own `lnlike` and `prior_transform`, a `SliceSampler` step sampler with `nsteps = 2 x n_dims` and random directions, and `run(min_num_live_points = max(400, nlive))`. It is serial (no pool), ignores `dlogz`, `maxiter` and `maxcall`, uses none of UltraNest's step-count calibrator, and its output is wrapped to look like dynesty's results. **Installed for this experiment** into `~/DEV/firefly-runs/ultranest_pkg` with `pip install --target` (UltraNest 4.6.3, no dependencies pulled), so that the project environment is untouched; a toy two-parameter run with the same configuration worked and printed its stopping tests (effective sample size, posterior information gain, evidence uncertainty).

## Scientific basis
**None read for this ADR.** UltraNest's own documentation and paper (Buchner 2021, JOSS; "Nested sampling methods", 2023, arXiv:2101.09675) were not read. What was checked this session, from the package's published API pages and a search: it is described as reactive nested sampling (a generalisation of dynamic nested sampling), uses MLFriends region sampling and step samplers, and has a calibrator for the number of steps. That it handles multimodal posteriors better than dynesty and handles likelihood plateaus is **not confirmed here**: it is what the experiment tests. No claim about speed is made.

## Pilot (before the criteria, recorded so it cannot be hidden)
A six-curve synthetic retrieval (`tests/test_console_acceptance.py`'s inputs, nlive 60, two processes, 11 parameters per batch) with `use_ultranest=True` had not finished after ten minutes on a machine shared with a running fit; the same retrieval takes about 20 seconds per batch with dynesty. **The cost may be too high before any accuracy question is asked**; the experiment is still run, because the real fits are the point.

## Acceptance test (written before the runs)
Arms (the 0.34.2 snapshot, `use_ultranest=True` the only change, nlive 800, 8 processes): **U** on HD 3167 b three times, WASP-39 b once (a clean planet), and 55 Cnc e once **without** the normalisation bound (the plateau case). Baselines: dynesty on HD 3167 b three runs (good, bad, bounded-good), WASP-39 b several, 55 Cnc e four unbounded runs (all failed).
1. **Modes (HD 3167 b):** all three U runs inside the published ranges for Rp/R\*, a/R\* and i. One or two in the wrong mode is no better than dynesty (two of three); all three in the good mode is the result that would matter.
2. **Plateau (55 Cnc e, unbounded):** no curve more than 5% from 1 and b below 1 + Rp/R\*.
3. **No harm (WASP-39 b):** Rp/R\*, a/R\* and i within the larger of one combined sigma and the dynesty runs' own spread.
4. **Cost:** sampling time no more than twice dynesty's (HD 3167 b about 18 minutes, WASP-39 b about 40, 55 Cnc e 22 unbounded).
5. **Integration:** no traceback; `summary_output.csv`, the folded plots and the density plot written and readable.
**The experiment says UltraNest is worth adopting only if 1 or 2 is met and 3 to 5 hold.** If 4 fails alone, the answer is "better but too slow as TransitFit configures it", with the calibrator and a parallel setup as the next thing to try, not a recommendation. A run that does not finish within five hours is stopped and recorded as a failure of criterion 4.

## Decisions
None. The result decides whether a second ADR proposes offering `sampler='ultranest'`.

## Verification
By the runs above against the published medians of `ps_all.csv` and the dynesty baselines (`validation/scoreboard/norm_arms.py` reads them). Independent data: the published values; regression: the baselines.
