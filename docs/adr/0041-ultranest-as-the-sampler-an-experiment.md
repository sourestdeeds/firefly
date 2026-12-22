# 0041: UltraNest as the sampler: an experiment, not a change

- Status: **Proposed, not run** (2026-12-19): an experiment written before it was run; nothing in Firefly changes. **Set aside by the owner on 2026-12-20 in favour of ADR 0042** (marginalising the nuisance parameters): no UltraNest fit was run, and the queue entry was removed. It stays open for later
- Date: 2026-12-19

## Feature
TransitFit can sample with UltraNest instead of dynesty (`use_ultranest=True`); Firefly does not offer it. The question is whether it removes two failures that dynesty shows in our runs, at an acceptable cost:
1. **[Added 2026-12-22: not a failure of the sampler, see ADR 0063, so this reason for the experiment is gone.]** **HD 3167 b lands in one of two modes from run to run** (a/R\* 4.6 or 2.75, i 88 or 72, b 0.16 or 0.83; three unbounded runs of the same code, two in the wrong mode; ADR 0040). A sampler that finds both modes and weighs them by their evidence would not give a different answer each time.
2. **The flat-model plateau** (ADR 0040), which the +-5% bound on the normalisation constant already removes at its source. A sampler that did not need the bound would be a second, independent fix; one that did better with the bound than without would say something about the mechanism.

## What TransitFit does with it (read from the installed 4.3.0, `retriever.py`)
`ReactiveNestedSampler` with TransitFit's own `lnlike` and `prior_transform`, a `SliceSampler` step sampler with `nsteps = 2 x n_dims` and random directions, and `run(min_num_live_points = max(400, nlive))`. It is serial (no pool), ignores `dlogz`, `maxiter` and `maxcall`, uses none of UltraNest's step-count calibrator, and its output is wrapped to look like dynesty's results. **Installed for this experiment** into `~/DEV/firefly-runs/ultranest_pkg` with `pip install --target` (UltraNest 4.6.3, no dependencies pulled), so that the project environment is untouched; a toy two-parameter run with the same configuration worked and printed its stopping tests (effective sample size, posterior information gain, evidence uncertainty).

## Scientific basis
**Read (raw text, 2026-12-19): Buchner, "Nested Sampling Methods", arXiv:2101.09675** (the review by UltraNest's author; Sections 4.3 to 4.5, 5.1.4 to 5.3, 6.2 and 7 to 8; its row in `docs/literature.md`). It is a review of the method, not a comparison of UltraNest with dynesty on problems like ours; **it reports no such comparison**. What it says that bears on this experiment:
- **Plateaus (4.5.2):** "Likelihood functions with plateaus can cause problems in nested sampling ... if two live points have the exact same likelihood, this should cause alarm", and Fowlie, Handley and Su (2021) proposed removing all live points at the minimum likelihood without replacement before replenishing. The review does **not** say whether UltraNest or dynesty implements that, so criterion 2 stays a real test and not a known result.
- **Narrow spikes (4.3):** "a spike will likely go undetected if it is smaller than V_i/N" (Pártay, Bartók and Csányi 2010), "it is impossible to find a flag pole in the Atlantic ocean" (Skilling). This is the general statement of the needle of ADR 0040 and holds for any nested sampler with N live points, UltraNest included.
- **Multimodality (5.2, 5.3):** UltraNest combines the MLFriends region and a single ellipsoid; "the former works well in low dimensions and with multiple clusters, while the latter works well for Gaussian-like likelihoods", and step samplers use both regions to pre-filter proposals. Our batches have 11 to 35 parameters, which the review does not call low.
- **Cost (4.4):** nested sampling scales as O(d^2) in theory and O(d^3) in one implementation in practice; rejection sampling from an ellipsoid wants at least 7 x d^2 live points. TransitFit's configuration uses a slice step sampler with `2 x n_dims` steps and no tuning; the review describes an auto-tuning of the number of steps (UltraNest's `adapt=move-distance`, 5.1.4) that TransitFit does not use.
- **Reactive sampling (6.2):** three agents add live points to meet the effective-sample-size, sampling-uncertainty and evidence-uncertainty targets, and enforce the minimum number of live points needed for the target evidence error.
- **Caution (7):** the author's own comparison says its cost ranking "is not representative of high-dimensional problems, where the ranking of methods may be different and even reversed", and finds MLFriends promising "for low-d" and the auto-tuned step sampler "for low and high-d".
So the paper gives reasons to try it and no reason to expect it to be faster in 25 dimensions. Not read: UltraNest's own documentation (the `ReactiveNestedSampler` options) and the JOSS paper.

**Why TransitFit has it, and what its authors tested (Priyadarshi, Manchester thesis 2025, read in the raw text, 2026-12-19; Section 6.4.2, pp. 179 to 180, and Section 3.6.1, p. 79):**
- Section 6.4 opens: "Although not directly used in the analyses presented here, these features are included in TransitFit to ensure flexibility and broader applicability for future studies." So **UltraNest was added to TransitFit but not used in any of the thesis's TransitFit analyses.**
- The reason given (6.4.2): retrieval problems "can yield posterior landscapes that are non-Gaussian, degenerate, and sometimes multimodal. In such regimes, posterior sampling and (when needed) principled model comparison are as important as raw speed. We include UltraNest as an alternative nested sampling model, which was designed for non-Gaussian and multimodal inference (Buchner, 2021)" (the JOSS paper, volume 6, 3001, per its reference list). Differential evolution is added for "fast global optimisation and large-scale initialisation".
- The one comparison in the thesis is not a transit fit: in the demography retrieval of Chapter 3 (dynesty on binned planet counts), "we also did some testing with Ultranest (Buchner, 2021), which was found to be consistent with but slower than Dynesty" (3.6.1). No numbers are given.
So the stated motive (degenerate, possibly multimodal posteriors) is the HD 3167 b case, and the only measured comparison says "consistent but slower", which is what the pilot also suggests.

## Pilot (before the criteria, recorded so it cannot be hidden)
A six-curve synthetic retrieval (`tests/test_console_acceptance.py`'s inputs, nlive 60, two processes, 11 parameters per batch) with `use_ultranest=True` had not finished after ten minutes on a machine shared with a running fit; the same retrieval takes about 20 seconds per batch with dynesty. **The cost may be too high before any accuracy question is asked**; the experiment is still run, because the real fits are the point.

**Second pilot (2026-12-20, same toy, nothing else changed):** after more than 30 minutes (stopped at the background time limit, with nothing written to `out/`) it still had not finished; dynesty finishes it in about two minutes with the same two processes. So the toy gives no completed UltraNest retrieval to check criterion 5 against yet.
**Change to the plan, made before any real UltraNest fit ran, for the cost of the machine's time and not for any result:** only **one** HD 3167 b run (U1) is queued, not the whole set, and each UltraNest run is stopped by a timer after five hours (as the criteria already said). The other arms (HD 3167 b U2 and U3, WASP-39 b, 55 Cnc e unbounded) are run only if U1 finishes inside the five hours, since five 5-hour failures would answer criterion 4 five times and nothing else. The criteria below are unchanged.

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
