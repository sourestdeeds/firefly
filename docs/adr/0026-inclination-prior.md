# 0026: The width of the prior on the inclination

- Status: Proposed (2026-12-12). The population analysis is done; the code is written behind a switch that is off (2026-12-13); no fit
- Date: 2026-12-12

## Feature
Every fit starts from a Gaussian prior on the inclination centred on the archive's value with a width of **20% of the
value** (`PriorBuilder._fit_rows`: `['inc', 'gaussian', i, i * 2e-1, '']`), 17.7 degrees for HAT-P-26 b. That width has no
source: it was an arbitrary choice (roadmap, "Priors still to be justified"). A prior that wide lets the sampler explore
geometries the data and the published solutions rule out, which costs sampling effort and leaves the a/R\*, inclination and
impact-parameter degeneracy open, and the failure analyses of ADR 0014 involved exactly those parameters. The goal is a width
that traces to a measurement.

## Scientific basis
The literature search (Haiku agent, 2026-12-11; `~/DEV/firefly-runs/archive_prior_research/sources_2026-12-11.md`) found **no paper
that recommends a numeric width for a prior on the inclination or a/R\***; Winn (arXiv:1001.2010, read through ar5iv by the
agent: the relations, not widths) gives the geometry: b = (a cos i / R\*) (1 - e^2) / (1 + e sin omega), so a transit needs
b <= 1 + Rp/R\*, i.e. i >= arccos((1 + k) / (a/R\*)) for a circular orbit, and cos i is uniform for a randomly placed
observer. So the width comes from a population measurement, as the roadmap's rules require: where independent published
solutions of the same planet fall relative to the archive's value (NASA `ps`, queried 2026-12-12).

## Facts measured (`validation/priors/`, output files beside the scripts)
17,233 published inclinations (not above 90 degrees) for 4,467 planets. Many rows repeat one paper's value, so each
distinct value counts once. With the archive's **default solution as the centre** and 1,813 pairs against a different published
value for 833 planets, the distance |other - default| is:

| Default inclination | Pairs | Median | 68% | 90% | 95% | 99% |
|---|---|---|---|---|---|---|
| below 80 | 47 | 1.60 | 3.50 | 9.18 | 11.42 | 27.61 |
| 80 to 85 | 241 | 0.60 | 1.50 | 4.55 | 5.79 | 9.91 |
| 85 to 88 | 448 | 0.69 | 1.30 | 2.85 | 3.68 | 7.25 |
| 88 to 89.5 | 690 | 0.50 | 0.87 | 1.83 | 3.19 | 13.88 |
| 89.5 to 90 | 387 | 0.26 | 0.54 | 2.00 | 3.84 | 8.23 |
| all | 1,813 | 0.50 | 0.97 | 2.77 | 4.40 | 10.98 |

- **The stated errors are too small to use alone:** another paper's value lies within 1, 2 and 3 of the default solution's
  stated errors for 39%, 59% and 71% of the pairs (median 1.42 errors).
- Width = max(k x stated error, floor) contains this share of the other solutions: (3 x error, 2 deg) 91.0%; **(3 x error, 3 deg)
  94.9%** with a median width of 3 degrees; (3 x error, 1 deg) 83.4%; (1 x error, 3 deg) 92.7%.
- **The current prior** (17.9 degrees at the median planet) contains 99.7% of them within one sigma: about six times wider than
  needed for 95%.
- **The geometric bound** i >= arccos((1 + k)/(a/R\*)) is satisfied by 99.4% of 15,838 published solutions (99 lie below it
  by more than 0.05 degrees: inconsistent solutions). For 91% of planets the bound is above 80 degrees. TransitFit's Gaussian
  prior is clipped at 90 degrees but has no lower truncation, so the bound cannot be imposed as a cut; it is reported.

## Published practice found later (2026-12-13; `docs/literature-notes-2026-12-13.md`)
The statement above that no paper gives a width needs one qualification. The SPEARNET group's own TransitFit fits state hand-chosen prior windows: HAT-P-26 b (arXiv:2303.03610, Table 5)
inclination 88.0 +- 0.5 Gaussian, a/R\* 13 +- 1 Gaussian; WASP-43 b (2604.05907, Table 4) inclination uniform 80 to 84, a/R\* uniform 4 to 6; WASP-11 b (2604.05570, Table 3)
inclination uniform 86 to 90, a/R\* uniform 11 to 14; all with e fixed at 0 and the host values fixed, centred on the discovery paper. No rule is given. They are 4 degrees wide or sigma 0.5 on the
inclination, so the proposed width (3 x the error, at least 3 degrees) lies inside the range these authors chose, and the current 17 degrees far outside it; on a/R\* their windows (8%, 13%, 20%) are
not wider than Firefly's 20%. Three planets with windows chosen by hand with the literature value in hand are not a population measurement.

## Second reading (2026-12-13, after the first screening fit and a literature skim; `docs/literature-notes-2026-12-13.md`)
- **The 55 Cnc e result was mis-read.** The baseline fit (a/R\* 3.67, i 70.0, k 0.023) has b = 3.67 cos(70.0) = **1.26, above 1 + k: it is not a transit**, and the consensus has b = 0.33. It "passed" at 0.2 sigma only because its errors were huge
  (+-0.65, +-8.7). The 3 degree arm (5.38, 78.3, k 0.014) has b = 1.09, also above 1 + k, but with errors of +-0.44 and +-1.4 and a/R\* moved 4.2 sigma away from the target. Both arms describe no transit; the narrow prior did not create the grazing solution, it
  made it precise. KELT-11 b (b 2.63) and WASP-127 b (1.65) in the baseline are the same. The distance in sigma cannot see this, so `compare.py` now gives b and names a fit "NO TRANSIT" or "grazing". The "criterion 1 fails" reading of the screening is withdrawn: it is "this planet's TESS transit does not constrain the geometry".
- **The literature names this degeneracy** (Sandford & Kipping 1710.07293: a larger Rp/R\*, a smaller b and a lower stellar density all lengthen the transit; Seager 2002: for noisy data b is underestimated and the density overestimated) and its remedy is a density prior (5 to 20% precise in Sandford, Seager, Van Eylen). Firefly's a/R\* prior is 20%, which is about **60% on the density** (density goes as (a/R\*)^3), three to ten times looser. A narrow inclination alone moves the fit along the ridge.
- **So the test is a joint geometry test:** narrow i together with a tighter a/R\* (or a prior on b with a density prior), not i alone. ADR 0027's "no change" concerned the centre of the a/R\* prior and the width as a fraction of published scatter; it did not test whether a tighter width is better. The next arms: i at max(3 x error, 3 degrees) with a/R\* at 5% (about 15% on the density), and the same with 10%; scored with b and the validity flag.
- **Not found:** any paper that argues for the width of a prior on i, and Espinoza 2018 (searched by a wrong title). SPEARNET's own windows (above) are the only published practice.

## Screening result (2026-12-13; four fits, one run each, `inclination_prior='scatter'` against the baseline of ADR 0023, frozen snapshots, nlive 800)
| Planet | a/R\* (baseline to 3 deg) | i | error ratio (a/R\*, i, Rp/R\*) | moved (sigma) | b target, baseline, 3 deg | time |
|---|---|---|---|---|---|---|
| WASP-39 b | 11.50 to 11.40 | 87.86 to 87.78 | 0.98, 0.97, 0.97 | -0.27, -0.19, +0.03 | 0.45, 0.43, 0.44 | 0.78 h to 0.82 h |
| GJ 436 b | 13.93 to 13.83 | 86.57 to 86.52 | 1.06, 1.05, 0.98 | +0.14, +0.11, +0.03 | 0.80, 0.83, 0.84 | 0.83 h to 0.78 h |
| KOI-94 d | 24.55 to 24.42 | 88.94 to 88.92 | 0.93, 0.96, 0.94 | +0.06, +0.03, -0.11 | 0.05, 0.46, 0.46 | 1.35 h to 1.26 h |
| 55 Cnc e | 3.67 to 5.38 | 70.0 to 78.3 | 0.68, 0.16, 1.01 | +3.9, -3.1, +0.02 | 0.33, **1.26, 1.09** (no transit in both) | 0.52 h to 1.94 h |
- **Three of four planets do not change**: the transit constrains the geometry, so the prior is irrelevant (errors within 7%, no value moved by more than 0.3 sigma, time unchanged). **Criterion 2 (a reason to do it) is not met** on those three: no posterior shrinks and no run is faster.
- **55 Cnc e (TESS depth 0.03%, k 0.014 to 0.023)** is the only planet where the prior matters, and it matters by making a fit that describes no transit more precise (errors on i 0.16 times, on a/R\* 0.68 times) and four times slower. Both arms have b above 1 + k; the consensus is b 0.33.
- **Verdict (proposed, by the ADR's own rule "if nothing improves, the prior is left alone"): keep the default at 'wide'; keep 'scatter' as a switch.** The problem the screening found is the b-k-density ridge of low-signal planets (Sandford & Kipping), for which a narrower inclination is not the remedy; see the next section.
- Caveats: one run each; no scatter; 4 planets, 3 of them well constrained by their data; the held-out pass was not run, and is not worth running on this evidence.

## The next test: a tighter prior on a/R\* with the narrow inclination (pre-registered 2026-12-13, before any fit)
`firefly(..., inclination_prior='scatter', a_prior_width=0.05)` (new argument: the Gaussian width of the prior on a as a fraction of its value, default 0.2). 5% on a/R\* is about 15% on the stellar density, the range the literature's density priors reach (5 to 20%).
Arm **A5** (5%) first, one run each, the same frozen snapshot and settings as the screening: **KELT-11 b, 55 Cnc e and WASP-127 b** (the three baselines with b above 1 + k: b 2.63, 1.26, 1.65) and **WASP-39 b** (control, a valid transit that did not change).
Arm **A10** (10%, about 30% on the density) only for a planet that fails A5's criterion 1 or 2.
**Right:** (1) on the three low-signal planets the fit describes a transit (`compare.py`: no NO TRANSIT, and b not above 1 - k unless the consensus b is); (2) their Rp/R\*, the one parameter these priors do not set, is within 2 combined sigma of the consensus (baseline: KELT-11 b 0.3, 55 Cnc e 0.8, WASP-127 b 1.6 sigma); (3) the control does not move by more than 1 sigma in any parameter from its baseline and its time is not more than twice the baseline's;
(4) no run takes more than twice its baseline time (55 Cnc e's 3 degree run took 3.7 times and is the case to watch).
**Wrong:** a planet still has NO TRANSIT, or its Rp/R\* moves beyond 2 sigma from the consensus, or the control moves.
**A caveat that decides what the test can show:** the archive's a for these planets is itself a density-derived value (ADR 0027: it is Kepler's third law on the host's mass and radius), and the consensus targets of the scoreboard are the published values of the same planets; with a 5% prior the fit will return nearly the archive geometry, so its a/R\* and i
agreeing with the targets proves nothing. The test shows whether a valid transit and a correct Rp/R\* come out, and what the cost is; it does not show that the data measure the geometry. If A5 passes, the accuracy question moves to the held-out planets of ADR 0023, scored with b and the validity flag.

## Result of arm A5 (2026-12-13; 55 Cnc e finished at 22:47 and is in the table, so all four fits are in)
`inclination_prior='scatter'`, `a_prior_width=0.05`, one run each, the same snapshot and settings, scored with `compare.py` (baseline of ADR 0023):
| Planet | a/R\* | i | Rp/R\* (target) | b: baseline, A5 (target) | time |
|---|---|---|---|---|---|
| WASP-127 b | 9.57 to 8.11 (7.95) | 80.1 to 89.0 (88.2) | 0.053 +- 0.029 to **0.0989 +- 0.0002** (0.1004 +- 0.0005; 2.7 sigma) | 1.65 NO TRANSIT, **0.14 valid** (0.25) | 1.10 h to 1.17 h |
| KELT-11 b | 6.27 to 4.74 (4.93) | 65.2 to 76.9 (85.3) | 0.047 +- 0.015 to 0.036 +- 0.015 (0.0512; 1.1 sigma) | 2.63, **1.08 still NO TRANSIT** (0.40) | 0.10 h to 0.16 h |
| WASP-39 b (control) | 11.50 to 11.50 | 87.86 to 87.88 | 0.1421 to 0.1419 | 0.43 to 0.42 | 0.78 h to 0.74 h |
| 55 Cnc e | 3.67 to 3.59 (3.52) | 70.0 to 72.6 (84.65) | 0.0231 +- 0.0053 to 0.0123 +- 0.0052 (0.0187 +- 0.0007; 1.2 sigma) | 1.26, **1.07 still NO TRANSIT** (0.33; 1 + k is 1.012) | 0.52 h to **3.78 h** (226.5 min, 7.3 times) |
- **WASP-127 b is rescued**: from no transit to b 0.14 and an Rp/R\* with a 0.2% error, 1.5% below the consensus (2.7 combined sigma, so criterion 2 fails narrowly: the consensus error is the 0.5% floor of ADR 0023).
- **KELT-11 b is not**: a 3 degree window on 85.3 and 5% on a/R\*, and the data still pull i to 76.9 (2.8 widths from the prior's centre; criterion 3 of this ADR, the warning, applies). The planet is an evolved star with granulation noise and a shallow transit; the fit's b is above 1 + k. Criterion 1 fails.
- **55 Cnc e is not rescued, and it is slow.** With i's prior centred on 84.65 and 3 degrees wide, and 5% on a/R\*, the data pull i to 72.6, 4.0 widths from the centre (criterion 3, the warning, applies): b is 1.07, above 1 + k = 1.012, so the fit still describes no transit (criterion 1 fails; the consensus b is 0.33). Rp/R\* 0.0123 +- 0.0052 is 1.2 combined sigma from the consensus (criterion 2 holds, as the baseline's 0.8 did). The run took 226.5 minutes against the baseline's 0.52 h: **7.3 times, so criterion 4 (no more than twice) fails**. It finished before the 4 hour cap that had been set for it (22:47, cap 23:01), so the cap never fired. The fit also fitted an eccentricity of 0.056 +- 0.023, which this planet's transit cannot measure.
- **The control does not move** (largest 0.1 sigma), errors 0.81 to 0.89 times, time unchanged. Times are within 2 times the baseline's.
- **Per the pre-registration**, arm A10 (10%) is run for a planet that fails: a looser prior will not rescue KELT-11 b or 55 Cnc e (a tighter prior has not given either a transit, and the 3 degree screening arm of 55 Cnc e (table above) took i to 78.3 and also gave no transit), so it is **not** run for them, **a deviation from the pre-registration that is stated here and not hidden**; WASP-127 b's failure is its tightness against a consensus with a floor error, so A10 would not change the reading either. Neither was run.
- **What this means:** a 5% prior on a/R\* (with i at 3 degrees) turns one invalid baseline into a valid fit and leaves the well-constrained planet alone; it does not fix the planet whose data pull the geometry away. The priors are centred on the archive's own geometry, so for WASP-127 b the agreement of a/R\* and i with the consensus is not evidence (the caveat above); the evidence is that the fit is a transit and its Rp/R\* has a sensible value.
- **Decision (this ADR stays Proposed): the defaults do not change.** Both switches (`inclination_prior`, `a_prior_width`) are merged as options, off by default; a default change waits for the held-out planets scored with b and for the 55 Cnc e result.

**Update 2026-12-16 (ADR 0031, "Finding during test A"):** the non-transit fits of 55 Cnc e, KELT-11 b and WASP-127 b all have many curves normalised to the wrong level in the first stage, and no run with a transit has any. That points at the batch fits, not the width of the inclination prior, and WASP-127 b's signal is strong (a 0.7% dip), so "low-signal planet" does not describe it. The A5 result above stands as measured; its explanation does not. Read the two together before deciding the default.

## Acceptance test (written before any fit)
**Proposal:** Gaussian centred on the archive's inclination with width max(3 x the archive's stated error, 3 degrees), still
clipped at 90; planets with no stated error use 3 degrees. Alternatives scored: 2 degrees and 5 degrees. The inclination is
always fitted, never fixed.
1. **No fit gets worse** by the rule of ADR 0023: on the tuning set no parameter's mean distance from the published value
   gets worse by more than the baseline's run-to-run scatter (the sum of distances must improve); on the held-out set no
   planet gets worse in any parameter by more than one combined sigma **and** more than the baseline's scatter, and none fails
   that fitted before.
2. **The reason to do it must show:** the posterior width of a/R\*, inclination or Rp/R\* shrinks, or the sampling time falls,
   on at least a third of the planets without any parameter moving beyond its scatter. If nothing improves, the prior is
   left alone: a defensible width that changes nothing is not worth a default change.
3. **A planet whose archive inclination is far from the data is reported:** where the fitted inclination lies more than 2
   widths from the prior's centre, the run says so (the prior was too narrow for this planet).
Wrong if the 3 degree floor contains fewer than 90% of independent solutions on a different sample (the two halves of the
planets are compared), or if any held-out planet's fit is pulled to the prior's edge.

## Decisions
None yet beyond the proposal. The cost of the evidence is the point: the prior changes for every planet, so "refit only what
changed" saves nothing; a screening pass on the cheapest planets (55 Cnc e, GJ 436 b, KOI-94 d, WASP-39 b) comes before any
held-out pass.

## Expected behaviour
`firefly(..., inclination_prior='scatter')` uses the proposed width; the default `'wide'` is the old 20% of the value, so
nothing changes until the acceptance test says so. The priors report prints one line, for example "Inclination prior width
3.00 degrees (ADR 0026): 3 x the archive error 0.7 is below the 3 degree floor, so the floor", and after the fit a run says when
the fitted inclination is more than 2 widths from the archive value (criterion 3). `priors(..., inclination_prior=)` takes the
same setting; any other value raises before any work.

The widths this gives for the 14 scoreboard planets (archive values, `tests/fixtures/nasa_inclination_rows.csv`): 3.0 degrees
for 11, 3.9 for WASP-43 b, 6.0 for WASP-18 b, against 16.4 to 18.0 now.

## Verification
The population analysis is offline and reads no fit. The code is checked by `tests/test_inclination_prior.py` (12 tests on 15
real NASA rows: the rule, the priors table, the report, the setting reaching the run, the warning; seven deliberate breaks of
the code were each caught). That checks the code does what this ADR says, **not that the rule improves a fit**: the screening
pass and the held-out pass of the acceptance test have not been run.

## What would make this wrong
- The archive's default solution is itself one paper's value: a planet with only one published inclination has no scatter to
  measure, and the floor is then a population number, not that planet's.
- Many published values descend from each other (catalogues quote papers), so independence is partial.
- A narrower prior can pull a poorly constrained fit toward a wrong archive value; the held-out set and criterion 3 are the checks.

## Sources
Read: NASA Exoplanet Archive `ps` table (queried 2026-12-12), the ADRs and roadmap named. Not read: Winn (2010) beyond the
agent's report of its relations; Seager and Mallen-Ornelas (2003), Kipping (2014) (arXiv ids checked only).
