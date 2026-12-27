# 0062: `level_bound` for every choice of missions, and the exposure of a user's own curves

- Status: An option, and since 0.73.0 the default where TESS is one of the missions. The test for making it the default of fits of TESS with another mission (written 2026-12-24) is met in all four criteria (2026-12-27). No transit was lost without it either; the owner made it the default for every fit that includes TESS the same day (0.73.0)
- Date: 2026-12-22

## Feature
`level_bound` (ADR 0055) holds each curve's normalisation constant near its median, so that a flat model cannot win and take the transit away. It works for TESS alone and is ignored otherwise. This ADR makes it an **option** for every choice of missions. It also gives an entry of `external_curves` an `exposure`, so that long exposures (600 s, 30 min) are
smeared as Kepler's are (ADR 0028).

**Why now.** On simulated PLATO light curves (ADR 0059) curves of the user's own, fitted as today, lost 8 transits of 8. With the level held within 5% and detrending limits of +-0.01 of the flux per day none was lost and 7 of 8 radii are within 3 errors of the truth. **ADR 0059's criterion 3 was not met** (the median distance of Rp/R\* from the truth is 3.4%, it asked for under 3%),
and by its criterion 4 nothing is extended on its account. So this is a new decision and a smaller one: an option, for which "no transit is lost" is reason enough. **It is not a default, and that experiment does not support making it one.**

## Scientific basis
Firefly's own runs: ADR 0040 (the mechanism), 0047 (limits of +-1 cost the per-curve bound its two rescues) and 0059. **No published support** was found for a limit on detrending coefficients or a bound on the level; none was searched for here beyond `docs/literature.md`, and no paper was read. The smearing rests on what ADR 0028 cites.

## What real curves look like (measured before the rule was chosen)
`validation/level_bound/slopes.py` fits level, depth, slope `d0` (per day) and quadratic term `d1` (per day squared) to each curve by linear least squares, with TransitFit's own detrending model and the window a run would cut. `h` is the half length of the curve, in days. "Beyond" means by more than 3 errors (`slopes_2026-12-22.txt`).

| Curves | `h`, median | `d0`: median, 90%, largest | `d1`: median, 90%, largest | either beyond 0.1 / 0.2 / 0.5 / 1 |
|---|---|---|---|---|
| JWST white light, 340 curves (every mode; an integration and planet each) | 0.14 | 0.0019, 0.016, 0.43 | 0.028, 0.18, 15 | 39 / 20 / 5 / 1 |
| TESS, 1,270 curves of 13 planets | 0.14 | 0.0009, 0.0043, 0.057 | 0.015, 0.06, 0.57 | 1 / 0 / 0 / 0 |
| Ground and SPEARNET, HAT-P-26 b, 8 curves | 0.13 | 0.003, 0.0054, 0.0066 | 0.021, 0.32, 0.64 (error 0.3) | 0 |
| PLATO, simulated, 96 transits | 2.05 | 0.00003, 0.0001, 0.0003 | 0.00001, 0.00005, 0.0001 | 0 |
| CHEOPS, 1 curve | 0.38 | 0.00004 | 0.0012 | 0 |

Two things follow. **The quadratic term sets the limit, not the slope**: TransitFit (its `Retriever`) takes one pair for all the coefficients of a model. **And a fixed limit fits no two of these**: +-0.01, right for PLATO, would cut 180 of the 340 JWST curves, and +-1 on a curve four days long lets the trend change the flux by 4 times itself.

## Decisions
1. **The limit follows the length of the curves.** For a polynomial of order n it is `0.02 x max(1/h, 1/h^n)` per day, never over 1 (today's): no term needs to change the flux by more than about 2% at the end of the curve. That is 0.0098 for PLATO's curves, the +-0.01 that was tested, 1.0 for a JWST visit of `h` 0.14, and 0.05 at 0.63 d.
   **How 0.02 was chosen:** of 0.001, 0.002, 0.005, 0.01, 0.02 and 0.05, the smallest that at most 1% of the JWST curves of odd-numbered programmes exceed (0.01: 3 of 187; 0.02: 1). The even-numbered programmes and the other missions are left for the acceptance test. I had seen the table above, for all curves, before choosing, so this split is weak.
2. **What it cuts for JWST:** two curves of 340, and the planet's transit is not measured properly in either: TOI-4010 d (`jw05894-o003`, depth 19 times the expected, `d1` -10) and WASP-17 b (`jw01353-o001`, depth -0.13 of the expected). **A fixed +-0.1 would cut 39**, TRAPPIST-1's and MIRI's ramps among them.
3. **The consequence, stated plainly: for a typical JWST visit the limit stays +-1**, so what `level_bound` changes there is the bound alone. That this is enough is **not tested**. For it: under a 5% bound with +-1 limits (B5, ADR 0040) the planets with short windows kept their transit (55 Cnc e, WASP-18 b, WASP-43 b, HD 3167 b, `h` 0.11 to 0.14) and the two that lost it have long ones (KELT-11 b 0.71, WASP-127 b 0.63); WASP-39 b (0.61, a fainter star) is the exception.
4. **TESS keeps ADR 0055's rule in every fit:** 1000 e-/s over the star's median flux, never over 1 in a joint fit. It is the rule its runs tested, and it is tighter for bright stars.
5. **One detrending model for each filter,** the same polynomial with its own pair, since TransitFit's limits belong to a model and each curve carries the index of its own. Per mission would give one limit to PLATO and ground curves in one fit. Rejected: one for each curve (the names of the coefficients would follow the curves), and limits measured from the data's own slopes (one bad curve would widen them; it uses the data twice).
6. **HST is in, not left out.** Eq. 29 has a level of its own, `1 - exp(-a t - b)`, that trades with the constant, so it was checked (`hst_level.py`, the three WASP-43 b visits): the best constants are 0.9991, 0.9993 and 0.9997, and every constant outside the bound is worse by 344 or more in chi-squared. The region the bound removes is the false shoulder (constant 0.5 to 0.95, small `b`). HST keeps its own coefficients in [-1, 1].
   `normalise_limits` is one pair for the whole run, so HST could not be left out of a joint fit without a change to TransitFit. **Where it would conflict:** forward and reverse scans that differ by more than 5%, or a visit mostly in a transit deeper than 5%. Neither is in these three visits, and they are of one planet.
7. **`detrending_limits` you give are kept,** for every filter, as in ADR 0055. A detrending model of your own that is not a polynomial gets +-1.
8. **`exposure`, in minutes, for an entry of `external_curves`.** A filter has one exposure (`supersample.py` looks it up by filter), so curves of one band with different exposures become two filters, each with its own Rp/R\*. Exposures of up to 2 minutes are not smeared, as for the other missions. An exposure over five times the median time step of the file is refused: it is probably in seconds. Kepler and K2 do not change.
9. **Repair (ADR 0057) is not extended.** The option is: let `remedy` propose `level_bound` for any missions whose fit lost a transit that is in the data (S/N 7.1 or more before the fit), under the conditions it has for TESS. For it: the failure is recognised by the same facts, a failed fit has nothing to lose, both zips are kept, and arm B of ADR 0059 repaired 8 of 8. Against it: those eight are simulated, of one instrument,
   with windows of days; B0 came back 6.7 errors from the truth **with the verdict "no problem found"**, so a repaired fit can look better than it is; and no JWST, HST or joint fit that lost its transit is on disk to repair. **Not switched on.** It should be when run 1 below is good.

## Acceptance test (written before the code)
No fit is run for this ADR.
1. **Off, nothing changes.** Dry runs against 0.49.0: WASP-43 b and WASP-4 b (default), WASP-39 b with TESS and NIRISS, and HAT-P-26 b's ground curves as `external`: the same priors, curves, filters, detrending column and call. The words of the console may differ where 0.50.0 changed them.
2. **On, TransitFit is given what this ADR says.** Dry runs of the last two with `level_bound=0.05`: the same curves and priors, `normalise_limits` [0.95, 1.05], and a limit per filter equal to the rule's. For the eight PLATO curves the limit is within 10% of the 0.01 that was tested, but for planets whose curves are shorter than 1.8 d either side, which are listed.
3. **It cuts next to nothing.** With the package's own limits, at most 1% of the curves of each set not used for the choice (JWST even programmes, TESS, ground, CHEOPS, PLATO) have a coefficient beyond the limit by 3 errors; and where the planet's transit is measured (S/N over 7.1), a least-squares fit with the coefficients held within the limits moves the depth by over 1 error in at most 1%.
4. **The exposure matters and is used.** On a noiseless curve of 30-minute points, made by averaging a transit model sampled every 10 s, a least-squares fit through TransitFit's likelihood path as a run patches it finds Rp/R\* and a/R\* within 0.2% and 1%; without the exposure at least one is off by more. In a fit of two filters only the one with an exposure is smeared.
5. Mutations of the rule, the routing of a curve to its limit, the bound, and the exposure fail a test.

**It would be wrong if** 1 shows any difference, or a filter's curves get another filter's limits.

## Results (2026-12-22; nothing was sampled)
1. **Met.** WASP-43 b and WASP-4 b (TESS), WASP-39 b (TESS and NIRISS) and HAT-P-26 b (own curves): the same priors, curves, filters, detrending column and call as 0.49.0. The TESS dry runs are marked as changed for one reason, where the console wraps the name of the output folder. TESS alone with the bound on is also as in 0.49.0.
2. **Not met as written.** Everything TransitFit is given is what the rule says (dry runs, and TransitFit's own `Retriever` in a test), but **the PLATO limits are within 10% of the tested 0.01 for two planets of eight, not for all with curves over 1.8 d**: 0.0140, 0.0121, 0.0084, 0.0094, 0.0098, 0.0085, 0.0152 and 0.0088. Planets 2, 5 and 7 are 12 to 16% under it, 0, 1 and 6 (the shorter curves) 21 to 52% over it.
   The criterion was careless: at `h` 2.4 the rule itself gives 0.0084. The largest coefficient measured is 0.0003, so none of these limits cuts anything.
3. **Not met, because of TESS's limit** (`cut_2026-12-22.txt`). Beyond the limit: JWST even programmes 1 of 153 (0.7%), all others none. Depth moved by over 1 error: JWST even 1 of 127 (0.8%), ground, CHEOPS and PLATO none, **TESS 15 of 1,066 (1.4%), 14 of them WASP-18 b's.** The rule of this ADR passes; the one it takes over from ADR 0055 does not.
   **WASP-18 b's limit is 0.021 and the quadratic term of its phase curve is 0.019 in the median, so 40% of its 219 curves have their best fit outside.** Held inside, their weighted mean depth grows by 0.25% (3.0 of its errors, Rp/R\* +0.13%). That is small beside the published spread, and it bears on ADR 0055's own pair for this planet. (204 more TESS curves, most of them of four bright stars, were saved without their flux and could not be checked.)
4. **Not met as written; the exposure does what it should.** With it Rp/R\* is 0.4% and a/R\* 2.0% from the truth (0.2% and 1% were asked); without it 8.5% and 31%. What is left is batman's: its sub-exposures include both ends of the exposure, which makes it effectively (n+1)/(n-1) too wide in variance, and Firefly's ladder ends at n = 101. The test's errors, 1e-5, are finer than most curves have.
   Kepler and K2 have the same small bias. Passing `exp_time x (n-1)/n` would remove it; not done here, since they were not to change. In a run only the filter that states an exposure is smeared: met.
   For seven of the eight PLATO planets one sample for each 600 s exposure is enough, so the missing smearing is not what kept ADR 0059's arm B from its criterion.
5. **Met:** 32 mutations, all caught, after a test was added for the two that were not at first (the limits that the verdict measures against).

## Runs that are needed before it could be a default
None has been started. The default needs an ADR of its own, with its criteria written first. `<code>` is a frozen checkout of the release that has this, `T` this folder's `validation/level_bound/run.py`, `W` a work folder; one fit at a time, with `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=VECLIB_MAXIMUM_THREADS=1`. `SMOKE=1` in front stops before the fit and shows the limits.

1. **PLATO with the option itself** (arm B patched the settings in, with +-0.01 for all): `for n in 0 1 2 3 4 5 6 7; do python -I $T plato <code> ~/DEV/firefly-runs/plato_1222/plato.py ~/DEV/firefly-runs/plato_1222/store $W/plato $n; done`, then `python -I ~/DEV/firefly-runs/plato_1222/plato.py read ~/DEV/firefly-runs/plato_1222/store $W/plato`.
2. **Precise JWST curves, off and on:** `python -I $T fit <code> $W/w39_off "WASP-39 b" '{"mission": "jwst", "jwst_instruments": ["NIRISS", "NIRSPEC"]}'` and the same into `$W/w39_on` with `"level_bound": 0.05` added; likewise `"WASP-18 b"` and `"GJ 3470 b"` with `{"mission": "jwst"}`.
3. **Joint fits with a star whose TESS fit loses its transit:** off and on, `python -I $T fit <code> $W/w127_on "WASP-127 b" '{"mission": ["tess", "jwst"], "level_bound": 0.05}'` and `python -I $T fit <code> $W/k11_on "KELT-11 b" '{"mission": ["tess", "cheops"], "level_bound": 0.05}'`.
4. **Nothing that is right gets worse:** off and on, `"TrES-2 b"` with `{"mission": "kepler", "curve_sample": 0.1, "seed": 1}`, `"WASP-43 b"` with `{"mission": "hst"}` and `"WASP-39 b"` with `{"mission": ["tess", "jwst"], "jwst_instruments": ["NIRISS"]}`.
5. **Own ground curves** (HAT-P-26 b, the table of A-thano et al. as described in `~/DEV/firefly-runs/hatp26_external/manifest.json`): off and on, `python -I $T fit <code> $W/h26_on "HAT-P-26 b" '{"mission": "external", "external_curves": "<home>/DEV/firefly-runs/hatp26_external/manifest.json", "level_bound": 0.05}'`.

Run 1 decides whether the repair of decision 9 is switched on; 2 and 3 are where the option has something to win and where a limit of +-1 may be too wide.

## Should it be the default for a fit of TESS with another mission? (test written 2026-12-24, before its runs)
Asked for by the owner. Five planets, each with the bound off (today's default) and on (`level_bound=0.05`), on one frozen 0.69.2, nlive 800, 8 processes, all the curves, one fit at a time (`~/DEV/firefly-runs/joint_bound_1224`):

| | Missions | Why |
|---|---|---|
| WASP-39 b | TESS, NIRISS | Right today: must stay so |
| HAT-P-26 b | TESS, NIRISS | The same, a shallow transit |
| WASP-127 b | TESS, JWST | Its fit of TESS alone loses the transit without the bound |
| KELT-11 b | TESS, CHEOPS | The same |
| GJ 3470 b | TESS, JWST | An M dwarf, four JWST filters with limits of +-1 |

1. **No transit is lost with the bound:** b under 1 + Rp/R\* and no curve at a wrong level (ADR 0034) on any of the five.
2. **Nothing gets worse:** no parameter (a/R\*, i, and Rp/R\* of the TESS filter) is further from its published median (`consensus_2026-12-11.csv`) than in the pair's other arm by more than 1 combined error of the pair. A planet whose arm without the bound finds no transit passes this if the arm with it finds one. Rp/R\* of the other filters is reported, since the published values are not of those bands.
3. **The limits do not bind:** in each arm with the bound, at most 5% of the detrending coefficients of the filters that are not TESS are beyond 90% of their limit, and no level is within 0.005 of the edge of its bound.
4. **It costs no more than twice the time**, summed over the five.

**It becomes the default for fits of TESS with another mission if** all four are met. It has shown its worth, and not only done no harm, if a transit that is lost without it is found with it on at least one planet; if none is lost either way, that is said, and the owner decides whether harmless is enough.
**If a planet fails 1 or 2** the pair is repeated once. If the repeat passes the result is mixed and goes to the owner; if it fails again the option stays off. The limits and the bound are not changed on the way.

**What it does not decide:** JWST, HST, Kepler, CHEOPS or the user's own curves without TESS (runs 1, 2, 4 and 5 above). One pair a planet shows a failure and not a small bias.

**State on 2026-12-26: nine of the ten fits are good and one has to be repeated, so nothing is decided.** GJ 3470 b without the bound was made on a day on which MAST delivered none of its four JWST observations, and is a fit of TESS alone (33 curves in 1 filter, against 37 in 5 of its partner). It is no pair, and this is no failure of the planet as meant above: that one fit is made again on the same version. `validation/level_bound/pairs.py` reads the pairs.

**Result (2026-12-27, `validation/level_bound/pairs_2026-12-27.txt`).** GJ 3470 b was made again with all its data (37 curves in 5 filters).
1. **Met.** Every one of the five has a transit with the bound, and no curve is at a wrong level.
2. **Met.** No parameter is further from its published median than in the other arm by more than 0.05 combined errors. Rp/R\* of the other filters moves by 0.73 combined errors at most (KELT-11 b, CHEOPS).
3. **Met.** None of the 20 detrending coefficients of the other filters is beyond 90% of its limit (the largest is at 60%, WASP-127 b), and no level is within 0.005 of the edge.
4. **Met.** It takes 0.86 times as long.

**It has done no harm, and it has not shown its worth:** no transit is lost without the bound on any of the five. WASP-127 b and KELT-11 b, whose fits of TESS alone lose theirs, keep them in a joint fit, where the curves are divided by their median and have a noise term. As written above the owner decides whether harmless is enough. **The owner's choice, 2026-12-27: it is the default (0.73.0)**, since it costs nothing and guards against a failure that is a bad one. The five pairs had JWST or CHEOPS beside TESS; with HST, Kepler, K2 or a user's own curves beside it no fit has been made.

These fits are also of two filters or more, so they count in the trial of ADR 0079, **each pair as one fit, since both arms are of the same data**.

## Expected behaviour
`firefly('X b', mission=['tess', 'jwst'], level_bound=0.05)` says `Levels: the normalisation of each curve is held within 5% of 1; detrending limits, of the flux per day: TESS +-0.0053, JWST NIRISS +-1 (ADR 0062).` TESS alone is as ADR 0055 says. `variables.txt` gives the limits of each filter.

## Verification
Criterion 1 is a regression check against our own release. 2, 3 and 4 use real curves and arithmetic, not a published number. **What stays unchecked is what matters most: no nested-sampling fit has been made with the limits of this ADR**, and the PLATO runs used +-0.01 for every planet.

## What would make this wrong
A fit of precise JWST curves that loses its transit with the bound on, because +-1 is still too wide. Run 2 would find it.
