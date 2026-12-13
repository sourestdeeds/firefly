# 0027: Should the prior on a/R* come from the stellar density?

- Status: **Proposed** (2026-12-13; an offline analysis and a recommendation to leave the prior as it is; no code, no fit)
- Date: 2026-12-13

## Feature
The roadmap's "Priors still to be justified" lists the prior on `a`: a Gaussian 20% of the archive's value in AU, with the
likely basis for a rule being **the stellar density**, Kepler's third law from the host's mass and radius, which would also
constrain the eccentricity. This ADR asks whether that would give a better centre or a narrower width than the archive's
own value, using published fits as the target. It is the check for the roadmap item, not a feature.

## Scientific basis
- Kepler's third law: a/R\* = (G M P^2 / (4 pi^2))^(1/3) / R\*, with M and R\* the host's mass and radius. Standard; nothing
  here depends on a paper (Winn, arXiv:1001.2010, gives the same relation between a/R\* and the stellar density; **not read**
  for this ADR). No paper was found that recommends a width for a prior on a/R\* (the literature search of 2026-12-11,
  `~/DEV/firefly-runs/archive_prior_research/sources_2026-12-11.md`).
- NASA Exoplanet Archive `ps` table, queried 2026-12-13 (40,428 rows; `validation/priors/density_check_ps.py`): each row is
  one paper's solution with its own host values, so the table holds several published fits of a/R\* for a planet.

## What the first check got wrong
The check of 2026-12-12 (`~/DEV/firefly-runs/priors/density_check.py`) compared Kepler's third law with the composite
table's a/R\*, and found the ratio to be 1.000 for 10 of the 14 scoreboard planets. That is circular: NASA computes the
composite's a/R\* from the same host mass and radius. **It showed nothing, and its numbers are not used.**

## Acceptance test (written before the analysis, then run)
The density is worth adopting as a centre or a width only if, against a/R\* that **other** papers fitted to transits, it is
closer than the archive's own value (predictor A, the default row's a over its stellar radius, which is what the prior is
centred on today). Right: B (density from the default row's host and period) or C (density from the median of the other
papers' host values, with a different host reference) has a smaller median distance than A, by more than the 1 percentage
point that separates the planets' own spread. Wrong: no better. A target counts only if its paper is not the default row's,
and it is called non-circular if its a/R\* is not what NASA would compute from the row's own a and R\* (agreement within 0.3%).

## Result
`validation/priors/density_check_ps_2026-12-13.txt`. 3,103 published a/R\* values from papers other than the default, 1,063
planets; 388 of them are circular and set apart, leaving 2,715 for 979 planets.

| Predictor of the published a/R\* (non-circular) | median distance | 68% | 90% | 95% |
|---|---|---|---|---|
| A, the default row's a/R\* | 8.0% | 14.8% | 42.2% | 66.4% |
| B, density from the default host | 8.1% | 15.0% | 42.8% | 62.7% |
| C, density from independent host values | 8.4% | 16.7% | 44.9% | 62.4% |

One value per planet (the median of its non-circular targets, 979 planets): A 5.6%, B 5.6%, C 6.4%. The three give the same
answers to within a point because the archive's a is itself Kepler's third law applied to the default row's host values;
B only restates A, and an independent host (C) is a little worse, not better. For the 14 scoreboard planets with targets the
three agree to within a few per cent except Kepler-7 b (A/target 0.90), KOI-94 d (0.87 for A and B, 0.94 for C) and WASP-43 b
(C is 0.86, A 1.05).

**How wide the current prior is.** The share of non-circular targets that lie within a given distance of A: 5%: 39%, 10%: 57%,
15%: 68%, 20%: 74%, 30%: 83%, 40%: 89%, 60%: 94% (one value per planet: 82% within 20%, 93% within 40%). A Gaussian of 20% of
the value holds about 68% of the probability within 20% and 95% within 40%, so its width matches the observed distribution
(74% within 20%, 89% within 40%) to within about ten points; it is not too narrow and not obviously too wide.

## Decisions
**None to change the prior** (proposed): keep the Gaussian centred on the archive's a with 20% of the value. The density
gives no information the archive's value does not already carry, and the independent density is no closer to the published
fits. The roadmap row for `a` is marked as examined, not as waiting.

## Expected behaviour
Nothing changes in a run.

## Verification
An offline analysis of published values: **independent data** (other papers' fits), not a regression check. Its limits:
- The host parameters of the "independent" predictor (C) are other papers' values of the same star, not a separate
  spectroscopic catalogue; **SWEET-Cat was not fetched**, so a truly independent host measurement was not tried.
- Many published values descend from one another, so independence is partial.
- The circular signature (0.3% agreement with the row's own a and R\*) is a rule chosen here; a looser or tighter one moves
  388 rows in or out.
- It says nothing about whether a narrower or wider prior changes a *fit*; that would need the refits of ADR 0023's scoreboard
  and has not been done.

## What would make this wrong
- A fit whose posterior on a/R\* is pulled by the prior (the 1.2 sigma tail of the table above holds 26% of the targets
  outside 20%): the scoreboard's results, once it has them, show whether the planets outside the prior's width are fitted
  worse. Not examined.
- A host mass or radius that is far from the truth would move B and C together; a measured stellar density (asteroseismic,
  or from the transit itself) is a different predictor and was not tested.
