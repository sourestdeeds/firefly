# What the papers say about our open failures (2026-12-21)

A review aimed at the fits Firefly still gets wrong. Four searches by a small model found about 45 candidates; the passages behind every statement here
were then read in the papers' own text, and each paper read has its row in [the literature index](literature.md). "Our inference" marks what is not the
papers' own statement.

## 1. The geometry of a shallow planet comes from its star, not from its light curve

**55 Cnc e.** Our TESS fits give a/R\* 2.6 to 3.0 and b about 0.7, against 3.52 and 0.37. The published fit of the same telescope's data (Zhao et al. 2022, arXiv:2212.03953) has Gaussian
priors on the star's mass and radius, the radius measured by interferometry. The two solutions have nearly the same duration (our arithmetic: 1.57 h against 1.54 h), so the light curve
hardly separates them and the star does. (Kipping and Jansen 2020, arXiv:2009.12601, find b = 0.35 from one sector and do not state their priors, so whether the light curve alone could do it is open.)

**HD 3167 b.** Bourrier et al. 2022 (arXiv:2209.06937) fit the stellar density with a normal prior of 1.289 +- 0.048 solar and find b = 0.18. Coy et al. 2026 take their priors from it. Our fits have a prior 20% wide on a/R\* and
land at 4.6 to 4.9 or at 2.75 to 3.74.

**What we do.** The prior on a is the archive's value with a width of 20%. ADR 0027 asked whether the star's density gives a better *centre* and found that it does not, because the archive's a already is Kepler's third law
applied to the same star. **It did not ask about the width.** Tayar et al. 2020 (arXiv:2012.07957) give systematic floors of about 4% in the radius and 5% in the mass of a solar-type host, which is 4.3% in a/R\* (our arithmetic): a fifth of
our width, with a published reason, where the 20% has none.

**Evidence of our own for it:** HD 3167 b with a 5% prior gave the good solution in two runs of two (ADR 0040). **Against it:** 55 Cnc e with a 5% prior still moved to 3.00, three prior widths from its centre, so its TESS curves do prefer a wrong
geometry, and the prior would hide that rather than cure it. Zhao et al. left out Sector 21 for "high-frequency correlated noise" and gave each sector a Gaussian process.
The archive's stars disagree with good transit fits by about 5% for WASP-43 b (5.10 against 4.87), so a width under the floor would do harm.

## 2. KELT-11 b was right

We have written that KELT-11 b's Rp/R\* is 10% low. Colon et al. 2020 (arXiv:2005.05153) fitted TESS data alone, with other codes: **0.04644 +- 0.00065**. Ours are 0.0462 to 0.0464. Their a/R\* is 4.82 +0.14 -0.13 against our 4.95 to 4.99, and their b 0.49 against our 0.4.
The published values split by instrument (NASA's table): the two TESS-only fits give 0.0464 and 0.0475 (Patel and Espinoza 2022), and the other four 0.0510 to 0.0519, which set the median of 0.0512 that we score against. **The error was in our yardstick**, and ADR 0040, 0047 and 0049 are to be read with that.

That does not make the TESS value the true one. Han et al. 2025 (arXiv:2506.19985) find that radius ratios resting on public TESS light curves are 6.1% +- 0.3% too small on average, from the correction for neighbouring stars' light, while ground-based ones agree with theirs. It is a statement
about a population and does not say that KELT-11 b is affected. Firefly uses the SPOC light curves and says nothing about it.

## 3. The number of live points

Buchner 2026 (arXiv:2606.22929, a preprint) shows when nested sampling loses one of two solutions by chance: when the live points do not comfortably exceed H / p, with H the information gained and p the smaller solution's share. **Applied to our runs (our inference):** the folded fit of HD 3167 b gains about 13
nats at 800 live points, so only a solution with a share under about 2% is at risk; a first-stage batch gains about 100, so one with a share under about 13% is. More live points would therefore not cure HD 3167 b's folded fit, where the good and bad runs also have the same evidence (ln Z -3548.0 to -3550.9).
Two solutions that fit equally well are the likelier reading, which leads back to section 1.

## 4. The baseline and the errors

- Luger et al. 2017 (arXiv:1710.11136): a linear baseline with a **Gaussian** prior integrates out exactly. This is the published basis for ADR 0042, and says what our uniform priors would have to become.
- Cubillos et al. 2017 (arXiv:1610.01336): with injected signals, inflating the errors by beta helps and still covered the truth in only 45 to 65% of trials where 68% was meant. A jitter term or beta does not make errors honest; only injection shows whether they are.
- Ivashtenko and Zackay 2026 (arXiv:2609.23159, a preprint) test their posteriors that way: the true values' p-values must be uniform. This is the test for our injection runs.
- Gilbert et al. 2022 (arXiv:2206.03432) recommend sampling the duration, or the true stellar density, in place of a pseudo-density, and warn that a/R\* can bias in the same way (1.6% in Rp/R\* for the median Kepler target).
- Chen et al. 2019 (arXiv:1908.04655): a prior taken from a quick fit can be used without trusting it, by letting the sampler decide how much of it to keep. This is a safer form of ADR 0045 than a narrowed prior.

## 5. Timing

Adams et al. 2024 (arXiv:2404.07339) are the model to follow for roadmap 2.1: Delta BIC of a quadratic against a linear ephemeris, repeated leaving out each time in turn, and again with all errors scaled to a reduced chi-squared of 1. That turns WASP-12 b's 936 into 331 and most others' into nothing. They also find that a published T0 or a
stacked time mixed with single transits, and HJD/UTC read as BJD/TDB (69 s), make false detections.

## What should change, in order

1. **A prior on a/R\* from the star with a published width** (its own errors, not under 4.3%), tested on 55 Cnc e, HD 3167 b and the planets that are right. Needs an ADR, and Eastman et al. 2022 (arXiv:2209.14301) read first. *The most promising change for shallow planets.*
2. **Score TESS radii against TESS radii.** The consensus of published values mixes wavelengths and eras; the verdict's scoring (ADR 0049) is the first to correct.
3. **Injection and recovery with the uniform p-value test**, which is the only one that says whether our errors are honest.
4. **Say something about dilution**, after finding out what the SPOC light curves already correct.
5. **55 Cnc e: leave out Sector 21 or model its noise**, and see whether the geometry moves.
6. Duration in place of a/R\* is not possible without changing TransitFit; the first item gets most of it.

## Not found, or not read

No published pass or fail rule for an automatic transit fit; no paper reporting two solutions for HD 3167 b; no measurement of how much a quadratic baseline biases a TESS a/R\*. Gilbert 2022 on umbrella sampling, Eastman et al. 2022 and the candidates the searches listed beyond the rows of the index were not read.
