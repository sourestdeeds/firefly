# 0054: Before the fit, is the transit in the data?

- Status: Accepted (criterion 3 not met, the others met)
- Date: 2026-12-22

## Feature
Before TransitFit is called, measure the depth of the transit at the predicted times in the curves that were cut, and say how clearly it stands out. A fit takes an hour or more and
always returns numbers, so a planet too shallow for the data, a wrong ephemeris or a wrong archive radius shows only afterwards, if at all. The verdict (ADR 0049) judges the finished fit;
this is its other half. It also separates two failures the verdict cannot tell apart: a fit that found no transit because there is none to see, and a fit that lost a transit that is
plainly there (ADR 0040). It advises. It changes no curve, prior or setting, and never stops a run.

## Scientific basis
- Pont, Zucker & Queloz 2006 ([astro-ph/0608597](https://arxiv.org/abs/astro-ph/0608597), raw text, Sections 2.1 to 2.6): the significance of a transit is its depth over the uncertainty of the
  depth (Eq. 2); with correlated noise that uncertainty is the scatter of means over a transit's duration, not sigma / sqrt(n) (Eqs. 6 and 7).
- Sullivan et al. 2015 ([1506.03845](https://arxiv.org/abs/1506.03845), raw text, the paragraph of Fig. 15): a signal-to-noise ratio of 7.1 gives about one statistical false positive in
  2 x 10^5 TESS light curves, the number Jenkins et al. (2002) found for Kepler; they adopt 7.3 for a TESS-specific loss. That threshold is for a **search** over many periods and phases. Here the time is known, so 7.1 is
  stricter than chance needs. It is kept because what matters here is a transit that can be measured, and no published threshold for that was found.
- **Not read:** Jenkins et al. 2002 (cited through Sullivan et al.).
- **No published support:** the use of the transit's shape from the archive as the template, and the depth limits, which are Firefly's own prior on Rp/R\* (0.5 to 1.5 times the archive's).

## Acceptance test (written before the code)
Offline; no nested sampling. Script `validation/preflight/check_preflight.py`.

1. **Real transits.** On the cut curves of the 14 scoreboard planets (`dry/base`, the curves a default fit would be given): S/N at least 7.1 for all 14, and no warning for any. Wrong if a planet whose fit is known to be right is warned about.
2. **No transit there.** Every sector of the eight injection stars (ADR 0050's store) cut 0.3 of a period after the real transit, one trial for each star and sector: at most 2% of the trials at S/N 7.1 or more, and at least 90% with |S/N| under 3.
   Wrong if stellar variability or systematics look like transits.
3. **Transits of known depth.** The 96 injections of ADR 0050 (one sector, depth 0.5 to 1.7 times the archive's, any impact parameter up to 0.9), measured with the archive's shape as a run would: the measured depth is within 3 of its errors or within 15% of the injected mid-transit depth
   for at least 90%, and every injection whose true depth is over 10 of its errors is found.
4. **It changes nothing.** Dry run against the release before it (default, `fit_ttv`, `edit_priors`, TESS + JWST): no difference in curves, priors, detrending or the call. The end of a run differs only by the new file.
5. **It is quick.** Under 10 s for WASP-18 b's 224 curves.
6. **It is caught when broken.** Mutations of the depth, the error, both limits and the verdict's sentence fail a test.

## Results (2026-12-22, `validation/preflight/check_preflight_2026-12-22.txt`)
1. **Met.** 14 of 14 planets at S/N 7.1 or more (the lowest KOI-94 d, 27.8) and none warned about.
2. **Met.** 40 trials: none at 7.1 or more, the largest 3.0; 97.5% under 3 in size. The spread of the S/N is 1.10, so the errors are about right.
3. **Not met.** 83% of the 96 injections are within 3 errors or 15% of the true depth, against the 90% asked. The median offset is -0.5% and all 91 with a true depth over 10 errors are found.
   The 16 misses all have an impact parameter of 0.64 or more and read 17 to 42% too shallow: the template has the archive's shape, and a transit near the limb is shorter and rounder. The depth is therefore documented as a check and not a measurement,
   and the warning about a shallow transit names a grazing planet as a possible cause. No injection came near the limits that cause a warning (0.25 and 2.25; the lowest reading is 0.30).
   Fitting the shape as well would remove the bias and is what the fast fit (ADR 0045) does; it was not added here, because finding the transit does not need it.
4. **Met.** Against 0.42.1 (default, `fit_ttv` and `edit_priors` on WASP-43 b, WASP-4 b and TrES-2 b; WASP-39 b with TESS and NIRISS) the only difference is the new line on the console; what a finished run leaves behind is identical when it is replayed. (The `edit_priors` arm was compared with 0.40.0.)
5. **Met.** 0.2 s for WASP-18 b.
6. **Met.** 17 mutations; two (beta, the limit 7.1) were missed at first, got tests, and are caught.

## Decisions
- **One number for each filter.** Each curve is fitted by linear least squares with a straight baseline and the archive's transit shape (the template of ADR 0015), at the priors' period and t0. Curves that do not cover the transit are left out. The
  depths are averaged with their weights.
- **The error is the larger of three.** Each curve's error is scaled by the square root of its reduced chi-squared and by beta (red noise), as the mid-times of ADR 0015 are, and the average's error by the scatter between the curves when that is larger than their errors say (Pont et al.'s point, measured between transits).
- **Two warnings.** Under 7.1: no transit stands out. Depth outside what the Rp/R\* prior can reach, by 3 errors: the fit cannot arrive at the depth in the data.
- **Written to `preflight.json`** and read by the verdict, which adds one sentence to a failed fit: whether the transit was in the data.
- **Not timed, not checked:** a filter whose curves are not to be timed (`Mission.timed`, the HST ramps) is left out and the run says nothing of it.
- **Rejected:** stopping the run (the check can be wrong and the user asked for a fit); a box search for the period (the period is known); lightkurve as a dependency (nothing here needs it).

## Expected behaviour
One line for each filter before the fit, for example `Transit in the data: TESS, depth 1.00 +- 0.0086 of the expected, S/N 117 from 120 curves.` A warning in its place when one of the limits is passed. If the
check cannot be made the run says why in one line and goes on.

## Verification
Criteria 1 to 3 use real TESS data; 2 and 3 have a known answer. None is a published number. Not checked: other missions' data beyond the dry run, and planets fainter than these.

## What would make this wrong
Curves whose real transit has a different shape from the archive's would read a biased depth (criterion 3 measures it). A transit present but at another time reads as absent: that is reported as "at the predicted times".
