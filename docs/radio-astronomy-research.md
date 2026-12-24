# What radio astronomy can teach transit photometry

Asked by the owner on 2026-12-24: is there anything in radio astronomy that would help our fits? Nine papers were read for it, in the parts named in `docs/literature.md`. **Nothing here is built.** The numbers marked "ours" are a first look (`validation/radio/`), made without a test written beforehand.

Pulsar timing is the closest relative: it fits a known shape to repeated, noisy events, wants their times and honest errors, and joins many instruments with different faults.

## The ideas, by what they would give us

| | From | What it would mend | Verdict |
|---|---|---|---|
| **1. Find bad points and leave them out, or give them little weight** | Interference flagging; pulsar timing | PRISM's depth; the error of CHEOPS | **Worth building first** |
| **2. Noise that is correlated in time, as part of the fit** | Pulsar timing arrays | JWST errors that are too small | **Worth a prototype**, on that of ADR 0042 |
| **3. A higher S/N before a mid-time is used** | Pulsar timing | Errors of the times of faint transits | Small, cheap |
| **4. Lessons on signal loss** | 21 cm cosmology | The injection tests | A check of what we do; no change |
| **5. Fast folding** | Pulsar searches | Finding a transit | Not needed |
| **6. Hidden Markov models for jumps** | Pulsar glitches | The jump warning, period changes | Not now |

### 1. Bad points
Firefly takes out what a mission flags, and no other point. **Vallisneri and van Haasteren 2017** show what a few outliers do to a fit that also fits its noise, as ours does for JWST and CHEOPS: in their example three bad times of 64 raise the fitted noise to 1.6 times the true one. Their cure is a likelihood in which each point may be bad, with a probability that is fitted. **Offringa et al. 2010** flag interference with `SumThreshold`: a limit for one sample, and lower ones for the sums of 2, 4, 8 and more neighbours, so that a run of slightly bad points is found as well.

**Ours:** the residuals of 24 filters of saved fits.

- **TESS: no need.** The largest share of points over 4 sigma is 0.3%, and leaving them out moves no depth by more than 0.3 of its error.
- **PRISM of WASP-39 b: this may be the fault we have known since ADR 0005.** A quarter of its 21,500 points lie far from their neighbours, nearly all of them below, by up to 48%. Its radius comes out 11% too small. Its depth would have to be some 27% larger than the fitted one to agree with the other instruments. Without those points it is 15 to 27% larger:

| Running median | Points left out (over 5 sigma) | Depth, over the one that Firefly fitted |
|---|---|---|
| None | 0 | 0.94 +- 0.01 |
| 11 points | 5,250 | 1.16 |
| 31 points | 5,369 | 1.23 |
| 101 points | 5,267 | 1.27 |

  **The depth depends on how they are found**, so this is not yet a measurement. When a quarter of the points are bad, "outlier" is a weak word for it: the cause is probably in the detector, and leaving the curve out may still be right.
- **CHEOPS, KELT-11 b:** 5 to 15 points of 1,512, one of them off by 3.3%. Without them the depth rises by 2%, towards the published one, and its error in our simple fit falls to a quarter (3.2% to 0.7%). In the real fit the noise term takes them up, as in the paper's example.
- **G140H of WASP-39 b:** 50 to 240 points lie low, by 0.1%, and the depth does not move.

### 2. Noise that is correlated in time
Pulsar timing has a standard recipe (**NANOGrav nine-year, Arzoumanian et al. 2015**): for each instrument a factor on the stated errors, a term added in quadrature, a term for what all measurements of one moment share, and slow noise with a power law spectrum. The parameters that enter linearly are integrated out by algebra (**van Haasteren and Levin 2013**), and slow noise is written as a sum of a few sines and cosines, which are linear as well and cost little (**van Haasteren and Vallisneri 2014**). Van Haasteren and Levin also warn that ignoring correlated noise can bias the parameters severely.

We have the added term (`error_scaling`) and nothing for noise that is correlated. **Ours**, as the scatter of 20 minute means over what white noise would give (points over 4 sigma left out):

| Data | Ratio |
|---|---|
| TESS, 14 planets | 0.90 to 1.24 |
| JWST, NIRISS, G140H, G235H, NIRCam | 1.4 to 1.9 |
| CHEOPS, KELT-11 b | 2.8 |
| JWST, G395H (both detectors) | 3.8 and 4.0 |
| MIRI | 1.0 |

So for JWST the errors of a depth are likely to be too small by a factor of about 1.5 to 4, and those of TESS are about right. **This may bear on the 40 s between TESS and NIRISS** in WASP-39 b's joint fit, which was not looked into. ADR 0042's prototype already integrates the level and the baseline out: a few sines and cosines for each curve would be more columns of the same matrix. TransitFit's own likelihood takes the points as independent, so it could not be done there without changing it. Cubillos et al. 2017, read earlier, found that the usual ways to allow for such noise covered the truth in only some 45 to 65% of trials where 68% was right, so it needs an injection test.

### 3. The times of faint transits
Below an S/N of about 10 the error of a time from a fitted shape is too small and its distribution has long tails, and NANOGrav leaves out every time under 8 (its Appendix B). Our mid-times (ADR 0015) ask for 5. **Ours**, on 1,500 simulated transits for each row, with white noise:

| S/N | Scatter over the stated error | Beyond 3 errors (0.3% is right) |
|---|---|---|
| 5 | 1.42 | 4.7% |
| 7 | 1.19 | 2.2% |
| 8 | 1.08 | 1.3% |
| 10 | 1.06 | 0.9% |
| 15 | 0.95 | 0.2% |

The core of the distribution is right at every S/N; it is the tails that are wrong. The linear fit already drops times beyond 4 sigma, so little harm is likely. A limit of 8 would be a small change and would cost the faintest planets their data ephemeris.

### 4. Signal loss
Experiments on the 21 cm line remove a foreground far brighter than the signal, and take some of the signal with it. **Cheng et al. 2018** had to raise a published limit because the loss had been measured with the injected signal alone, and not together with the data it correlates with. Our baseline can take part of a transit in the same way. ADR 0050 injects into real curves and runs all of Firefly on them, baseline and all, so it does it the right way; the thing to add is the recovered depth against the injected one for shallow and deep transits apart.

### 5. Fast folding
**Shahaf et al. 2022** (fBLS) use the pulsar searchers' fast folding to look for planets with periods under a day at a fraction of the cost. Firefly fits planets whose period is known, and where the ephemeris is poor it searches a narrow range (ADR 0060). It would matter only if Firefly were to search for new planets.

### 6. Jumps
**Melatos et al. 2020** find glitches of pulsars with a hidden Markov model that knows slow wandering from sudden steps, and give its rate of false alarms. Our jump warning (ADR 0077) does this with one limit. Better to first see what the warning finds.

## What I would do
Idea 1 first: a step before the fit for JWST and CHEOPS that finds points far from their neighbours, says how many there are, and leaves them out if they are few; where they are many, as for PRISM, a warning that the curve is not to be trusted. TESS stays as it is. Its test has to be written first and include that it leaves the depth of good curves alone, that it does not cut the transit's own edges, and injected transits in curves with real bad points. Then idea 2 as a prototype.
