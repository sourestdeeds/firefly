# 0097: Markov chains in place of nested sampling, as an option

- Status: Proposed
- Date: 2027-01-02

## Feature
`sampler='chains'`: an optimiser finds the peak of the posterior, and several Markov chains then explore from different places near it, until they agree with each other and hold enough independent samples. The default stays `'nested'`. The reason is time: most of a fit goes on sampling batches of up to 25 parameters, and in ADR 0096 one
long chain gave the right answer for five such batches in 4 to 12 minutes where nested sampling took 11 to 31.

## Scientific basis
**No paper was read for this.** Random-walk Metropolis sampling, its scaling with the number of parameters, and the comparison of several chains (R-hat) are textbook methods, used here from general knowledge; the numbers below were chosen by trial on our own problems. TransitFit's papers use nested sampling, and results from this option should say that they do not.

## Design
- **Start:** the optimiser of ADR 0096 from several points. The chains begin at different ends of what it finds, spread about.
- **Chains:** four. Their steps follow the covariance of all four, learned in a warm-up whose samples are thrown away, and fixed after it.
- **Stop:** when R-hat is under 1.01 for every parameter and the four together hold at least 2,000 independent samples of each (1,000 until criterion 1 was first read, below). A batch which has not got there after a set number of steps is sampled by nested sampling, and the log says so. So is one for which no transit is found.
- **What TransitFit gets:** equally weighted samples with their likelihoods, and the peak itself with no weight, so that its `Best` is the real one. TransitFit is not edited.
- **What is given up:** the evidence, which Firefly does not use; and a second solution far from the first, which chains do not find if none of the starts is near it.

## Acceptance test (written before the code)
1. **Right and repeatable:** on the five saved batches of ADR 0096, two runs each: a/R\*, inclination and Rp/R\* within 0.15 errors of the long chains' medians, and errors 0.9 to 1.1 times theirs, in every run.
2. **The same planets:** full fits with 8 processes of HD 3167 b, 55 Cnc e, KELT-11 b, WASP-127 b and WASP-43 b, both ways: Rp/R\*, a/R\* and b within 1 error.
3. **Faster, enough to be worth it:** the five together take at least 40% less time, and none takes longer.
4. **Safe where the truth is known:** on 96 injected transits (numbers 0 to 47 and 96 to 143), both ways: no more fits over 3 errors from the truth in Rp/R\*, a/R\* or b, and the share of Rp/R\* within 1 error no more than 5 points further from 68%.
5. With `sampler='nested'` everything is as before; the quick and slow tests pass.

**What follows:** all met, it is merged as an option and the owner is asked about the default. 1 not met: the design is changed before anything longer is run. 2, 3 or 4 not met: it is not merged.

**Reported without a criterion:** how often a batch fell back; memory.

## The first reading of criterion 1, and what was changed (2027-01-02)
With 1,000 independent samples, two runs of each of the five batches: 29 of the 30 values were within the limits, and the error of WASP-127 b's inclination was 0.89 of the reference in one run, where 0.9 was asked. **So it was not met**, by what looks like the noise of so few samples. 2,000 are now asked for, and the criterion is
read again on new runs with other seeds. Two other kinds of step were tried for the curved valley, differences of earlier samples and steps along one axis of the covariance; neither gave more independent samples for a step, and neither is in the code.

**Read again with 2,000 (two new runs of each batch): met.** All 30 values are within the limits, the errors 0.94 to 1.06 of the reference and the medians within 0.09 errors. On one core, with other fits running: WASP-43 b 3 minutes, KELT-11 b 5, HD 3167 b 3 to 4, 55 Cnc e 9 to 10, WASP-127 b 12 to 18 (nested sampling: 13, 31, 11, 11 and 29, on a less busy machine).

## What would make this wrong
- Chains which agree with each other and have all missed the same thing. Criterion 4 is the test for it.
- The long chains used as the reference are the same kind of method. Nested sampling agrees with them to within its noise (ADR 0096), which is the independent check.
