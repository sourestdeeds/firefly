# A neural network which predicts the posterior of a transit fit: what has been published

This review was made on 1 January 2027, ahead of the work listed in the [roadmap](roadmap.md) for after version 0.80. The question is whether a network can be given a lightcurve and its priors and return the posterior
of Rp/R\*, a/R\* and b, how this has been done for similar problems, and what can go wrong.

The arXiv API and a web search were used for transits, light curves, neural posterior estimation and model misspecification, and the papers closest to the question were chosen. Only the passages named in
[the literature index](literature.md) were read, which for most is the abstract.

## In short

- The method is established and is called neural posterior estimation (NPE): a network is trained on simulations, and then returns a posterior for new data in seconds.
- No paper was found which does this for Rp/R\*, a/R\* and b of TESS transits. This is not proof that there is none.
- Its known weakness is that it can be overconfident, most of all where the data differ from the simulations. As such, it has to be tested in the same way as Firefly, and it should not replace the sampler without a check.

## Transits

- **Salinas et al. 2026 (2610.24882)** train a convolutional network on 300,000 simulated TESS lightcurves to give the depth, duration and mid-time of a single transit, each with a Gaussian error. The simulations hold white noise,
  correlated noise, stellar variability and outlying points. After a scaling of the errors, the truth is within them in 70 to 73% of simulated cases (68% expected), and the network was compared with six fitting methods on 120
  confirmed planets. It does not give a posterior, nor Rp/R\*, a/R\* or b.
- Two code projects which apply NPE to transits appeared in the web search. They are not papers and were not read.

## The same method for similar problems

- **Eclipsing binaries.** Blaum Hough and Bloom 2026 (2604.19919) return a posterior of 16 parameters, with noise and times of observation taken from real surveys, and check it on nearly 5,000 simulations held back from training. This is the closest
  design to ours. Their calibration is shown on simulations, and they note that differences on real systems are more likely to come from the model or the data.
- **Microlensing.** Zhang et al. 2021 (2102.05673) train on 291,012 simulations, and propose that the result be refined by a sampler.
- **Atmospheric retrieval.** Vasist et al. 2023 (2301.06575) find posteriors in agreement with nested sampling within seconds. Gebhard et al. 2024 (2410.21477) tell the network the size of the error bars, so that one network serves many
  noise levels, and correct its result by importance sampling.
- **X-ray timing.** Huppenkothen and Bachetti 2021 (2104.03278) use it where an instrument's effect can be simulated more easily than it can be written as a likelihood.

## Checking and correcting the network

- **Importance sampling** (Dax et al. 2022, 2210.05686; Zhang 2023, 2312.03824; Gebhard et al. 2024): the samples of the network are weighted by the true likelihood and priors. This gives the exact posterior of that likelihood, and
  the share of samples which survive shows when the network has failed.
- **nbi** (Zhang 2023, 2312.03824) is an open package which does NPE with importance sampling, and includes networks made for lightcurves.
- **Coverage tests** ask how often the truth lies within the stated region. TARP (Lemos et al. 2023, 2302.03026) tests all of the parameters together.

## What can go wrong

- **Overconfidence.** Hermans et al. 2021 (2110.06581) find that all of the methods which they tested can give posteriors which are too narrow, and that combining several networks helps.
- **Simulations which differ from the data.** Cannon et al. 2022 (2209.01845) find the effect can be severe, and that no remedy which they tried prevents it in all cases.
- **A remedy in research.** O'Callaghan et al. 2025 (2509.05724) learn a model of the difference from observations without labels.

## Using a network to speed the fit itself

- **Posterior repartitioning** (Chen, Feroz and Hobson 2019, 1908.04655) gives nested sampling a guess of where the answer lies by moving weight between the prior and the likelihood, while their product is unchanged, so that the posterior and evidence are too. A poor guess is guarded against by fitting how far it is trusted.
  Petrosyan and Handley 2022 (2212.01760) use this with a proposal supplied from elsewhere.
- **A network trained during the fit.** Williams et al. 2021 (2102.11056), in the sampler nessai, needed about half the likelihood evaluations of dynesty for gravitational waves, and state that it is meant for likelihoods which are expensive to compute.

## What this suggests for Firefly

These are our own conclusions, which no paper states.

- **Importance sampling and honest errors pull apart.** Weighting by TransitFit's likelihood gives TransitFit's answer, including errors which are too small, as that likelihood takes the noise to be uncorrelated. The two uses should
  thus be kept apart: with importance sampling, the network is a faster route to the same fit; without it, and trained on real noise, it may give more honest errors, which only a coverage test can show.
- **Noise from real stars, split by star.** The stars used for the test, among them the eight of our injections, must not appear in training.
- **Priors, period and noise level as inputs**, so that one network serves many planets.
- **For speed, guide the sampler and do not narrow the priors.** A prior narrowed by a network which has seen the lightcurve uses the data twice. Posterior repartitioning leaves the answer unchanged. It could likely be set up from Firefly's side, without editing TransitFit; this has not been tried.
- **Apple silicon.** The owner asks that it runs well there (2027-01-01). The machine used is an M1 Max with 64 GB. PyTorch or MLX would use its graphics processor, while TransitFit samples on the processor cores; neither has been tried here.
- **A small first trial:** one sector of TESS, a folded lightcurve, circular orbits, and the three parameters. It would pass if the truth lies within 1 error in 58 to 78% of our injected planets, and within 2 in at least 90%, in two sets,
  with values no further from the truth than Firefly's. The thresholds are those of ADR 0087; they are to be fixed in an ADR before any training.

## Not yet known

- How many simulations are needed. The counts above are of about 300,000, for other problems.
- How long training would take on the machine used for Firefly. The eclipsing binary paper quotes 10 to 15 hours on a large graphics card (NVIDIA A100). This has not been measured here.
- Whether a lightcurve is better given folded or transit by transit.
