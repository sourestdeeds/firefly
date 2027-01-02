# Architecture decision records

One record per feature, written when work on it starts and updated as it goes. The
rules are in `CLAUDE.md` under "Starting a new feature". To add one, copy
`template.md` to `NNNN-short-name.md` and add a row below.

| ADR | Title | Status | Date | Touches |
|---|---|---|---|---|
| [0001](0001-object-oriented-rewrite.md) | Object-oriented rewrite | Accepted | 2026-12-05 | every module in `firefly/` |
| [0002](0002-fix-bugs-found-in-rewrite.md) | Fix the bugs found during the rewrite | Accepted | 2026-12-06 | priors, archive, retrieval, results, timing, runner |
| [0003](0003-spearnet-duration-estimate.md) | Transit duration estimate for the SPEARNET archive | Accepted | 2026-12-06 | prior_builder |
| [0004](0004-centre-tess-ephemeris-priors.md) | Centre the TESS ephemeris priors on the data | Accepted | 2026-12-06 | retrieval |
| [0005](0005-jwst-mode-listing-and-timing-diagnosis.md) | List the JWST modes in a fit, and what the 45 s offset is | Accepted | 2026-12-06 | missions/jwst |
| [0006](0006-centre-density-plot-window.md) | Centre the density plot window on the transit | Accepted | 2026-12-06 | results, plotting |
| [0007](0007-seed-the-curve-sampling.md) | Seed the curve sampling | Accepted | 2026-12-07 | curves, runner, retrieval |
| [0008](0008-asymmetric-errors-in-the-summary-tables.md) | Asymmetric errors in the summary tables | Accepted | 2026-12-07 | results, retrieval |
| [0009](0009-external-light-curves.md) | Fit light curves the user supplies | Accepted | 2026-12-07 | missions, curves, retrieval, runner |
| [0010](0010-fold-only-when-the-period-can-be-measured.md) | Fold only when a filter can measure the period, and check the fold afterwards | Accepted | 2026-12-07 | retrieval, curves, alignment |
| [0011](0011-hst-wfc3-systematics.md) | HST WFC3 systematics model, and HST in a fit alone | Accepted | 2026-12-07 | hst, missions/external, config |
| [0012](0012-hst-reduction-from-mast.md) | Reduce HST WFC3 visits from MAST with the user's own Iraclis | Accepted | 2026-12-07 | hst_reduction, results (model curve) |
| [0013](0013-density-plot-colours-and-binning.md) | The density plot: model line, colours and binned scatter | Accepted | 2026-12-07 | plotting/density, results |
| [0014](0014-hst-in-a-joint-fit.md) | HST WFC3 curves in a fit with other missions | Accepted (mechanism) | 2026-12-07 | config, retrieval |
| [0015](0015-data-driven-ephemeris.md) | A data-driven ephemeris, and the checks that depend on it | Accepted | 2026-12-07 | ephemeris, retrieval, alignment |
| [0016](0016-folded-batch-consistency.md) | Say when the batches of a folded fit disagree | Accepted | 2026-12-07 | alignment, retrieval |
| [0017](0017-console-stage-rules-and-warnings.md) | Stage rules, a firefly spinner and fewer warnings in the console | Accepted | 2026-12-07 | console, archive, auto_retrieval |
| [0018](0018-console-summaries.md) | One summary line where a run printed many | Proposed | 2026-12-07 | console, archive, curves, retrieval |
| [0019](0019-pinned-status-line.md) | One status line pinned to the bottom of the terminal | Accepted | 2026-12-07 | console, runner, retrieval |
| [0020](0020-eccentricity-in-joint-fits.md) | When a fit should let the eccentricity vary | Accepted | 2026-12-10 | prior_builder, retrieval, config |
| [0021](0021-archive-review.md) | Which exoplanet archives to read | Accepted | 2026-12-10 | archive, prior_builder |
| [0022](0022-joint-folding-ephemeris.md) | Fold with a period and t0 that were combined together | Accepted | 2026-12-11 | TransitFit, alignment |
| [0023](0023-scoreboard-and-held-out-planets.md) | The scoreboard and the held-out planets | Accepted | 2026-12-11 | validation/scoreboard |
| [0024](0024-archive-plumbing.md) | Eccentricity limits and errors from the archives, and exoplanets.org off by default | Accepted | 2026-12-11 | archive, prior_builder |
| [0025](0025-exoclock-ephemeris.md) | ExoClock as the default source of P and t0, chosen planet by planet | Accepted | 2026-12-12 | archive, retrieval |
| [0026](0026-inclination-prior.md) | The width of the prior on the inclination | Proposed | 2026-12-12 | prior_builder |
| [0027](0027-a-prior-from-stellar-density.md) | Should the prior on a/R\* come from the stellar density? | Proposed (recommends no change) | 2026-12-13 | prior_builder, validation/priors |
| [0028](0028-kepler-k2-cheops.md) | Kepler, K2 and CHEOPS light curves | Accepted with stated deviations (Kepler, K2 and CHEOPS built; K2 experimental) | 2026-12-13 | missions |
| [0029](0029-one-pipeline.md) | One pipeline: TessRetrieval folded into MultiRetrieval | Steps 1 to 5 built (step 5 verified 2026-12-21) | 2026-12-13 | retrieval, config |
| [0030](0030-detrending-limits.md) | The limits on the detrending coefficients | Settled by 0055 for TESS alone: limits that follow the star | 2026-12-13 | config, retrieval |
| [0031](0031-test-campaign.md) | A test campaign for the features added in 2026-12 | Proposed (future plan) | 2026-12-13 | validation |
| [0032](0032-hst-as-a-mission.md) | HST as a mission: visits found, reduced and cached by `HstMission`; WFC3 leaves external entries | Accepted | 2026-12-13 | missions, config, retrieval, hst |
| [0033](0033-light-curve-splitting.md) | Light-curve splitting: checked, left alone, with one known gap | Accepted | 2026-12-15 | curves |
| [0034](0034-wrong-level-curve-check.md) | Say when curves came out of the first stage at the wrong flux level | Accepted (warning only; out-of-sample test pending) | 2026-12-16 | alignment, retrieval |
| [0035](0035-missing-archive-values.md) | Priors for a planet whose archive row lacks an inclination or a semi-major axis | Accepted (no fit of a derived-value planet yet) | 2026-12-16 | prior_builder |
| [0036](0036-star-and-planet-figure.md) | The star and the planet on the density figure | Proposed (built; draft PR) | 2026-12-17 | plotting |
| [0037](0037-window-cap-for-short-periods.md) | Cap the per-epoch window for short periods | Accepted | 2026-12-17 | curves, TESS |
| [0038](0038-console-colour-flicker-quiet-workers.md) | Console colour, a firefly that flickers, and quiet worker processes | Accepted | 2026-12-18 | console |
| [0039](0039-eccentricity-in-tess-only-fits.md) | The eccentricity in TESS-only fits | Accepted | 2026-12-19 | priors, TESS |
| [0040](0040-bound-the-normalisation-constant.md) | Bound each curve's normalisation constant to the data's level | Carried out by 0055, with a bound for each curve | 2026-12-19 | fitting, TESS |
| [0041](0041-ultranest-as-the-sampler-an-experiment.md) | UltraNest as the sampler: an experiment, not a change | Proposed | 2026-12-19 | fitting |
| [0042](0042-marginalise-the-nuisance-parameters.md) | Marginalise the per-curve level and baseline out of the sampler: a prototype and its test | Proposed (prototype run: A, B, C met; D and E not met as written) | 2026-12-20 | fitting |
| [0043](0043-documentation-site.md) | A documentation site | Accepted | 2026-12-20 | docs, CI |
| [0044](0044-worker-guards.md) | Firefly sets up its worker processes itself: no `__main__` guard and no BLAS variables for the user | Accepted (guard met; the BLAS limit is protective, not shown needed) | 2026-12-20 | workers, retrieval |
| [0045](0045-a-fast-fit-sets-the-prior.md) | A fast fit of the folded curve sets the centre and width of the geometry priors | Option built, off by default (nested runs to do) | 2026-12-20 | prior_builder, retrieval |
| [0046](0046-module-layout.md) | A clearer layout of the package: `console/`, `utils/` and `analysis/` | Proposed (steps 1 to 3 built) | 2026-12-20 | every module (moves only) |
| [0047](0047-which-half-of-b5-failed.md) | Which half of B5 failed, the limits or the normalisation; and a jitter term on the planets that were right | Accepted (both parts met) | 2026-12-21 | validation, TESS |
| [0048](0048-progress-during-the-fit.md) | Progress during the fit, with one process and with several | Accepted | 2026-12-21 | console |
| [0049](0049-a-verdict-on-every-fit.md) | A verdict on every fit: do not use, caution, no problem found | Built (out-of-sample and injection tests pending) | 2026-12-21 | analysis, retrieval, validation/verdict |
| [0050](0050-injection-and-recovery.md) | Injection and recovery: are the values and the errors honest? | Accepted (errors of Rp/R\* too small: by a quarter over two sets; the rest met) | 2026-12-21 | validation/injection |
| [0051](0051-a-prior-on-a-from-the-star.md) | The width of the prior on a/R\* from the star | Accepted as an option (criteria 1 and 2 not met) | 2026-12-21 | prior_builder |
| [0052](0052-editing-the-priors-in-every-run.md) | `auto=False` waits for the user's priors in every run | Accepted | 2026-12-21 | retrieval |
| [0053](0053-is-the-period-changing.md) | Is the period changing? | Accepted (all criteria met) | 2026-12-21 | analysis, retrieval, validation/timing |
| [0054](0054-is-the-transit-in-the-data.md) | Before the fit, is the transit in the data? | Accepted (criterion 3 not met) | 2026-12-22 | analysis, retrieval, validation/preflight |
| [0055](0055-bound-each-curves-level.md) | `level_bound`: bound each curve's level, with detrending limits that follow the star | Accepted; the default for TESS alone since 0.66.0 (the owner; one planet of eleven missed the criterion) | 2026-12-22 | config, curves, retrieval |
| [0056](0056-find-a-star-by-position.md) | Find a star's JWST and HST data by its position, and by its name | Accepted (all criteria met) | 2026-12-22 | missions, archive |
| [0057](0057-a-failed-fit-is-repaired-once.md) | A fit that failed for a known reason is repaired, once | Accepted (criterion 2 half met) | 2026-12-22 | analysis, runner |
| [0058](0058-when-exoclock-no-longer-knows-the-time.md) | NASA's ephemeris when ExoClock's can no longer say when the transit is | Accepted | 2026-12-22 | ephemeris_source |
| [0059](0059-firefly-on-plato-like-curves.md) | Firefly on simulated PLATO light curves | Accepted as an experiment (criterion 2 met, 1 and 3 not met; nothing extended) | 2026-12-22 | validation/plato |
| [0060](0060-find-the-transit-when-the-time-is-not-known.md) | Look for the transit when the ephemeris does not know the time | Accepted (all criteria met) | 2026-12-22 | analysis, retrieval |
| [0061](0061-white-light-from-the-spectra.md) | A JWST white-light curve built from the spectra where MAST's own is unusable | Accepted (one criterion of the fits not met: slow noise in the data) | 2026-12-22 | missions/jwst, missions/jwst_spectra, validation/jwst |
| [0062](0062-level-bound-for-every-mission.md) | `level_bound` for every choice of missions, and the exposure of a user's own curves | An option, and the default where TESS is included (the test is met; the owner's choice) | 2026-12-22 | config, curves, missions, retrieval, verdict |
| [0063](0063-does-another-solution-fit.md) | Does another solution fit as well? | Rejected by its own acceptance test (criteria 1 and 2 not met); tool kept | 2026-12-22 | validation/verdict |
| [0064](0064-radial-velocities.md) | Radial velocities beside the transit fit | Proposed (research and a prototype; its rule failed test A1) | 2026-12-22 | none yet |
| [0065](0065-report-the-middle-of-the-posterior.md) | Report the middle of the posterior, not its highest-likelihood sample | Accepted (all criteria met) | 2026-12-22 | analysis, console, results, plotting, validation/posterior |
| [0066](0066-the-archives-eccentricity-in-a-tess-fit.md) | A TESS-only fit takes the archive's eccentricity when it is measured and matters | Accepted (V1 to V5 met; the first version failed) | 2026-12-22 | prior_builder, analysis/ephemeris |
| [0067](0067-velocities.md) | `velocities()`: a planet's public radial velocities, fitted by themselves | Accepted (criterion S3 not met: `e` of one planet of five) | 2026-12-22 | radial, validation/velocities |
| [0068](0068-defaults-that-are-tested.md) | The defaults are the settings that are tested: `nlive` 800 and as many processes as there is room for | Accepted (the owner's decision; criteria 1 and 3, the runs, were not made) | 2026-12-23 | config, utils/processes |
| [0069](0069-a-queue-of-planets.md) | `Queue`: several planets, each with its own settings, sharing the cores | Step 1 accepted; step 2 (sharing the cores) built, saved 19% of the time where 20% was asked; the default since 0.62.0 by the owner's choice | 2026-12-23 | planet_queue, runner |
| [0070](0070-the-wording-of-the-console.md) | The wording of the console | Accepted (all criteria met) | 2026-12-23 | console, retrieval, prior_builder, analysis/verdict, missions |
| [0071](0071-independent-checks.md) | Check the priors and the result by independent ways | Accepted (0.61.0; three steps; the velocity check gives a false alarm for HAT-P-2 b) | 2026-12-23 | analysis/preflight, analysis/verdict, radial, validation/crosscheck |
| [0072](0072-light-of-neighbours.md) | Does the light of neighbouring stars make our radius ratios too small? | Accepted: no, the offset found by Han et al. does not follow the light of the neighbours; nothing built | 2026-12-24 | validation/neighbours |
| [0073](0073-are-our-tess-radii-low.md) | Are Firefly's own radius ratios from TESS too small? | Accepted: no, -0.7 +- 0.6% for 21 planets; nothing built | 2026-12-24 | validation/tessradii |
| [0074](0074-the-star-from-gaia.md) | Is a/R\* from a uniform catalogue of stars closer to the published values? | Accepted: no, 7.7 and 7.8% off where the archive is 5.5%; nothing built | 2026-12-24 | validation/stars |
| [0075](0075-save-the-posteriors.md) | Keep the posterior samples, and the corner plots of the batches when asked for | Accepted (0.63.0) | 2026-12-24 | analysis/posterior, retrieval |
| [0076](0076-every-filter-in-one-plot.md) | Every filter of a joint fit in one density plot | Accepted (0.64.0) | 2026-12-24 | plotting/combined |
| [0077](0077-sudden-jumps.md) | Sudden jumps in a JWST light curve | Accepted: a warning; nothing is corrected | 2026-12-24 | analysis/jumps, validation/jwst |
| [0078](0078-split-the-retrieval.md) | `retrieval.py` split by job, a `prior/` folder, and no `legacy/` | Accepted (0.67.0, 0.68.0) | 2026-12-24 | retrieval, prior |
| [0079](0079-radii-no-atmosphere-can-explain.md) | Radii that no atmosphere can explain | Accepted as a warning on trial (first test not met) | 2026-12-24 | analysis/atmosphere, retrieval/checks, validation/atmosphere |
| [0080](0080-leave-out-bad-points.md) | Leave out the bad points of JWST and CHEOPS curves | Accepted in part: reported, left out only on request (test not met) | 2026-12-24 | analysis/outliers, retrieval/checks, validation/outliers |
| [0082](0082-which-kepler-points-to-drop.md) | Which flagged points of a Kepler lightcurve to drop | Rejected: all are still dropped (test not met) | 2026-12-25 | missions/kepler, validation/quality |
| [0083](0083-install-with-pip.md) | Install Firefly with pip, with TransitFit inside it | Accepted | 2026-12-25 | transitfit, pyproject.toml, validation/packaging |
| [0084](0084-a-noise-term-for-tess.md) | A noise term for each TESS lightcurve | Accepted as an option (errors of Rp/R\* better, not yet right) | 2026-12-26 | config, retrieval, validation/injection |
| [0085](0085-the-baseline-of-the-folded-stage.md) | Is the fixed baseline of the folded stage why the errors are too small? | Nothing built (its test settles nothing; probably not) | 2026-12-27 | validation/injection |
| [0086](0086-errors-from-the-noise-of-a-transits-length.md) | Errors made larger by the noise on the length of a transit | Rejected (passed on the first set, failed on the second) | 2026-12-27 | validation/injection |
| [0087](0087-limb-darkening-of-tess.md) | How far to trust the model limb darkening of a TESS fit | Accepted as an option | 2026-12-30 | config, retrieval, validation/injection |
| [0088](0088-the-run-folder.md) | The run folder is called firefly_runs | Accepted | 2026-12-31 | every writer of output |
| [0089](0089-juliet-on-the-injected-transits.md) | juliet on the injected transits, to see whether its errors are honest | Rejected | 2026-12-31 | validation/juliet |
| [0090](0090-scoreboard-with-wider-limb-darkening.md) | The scoreboard with a limb darkening multiplier of 10 | Accepted | 2026-12-31 | validation/scoreboard |
| [0091](0091-a-faster-check-for-a-flat-model.md) | A faster check for a model without a transit | Accepted | 2027-01-01 | bundled TransitFit |
| [0092](0092-spearnets-performance-changes.md) | SPEARNET's three performance changes to TransitFit | Accepted | 2027-01-01 | bundled TransitFit, console/workers |
| [0093](0093-semi-major-axis-error-and-weighted-medians.md) | The error of a/AU and weighted medians in TransitFit's full output | Accepted | 2027-01-01 | bundled TransitFit |
| [0094](0094-a-shared-cache-of-downloads.md) | Downloads are shared between run folders | Accepted | 2027-01-01 | utils, prior/archive, retrieval |
| [0095](0095-warm-colours-for-the-firefly.md) | Warm colours for the status line, as an option, and for the banner | Accepted | 2027-01-01 | console, docs banner |
| [0096](0096-guided-sampling.md) | Guided sampling: the sampler is told where the answer lies, and the answer is unchanged | Not merged | 2027-01-02 | sampler |
| [0097](0097-markov-chains.md) | Markov chains in place of nested sampling, as an option | Proposed | 2027-01-02 | sampler |

## References used across ADRs

IDs, first authors, years and titles were checked against the arXiv API on the date
shown. That check does not mean the paper was read. **What was read of each paper, and what it
gave, is kept in `docs/literature.md`**, which is the authority where this table disagrees (it says
"not read" for papers that were read since).

| arXiv | Reference | SPEARNET | Checked | Cited by |
|---|---|---|---|---|
| [2103.12139](https://arxiv.org/abs/2103.12139) | Hayes et al., "TransitFit: combined multi-instrument exoplanet transit fitting for JWST, HST and ground-based transmission spectroscopy studies" | yes | 2026-12-05 | 0001, 0022 |
| [2604.05907](https://arxiv.org/abs/2604.05907) | A-thano et al., transit timing and transmission spectrum of WASP-43 b | yes | 2026-12-05 | 0001 |
| [2303.03610](https://arxiv.org/abs/2303.03610) | A-thano et al., transit timing and atmosphere of HAT-P-26 b (published as [AJ 166, 2023](https://doi.org/10.3847/1538-3881/acfeea); title checked against Crossref 2026-12-06) | yes | 2026-12-05 | 0020 |
| [2604.05570](https://arxiv.org/abs/2604.05570) | A-thano et al., transit timing and optical transmission spectrum of WASP-11 b | yes | 2026-12-05 | |
| [1001.2010](https://arxiv.org/abs/1001.2010) | Winn, "Transits and Occultations" | no | 2026-12-06 | 0003 |
| [2201.08350](https://arxiv.org/abs/2201.08350) | Gilbert, "Accurate modeling of grazing transits using umbrella sampling" | no | 2026-12-22 | 0063 |
| [astro-ph/0206228](https://arxiv.org/abs/astro-ph/0206228) | Seager and Mallen-Ornelas, "On the Unique Solution of Planet and Star Parameters from an Extrasolar Planet Transit Light Curve" | no | 2026-12-06 | 0003, 0063 |
| [2409.07865](https://arxiv.org/abs/2409.07865) | Yang et al., transit timing variation of K2-237 b: hints toward planet disc migration (MNRAS Letters 535, doi 10.1093/mnrasl/slae083; title and authors checked against the arXiv API and Crossref) | yes | 2026-12-07 | |
| [1410.2255](https://arxiv.org/abs/1410.2255) | Kreidberg et al., A Precise Water Abundance Measurement for the Hot Jupiter WASP-43b (title and first author checked against the arXiv API; values used only as quoted in Hayes et al.) | no | 2026-12-07 | 0011 |
| [1511.07796](https://arxiv.org/abs/1511.07796) | Tsiaras et al., A new approach to analysing HST spatial scans: the transmission spectrum of HD 209458 b (id, title and first author checked against the arXiv API; the method section read from the raw text 2026-12-07) | no | 2026-12-07 | 0012 |
| [0804.4475](https://arxiv.org/abs/0804.4475) | Winn et al., The Transit Light Curve Project. IX. Evidence for a Smaller Radius of the Exoplanet XO-3b (id, title and first author checked against the arXiv API; raw text read 2026-12-07: Eq. 2 defines the beta of ADR 0013) | no | 2026-12-07 | 0013 |
| [1805.00029](https://arxiv.org/abs/1805.00029) | Kreidberg et al., Global Climate and Atmospheric Composition of the Ultra-Hot Jupiter WASP-103b from HST and Spitzer Phase Curve Observations (AJ 156, 17; id and title checked against the arXiv API; Sec. III.2.1 read from the raw text 2026-12-07) | no | 2026-12-07 | 0011 |
| [1010.1008](https://arxiv.org/abs/1010.1008) | Hartman et al., HAT-P-26b: A Low-Density Neptune-Mass Planet Transiting a K Star | no | 2026-12-10 | 0020 |
| [1312.2954](https://arxiv.org/abs/1312.2954) | Knutson et al., Friends of Hot Jupiters I: A Radial Velocity Search for Massive, Long-Period Companions to Close-In Gas Giant Planets | no | 2026-12-10 | 0020 |
| [1908.00014](https://arxiv.org/abs/1908.00014) | Wallack et al., Investigating Trends in Atmospheric Compositions of Cool Gas Giant Planets Using Spitzer Secondary Eclipses | no | 2026-12-10 | 0020 |
| [1704.00373](https://arxiv.org/abs/1704.00373) | Bonomo et al., The GAPS Programme with HARPS-N@TNG XIV (eccentricities of 231 transiting giant planets) | no | 2026-12-10 | 0020, 0064, 0066, 0067 |
| [1105.3179](https://arxiv.org/abs/1105.3179) | Anderson et al., WASP-44b, WASP-45b and WASP-46b: three short-period, transiting extrasolar planets | no | 2026-12-10 | 0020 |
| [1203.5537](https://arxiv.org/abs/1203.5537) | Dawson & Johnson, The Photoeccentric Effect and Proto-Hot Jupiters I | no | 2026-12-10 | 0020, 0064, 0066 |
| [1505.02814](https://arxiv.org/abs/1505.02814) | Van Eylen & Albrecht, Eccentricity from transit photometry | no | 2026-12-10 | 0020 |
| [2511.14407](https://arxiv.org/abs/2511.14407) | Kokori et al., ExoClock Project IV: A homogeneous catalogue of 620 updated exoplanet ephemerides (id and title checked; not read) | no | 2026-12-10 | 0021 |
| [1001.0268](https://arxiv.org/abs/1001.0268) | Koch et al., Kepler Mission Design, Realized Photometric Performance, and Early Science (passbands and cadences read) | no | 2026-12-13 | 0028 |
| [1402.5163](https://arxiv.org/abs/1402.5163) | Howell et al., The K2 Mission: Characterization and Early Results (cadences and pointing read) | no | 2026-12-13 | 0028 |
| [1408.3853](https://arxiv.org/abs/1408.3853) | Vanderburg & Johnson, A Technique for Extracting Highly Precise Photometry for the Two-Wheeled Kepler Mission (arclength section read) | no | 2026-12-13 | 0028 |
| [2009.11633](https://arxiv.org/abs/2009.11633) | Benz et al., The CHEOPS mission (partly read) | no | 2026-12-13 | 0028 |
| [2111.08828](https://arxiv.org/abs/2111.08828) | Maxted et al., Analysis of Early Science observations with CHEOPS using pycheops (Sec. 2.1 and 2.4 read) | no | 2026-12-13 | 0028 |
| [2409.07865](https://arxiv.org/abs/2409.07865) | Yang et al., K2-237 b (K2 and TESS timings; detrending and 30-minute cadence passages read) | yes | 2026-12-13 | 0028 |
| [1004.3741](https://arxiv.org/abs/1004.3741) | Kipping, Binning is sinning: morphological light-curve distortions due to finite integration time (title checked; not read) | no | 2026-12-13 | 0028 |
| [2101.09675](https://arxiv.org/abs/2101.09675) | Buchner, Nested Sampling Methods (the review; sections on termination, plateaus, region and step sampling read) | yes | 2026-12-19 | 0040, 0041 |
| [1911.09131](https://arxiv.org/abs/1911.09131) | Yee et al., The Orbit of WASP-12b is Decaying (the radial-velocity eccentricity paragraph) | yes | 2026-12-19 | 0039 |
| [1912.01360](https://arxiv.org/abs/1912.01360) | Maciejewski et al., an apparently eccentric orbit of WASP-12 b as a tidal radial-velocity signature (id only; body not read) | no | 2026-12-19 | 0039 |
| [1811.06020](https://arxiv.org/abs/1811.06020) | Shporer et al., TESS full orbital phase curve of the WASP-18b system (abstract only; body not read) | no | 2026-12-17 | 0037 |
| [astro-ph/0608597](https://arxiv.org/abs/astro-ph/0608597) | Pont, Zucker & Queloz, The effect of red noise on planetary transit detection (Sections 2.1 to 2.6 read) | no | 2026-12-22 | 0054 |
| [1506.03845](https://arxiv.org/abs/1506.03845) | Sullivan et al., The Transiting Exoplanet Survey Satellite: Simulations of planet detections and astrophysical false positives (the threshold paragraph read) | no | 2026-12-22 | 0054 |
| [2609.15493](https://arxiv.org/abs/2609.15493) | Talens et al., Detecting transiting exoplanets in simulated PLATO data (Section 2.1, read by an agent) | no | 2026-12-22 | 0059 |
| [0704.1570](https://arxiv.org/abs/0704.1570) | Southworth, Wheatley & Sams, "A method for the direct determination of the surface gravities of transiting extrasolar planets" | no | 2026-12-22 | 0064, 0067 |
| [1107.6005](https://arxiv.org/abs/1107.6005) | Arras et al., "The Radial Velocity Signature of Tides Raised in Stars Hosting Exoplanets" | no | 2026-12-22 | 0064, 0066, 0067 |
| [1706.02532](https://arxiv.org/abs/1706.02532) | Gandolfi et al., "The transiting multi-planet system HD3167: a 5.7 MEarth Super-Earth and a 8.3 MEarth mini-Neptune" | no | 2026-12-22 | 0064, 0067 |
| [2212.06966](https://arxiv.org/abs/2212.06966) | Householder & Weiss, "The Inconsistent use of ω in the RV Equation" | no | 2026-12-22 | 0064, 0066, 0067 |
| [2001.05942](https://arxiv.org/abs/2001.05942) | Trifonov et al., "A public HARPS radial velocity database corrected for systematic errors" | no | 2026-12-22 | 0067 |
| [2506.19985](https://arxiv.org/abs/2506.19985) | Han et al., "Hundreds of TESS exoplanets might be larger than we thought" | no | 2026-12-23 | 0072, 0073 |
| [1905.10694](https://arxiv.org/abs/1905.10694) | Stassun et al., "The Revised TESS Input Catalog and Candidate Target List" | no | 2026-12-24 | 0074 |
| [2206.05992](https://arxiv.org/abs/2206.05992) | Fouesneau et al., "Gaia Data Release 3: Apsis II -- Stellar Parameters" | no | 2026-12-24 | 0074 |
| [2206.05864](https://arxiv.org/abs/2206.05864) | Creevey et al., "Gaia Data Release 3: Astrophysical parameters inference system (Apsis) I -- methods and content overview" | no | 2026-12-24 | 0074 |
| [2207.05632](https://arxiv.org/abs/2207.05632) | Rigby et al., "The Science Performance of JWST as Characterized in Commissioning" | no | 2026-12-24 | 0077 |
| [2007.07716](https://arxiv.org/abs/2007.07716) | Alexoudi et al., "Role of the impact parameter in exoplanet transmission spectroscopy" | no | 2026-12-24 | 0079 |
| [1601.03492](https://arxiv.org/abs/1601.03492) | Stevenson, "Quantifying and Predicting the Presence of Clouds in Exoplanet Atmospheres" | no | 2026-12-24 | 0079 |
| [2310.07714](https://arxiv.org/abs/2310.07714) | Brande et al., "Clouds and Clarity: Revisiting Atmospheric Feature Trends in Neptune-size Exoplanets" | no | 2026-12-24 | 0079 |
| [2009.10438](https://arxiv.org/abs/2009.10438) | Yip et al., "On The Compatibility of Ground-based and Space-based Data: WASP-96 b, An Example" | no | 2026-12-24 | 0079 |
| [2407.17564](https://arxiv.org/abs/2407.17564) | Murphy et al., "An Analytic Characterization of the Limb Asymmetry -- Transit Time Degeneracy" | no | 2026-12-24 | 0079 |
| [1609.02144](https://arxiv.org/abs/1609.02144) | Vallisneri & van Haasteren, "Taming outliers in pulsar-timing datasets with hierarchical likelihoods and Hamiltonian sampling" | no | 2026-12-24 | 0080 |
| [1002.1957](https://arxiv.org/abs/1002.1957) | Offringa et al., "Post-correlation radio frequency interference classification methods" | no | 2026-12-24 | 0080 |
| [1409.1366](https://arxiv.org/abs/1409.1366) | Handberg & Lund, "Automated preparation of Kepler time series of planet hosts for asteroseismic analysis" | no | 2026-12-25 | 0082 |
| [1812.08549](https://arxiv.org/abs/1812.08549) | Espinoza, Kossakowski & Brahm, "juliet: a versatile modelling tool for transiting and non-transiting exoplanetary systems" | yes, in part | 2026-12-31 | 0089 |
| [1703.09710](https://arxiv.org/abs/1703.09710) | Foreman-Mackey et al., "Fast and scalable Gaussian process modeling with applications to astronomical time series" | no | 2026-12-31 | 0089 |
