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
| [0012](0012-hst-reduction-from-mast.md) | Reduce HST WFC3 visits from MAST with the user's own Iraclis | Accepted | 2026-12-07 | hst_reduction, results (model curve) || [0013](0013-density-plot-colours-and-binning.md) | The density plot: model line, colours and binned scatter | Accepted | 2026-12-07 | plotting/density, results |
| [0013](0013-density-plot-colours-and-binning.md) | The density plot: model line, colours and binned scatter | Accepted | 2026-12-07 | plotting/density, results |
| [0014](0014-hst-in-a-joint-fit.md) | HST WFC3 curves in a fit with other missions | Accepted (mechanism) | 2026-12-07 | config, retrieval |
| [0015](0015-data-driven-ephemeris.md) | A data-driven ephemeris, and the checks that depend on it | Accepted | 2026-12-07 | ephemeris, retrieval, alignment |
| [0016](0016-folded-batch-consistency.md) | Say when the batches of a folded fit disagree | Accepted | 2026-12-07 | alignment, retrieval |
| [0017](0017-console-stage-rules-and-warnings.md) | Stage rules, a firefly spinner and fewer warnings in the console | Accepted | 2026-12-07 | console, archive, auto_retrieval |
| [0018](0018-console-summaries.md) | One summary line where a run printed many | Proposed | 2026-12-07 | console, archive, curves, retrieval |
| [0019](0019-pinned-status-line.md) | One status line pinned to the bottom of the terminal | Proposed | 2026-12-07 | console, runner, retrieval |

## References used across ADRs

IDs, first authors, years and titles were checked against the arXiv API on the date
shown. That check does not mean the paper was read.

| arXiv | Reference | SPEARNET | Checked | Cited by |
|---|---|---|---|---|
| [2103.12139](https://arxiv.org/abs/2103.12139) | Hayes et al., "TransitFit: combined multi-instrument exoplanet transit fitting for JWST, HST and ground-based transmission spectroscopy studies" | yes | 2026-12-05 | 0001 |
| [2604.05907](https://arxiv.org/abs/2604.05907) | A-thano et al., transit timing and transmission spectrum of WASP-43 b | yes | 2026-12-05 | 0001 |
| [2303.03610](https://arxiv.org/abs/2303.03610) | A-thano et al., transit timing and atmosphere of HAT-P-26 b (published as [AJ 166, 2023](https://doi.org/10.3847/1538-3881/acfeea); title checked against Crossref 2026-12-06) | yes | 2026-12-05 | |
| [2604.05570](https://arxiv.org/abs/2604.05570) | A-thano et al., transit timing and optical transmission spectrum of WASP-11 b | yes | 2026-12-05 | |
| [1001.2010](https://arxiv.org/abs/1001.2010) | Winn, "Transits and Occultations" | no | 2026-12-06 | 0003 |
| [astro-ph/0206228](https://arxiv.org/abs/astro-ph/0206228) | Seager and Mallen-Ornelas, "On the Unique Solution of Planet and Star Parameters from an Extrasolar Planet Transit Light Curve" | no | 2026-12-06 | 0003 |
| [2409.07865](https://arxiv.org/abs/2409.07865) | Yang et al., transit timing variation of K2-237 b: hints toward planet disc migration (MNRAS Letters 535, doi 10.1093/mnrasl/slae083; title and authors checked against the arXiv API and Crossref) | yes | 2026-12-07 | |
| [1410.2255](https://arxiv.org/abs/1410.2255) | Kreidberg et al., A Precise Water Abundance Measurement for the Hot Jupiter WASP-43b (title and first author checked against the arXiv API; values used only as quoted in Hayes et al.) | no | 2026-12-07 | 0011 |
| [1511.07796](https://arxiv.org/abs/1511.07796) | Tsiaras et al., A new approach to analysing HST spatial scans: the transmission spectrum of HD 209458 b (id, title and first author checked against the arXiv API; the method section read from the raw text 2026-12-07) | no | 2026-12-07 | 0012 |
| [0804.4475](https://arxiv.org/abs/0804.4475) | Winn et al., The Transit Light Curve Project. IX. Evidence for a Smaller Radius of the Exoplanet XO-3b (id, title and first author checked against the arXiv API; raw text read 2026-12-07: Eq. 2 defines the beta of ADR 0013) | no | 2026-12-07 | 0013 |
| [1805.00029](https://arxiv.org/abs/1805.00029) | Kreidberg et al., Global Climate and Atmospheric Composition of the Ultra-Hot Jupiter WASP-103b from HST and Spitzer Phase Curve Observations (AJ 156, 17; id and title checked against the arXiv API; Sec. III.2.1 read from the raw text 2026-12-07) | no | 2026-12-07 | 0011 |
