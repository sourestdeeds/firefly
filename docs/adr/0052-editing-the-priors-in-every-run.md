# 0052: `edit_priors=True` waits for the user's priors in every run

- Status: **Accepted** (owner, 2026-12-21: "Yes include that"); built in 0.40.0
- Date: 2026-12-21

## Feature
With `auto=False` a TESS-only run stops after writing the priors file, waits for the user to edit it and keeps what they wrote. A run with any other mission ignored the setting without saying so (found in ADR 0029, step 2). It now does the same, and so does a run whose priors have missing values, which went on to a fit with an empty prior.

**The argument is renamed** (owner, the same day: "rename auto to something more descriptive of its function"): `auto=False` becomes `edit_priors=True`, off by default. The old name is gone and raises a `TypeError`; `priors()` loses its `auto`, which did nothing.

## Scientific basis
None: no method changes.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| Every choice of missions asks and waits, and then leaves P and t0 as the user set them | One pipeline, one meaning (ADR 0029) | A warning that it is ignored |
| **A filter without an Rp/R\* row of its own still gets a copy of the first** | TransitFit needs one per filter, and the number of filters is known only after the data are fetched, which is after the edit | Asking after the fetch: the priors could then not shape the cutting, and a TESS-only run would change |
| A row the user wrote for a filter is kept | It is their edit | |
| With no terminal the run stops and says why, as a TESS-only one does | An unattended run must not wait for ever | |

## Acceptance test (written before the code)
1. `edit_priors=True` in a joint run asks once, before any download, and the P, t0, a and i rows the fit gets are the edited ones. 2. Two filters get two Rp/R\* rows: a copy, or the user's own where they wrote one. 3. The default with complete priors changes nothing in any run (dry run: 0 differences). 4. TESS alone is unchanged with every setting.

## What would make this wrong
Scripts that pass `auto` stop at once with a `TypeError`. The version's minor number is raised for it (the project keeps no old names).
