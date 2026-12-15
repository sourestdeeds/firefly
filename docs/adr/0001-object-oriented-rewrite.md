# 0001: Object-oriented rewrite

- Status: Accepted
- Date: 2026-12-05

This record was written after the port, because the ADR rule started during it.

## Feature
Reorganise Firefly from long functions into classes, so that missions, outputs and
options are easier to add. No change to what is fitted or how.

## Scientific basis
The rewrite introduces no new method. It preserves the existing ones:

- Hayes et al., [arXiv:2103.12139](https://arxiv.org/abs/2103.12139) (SPEARNET):
  TransitFit, including folded fitting with one filter per instrument mode and
  inflated limb-darkening uncertainties for JWST.
- A-thano et al., [arXiv:2604.05907](https://arxiv.org/abs/2604.05907) (SPEARNET):
  WASP-43 b with TESS and JWST, the like-for-like comparison. It fits the missions
  separately; **fitting them jointly in one run is Firefly's own extension, with no
  published precedent found.** *(Correction 2026-12-15: found since, in the raw text of Carter et al.,
  [arXiv:2407.13893](https://arxiv.org/abs/2407.13893), Methods, "White Light Curve Analysis": one joint fit of seven
  JWST white-light curves, six NGTS curves, one TESS light curve of three transits and radial velocities, with shared
  orbital parameters, 84 free parameters and dynesty. It is not a TransitFit fit, so the extension stands for TransitFit;
  the claim of no precedent does not. See `docs/priors-in-the-literature.md`.)*

Neither paper was re-read for this ADR. The method-by-method literature check is in
`docs/jwst-fitting-research.md`.

## Decisions

| Decision | Why | Rejected |
|---|---|---|
| Port behaviour exactly, bugs included; fix afterwards | A difference then always means a porting error | Fixing while porting |
| Compare old and new with TransitFit and all servers faked | Fits are unseeded, so two runs never match; only Firefly's side changed | Comparing real fits |
| `Mission` base class and a `MISSIONS` registry | A telescope (e.g. HST) is one subclass | Branches on mission names |
| `TessRetrieval` and `MultiRetrieval` stay separate | They differ in period prior, error scaling, sampling and plots | One merged pipeline, which would change behaviour |
| Plots stay functions | They hold no state | Plot classes |
| No support for the old module names or function wrappers | User's decision | Alias modules |
| Remove dead and unrunnable code | Nothing calls it, or it fails today. The originals are in the legacy archive | Keeping it |
| Archive the old code as a tarball and keep public-interface parity runnable | Regression check without a second live copy | Saved plot fixtures, tied to library versions |

## Expected behaviour
Public interface: `firefly`, `priors`, `tess`, `tess_candidate`, `gen_tess`, `mast`,
`oc`, `oc_fold`. Their arguments and outputs are as before.

Removed from the interface: `discover` (always raised `NameError`) and `plot_epoch`
(raises `KeyError` under pandas 3).

The faults reproduced during the port were fixed afterwards: see
[0002](0002-fix-bugs-found-in-rewrite.md).

## Verification
- Before the old names were removed, 58 old-versus-new cases and the unit tests
  passed (76 tests), including pixel comparison of the plots; 7 deliberate changes to
  the old code were all detected.
- After removal, only cases that use the public interface can still be compared;
  they pass, and internals have direct tests (63 tests in total).
- Real fits on the final code (WASP-39 b, TransitFit 4.3.0 at `6bb8ce9`, nlive=800, one
  run each, so a consistency check): TESS gives a/R* 11.49 ± 0.28, i 87.86 ± 0.31,
  Rp/R* 0.1418; NIRISS gives 11.44, 87.78, 0.1450 (the pre-rewrite code gave 11.50,
  87.89, 0.1418 and 11.44, 87.78, 0.1449); the joint fit gives 11.44 ± 0.03,
  87.78 ± 0.04, Rp/R* 0.1429 (TESS) and 0.1450 (NIRISS) (pre-rewrite 11.44, 87.78,
  0.1427 and 0.1448). Folded panels are centred at phase 0. The joint NIRISS
  residuals still show the known timing offset, and the fitted jitter is near its
  lower limit with a large error. WASP-43 b TTV runs end to end; see
  `docs/wasp43b-report.md`.
- WASP-43 b in normal TESS mode failed with TransitFit 4.3.0 in both the old and the
  rewritten code (loose P prior, t0 prior at the 2010 epoch), so it did not count against
  the rewrite. ADR 0004 fixed it, and two reruns agree with the paper's TESS values.
- Not verified: the SPEARNET-archive fits other than that one TTV run, Python other
  than 3.11, and the items listed in `tests/parity/README.md`.
