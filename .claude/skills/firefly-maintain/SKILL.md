---
name: firefly-maintain
description: Use when updating the pinned TransitFit commit, setting up or repairing the Python environment, or asking what is known broken in Firefly. Holds the TransitFit update procedure, the environment notes, the known problems and the traps in dependencies and downloads. The decisions behind the fit defaults are in CLAUDE.md.
---

# Maintaining Firefly: the TransitFit pin, the environment, known problems

Moved here from CLAUDE.md so it loads only when the dependencies change or a known problem is looked up.

## Updating TransitFit

The PyPI release (3.4.1) is no longer maintained (user, 2026-12-05). Firefly depends
on a **fork**, https://github.com/sourestdeeds/TransitFit-firefly (since 2026-12-11), pinned
to a commit in `pyproject.toml`, which is the only place dependencies are declared (`setup.py`
is an empty shim). The fork is SPEARNET's `6bb8ce9` plus one fix (ADR 0022: folded mode
combines P and t0 together); branch `fix/joint-folding-ephemeris`, commit `2f38e2f`, tag
`firefly-folding-1`, and its `MODIFICATIONS.md` is the GPL notice. If SPEARNET takes the fix,
move the pin back to their repository. Upstream has no tags or releases, and its `setup.cfg`
version is stale; the real one is `transitfit.__version__` (4.3.0 at commit `6bb8ce9`). To
move the pin (the project `.venv` has no `uv`: use `.venv/bin/python -m ensurepip`, then
`pip install --no-deps --force-reinstall "transitfit @ git+<url>@<sha>"`):

1. Read the upstream diff from the old commit, especially `retriever.py`,
   `_likelihood.py`, `io.py` and `output_handler.py`.
2. Change the commit hash, reinstall, and run `tests/test_transitfit_compat.py`.
3. Run the WASP-39 b fits ("Running and checking a fit" in the `firefly-verify-fit` skill) and compare.

Differences from 3.4.1 that matter here:
- The log likelihood is now `-chi2/2`; 3.4.1 returned `-chi2`, so its posteriors were
  too narrow. Do not compare uncertainties across the two.
- `ld_fit_method='exoctk'` and `'exotik'` fail to import (`pkg_resources`). Firefly
  does not use them by default.
- A direct git dependency cannot be uploaded to PyPI, so `firefly-tess` cannot be
  republished as it stands.

## Environment

Check what applies where you are running before copying any of this.

**General**
- Python 3.11 in a gitignored `.venv`, created with `uv venv .venv --python 3.11` and
  `uv pip install --python .venv/bin/python -e .`. Python 3.15 was avoided because
  the scientific stack is unlikely to have wheels for it. Only 3.11 has been tested.
- TransitFit comes from GitHub, not PyPI (see "Updating TransitFit"). Other versions
  that matter: pandas 3.x, plus numpy, astropy, astroquery, dynesty and ldtk. This is a
  recent stack, so old pandas idioms break (see the traps below). Re-check these before
  assuming they still hold.
- Fits write to `firefly/` relative to the current directory. See "Running and
  checking a fit" in the `firefly-verify-fit` skill.

**Notes**
- Core count matters for `nprocs`. Extra processes only help fits with several TransitFit batches, which in
  practice means many TESS curves. See the multiprocess gotcha in the `firefly-verify-fit` skill.
- MAST and astroquery use `requests`, which verifies against certifi; astropy ignores `REQUESTS_CA_BUNDLE` and
  `SSL_CERT_FILE`, which is why `TessMission` falls back to `requests`. Never disable certificate verification or
  use `curl -k`.

## Known problems, not fixed

- The `kep` (K2 names) archive is downloaded but nothing reads it. TEP was dropped
  from the download lists for the same reason (nothing reads it and its server failed
  the TLS handshake from here).
- The TESS path uses no `error_scaling` (`docs/roadmap.md`, item 2.5).
- **JWST multi-mode fits need `fitting_mode='all'` (ADR 0010).** TransitFit's folded mode
  folds filters that each saw one visit with a period nothing measured: NIRISS + G235H gave
  a/r* 11.02 folded and 11.41 in `all` mode (11.44 and 11.40 alone). `MultiRetrieval` now
  switches to `all` when there are two or more filters and none has 3 curves, and checks
  every folded multi-filter run (`firefly/alignment.py`, `fold_alignment.csv`). Joint TESS +
  JWST fits stay folded; the JWST curve used to be left about 130 s out, which was the folding
  averaging P and t0 separately and is fixed by ADR 0022 (NIRISS now within 3 s). That switch to
  `all` was justified by the old behaviour and is worth retesting; it was not changed.
  PRISM is not the cause of the old 10.49.
- `batman` imports `distutils`, so Python 3.12+ may need `setuptools` installed
  (not tested).
- **Non-transit fits come from wrongly normalised curves (ADR 0031, "Finding during test A").** Every run that fitted no transit
  (55 Cnc e, KELT-11 b, WASP-127 b) has curves whose median flux is far from 1, and no run with a transit has one; why the
  first-stage batches leave `norm` unconstrained is not known. Since 0.29.0 a warning says so (`alignment.wrong_level`, ADR 0034), but nothing
  stops or retries the run (`batch_gaps` reads only the folded stage, and applied to the first stage it caught 2 of the 6 failing runs).
- **A missing inclination or a is now derived, but never fitted for.** 847 of the 5,169 NASA planets that have a period and a mid-time lacked
  an inclination (587), a semi-major axis (448), a radius or a stellar radius. Since 0.30.0 (ADR 0035) a is taken from Kepler's third law, the
  inclination from the stated transit duration (3 degrees wide) or the population (88.7 +- 5), and only when the archive lacks it. No fit of such a
  planet has been run, and the derived inclination has no run-time warning if the fit moves far from it. A planet with no stellar mass or planet
  radius still stops at the priors prompt, which names the parameter.
- **omega 0 or missing means a circular orbit** (`fill_missing`): 407 NASA rows have e above 0 and no omega, 16 have omega 0, and
  fitting `e` is impossible for them whatever `fit_eccentricity` says. A fitted omega would need a width rule (`_w_width` gives
  0 x 0.5 for omega 0). Only an omega of exactly 90 with a stated error is now taken as known (2 of 20 such rows).
- **The TESS quality mask is now a bit mask** (it compared flag values for equality). In 33 sector files of the default mask the
  extra cadences it removes (5,645 of 624,813) all have a NaN flux, so no fit changed; the 'hard' mask was not measured.

## Traps found the hard way (dependencies and downloads)

- **pandas 3:** `float(<one-element Series>)` raises `TypeError`; concatenating onto an
  empty `DataFrame(columns=...)` leaves object dtype and breaks `sigma_clip`. Both were
  fixed; avoid reintroducing them.
- **TESS downloads** (`TessMission._read`) used to retry forever in a bare `except`. It is now five bounded attempts
  with a `requests` fallback and a clear error.
- **LDTk cache:** a transient network failure leaves a zero-byte `.fits`, and LDTk then
  fails with "Empty or corrupt FITS file" on every run. `_clean_ldtk_cache` deletes
  files under 2 KB before fitting.
