---
name: firefly-maintain
description: Use when updating the pinned TransitFit commit, setting up or repairing the Python environment, or asking what is known broken or already ruled out in Firefly. Holds the TransitFit update procedure, the environment notes, the known problems and the traps in dependencies and downloads, and how the third-party astropy skill was installed and is updated. The decisions behind the fit defaults are in firefly-decisions.
---

# Maintaining Firefly: the TransitFit pin, the environment, known problems

Moved here from CLAUDE.md so it loads only when the dependencies change or a known problem is looked up.

## Updating TransitFit

**Keep TransitFit as close to unmodified as possible** (owner, 2026-12-31): build a change on Firefly's side where it can be; a change to the fork is the smallest which works, and its ADR says why Firefly could not do it.

**The fork's `master` is what Firefly includes** (owner, 2027-01-01). A change which Firefly adopts is merged into the fork's `master` in the same piece of work, and `firefly/transitfit` is made from that commit.

The PyPI release (3.4.1) is no longer maintained (user, 2026-12-05). Firefly carries a copy of a **fork**, https://github.com/sourestdeeds/TransitFit-firefly
(since 2026-12-11), in `firefly_runs/transitfit` (since 0.71.0, ADR 0083). The fork is SPEARNET's `6bb8ce9` plus one fix (ADR 0022: folded mode combines P and t0
together); branch `fix/joint-folding-ephemeris`, commit `2f38e2f`, tag `firefly-folding-1`, and its `MODIFICATIONS.md` is the GPL notice. Upstream has no tags or
releases, and its `setup.cfg` version is stale; the real one is `transitfit.__version__` (4.3.0 at commit `6bb8ce9`). If SPEARNET releases the fix on PyPI, depend on
that and drop the copy. **Never edit `firefly_runs/transitfit` by hand** (`tests/test_bundled_transitfit.py` fails): change the fork, commit, then

1. Read the upstream diff from the old commit, especially `retriever.py`, `_likelihood.py`, `io.py` and `output_handler.py`.
2. Run `python -I validation/packaging/bundle_transitfit.py <clean checkout of the fork>`, then `tests/test_transitfit_compat.py`. A new dependency of TransitFit goes into `pyproject.toml`.
3. Run the WASP-39 b fits ("Running and checking a fit" in the `firefly-verify-fit` skill) and compare.

Differences from 3.4.1 that matter here:
- The log likelihood is now `-chi2/2`; 3.4.1 returned `-chi2`, so its posteriors were
  too narrow. Do not compare uncertainties across the two.
- `ld_fit_method='exoctk'` and `'exotik'` fail to import (`pkg_resources`). Firefly
  does not use them by default.
- `batman-package` imports `distutils`, which Python 3.12 removed: `setuptools` is a dependency from 3.12 on.

## Releasing

The name on PyPI is `firefly-transitfit`; `firefly-tess` (0.9.3) is left as legacy (owner, 2026-12-25). `.github/workflows/release.yml` builds and uploads when a release is published on
GitHub with the version as its tag (`v0.71.0`), by PyPI's trusted publishing. Do not publish a release unless asked.

## Environment

Check what applies where you are running before copying any of this.

**General**
- Python 3.11 in a gitignored `.venv`, created with `uv venv .venv --python 3.11` and
  `uv pip install --python .venv/bin/python -e .`. Python 3.15 was avoided because
  the scientific stack is unlikely to have wheels for it. Only 3.11 has been tested.
- TransitFit is in the package (see "Updating TransitFit"). Other versions
  that matter: pandas 3.x, plus numpy, astropy, astroquery, dynesty and ldtk. This is a
  recent stack, so old pandas idioms break (see the traps below). Re-check these before
  assuming they still hold.
- Fits write to `firefly_runs/` relative to the current directory. See "Running and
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
- The TESS path uses no `error_scaling`. Tested (ADR 0047, part 2): on WASP-39 b, WASP-43 b and WASP-4 b it moved nothing beyond 0.7 sigma and left the errors as they were; for 55 Cnc e it widened them 1.5 times. No reason to adopt it was shown.
- **JWST multi-mode fits need `fitting_mode='all'` (ADR 0010).** TransitFit's folded mode
  folds filters that each saw one visit with a period nothing measured: NIRISS + G235H gave
  a/r* 11.02 folded and 11.41 in `all` mode (11.44 and 11.40 alone). `MultiRetrieval` now
  switches to `all` when there are two or more filters and none has 3 curves, and checks
  every folded multi-filter run (`firefly/analysis/alignment.py`, `fold_alignment.csv`). Joint TESS +
  JWST fits stay folded; the JWST curve used to be left about 130 s out, which was the folding
  averaging P and t0 separately and is fixed by ADR 0022 (NIRISS now within 3 s). That switch to
  `all` was justified by the old behaviour and is worth retesting; it was not changed.
  PRISM is not the cause of the old 10.49.
- `batman` imports `distutils`, so Python 3.12+ may need `setuptools` installed
  (not tested).
- **Non-transit fits come from the normalisation constant's wide prior (ADR 0031, 0034, 0040).** Every run that fitted no transit
  (55 Cnc e, KELT-11 b, WASP-127 b) has curves whose median flux is far from 1. Mechanism (read from TransitFit's code, then tested):
  `norm` has a uniform prior from 0.5/max to 1.5/min of the flux and a flat model adds a constant 1e7 to chi-squared, so for
  photometry more precise than about 7% of that range a transit model with a wrong constant scores worse than the plateau and the
  sampler stays on it. **Bounding `norm` to +-5% of the data's level removed the failure on all three.** It is built as `level_bound=0.05` (0.44.0, ADR 0055; TESS alone): each curve divided by its median, and detrending limits
  that follow the star's flux, since +-1 on normalised flux loses the transit again (ADR 0047). It is **off by default** until its pairs of runs are read (`~/DEV/firefly-runs/bound_1222`). Meanwhile the run warns (ADR 0034), the verdict is
  `no valid solution` (0049), and a TESS fit whose transit is in the data is fitted once more with the bound (0057). The failure is partly chance: WASP-127 b found its transit without a bound once.
- **55 Cnc e's geometry stays wrong after the normalisation is fixed** (a/R* 2.61 and i 73 against 3.52 and 84.65, b 0.75 against about
  0.37; a fit at the published geometry is worse by chi-squared 139, but the implied stellar density is 2.4 times below the
  archive's). Not the cause: a longer window than needed (`window_phase=0.10` changes nothing), a missing jitter term (ADR 0040), the detrending limits (0047). A 5% prior on a moved a/R* only to 3.00. Untested: thermal variability and the baseline model.
- **HD 3167 b: solved in 0.52.0** (ADR 0063, 0065). Its runs were reported at a/R* 2.5 to 4.8 from one posterior (4.2 to 4.4 +- 0.5), because TransitFit's `Best` is the highest-likelihood sample (`Results` in its `output_handler.py`; its own `median` is unweighted). A run now reports the weighted median: 4.32 and 4.52 in two runs. `a_prior_width=0.05` gave the good mode in two runs of two **by excluding the other, not by the data** (ADR 0040); `'star'` is the option with a published
  width (0051: did not bring back the good mode for certain, so it stays an option). The stale start time (0058) is not the cause: four runs from the right one all landed near b 0.8 (2026-12-22, `~/DEV/firefly-runs/hd3167_1222/report.txt`).
- **Only synthetic tests exercise the TTV summary** (`summarise_ttv`, `tests/test_ttv_summary.py`): no finished TTV run exists to
  replay. A killed worker is tested in a real retrieval (`tests/test_console_acceptance.py`), not a real out-of-memory kill.
- **A missing inclination or a is now derived, but never fitted for.** 847 of the 5,169 NASA planets that have a period and a mid-time lacked
  an inclination (587), a semi-major axis (448), a radius or a stellar radius. Since 0.30.0 (ADR 0035) a is taken from Kepler's third law, the
  inclination from the stated transit duration (3 degrees wide) or the population (88.7 +- 5), and only when the archive lacks it. No fit of such a
  planet has been run, and the derived inclination has no run-time warning if the fit moves far from it. A planet with no stellar mass or planet
  radius still stops at the priors prompt, which names the parameter.
- **JWST: MAST's white-light flux of NIRSpec NRS1 is unusable** (all 114 G395H and 24 G395M products of the audit of 2026-12-22). Since 0.54.0 it is summed from the spectra without the bad channels (`missions/jwst_spectra.py`, ADR 0061); not for PRISM and MIRI. Whether NRS1 needs more than a polynomial baseline is open.
- **omega 0 or missing means a circular orbit** (`fill_missing`): 407 NASA rows have e above 0 and no omega, 16 have omega 0, and
  fitting `e` is impossible for them whatever `fit_eccentricity` says. A fitted omega would need a width rule (`_w_width` gives
  0 x 0.5 for omega 0). Only an omega of exactly 90 with a stated error is now taken as known (2 of 20 such rows).
- **The TESS quality mask is now a bit mask** (it compared flag values for equality). In 33 sector files of the default mask the
  extra cadences it removes (5,645 of 624,813) all have a NaN flux, so no fit changed; the 'hard' mask was not measured.

## Traps found the hard way (dependencies and downloads)

- **pandas 3:** `float(<one-element Series>)` raises `TypeError`; concatenating onto an
  empty `DataFrame(columns=...)` leaves object dtype and breaks `sigma_clip`. Both were
  fixed; avoid reintroducing them.
- **`git worktree` snapshots for long fits and for comparisons** (`~/DEV/firefly-snap-*`): remove them with `git worktree remove` when
  done; a detached snapshot is the baseline of every "changes nothing" claim.
- **TESS downloads** (`TessMission._read`) used to retry forever in a bare `except`. It is now five bounded attempts
  with a `requests` fallback and a clear error.
- **LDTk cache:** a transient network failure leaves a zero-byte `.fits`, and LDTk then
  fails with "Empty or corrupt FITS file" on every run. `_clean_ldtk_cache` deletes
  files under 2 KB before fitting.

## The third-party `astropy` skill

Nothing has to be installed to use it: it is in the repository, in `.claude/skills/astropy/`, and Claude Code reads the skills there in every clone. It is a copy of `skills/astropy` of
[K-Dense-AI/scientific-agent-skills](https://github.com/K-Dense-AI/scientific-agent-skills) (MIT), at commit e4e38c1. It is text only and is not the `astropy` package, which comes with Firefly's own dependencies.

To update it, or to add another third-party skill:

```bash
git clone --depth 1 https://github.com/K-Dense-AI/scientific-agent-skills ~/DEV/skills-review/k-dense     # or: git -C ~/DEV/skills-review/k-dense pull
diff -r .claude/skills/astropy ~/DEV/skills-review/k-dense/skills/astropy
```

1. **Read every file first.** A skill is instructions that later sessions follow: look for commands, scripts, downloads and requests. Do not use a marketplace's installer (`npx ...`), which runs someone else's code to copy text files.
2. Prefer the source to a marketplace's copy. The one on mcpmarket.com (`ovachiever/droid-tings`) is an old text of this skill, and five of its statements fail or are wrong with astropy 8.0.3.
3. Copy `SKILL.md`, `references/` and the licence, and make again the changes listed in the note at the top of `SKILL.md`. Write the new commit there and here.
4. Try the statements that matter with the installed version, then run `tests/test_docs.py` and `tests/test_literature_index.py` (an arXiv id in a skill needs its row).
