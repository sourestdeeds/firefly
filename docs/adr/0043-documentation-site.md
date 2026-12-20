# 0043: A documentation site

- Status: **Accepted** (2026-12-20; the owner asked for a "read the docs" site, hosted at the repository's About link, replacing the current page, written comprehensively)
- Date: 2026-12-20

## Feature
Firefly's documentation is one long README (713 lines), 42 architecture decision records, a roadmap, a literature index and several research notes, in `docs/`. The page at the repository's About link, `https://sourestdeeds.github.io/firefly/`, is a Jekyll rendering of `docs/index.md`, whose text is the introduction of a 2021 TESS-only project (it still says Firefly "fits TESS lightcurves"). A user cannot find how to fit a Kepler planet, what a file in the zip is, or what a warning means without reading the README top to bottom or the code.

The site is a Sphinx project in the Read the Docs theme, with a landing page, a getting-started path, a user guide per mission and per decision the user can influence, a guide to checking a fit, troubleshooting, a reference (the `firefly()` arguments from its docstring, the output files, the warnings, the environment variables), how the pipeline works, the design decisions (these ADRs, rendered in place), project records, development notes and citation.

## Scientific basis
None: this is documentation. **Every scientific statement on the site is taken from a place that already carries its source** (the README, an ADR, `docs/literature.md`) and is checked against the code when it is moved. A statement that a decision has no published support keeps saying so. Proposed ADRs (0040, 0041, 0042 and any other not yet built) are marked as not in the code.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **Sphinx, `sphinx_rtd_theme`, `myst_parser`, `autodoc` with `napoleon`** | Existing markdown (README, 42 ADRs, notes) renders as it is; the `firefly()` and class docstrings are numpy style, so the argument reference has one source | MkDocs (no autodoc of numpy docstrings without a plugin), rewriting the ADRs as reStructuredText |
| **Built by a GitHub Actions workflow and served by GitHub Pages at the existing URL** (`https://sourestdeeds.github.io/firefly/`) | The About link already points there, so nothing outside the repository changes; the build is checked on every pull request. `.readthedocs.yaml` is also provided, so that importing the repository on readthedocs.org (an account step only the owner can take) would work with no change | Making readthedocs.org the only host (needs the owner's account; would change the About link) |
| **Nothing moves** | `CLAUDE.md`, the skills and tests name `docs/...` paths (ADRs, `literature.md`, `reference-values.csv`); `docs/conf.py` sits beside them and the ADRs render where they are | A `docs/source/` tree with symlinks or copies |
| **The `firefly()` docstring is the one source of the argument reference** (autodoc), with a test that every `FitConfig` field is documented in it | A hand-written table of 48 arguments is stale within a week | A separate argument table |
| **Console output shown is real**: taken from saved run logs or the dry-run console of a named planet, with the user's home folder replaced by `~` | The project's README rule | Examples written by hand |
| **The warning count must reach zero**, then CI builds with `-W` | A site that is allowed to warn rots | `-W` from the first build (the first build of 43 ADRs (42 earlier ones and this) is expected to warn) |
| **A user-facing change updates its page in the same pull request** (a rule added to CLAUDE.md) | Documentation that lags the code is what this replaces | A separate documentation backlog |

## Acceptance test (written before the site)
- The site builds with `sphinx -W --keep-going` in CI from a clean checkout (the project installed with `pip install .`), and a pull request's build must pass.
- **Coverage:** every `firefly()` argument, every `MISSIONS` entry, every environment variable Firefly reads, every `Warning:` line the code can print and every file kind a finished run leaves behind has a place on the site, checked against an inventory made from the code (`grep` and a real run's file tree), not from memory.
- **Accuracy:** every console block on the site matches a saved run's real output; every number that is a result carries its source.
- **Reachability:** every document is in a table of contents; the live URL serves the new page (its `<title>`), not the Jekyll page, after the deployment is switched.
- **Wrong if:** a page contradicts the code or an accepted ADR, a Proposed ADR is described as built, or a command on a page fails when run as written.

## Expected behaviour
`https://sourestdeeds.github.io/firefly/` shows the new site after the workflow runs on `main`. `README.md` stays the short front page and links to it. `docs/_config.yml` (Jekyll) is removed only after the new site is live.

## Verification
The build (zero warnings), the inventory check above, a manual read of the landing, one mission, the API and one ADR page in the rendered HTML, and a fetch of the live URL after deployment. **Not verified until it happens:** the deployment itself (the Pages source must be switched from the branch build to Actions; if the token cannot do that the owner switches it in Settings, Pages).

## Results (2026-12-20, the first pull request)
Reported against the acceptance test above, as written.

| Criterion | State |
|---|---|
| Builds with `sphinx -W --keep-going` in CI from a clean checkout | **Met locally** (zero warnings with `-W --keep-going -n`, Sphinx 9 with `myst_parser` 5.2; 84 HTML pages including the 45 design records). **Not yet seen in CI**: the workflow runs for the first time on this pull request |
| Coverage: every `firefly()` argument, every `MISSIONS` entry, every environment variable, every `Warning:` line, every file kind | **Met for arguments, missions, environment variables and the `Warning:` prefixes**, by `tests/test_docs.py` (checked by two mutations: renaming a docstring entry and an environment variable on its page each failed the test). **Not checked by a test**: the file kinds (read by hand from the file trees of a WASP-4 b TESS run and a WASP-39 b TESS + JWST run) and the yellow notes that are not `Warning:` lines (listed from `firefly/styling.py` and a grep; a new one can be missed) |
| Accuracy: every console block matches a saved run | **Partly met.** The first-fit page is the WASP-4 b run of 2026-12-19 (0.34.2); the other blocks are those of the README, taken from runs on earlier versions (the JWST page says so). No block was written by hand. Result numbers carry their source beside them |
| Reachability: every document in a table of contents; the live URL serves the new page | **Met for the table of contents** (Sphinx warns of any document outside one). **Not met yet for the live URL**: Pages still serves the Jekyll page until the source is switched to Actions |
| Wrong if: a page contradicts the code or an accepted ADR, a Proposed ADR is described as built, a command fails when run as written | Not found, **not proved**: the pages were checked against the code where a claim was doubtful (the fitting modes were corrected from TransitFit's own docstring; the period-drift warning from the code), but the commands on the pages were not all run |

**Added by the owner's request during the work:** a firefly colour scheme (`docs/_static/custom.css`: a night-sky sidebar, firefly green in the
dark scheme and amber in the light one, as in the console; an animated banner of stars that flash on the firefly's own timings and colours (`validation/docs_banner/make_stars.py`, which imports `firefly.flicker`; first a gif of 111 KB, then, at the owner's suggestion, an SVG of 8 KB that is sharp at any screen density; the owner did not like a drawn firefly logo), and the flashing dot after each page title became a flashing star of the same kind to the left of it (`star.svg`); a page title that flashes, off under `prefers-reduced-motion`),
read from the rendered pages in both schemes with Playwright's Chromium.

**Deployment, in order.** Merge the sources and the workflow while Pages still serves the branch build; switch the Pages source to GitHub
Actions (`gh api -X PUT repos/sourestdeeds/firefly/pages -f build_type=workflow`, or in Settings, Pages by the owner); run the workflow on `main`;
fetch `https://sourestdeeds.github.io/firefly/` and read its `<title>`; only then delete `docs/_config.yml`.

## Deployment (2026-12-20)
Pull request 119 passed its build in CI (Linux, Python 3.11, `-W --keep-going -n`) and was merged. The Pages source was switched from the branch build
to GitHub Actions with `gh api -X PUT repos/sourestdeeds/firefly/pages -f build_type=workflow`, and the workflow run on `main` built and deployed. **Reachability is now met**:
`https://sourestdeeds.github.io/firefly/` serves a page titled "Firefly — Firefly 0.34.2", and `first-fit.html` and `_static/stars.gif` are served.
`docs/_config.yml` (the Jekyll theme) was removed after that check.
