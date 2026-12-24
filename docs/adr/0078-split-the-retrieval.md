# 0078: `retrieval.py` split by job, a `prior/` folder, and no `legacy/`

- Status: Accepted by the owner (2026-12-24; 0.67.0 and 0.68.0); the checks below are written before the move
- Date: 2026-12-24

## Feature
`firefly/retrieval.py` has 1,609 lines and about 70 methods, twice the size of any other module, and nearly every feature adds to it. ADR 0046 left it alone until the TESS-only pipeline was gone, which it is (ADR 0029, step 5). The modules that say what is known before a fit stand side by side at the top level. `legacy/` holds the scripts of before the rewrite, which nobody supports. **Nothing a user sees changes.**

## Scientific basis
None: no number changes, and that is what is checked.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| `firefly/retrieval/` with `__init__.py` (the class, the run from start to end, and the call to TransitFit), `inputs.py` (light curves, filters, detrending limits, the fitting mode), `ephemeris.py` (P and t0), `checks.py` (everything that says something and changes nothing, and the verdict) and `output.py` (results, plots, tables, the zip) | One file for each question | More, smaller files |
| The parts are mixin classes, and `Retrieval` is made of them | The methods share one state, `self`; moved so, not one line of them changes, which can be shown | Functions or objects of their own: better in the end for some, but every line would change with the move. They can follow one by one |
| `Retrieval` and `MultiRetrieval` become one class, `Retrieval` | The base has had one subclass since ADR 0029 | Keeping both |
| `run_retrieval` is still called from `firefly.retrieval` itself | The harness and the tests replace it there | |
| `firefly/prior/` with `archive.py`, `builder.py` (`prior_builder.py`) and `ephemeris_source.py` | They are what is known before a fit. The documentation told users to set `firefly.archive.ARCHIVE_FIRST_TIMEOUT`; I wanted to leave `archive.py` where it was for that, and the owner decided that it belongs here and the page is to change | `firefly/priors/`: `firefly.priors` is the public function `priors()`, and a package of that name would hide it or be hidden by it, by the order of imports |
| `firefly.archive`, `firefly.prior_builder` and `firefly.ephemeris_source` are gone, with no module left in their place | The project's rule: no legacy shims. What is documented, `firefly.priors`, `tess` and the others, is imported from `firefly` | |
| `legacy/` is deleted | It is in git history | |
| Three pull requests: `legacy/`, `retrieval/`, `prior/`; the last two raise the minor version | One change can be looked at by itself. `MultiRetrieval`, `firefly.archive` and `firefly.prior_builder` are named in the development page as what to build on, so that their going is a breaking change by the project's own rule | No bump, as this ADR first had it |

## Checks (written before the move)
Against a frozen copy of 0.66.0:
- **S1.** Every method and function of `retrieval.py` is in the new package once, with the same code: compared by its syntax tree. The exceptions are listed: the methods that both classes had, and imports.
- **S2.** The dry run (priors, curves, the bound call to TransitFit, the fitting mode, the console up to the fit) is the same for the fourteen planets by default, for three with `fit_ttv` and with `level_bound=False`, for three eccentric planets, and for joint fits of WASP-39 b.
- **S3.** `post_process_compare.py`: what a finished run leaves behind and the console of the Results stage are the same, for TESS alone and for a joint fit.
- **S4.** The full suite. A test that patches a name in `firefly.retrieval` patches it in the module that holds it now, and nothing else in the tests changes.
- **S5.** `tests/test_layout.py` holds the new rule: the parts of `retrieval/` do not import each other or `firefly.retrieval`, and no file of the package has over 800 lines.
- The comparison is shown to be able to fail: a line broken on purpose in each new file is caught by S2, S3 or S4.

## What would make this wrong
- A method that uses a name of the old module's top level and is moved without it: Python finds that only when the line runs. The names each file uses are therefore checked by a linter as well.
