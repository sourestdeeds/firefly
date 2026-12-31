---
name: firefly-release
description: Use when finishing a Firefly change - the documentation that goes with it, the changelog, the version number, showing that a refactor changes nothing, the writing style of user pages, and the daily blog post on the website.
---

# Finishing a change: documentation, version, writing

Moved here from CLAUDE.md so that it loads when a change is finished or something is written for users.

## Documentation

- **Every new feature and every fix updates the documentation in the same pull request** (owner, 2026-12-23); it is not finished until it does. Go through this list, and say in the pull request what was updated or why nothing needed it:
  the guide page of what changed (`docs/guide/`); pages that describe the old behaviour, found by searching `docs/`, `README.md` and `.claude/skills/` for the old words, numbers and messages; `docs/limitations.md` and `docs/troubleshooting.md` when a fix removes a limit or a new one appears; the ADR and its row in the index; `docs/roadmap.md`; and this file when a rule, a path or a default changes.
- **A change a user can see also has its fixed places** (a line in `CHANGELOG.md` under "Unreleased", in the owner's style; a new argument needs its entry in the `firefly()` docstring, which is the site's argument reference; a new warning, environment variable, mission or output file needs its line on the matching `docs/reference/` page, which `tests/test_docs.py` checks). Build with `python -m sphinx -b html -W --keep-going -n docs docs/_build/html`; show real console output only, and document Proposed ADRs as not in the code.

## Refactors

- **A refactor that "changes nothing" must be shown to change nothing**: `validation/scoreboard/dry_run.py` (priors,
  curves, detrending, the call at `run_retrieval` bound with its defaults, the fitting mode and the console up to the fit, also with
  `fit_ttv`, `edit_priors=True` (`auto=False` before 0.40.0) and `curve_sample`) and `post_process_compare.py` (the console of the Results stage and what a finished run leaves behind) against a frozen
  snapshot of the previous release; and show that the comparison can fail (break a line, see it caught).

## Version

- **Bump the version with every change that is released** (user, 2026-12-06). It lives
  in one place, `__version__` in `firefly/__init__.py`; `pyproject.toml` reads it.
  Follow semantic versioning and name the commit type in the commit message
  (`feat:`, `fix:`, `chore:`, `docs:`, `test:`, `refactor:`):
  - `fix:` raises the patch number (0.10.0 to 0.10.1).
  - `feat:` raises the minor number and resets the patch (0.10.1 to 0.11.0).
  - A breaking change (removed or renamed public function, changed output) raises the
    minor number while the version is below 1.0, and the major number from 1.0.
  - `chore:`, `docs:`, `test:` and `refactor:` with no change to behaviour leave it
    alone, unless they ship alongside one of the above, in which case the highest bump
    wins once per pull request.
  Say the new version and the reason in the pull request description. Do not tag or
  publish a release unless asked: **publishing a GitHub release with a tag `v<version>` uploads it to PyPI** (`release.yml`).

## Writing

- **User-facing pages are written in the owner's style** (owner, 2026-12-23): the README, the `docs/*.md` for users, `docs/guide/`, `docs/reference/`, `examples/README.md`. ADRs and dated reports are records and keep theirs. The samples are the
  README and the `firefly()` docstring at `00e1885`, and the owner's Bath dissertation; the pages to imitate are `docs/guide/queue.md` (approved) and `docs/checking-a-fit.md`.
  - Open with a short paragraph on the purpose, then the detail. Where something has steps, list them first and then explain each.
  - Full, connected, fairly formal British sentences. The purpose comes before the step ("To prevent this, we can ..."), and each choice has its reason.
  - "We" when walking the reader through something, "the user" for what the user does or provides; "I" only in the README's introduction.
  - Talk through a plot or an output ("we can see that"), with careful words where it is not certain ("suggests", "likely").
  - "lightcurves" and "epochs"; a term is explained in brackets where it is first used; papers by author and year.
  - No bold for emphasis, and no version or ADR notes in the middle of a sentence: put them at the end of the paragraph.
  - Console output is copied by a script, never retyped, and no fact, number or threshold changes with the wording.
- README style: `#` headings, a prose paragraph, a Python example, then real console
  output. Example output in the README must be real pipeline output.

## The blog

- **A blog post for each day of work on Firefly** (owner, 2026-12-25), on their website: the repository `sourestdeeds/sourestdeeds.github.io`, served from `main` (a clone is in `~/DEV/portfolio/`; if it is not attached
  to the session, ask). One post for a day on which something was learned or released, none for a day without; written at the end of the day and dated with it, never backdated.
  - **What:** one or two questions of the day and what was found, for a reader who does not know the code: why it was looked at, how it was tested, the result with its numbers, what was not met, what is next. 400 to 900
    words, with one figure from the day's own runs. Not a list of pull requests.
  - **Style:** the owner's own, as for the user pages of the docs (the sample is `git show 00e1885:README.md`, and `docs/guide/queue.md`): purpose first, full and fairly formal British sentences, terms defined in brackets on
    first first use, "we" when walking the reader through something, papers by author and year, no bold for emphasis, no marketing.
    Titles and headings are plain ("Testing the Errors of a Fit"; Method, Results, Next steps) and not catchy. No sayings, metaphors, one-line punches or sentences which open with "But" (approved by the owner, 2026-12-30).
    Where a later result changes an earlier post, a short dated update note at its top links to the newer one.
  - **True:** every number from a run, an ADR or a paper that was read; results that failed are told as such. Nothing private (paths, keys, addresses, other people's work without their name).
  - **How:** `_posts/YYYY-MM-DD-firefly-<topic>.md`, with the front matter of the post before it (`categories: [Firefly]`, `permalink: /blog/:title/`), pictures in `photos/firefly_runs/` with alt text, under about 200 kB. Build it with
    Jekyll, look at it at phone and desktop width, publish it, and check the live page.
