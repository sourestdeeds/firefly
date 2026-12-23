# 0070: The wording of the console

- Status: Proposed (written before the change)
- Date: 2026-12-23

## Feature
What a run prints is rewritten in the owner's writing style, as the user pages were on the same day (the rule is in `CLAUDE.md`). The owner asked for it and agreed to the limits below.

## Scientific basis
None: no number, threshold or decision of a fit changes. No published support is needed or claimed.

## Decisions
| Decision | Why |
|---|---|
| The sentences are rewritten: warnings, explanations, notes and the verdict's reasons | They are read in every run, and some were hard to follow |
| Status lines, one-line summaries (`Light curves: 126 generated, all used.`) and tables stay | They work better short |
| `Warning:`, `Traceback`, the three grades of the verdict and the names of settings stay | People, the queue and the tools look for them |
| ADR numbers leave the messages and are given on the warnings page | They mean nothing to a user in the middle of a run |
| A message that says something could not be done begins with "Unable to" | One form for one meaning, and the console colours it by that |
| The console's colour patterns change with the words | They match text |
| The warning on wrong levels now advises `level_bound=0.05` in place of a narrower geometry prior | The one that was named helped one planet of three (ADR 0026), `level_bound` every one it was tried on (ADR 0047) |
| Docstrings that the site shows are rewritten after it, in a pull request of their own | They are the reference pages, but change nothing that a run prints |

## Acceptance test (before the change)
1. **Nothing but words changes:** the dry run of the scoreboard's planets gives the same priors, curves and call to TransitFit as 0.59.0, and the end of a finished run leaves the same files with the same numbers (`dry_run.py`, `post_process_compare.py`; the reasons in `verdict.json` are words and may differ).
2. **No message has an ADR number**, by a test over the source.
3. **Every message keeps its colour:** for each pattern, a message that the code can print is styled as before.
4. The warnings page names every warning (the existing test), and gives the ADR where there is one.
5. The verdicts of the saved fits get the same grade as before.
6. The full suite passes, none skipped.

## Expected behaviour
`The period cannot be measured by folding, as no filter has at least 3 lightcurves. All 5 lightcurves will be fitted together instead (fitting_mode='all').`

The examples of output in the pages are replaced from fresh runs, not edited; until a run has been made a page keeps its older output and says which version it is from.

## What would make this wrong
A tool of ours that reads a log by words that changed. `validation/` was searched for them.
