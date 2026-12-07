# 0019: One status line pinned to the bottom of the terminal

- Status: Proposed (written before the code; presentation only)
- Date: 2026-12-07

## Feature
Today each wait draws its own short-lived spinner (`waiting`, `progress`, the LDTk spinner, the sampler bar), so the
bottom of the terminal changes owner many times and a printed line can land beside a spinner. This pins **one** status
line to the bottom for the whole run, as Claude Code does: the stage and the current task with its progress
(`✦ Fitting · Sampling 38% · 2,901 it · 0:05 elapsed · 0:09 left · dlogz 4.51e+03 → 0.41`), and everything else the run
prints scrolls above it.

## Scientific basis
None: presentation, no method, no paper. Rich's `Live` display with `redirect_stdout` and `redirect_stderr` is the
mechanism (it prints above the live line), read from its documentation and source, not a published method.

## Acceptance test (written before the code)
1. On a terminal, during a real fit, the bottom line is the firefly spinner with the stage and task, **every other line
   the run prints appears above it, whole, in order**, and no spinner text is left in the scrollback.
2. Off a terminal, with `NO_COLOR` or `FIREFLY_PLAIN`, **the output is byte for byte what it is now** (the parity tests).
3. The status line is stopped before `input()` (the priors prompt) and before an error is printed, and the prompt and
   the traceback are readable; `stdout` and `stderr` are restored after a run that fails.
4. A wait inside another (`waiting` inside `progress`) updates the one line, not a second live display.
5. Checked on real fits in a pseudo-terminal, including one with worker processes, where the workers' own lines are
   expected to land on the screen without breaking the status line for longer than one refresh.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| One `Live` for the run (`PinnedStatus`), started and stopped by `FireflyRun`; the spinners update it | Two live displays cannot share a terminal: that is why `_waiting` guards exist today | Keeping a Live per wait and teaching them to cooperate |
| Rich's own redirect of `sys.stdout` and `sys.stderr` | It prints above the live line and redraws it, and it also covers warnings written to stderr | Writing cursor codes by hand |
| Stage and task are a stack (`stage()` sets the first, `progress`, `waiting`, the LDTk steps and the sampler bar push a task) | The line shows where the run is, not only what it waits for | A line per wait as now |
| A run without a pinned line (`priors()`, `mast()`, a pipe) keeps today's behaviour | Nothing is lost and nothing off a terminal changes | Making the pinned line the only path |
| Pause for `input()` and before the final report | A live line over a prompt makes it unreadable | Leaving it running |
| Worker processes are **not** captured | They write straight to the terminal fd; the line redraws at 8 to 12 Hz, so a stray line is repaired within a refresh | Capturing every worker's stdout through a pipe (a larger change, not attempted) |

## Expected behaviour
On a terminal the last line of the screen is the status line for the whole run and the rest scrolls above it; when the
run ends it disappears and the final lines remain. Everywhere else, as before.

## Verification
To be filled in after the work.

## What would make this wrong
A terminal or multiplexer that handles the redraw badly, a worker's output that breaks the line for longer than a
refresh, or a path that prints while the line is paused and never resumes it. `FIREFLY_PLAIN=1` is the escape.
