# 0019: One status line pinned to the bottom of the terminal

- Status: Accepted (ADR and acceptance test written before the code; presentation only)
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
| Worker processes are **not** captured; the line is **blanked** while TransitFit's pool runs (from its "spawning n_procs" line to the parent's next line) | A worker writes at the cursor, which sits at the end of the status line, and the redraw only clears the current line: the first version left `✧ FittingRunning batch 1 of 2` in the scrollback (3 lines in a two-process fit). A blank line has the cursor at its start | Trusting the redraw to repair it (it did not); capturing every worker's stdout through a pipe (larger, not attempted) |
| The line is redrawn by a thread of our own that holds a gate while it draws, and every fork takes the gate (`os.register_at_fork`) | With rich's own refresh thread, a forked fit (Linux, WSL) **hung**: the child inherited a console the thread was writing. Baseline without the line: the same forked fit finishes | Rich's `auto_refresh` thread; relying on rich's locks |

## Expected behaviour
On a terminal the last line of the screen is the status line for the whole run and the rest scrolls above it; when the
run ends it disappears and the final lines remain. Everywhere else, as before.

## Verification
Checked with a terminal emulator (`pyte`, in a throwaway environment, not a dependency) fed the bytes of real fits run in a
pseudo-terminal of 24 rows by 80 columns; a stripped log cannot tell erased text from text left in the scrollback.
- **Acceptance 1**: a real single-process fit (stage rules, a wait, per-sector progress, LDTk's cache, a sampler) cut at
  413 clean redraw boundaries: at **413 of 413** the bottom row is the spinner line and no spinner text is above it or in the
  scrollback. The text of the finished run equals the plain run's (rules, timings and digits left out, whitespace ignored).
  One warning appears at a different point relative to stdout, because rich keeps the two streams in order.
- **Acceptance 3**: `input()` while the line is pinned: the prompt shows, takes the answer, the line comes back, the final
  screen is clean. `stdout` and `stderr` are restored after `KeyboardInterrupt` (test).
- **Acceptance 4**: a test spies on `Live.start`: one per run, with `waiting`, `progress`, a sampler bar and the LDTk spinner inside.
- **Acceptance 5**: a four-batch fit in two worker processes, with **spawn** and with **fork**: both finish and neither
  leaves spinner text in the scrollback. **Before the two changes in the decisions table**: spawn left 3 glued lines and fork
  hung (53 of 166 lines, never finished), while the same fork run without the line finished.
- 55 tests in `tests/test_console.py`; each of the new guards was broken in turn and failed a test (child keeps the gate,
  parent never releases it, line not blanked for the workers, line never comes back, hidden line still drawn, stopping for
  the prompt, a second live display from `waiting`, not stopped when the run fails). One break survived at first, a
  restore of the task stack that was dead code, and was deleted.
- **Acceptance 2** (off a terminal, byte for byte as before): the parity tests, below.
**Not checked:** a terminal other than the emulator (iTerm, Windows Terminal, tmux), the 15 minute product count, a run that
resizes the terminal, and the workers' own printed lines (they still appear as before; they are not captured).
**Independent or regression:** emulator checks on real runs, not on data.

## What would make this wrong
A terminal or multiplexer that handles the redraw badly, a worker's output that breaks the line for longer than a
refresh, or a path that prints while the line is paused and never resumes it. `FIREFLY_PLAIN=1` is the escape.
