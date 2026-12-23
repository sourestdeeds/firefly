# The console

In a terminal a run draws a rule between its stages (priors, light curves, fitting, results), colours its text by what a line
is and keeps one status line at the bottom, with a firefly that flashes at random while Firefly works. The status line says what
it is doing and how far it is. The run ends with the fit beside the archive's values.

<p align="center"><img src="../_static/console_wasp43b.gif" width="824" height="504" loading="lazy" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result"></p>

## What the colours mean

Seven roles, each with one meaning and each also said in words, so that nothing is lost in a log, a pipe or with the colour off:

| Role | Colour | Meaning |
|---|---|---|
| dim | grey | Labels, borders and the supporting lines |
| plain | none | A value |
| bold | bold | A title or a result |
| note | cyan | Something Firefly changed or measured for you (the window cap, the ephemeris, the sampling) |
| good | green | A check that passed |
| warn | yellow | **Look at this**: a `Warning:` paragraph, or a step that could not be done |
| error | red | A traceback |

## Turning it off, or changing it

- `NO_COLOR=1` or `FIREFLY_PLAIN=1` turns the colour, the rules and the firefly off in a terminal too.
- `FIREFLY_THEME=light` gives the firefly an amber colour that shows on a light background; `dark` gives the green one. With
  neither, the `COLORFGBG` hint that some terminals set is used, else dark (macOS Terminal does not set it).
- **In a log file or a pipe** none of the colour or the firefly is written, so the output is plain text.

## Progress

**A [queue of planets](queue.md#what-you-see)** has a line for itself and one for each open planet.

**With `nprocs` above 1** the batches of the first stage are sampled side by side. The status line says how many are done, how far
the running ones are (the least and the most advanced), the time so far and about how long is left:

```
Sampling batches: 2 of 5 done, 3 at 41-83% · 43:51 · about 5:10 left
```

Early in a batch, before a percentage can be given, it shows the iterations instead (`5 running (12,300 it)`).

Each worker process writes what it prints to its own file in `firefly/<planet>/worker_logs/`.

**With one process**, and for the folded fit, the line follows the sampler: the filter and batch it is on, the iterations, the time, about
how long this batch has left, and `dlogz`, which falls to the value on the right of the arrow when the batch is finished:

```
Batch 2/5 43% · 12,300 it · 5:19 · 7:02 left · dlogz 12 → 0.81
```

When a batch ends, one line says how many are left and about how long they will take.

**In a log file or a pipe** a line is written at each tenth of the batches, and at least every 10 minutes while the fit samples.

The percentage is an estimate: the sampler does not know how many iterations it needs, so Firefly follows the fall of `dlogz` to its goal. It
is shown only when there is enough to go on, about 40% of the way into a batch, and it can jump for a posterior with two modes. How good it is on a
real fit is in [ADR 0048](../adr/0048-progress-during-the-fit.md).

TransitFit's own progress messages ("Extracting results dict",
"Quicksaving ...") are kept in `firefly/<planet>/transitfit.log` and not shown.

## Warnings that are hidden

Three warnings that say nothing about the run are left out: a pandas mixed-type notice on the archives, a pandas parser notice
from TransitFit and a dynesty notice about `walks` with a slice sampler. **Every other warning is shown.** The design is in
[ADR 0038](../adr/0038-console-colour-flicker-quiet-workers.md) and [ADR 0017](../adr/0017-console-stage-rules-and-warnings.md).
