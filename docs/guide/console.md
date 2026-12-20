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

With `nprocs` above 1 each worker process writes to its own file in `firefly/<planet>/worker_logs/`, and the status line
counts the batches of the first stage:

```
Sampling batches: 14 of 40 done · 1:12:03 elapsed · about 2:05 left · 8 processes
```

Off a terminal, one line is written at each tenth. TransitFit's own progress messages ("Extracting results dict",
"Quicksaving ...") are kept in `firefly/<planet>/transitfit.log` and not shown.

## Warnings that are hidden

Three warnings that say nothing about the run are left out: a pandas mixed-type notice on the archives, a pandas parser notice
from TransitFit and a dynesty notice about `walks` with a slice sampler. **Every other warning is shown.** The design is in
[ADR 0038](../adr/0038-console-colour-flicker-quiet-workers.md) and [ADR 0017](../adr/0017-console-stage-rules-and-warnings.md).
