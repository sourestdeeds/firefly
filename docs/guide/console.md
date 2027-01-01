# The console

A fit can take several hours, so it is useful to see what is happening and how long is left. When run in a terminal, Firefly separates
each stage with a line, colours the text according to its meaning, and shows the current progress at the bottom, next to a flashing
firefly.

<p align="center"><img src="../_static/console_wasp43b.gif" width="824" height="504" loading="lazy" alt="A terminal running firefly('wasp43b'): priors, MAST, the split curves, the fit and the result"></p>

## Colours

By setting `FIREFLY_COLOURS=warm`, the current progress and its firefly go slowly round from white through yellow and orange to red, moving from left to right. This is only for show, and these colours have no meaning.

Each colour has a single meaning. The same information is always given in words, so nothing is lost if the colours are turned off.

| Colour | Meaning |
|---|---|
| Grey | Labels, borders and supporting information |
| None | A value |
| Bold | A title or a result |
| Cyan | Something which Firefly has changed or measured, such as the ephemeris |
| Green | A check which has passed |
| Yellow | A warning, or a step which could not be completed. These should always be read |
| Red | An error |

The appearance can be changed using environment variables:

- `NO_COLOR=1` or `FIREFLY_PLAIN=1` turns off the colours, lines and firefly.
- `FIREFLY_THEME=light` changes the colour of the firefly to suit a light background, and `FIREFLY_THEME=dark` a dark one. By default this
  is taken from `COLORFGBG` if the terminal provides it, and is otherwise dark. The macOS Terminal does not provide it.

If the output is saved to a file, only plain text is written.

## Progress

### Fitting in batches

When several processes are used, the batches are fitted at the same time. The status line shows how many are complete, the progress of the
slowest and fastest of those running, the time taken, and an estimate of the time left:

```
Sampling batches: 2 of 5 done, 3 at 41-83% · 43:51 · about 5:10 left
```

It is too early to give a percentage at the start of a batch, so the number of iterations is shown instead, for example
`5 running (12,300 it)`. The output of each process is saved to `firefly_runs/<planet>/worker_logs/`.

### Fitting a single batch

With only one process, and for the final folded fit, the progress of the sampler itself is shown:

```
Batch 2/5 43% · 12,300 it · 5:19 · 7:02 left · dlogz 12 → 0.81
```

From left to right, these are the current batch, the number of iterations, the time taken, the time left, and `dlogz`. The latter falls as the
sampler converges, and the batch is complete once it reaches the value on the right of the arrow.

### How the percentage is estimated

The sampler does not know in advance how many iterations will be needed. Firefly therefore estimates the progress from how quickly `dlogz` is
falling. This is only possible from around 40% of the way through a batch, and the estimate can jump if there is more than one solution. How
accurate it is for real fits is shown in [ADR 0048](../adr/0048-progress-during-the-fit.md).

### Saving to a file

If the output is saved to a file, a line is written after each tenth of the batches, and at least every 10 minutes.

A [queue of planets](queue.md#what-you-see) has its own display, with a line for each planet.

## Hidden messages

Messages from TransitFit, such as `Extracting results dict` and `Quicksaving ...`, are saved to `firefly_runs/<planet>/transitfit.log`.

Three warnings from other packages are also hidden, as they have no effect on the fit. Two are from pandas, on the types of the columns in
the archives and on how TransitFit reads its files, and one is from dynesty, on `walks` having no effect. All other warnings are shown.

The design of the console is described in [ADR 0017](../adr/0017-console-stage-rules-and-warnings.md) and
[ADR 0038](../adr/0038-console-colour-flicker-quiet-workers.md).
