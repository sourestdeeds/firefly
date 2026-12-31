# Fitting a list of planets

Fitting a single planet with `firefly()` can take anywhere from twenty minutes to several hours, depending on the
number of lightcurves available. For this reason, Firefly includes a `Queue`, which takes a list of planets, each with
its own settings, and fits them without any further input from the user.

```python
from firefly import Queue

q = Queue()
q.add('HAT-P-26 b', nlive=100, nprocs=3)
q.add('wasp43b', nlive=60, curve_sample=0.03, seed=2, nprocs=3)
q.run()
```

Each call to `add()` takes the name of a planet, followed by any of the arguments of
[`firefly()`](../reference/firefly.md). As with `firefly()`, targets passed are corrected for basic user input, such that
'wasp43b' is interpreted as 'WASP-43 b'. The settings are checked as each planet is added, so a mistake is found
immediately rather than hours into a run.

The output below was produced with two short fits. The number of live points used here is far too low for the values to
be relied upon, and serves only as an example. The second planet begins while the first is still being fitted, as described in
[sharing cores between planets](#sharing-cores-between-planets).

```
Archives: EU, EXOCLOCK, KEP, NASA, OEC downloaded.
2 planets to fit, up to 3 at a time, sharing 8 cores. Logs in firefly_runs/queue/HAT-P-26 b and 1 more 24-Dec-2026 00:14:19.
1 of 2: HAT-P-26 b (nlive=100, nprocs=3)
2 of 2: WASP-43 b (curve_sample=0.03, nlive=60, nprocs=3, seed=2)
1 of 2: HAT-P-26 b done in 8 min: questionable solution.
2 of 2: WASP-43 b done in 5 min: no inconsistency found.
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
| Planet     | Verdict                | Rp/R*                  | a/R*                | b                   | Minutes   |
|------------+------------------------+------------------------+---------------------+---------------------+-----------|
| HAT-P-26 b | questionable solution  | 0.0721 +0.0023 −0.0019 | 12.8 +1.4 −1.7      | 0.49 +0.16 −0.24    | 8         |
| WASP-43 b  | no inconsistency found | 0.1585 +0.0011 −0.0013 | 4.892 +0.112 −0.099 | 0.663 +0.018 −0.024 | 5         |
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
All values, zips and logs are in firefly_runs/queue/HAT-P-26 b and 1 more 24-Dec-2026 00:14:19/summary.csv.
```

## Fitting every TESS planet

A list of planets with TESS lightcurves is included with Firefly, and can be accessed with `tess('nasa')`. The list
was compiled in June 2021 and contains 541 planets with 120 second cadence data. Planets discovered since are not
included, and must be added by name.

```python
from firefly import Queue, tess

planets, _, _ = tess('nasa')          # tess('nasa', survey='WASP') for the WASP planets only
q = Queue('tess')
for planet in planets[:3]:
    q.add(planet)
q.run()
```

Fitting the full list would take several weeks, so it is best to begin with a small number of planets. As the queue has
been given a name, the number can be increased later and the script run again, in which case only the planets without a
result are fitted. The full script is provided in `examples/11_tess_queue.py`, which also removes any planets that have
since been renamed in the archive.

## When a planet fails

Each planet is fitted in a separate process. In instances where a fit fails, or is ended by the system due to a lack of
memory, the error is reported and the queue continues with the next planet. The full output for each planet is saved to a
log file within the folder of the queue, named `<number> <planet>.log`.

## Stopping and resuming

The progress of a queue is saved as it runs. If it is interrupted for any reason, running the same script again will
continue from where it stopped. Planets which already have a result are skipped, and those which failed or were
interrupted are fitted again.

Each queue is given its own folder, named after the planets and the time it was started, for example
`firefly_runs/queue/WASP-100 b and 2 more 23-Dec-2026 15:31:50/`. Which folder is used depends on what has changed since the
last run:

- If the planets and settings are the same, the queue resumes in the same folder.
- If planets have been added, a new folder is created and the existing results are carried over.
- If a planet has been removed, or a setting changed, a new queue is started and every planet is fitted.
- If the queue was given a name, for example `Queue('hot jupiters')`, the folder of that name is always used. Any planet
  with the same settings keeps its result.

To stop a queue, press Ctrl-C once. The planets being fitted are given up to 20 seconds to finish cleanly, and pressing
Ctrl-C a second time will end them immediately.

A result is only reused while its zip file exists, so to fit a planet again, delete the zip. This includes fits which
completed with the verdict `no valid solution`. The same planet should not be fitted by two queues, or by a queue
and `firefly()`, from the same directory at the same time, as both would write to `firefly_runs/<planet>/`.

## Results

Once all planets are complete, `run()` prints a table of the results and returns it as a pandas DataFrame. The same table
is saved to `summary.csv` in the folder of the queue, and contains:

- The verdict on each fit.
- The median and errors of Rp/R\*, a/R\*, the inclination and b, as described in
  [reading the results](../reading-results.md#the-result-files). For fits with more than one filter, Rp/R\* is that of the
  first.
- The time taken in minutes, and the location of the zip and log files.

The zip file for each planet is identical to that produced by `firefly()`.

## Sharing cores between planets

TransitFit divides the lightcurves of a planet into batches, and each batch is fitted using a single core. A planet with
only two batches will therefore leave most of the machine idle. For this reason, the next planet begins on the cores which are
not in use, so that several planets are fitted alongside each other. To fit them one at a time instead, set `share=False`.

```python
q = Queue(cores=16, planets=5)     # a workstation
q = Queue(cores=4, planets=2)      # a small laptop
q = Queue(share=False)             # one planet at a time
```

| Argument | Default | Meaning |
|---|---|---|
| `share` | `True` on macOS and Linux | If True, planets are fitted alongside each other. If False, they are fitted one at a time |
| `cores` | Two less than the machine has, up to 8 | The maximum number of batches fitted at once, across all planets. This can be set higher than 8 on larger machines |
| `planets` | `3` | The maximum number of planets fitted at once. Each holds its lightcurves and samples in memory, so lower this first if memory runs out |

The next planet begins once a core has been free for 15 seconds and all other planets have started sampling, which means
that only one planet downloads data at a time. The final stage of a fit consists of a single batch, and makes use of
whichever cores are free when it starts. If `nprocs` is given for a planet, it limits the number of batches of that planet
which can run at once, and is usually best left out.

To test this, six planets were fitted both ways using 8 cores. Sharing the cores took 112 minutes, compared with 139 minutes
when fitted one at a time, and the results agreed to within their errors. Up to 16 GB of memory was in use. This is a saving of
19% ([ADR 0069](../adr/0069-a-queue-of-planets.md)). It is likely to be of most use for a long queue of planets with few batches.

Only the number of batches is limited. The other stages of a fit, such as the plots, can briefly use further cores, so the
machine may be slower to respond. If this is a problem, reduce `cores`. Sharing makes no difference for a single planet, and is
not available on Windows, where planets are always fitted one at a time.

## What you see

While the queue is running, the bottom of the terminal shows the overall progress, followed by a line for each planet
being fitted. The example below is taken from a test of the display, rather than from real fits.

```
    ✦ Queue: 0 of 4 done · 1 waiting · 6 of 6 cores · 0:02
  ·   HD 3167 b: Sampling batches: 1 of 3 done, 2 at 47% · 4:07 · about 2:10 left
✦     WASP-43 b: Sampling batches: 1 of 3 done, 2 at 46% · 4:06 · about 2:10 left
 ·    GJ 436 b:  Sampling batches: 1 of 3 done, 2 at 44% · 4:04 · about 2:10 left
```

If the output is redirected to a file, the same lines are written every 10 minutes.

## Limitations

- The priors cannot be edited by hand, so `edit_priors=True` is not accepted.
- Custom detrending functions must be placed in a separate module and imported, rather than defined in the script itself.
- If the queue is killed with `kill -9`, any planet being fitted will continue to run on its own.
- The queue does not prevent a laptop from sleeping. On a Mac, run the script with `caffeinate -i python run.py` and leave
  the lid open.
