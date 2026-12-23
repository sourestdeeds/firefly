# Several planets

`firefly()` fits one planet. A `Queue` fits a list of them, each with its own settings, and can be left alone for a night.

```python
from firefly import Queue

q = Queue()
q.add('HAT-P-26 b', nlive=100, nprocs=3)
q.add('wasp43b', nlive=60, curve_sample=0.03, seed=2, nprocs=3)
q.run()
```

`add()` takes the planet and any argument of [`firefly()`](../reference/firefly.md). A misspelt name or a wrong value is refused at once, not when the planet's turn comes. The script needs no `if __name__ == '__main__':`. Real output (two quick fits to show it: `nlive` is far too small here for values to use; made with `Queue('queue')`, and since 0.57.0 the planets go by their names in the archive, whatever you typed):

```
2 planets to fit, one after another. Logs in firefly/queue/queue.
1 of 2: HAT-P-26 b (nlive=100, nprocs=3)
1 of 2: HAT-P-26 b done in 3 min: questionable solution.
2 of 2: WASP-43 b (curve_sample=0.03, nlive=60, nprocs=3, seed=2)
2 of 2: WASP-43 b done in 4 min: no inconsistency found.
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
| Planet     | Verdict                | Rp/R*                  | a/R*                | b                   | Minutes   |
|------------+------------------------+------------------------+---------------------+---------------------+-----------|
| HAT-P-26 b | questionable solution  | 0.0731 +0.0023 −0.0024 | 12.3 +1.7 −1.4      | 0.53 +0.14 −0.25    | 3         |
| WASP-43 b  | no inconsistency found | 0.1582 +0.0011 −0.0014 | 4.898 +0.099 −0.095 | 0.662 +0.017 −0.021 | 4         |
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
All values, zips and logs are in firefly/queue/queue/summary.csv.
```

## All TESS planets

`tess('nasa')` gives the planets of the list that comes with Firefly: 541 that had 120 s light curves in June 2021.

```python
from firefly import Queue, tess

planets, _, _ = tess('nasa')          # tess('nasa', survey='WASP') for the WASP planets alone
q = Queue('tess')
for planet in planets[:3]:            # all of them take weeks: begin with a few
    q.add(planet)
q.run()
```

Raise the number later and run it again: a queue with a name goes on where it was. `examples/11_tess_queue.py` is the whole script; it also leaves out the names that the archive no longer has, for which `firefly()` would take the closest one, which can be another planet.

## What happens to a planet that fails

Each planet runs in a process of its own. One that fails, crashes or is ended by the system for want of memory does not stop the others: the queue says what happened and goes on. What the planet printed is in its log, `firefly/queue/<name>/<number> <planet>.log`.

## Stopping and going on

Each queue has a folder of its own, called after its planets and the time, such as `firefly/queue/WASP-100 b and 2 more 23-Dec-2026 15:31:50/` (before 0.57.0 all were called `queue`). What was done is kept there in `queue.json`. **Start the same script again and it goes on where it was, in the same folder:** planets with a result are left out, and those that failed or were cut off are fitted again. That holds for Ctrl-C, for a closed terminal and for a machine that was switched off.

- A result is used again only for the same planet with the same settings, and while its zip is there. You can change the order. If you add planets, the queue gets a new folder and takes over the results it has; the earlier folder stays as it is. With a planet left out or a setting changed it is a new queue, and all of it is fitted.
- A fit that finished with the verdict `no valid solution` has a result. To fit a planet again all the same, delete its zip.
- `Queue('hot jupiters')` gives the folder that name, and every queue of that name goes on in it, whatever its planets: a result is used for each planet with the same settings, and the record is written anew. Use a name to fit planets again that an earlier queue has done.
- **Ctrl-C ends the planets that are running, which can take 20 seconds; the queue says so. A second Ctrl-C kills them at once.** (Before 0.57.0 a second one left them running, and such a planet removed `firefly/<planet>/` under the next queue: `No such file or directory: ... Priors.csv`.)
- Two queues, or a queue and a `firefly()`, must not fit the same planet in the same folder at the same time: a planet's files are in `firefly/<planet>/`.

## The results

`run()` prints a table and returns it as a DataFrame; `firefly/queue/<name>/summary.csv` holds it too: the verdict, the median and errors of Rp/R\*, a/R\*, the inclination and b ([what they are](../reading-results.md#the-result-files)), the minutes, the zip and the log of each planet. Rp/R\* is that of the first filter. Each planet's zip is the one that `firefly()` makes.

## Sharing the cores

A planet with two batches uses two cores, and the others wait. With `share=True` the next planet begins on them:

```python
q = Queue(share=True)
q = Queue(share=True, cores=16, planets=5)     # a workstation
q = Queue(share=True, cores=4, planets=2)      # a small laptop
```

| Argument | Default | Meaning |
|---|---|---|
| `share` | `False` | Whether planets overlap. `False` fits them one after another, each with all the cores |
| `cores` | the machine's less 2, at most 8 | The most batches that are sampled at once, over all planets. It can be more than 8 on a large machine |
| `planets` | `3` | How many planets may be open at once when they share. Each holds its light curves and samples in memory: **lower this first if the memory runs out** |

- Each batch asks for a core before it is sampled and gives it back after it, so there are never more at work than `cores`. A fit that crashes gives its cores back.
- The next planet opens when a core has been free for 15 seconds and every open planet has begun to sample, so that only one planet at a time downloads.
- The last stage of a planet, which has one batch, takes the cores that are free when it begins, and at least one.
- A planet's own `nprocs` limits how many batches of that planet run at once.
- A single planet is not faster this way, and can be a little slower. It needs macOS or Linux.

**It is new and has not been timed on real planets yet**, which is why it is not the default ([ADR 0069](../adr/0069-a-queue-of-planets.md)).

## What you see

On a terminal there is a line for the queue and one for each open planet at the bottom, and the planets that begin and end scroll by above them:

```
    ✦ Queue: 0 of 4 done · 1 waiting · 6 of 6 cores · 0:02
  ·   HD 3167 b: Sampling batches: 1 of 3 done, 2 at 47% · 4:07 · about 2:10 left
✦     WASP-43 b: Sampling batches: 1 of 3 done, 2 at 46% · 4:06 · about 2:10 left
 ·    GJ 436 b:  Sampling batches: 1 of 3 done, 2 at 44% · 4:04 · about 2:10 left
```

(from the test of the display, with stand-ins for the fits). When the output is a file the same lines are written every 10 minutes. Everything a planet prints is in its log.

## What it does not do

- `edit_priors=True` is refused, since nobody is there to edit them, and so is a detrending model defined in the script itself: put it in a module and import it.
- If the queue's own process is killed outright (`kill -9`), the planet that is running goes on by itself.
- It does not keep a laptop awake. On a Mac start the script with `caffeinate -i python run.py`, and leave the lid open.
