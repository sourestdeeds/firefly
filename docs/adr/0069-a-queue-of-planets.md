# 0069: `Queue`: several planets, each with its own settings, sharing the cores

- Status: **Step 1 accepted** (all six criteria met, 2026-12-23); step 2 proposed. The acceptance tests of both steps were written before their code
- Date: 2026-12-23

## Feature
`firefly()` fits one planet. `Queue` fits a list of them:

```python
from firefly import Queue

q = Queue()
q.add('WASP-43 b')
q.add('HD 3167 b', nlive=2000)
q.run()
```

**Step 1:** one after another, each in a process of its own with its own settings and log, a planet that fails not stopping the others, a stopped queue going on where it was, and a table at the end. **Step 2:** planets overlap and share the cores. The idea is the owner's (2026-12-23), who asked first for a list of planets in `firefly()` and then for a class beside it.

## What was measured (2026-12-23)
- **How much of the machine a fit uses** (36 finished fits at 8 processes, from the times in their logs; one core counted for everything outside the first stage, which is too few for the last stage): about 68% of 8 cores. 39% for planets of up to 5 batches, 69% for 6 to 8, 77% for more. The last stage is 6 to 15% of the time, and downloads, limb darkening and plots another 13 to 17%.
- **What is quicker: more batches or more cores for one** (`~/DEV/firefly-runs/cores_1223`; one batch of 5 transits and 22 parameters, 12,000 iterations): 104 s on one core, 73 on two, 44 on four. Four batches side by side took 107 s, 27 s each, so 1.6 times more is done in the same time than with four cores for each in turn.

So the time is in cores that wait for the slowest batch, and planets that fill them with batches of their own are the way to use it. No paper is needed for this and none was read.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| A class beside `firefly()`, which is not changed | One planet in, one result out stays true, and nothing that works today can break | A list as the first argument of `firefly()` |
| Each planet runs in a process of its own | A crash, or the system ending a run that takes too much memory, costs one planet | Threads or one process |
| The settings are those of `firefly()`, checked when they are added | A misspelt name should not be found after a night | Checking when the planet's turn comes |
| `edit_priors=True` and a detrending model defined in the user's script are refused | Nobody answers a question in a queue, and another process cannot import the model from the script | |
| What was done is kept in `firefly/queue/<name>/queue.json`; `run()` again leaves out what has a result and repeats what failed or was cut off | Fits take hours, and a laptop sleeps | |
| Step 2: a run **asks for a core** before each batch and gives it back after it; the cores are locks on files (`flock`), which the system frees when a process dies | The number in use can never be more than allowed, and a killed run cannot keep a core | Watching from outside what stage each run is at: guessed from logs, and always late |
| Step 2: the next planet starts when a core is free that no open planet is waiting for, with at most 3 open at once | Each open planet holds memory | |
| **The terminal** (the owner, 2026-12-23): a pinned line for the queue and one for each open planet, in place of one line for all. Each fit writes the text its own line would have to a file that the queue shows | The fit knows its batches and what is left; the queue would have to work it out again from its files | Progress bars: the owner prefers the firefly lines (ADR 0019) |
| Step 2 (added before its code): the core is asked for where TransitFit samples (`Retriever._run_dynesty`), in the workers and in the planet's own process | It is the one place that every batch and the last stage go through; preparing and plotting take no slot, and the two cores left free are for them | Around `pool.map`, which the last stage does not use |
| Step 2 (added before its code): a planet is started only when every open one has begun to sample | Archives, MAST and the limb-darkening cache are used before that, so one planet at a time asks for downloads and writes there | A lock on each of them |
| Step 2 (added after a test that failed on a busy machine): a core has to stay free for 15 seconds before the next planet is opened | The workers of a planet do not all ask at the same moment: while the first samples the others are still being started, and a core looks free that they are about to ask for | Opening at once |
| Step 2 (added before its code): the summary table `spear.csv` is changed under a lock | It is the one shared file that is written at the end of a run | |
| Step 2: a single batch (the last stage) takes the cores that are free at that moment, at least one | More cores for one batch do help, only less than more batches | Always 8, as TransitFit does; always 1 |

## Acceptance test
**Step 1 (written before its code):**
1. Settings: an unknown name, a wrong value, `edit_priors=True` and a model from `__main__` are refused by `add()` with a sentence, and the queue is unchanged.
2. A queue of three stand-in runs of which the second raises, and one that is killed by a signal: the others have their results, the table says what happened to each, and `run()` afterwards runs only those without a result.
3. The same job added twice is two jobs. A queue that is changed (a planet added, another's settings changed) keeps the results that still apply.
4. A script of four lines without a `__main__` guard runs it, with two real planets of few curves: each zip and `posterior.csv` is there, and the settings in each `variables.txt` are its own.
5. Ctrl-C ends the running planet and the queue, leaves no process behind, and the next `run()` goes on.
6. `firefly()` is not changed: its files differ only in what a run says of itself to the queue.

**Results of step 1 (2026-12-23):** 1, 2, 3 and 5 **met** by `tests/test_planet_queue.py`, with stand-in runs and real signals. 4 **met**: HAT-P-26 b (`nlive` 100) and WASP-43 b (4 of its curves, `nlive` 60) from a script of four lines, in 7 minutes; both zips have their `posterior.csv` and each `variables.txt` its own settings. 6 **met**: `auto_retrieval.py` is not
touched and `runner.py` gained the lines that tell the queue how the run ended. 16 mutations, all caught, two of them after a test was sharpened; a seventeenth showed a piece of code that did nothing, which was removed.
**Found by trying it:** the output of a queue whose output is a file stayed in a buffer until the end, and a queue that was ended by `kill` left its planet running alone; both are mended, and closing the terminal is treated like Ctrl-C too.

**Step 2 (written before its code):**
7. No more batches at any time than cores, measured from the locks and from the process table, with three planets open; and a run that is killed while it holds cores frees them.
8. **Faster:** six fits of our own planets (HD 3167 b, HAT-P-26 b, GJ 436 b, GJ 3470 b, WASP-43 b and WASP-4 b, the last two on 32 curves; `nlive` 800, 8 cores) take at least 20% less time together than one after another. **If not, overlapping is not the default.**
9. **The same results:** for each of the six, a/R\*, i, b and Rp/R\* of the two ways differ by less than one error, and HD 3167 b's a/R\* by less than 0.3.
10. The most memory in use is reported.

**Step 2 so far (2026-12-23): built, off by default.** Criterion 7 is met by the tests: with stand-ins for the planets and with TransitFit itself (spawn and fork) there are never more batches than cores, and a killed run gives its cores back. 26 mutations of the sharing and of the display; three were not caught at first and have a test now. Criteria 8, 9 and 10 need the six planets and have not been run.

**0.56.1 (2026-12-23).** A test of the queue failed now and then: the test that Ctrl-C ends every open planet. Counting the free cores took the locks of all of them for a moment, so two that counted at the
same time counted each other, and the test sent Ctrl-C before the second planet was open. A planet's last stage that asked for its cores during such a count could also get fewer than were free. The count now
uses a shared lock, one core at a time. The run that times sharing (criteria 8 to 10) uses 0.56.0, before this.

**Results of criteria 8 to 10 (2026-12-23, 0.56.0, one run each way, `~/DEV/firefly-runs/share_1223`):**
- **8 not met.** 112.4 minutes shared, 138.9 one after another: 19.1% less, where 20% was asked. **By this criterion sharing stays off by default; the owner has since chosen otherwise, see below.** Two things blur the number and pull in opposite directions: GJ 436 b's first fit failed in the shared run only and was made again (81 minutes in all, against 26), which cost sharing time; and test suites on one core at low priority ran beside both runs, in amounts that were not recorded.
- **9 met.** For all six planets a/R\*, i, b and Rp/R\* differ by less than one error; HD 3167 b's a/R\* is 4.36 shared and 4.54 alone (0.18, limit 0.3).
- **10:** at most 16.0 GB shared and 18.0 GB one after another, so three open planets did not need more memory than one here. On average 6.4 cores were used against 4.9. Shared, up to 16 processes were busy at a moment on 8 cores: only the batches are limited, not the other work of a planet.

**The default since 0.62.0 (the owner, 2026-12-23): the cores are shared**, with 19.1% judged a good result although criterion 8 asked for 20% and is recorded as not met. The results of the two ways agree and the memory was no higher, so what it can cost a user is a machine that answers more slowly.
`share=None` is the new default: shared where the system has `flock` (macOS, Linux), one after another elsewhere, where `share=True` is still refused. 0.62.0 also holds the change of 0.56.1 to the count of free cores, which was not in the timed version.

## Amendment, 2026-12-23: names, folders and a second Ctrl-C (the owner, on the first use of 0.56)
Three things the owner met: planets are shown as typed (`wasp43b`); every queue without a name is called `queue`, so the next one writes over the last one's record; and WASP-100 b failed with `Priors.csv` missing, because a second Ctrl-C had cut the queue off while it was ending its
planets: the old WASP-100 b lived on and removed the folder of the new one when it ended. The last was reproduced with a stand-in; that it is what happened on the owner's machine is inferred from the traceback.

- **A planet is shown under its name in the archive**, found as `firefly()` finds it.
- **A queue without a name gets a folder of its own**, called after its planets and the time: `firefly/queue/WASP-100 b and 2 more 23-Dec-2026 15:31:50/`. The same queue made again (the same planets and settings) goes on in its folder, so that a script can still be started again. A queue that has
  all the planets of an earlier one and more takes over its results into a new folder. It says so. No folder is written by a queue of other planets. A queue with a name keeps its folder, as before.
- **The queue says that it is ending its planets, and a second Ctrl-C kills them at once** instead of leaving them.

Acceptance: (11) all lines, the pinned lines and the table use the archive's name; (12) two queues of different planets leave two folders, both whole; the same script started again goes on in the same one, and with a planet added gets a new one with the results taken over, and with a planet left out or a setting changed a new one without; (13) after two Ctrl-C no process of a planet is alive when the
queue has ended, and the record says `stopped`.

## Expected behaviour
```
Queue: 2 planets, one after another. Logs in firefly/queue/queue.
1 of 2: WASP-43 b
1 of 2: WASP-43 b done in 24 min: no inconsistency found.
...
```

## What would make this wrong
Two runs of the same planet at the same time share the folder `firefly/<planet>/`; the queue never opens a planet twice. Downloads of several planets at once could be too many requests for MAST: step 2 lets one planet at a time prepare its curves.
