# Several planets

`firefly()` fits one planet. A `Queue` fits a list of them, each with its own settings, and can be left alone for a night.

```python
from firefly import Queue

q = Queue()
q.add('HAT-P-26 b', nlive=100, nprocs=3)
q.add('wasp43b', nlive=60, curve_sample=0.03, seed=2, nprocs=3)
q.run()
```

`add()` takes the planet and any argument of [`firefly()`](../reference/firefly.md). A misspelt name or a wrong value is refused at once, not when the planet's turn comes. The script needs no `if __name__ == '__main__':`. Real output (two quick fits to show it: `nlive` is far too small here for values to use):

```
2 planets to fit, one after another. Logs in firefly/queue/queue.
1 of 2: HAT-P-26 b (nlive=100, nprocs=3)
1 of 2: HAT-P-26 b done in 3 min: questionable solution.
2 of 2: wasp43b (curve_sample=0.03, nlive=60, nprocs=3, seed=2)
2 of 2: wasp43b done in 4 min: no inconsistency found.
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
| Planet     | Verdict                | Rp/R*                  | a/R*                | b                   | Minutes   |
|------------+------------------------+------------------------+---------------------+---------------------+-----------|
| HAT-P-26 b | questionable solution  | 0.0731 +0.0023 −0.0024 | 12.3 +1.7 −1.4      | 0.53 +0.14 −0.25    | 3         |
| WASP-43 b  | no inconsistency found | 0.1582 +0.0011 −0.0014 | 4.898 +0.099 −0.095 | 0.662 +0.017 −0.021 | 4         |
+------------+------------------------+------------------------+---------------------+---------------------+-----------+
All values, zips and logs are in firefly/queue/queue/summary.csv.
```

## What happens to a planet that fails

Each planet runs in a process of its own. One that fails, crashes or is ended by the system for want of memory does not stop the others: the queue says what happened and goes on. What the planet printed is in its log, `firefly/queue/<name>/<number> <planet>.log`.

## Stopping and going on

What was done is kept in `firefly/queue/<name>/queue.json`. **Start the same script again and it goes on where it was:** planets with a result are left out, and those that failed or were cut off are fitted again. That holds for Ctrl-C, for a closed terminal and for a machine that was switched off.

- A result is used again only for the same planet with the same settings, and while its zip is there. You can add planets, change the order or change a setting: only what is new is fitted.
- A fit that finished with the verdict `no valid solution` has a result. To fit a planet again all the same, delete its zip.
- `Queue('another name')` is a queue of its own. Two queues, or a queue and a `firefly()`, must not fit the same planet in the same folder at the same time: a planet's files are in `firefly/<planet>/`.

## The results

`run()` prints a table and returns it as a DataFrame; `firefly/queue/<name>/summary.csv` holds it too: the verdict, the median and errors of Rp/R\*, a/R\*, the inclination and b ([what they are](../reading-results.md#the-result-files)), the minutes, the zip and the log of each planet. Rp/R\* is that of the first filter. Each planet's zip is the one that `firefly()` makes.

## What it does not do

- **Planets are fitted one after another.** Sharing the cores between planets is being worked on ([ADR 0069](../adr/0069-a-queue-of-planets.md)).
- `edit_priors=True` is refused, since nobody is there to edit them, and so is a detrending model defined in the script itself: put it in a module and import it.
- If the queue's own process is killed outright (`kill -9`), the planet that is running goes on by itself.
- It does not keep a laptop awake. On a Mac start the script with `caffeinate -i python run.py`, and leave the lid open.
