# 0048: Progress during the fit, with one process and with several

- Status: **Proposed** (2026-12-21); acceptance test written before the code
- Date: 2026-12-21

## Feature
The owner, 2026-12-21: "Can you add more information on progress during fitting in both single and nprocs>1?" The fit is nearly all of a run's time and says the least about itself.

## What is missing now (read from the code and from real logs)
- **`nprocs` above 1.** The parent counts finished batches only (ADR 0038). A batch is long and they run together, so nothing moves: KELT-11 b (5 batches, 5 processes, nlive 800; `arms_1221/KELT-11_b_E1`) gave its first line after **30 min 54 s**, and the other four within the next 14 minutes. The time left is worked out from the finished batches alone, so it is absent until then and wrong when all batches run at once. What each worker's sampler knows (iterations, dlogz) is switched off with its progress bar.
- **One process.** On a terminal the status line has the sampler's iterations, time, estimate and dlogz, but not which filter or batch it is on nor how much is left after this batch. **In a log or a pipe nothing is written while a batch samples** (9 minutes a batch for WASP-4 b at nlive 300; hours for a large one).
- **The percentage shown is dynesty's own estimate**, a log-linear extrapolation of dlogz over the sampler's *last ten iterations* (`dynesty/utils.py`, `_update_tqdm_eta_from_dlogz` and `_tqdm_eta_slope`, 3.2.0), which is noisy.

## Scientific basis
Presentation, not method: no result, prior or sampler setting changes. The estimate of what is left rests on one property of static nested sampling, stated here as our own reasoning and **not taken from a paper**: the prior volume falls as exp(-i / nlive), and for a Gaussian-like posterior in d dimensions the distance of the live points from the peak in ln L falls as exp(-2i / (nlive d)), so ln(dlogz) falls about linearly with the iteration i. That is also what dynesty extrapolates. How well it holds for our fits is measured below, not assumed.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **Each worker writes its sampler's state to a small file**, `worker_logs/progress_<pid>.json` (iterations, dlogz and its goal, time started), replaced atomically, at most once every 2 s, by a stand-in for dynesty's bar set in the pool initializer. The parent, which already reads the logs once a second, reads these too | The initializer and the reader exist (ADR 0038) and work under spawn and fork; a file cannot block a sampler or hang a pool | A queue or shared memory (another way for a pool to hang); parsing dynesty's printed bar from the log (thousands of lines a batch) |
| **The status line says how far the running batches are**, and counts them in the time left: `Sampling batches: 2 of 5 done, 3 at 41-83% · 43:51 elapsed · about 5:10 left` | One line, as the owner wants (no bars) | A line or a bar per worker |
| **With one process the line says the batch** (`Batch 2/5`, and `filter 1/2` with several), and the line that ends a batch says how many are left and about how long | The place is known from TransitFit's own lines, which already pass through `TransitFitOutput` | Counting batches in TransitFit |
| **In a log, a line at least every 10 minutes** (`HEARTBEAT`) while sampling, in both modes, beside the lines printed today | A log must show that a fit is alive and how far it is; 10 minutes is a choice, giving 6 lines an hour | A line per percent; nothing (as now) |
| **Our own estimate of what is left** replaces dynesty's, fitted over a longer stretch, and is shown only once it means something; the thresholds are set from the measurement below | A wrong percentage is worse than none | Showing dynesty's from the start |

## Acceptance test (written before the code)
1. **The estimate.** On recorded trajectories of a real fit, from the point where a percentage is first shown to the end, the estimated total number of iterations is within 25% of the real one at every tenth of the run. If no window does that, no percentage is shown before the point where it holds, and the point is stated.
2. **`nprocs` above 1.** In a real retrieval in a pseudo-terminal, under spawn and under fork, the status line shows a running batch's percentage before that batch ends; no worker line reaches the screen; the progress files are gone when the pool closes; the fit's values are recovered as before.
3. **One process.** On a terminal the line names the batch; off a terminal a sampler that runs for longer than the heartbeat gets a line, and a shorter one gets none beyond today's.
4. **No effect on the fit.** With the same seed a sampler gives the same samples with and without the worker's bar (it draws no random numbers), and writing the state costs under 1% of the sampling time.
5. **It never breaks a run.** A folder that cannot be written, a half-written or foreign progress file, a worker killed in a batch and a dynesty without the bar hook all leave the fit as it is today, with less information.
6. The dry-run harness shows 0 differences up to the fit against 0.36.0 (this change starts at the fit).

## Expected behaviour
As the decisions say. `NO_COLOR` or `FIREFLY_PLAIN` in a terminal behave as a log. Lines printed today keep their wording at the start (`Sampling batches: 14 of 40 done`), so a script that reads a log goes on working.

## Verification
The tests above; the values are regression checks on our own output, there is nothing published to compare with.

## What would make this wrong
- A posterior far from Gaussian (two modes, HD 3167 b) makes ln(dlogz) fall in steps: the time left then jumps. It is always worded "about".
- TransitFit or dynesty renaming what is read (`Running batch k of N`, `Sampler time:`, the bar's postfix): the information is then missing, not wrong.
