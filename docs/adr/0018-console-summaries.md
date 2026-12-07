# 0018: One summary line where a run printed many

- Status: Accepted (ADR written before the code; presentation only)
- Date: 2026-12-07

## Feature
Reading the log of run C (the default all-missions fit) showed stages that print many lines for one fact, lines that
wrap and lose information, and numbers that are hard to use. This changes how Firefly's own messages are worded and
filters part of TransitFit's. No result, file or default changes.

## Scientific basis
None: presentation, no method, no paper. Two printed numbers are new and are computed from quantities already in the
run (the share of cadences removed, and a/R\* from the archive's a in AU and the host radius); both are checked against
the values TransitFit itself prints.

## Acceptance test (written before the code)
1. Every fact a replaced message carried is still printed (counts, epoch numbers, scatter, periods), checked by a test
   per message that parses the new text and gets the old facts back.
2. The parity tests still pass with a normaliser that rewrites the **current** output into the legacy wording only where
   the facts survive, with a guard test per normaliser that the new wording really is in the current output, and the
   harness self-test (`mutants.py`) still catches every mutant.
3. a/R\* printed for the HAT-P-26 b priors equals TransitFit's own printed value: archive a 0.04748 AU gives mean
   11.735 and sigma 2.347 (read from the run C log, not from memory).
4. On a real run: no message of the replaced kinds is printed twice, no printed line is wrapped by Firefly's own tables
   at 80 columns, and the number of lines before "Starting transitfit" falls (run C had about 110).

## Decisions
| Message | Change | Why / rejected |
|---|---|---|
| Archive refresh | one line after every download has finished: which are cached, which unavailable and why | five lines described one failure; the "X archive unavailable" lines are folded in, or they would repeat it |
| Closest name | one line with the matched name, similarity and the alternatives | three lines, one wrapped |
| Target, priors header | one line (`Target: ...`); the seed line is kept as it was | the seed is printed by the runner, not at this stage |
| Priors table | t0 in full digits; a also as a/R\* | `2.4569e+06` lost 4 digits; AU hides the meaning |
| MAST table | cut to the terminal width, a single product as one line | the table wrapped at 80 columns and cut the name |
| Bad cadences | count, share of all cadences, the filter that did it | read in `tess.py`; the share is over `len(df)` |
| External curves | grouped by filter | 13 wrapped lines repeated the file name |
| Curve count | a table (filter, curves, points), printed before curve_sample is applied, as the old line was; a second line says how many curve_sample kept | one wrapped list of nine names |
| Ephemeris | one block: archive, data, used | four lines said it in pieces |
| Download | file name and size, not the URL | the URL is cut |
| Fitting plan | filters, curves, nlive, processes | nothing said what was about to run. **The number of batches is not printed: TransitFit chooses it** |
| Discarded epochs | `Cut N epochs: kept K, discarded D ... (epochs 0, 3, 6)` | one line per epoch from TransitFit's split |
| TransitFit's per-filter priors dump and LDTk boilerplate | pass through a line filter on the parent's stdout, full text kept in a file in the run folder | **only what the parent process prints**: output of worker processes cannot be reached this way |
| dynesty progress bars in a log | not changed | they are written by dynesty (stderr, by the log's `2>&1`); changing that needs TransitFit options we do not own; on a terminal they redraw one line |

## Expected behaviour
See the table. `FIREFLY_PLAIN` does not bring the old wording back: only the spinner and rules are terminal-only.

## Verification
- Acceptance 1: a test per message parses the new text and gets the old facts back (`tests/test_parity_console.py`, 11
  tests, built on the package's own formatters). Acceptance 3: `a_in_stellar_radii` gives 11.74 for 0.04748 AU and 0.87
  solar radii, against TransitFit's printed 11.735 (`tests/test_console.py`).
- Acceptance 2: all 54 parity cases pass with `tests/parity/console_forms.py` applied to both sides (first run: 53, the
  one failure was `mast()`'s own wording, which the normaliser did not cover; added with a test). `mutants.py`: 7 of 7
  caught, including a changed cadence count and a changed target name in the reworded messages.
- The TransitFit filter is a line filter on `sys.stdout` of the parent process: tested for the real block text cut into
  writes of any size, for an unfinished block, a partial line, and the restore of stdout after an error. **It was not
  tested against a real multi-process fit**; the first real run after merging should show the per-filter blocks
  condensed and `transitfit_priors.txt` in the run folder.
- Acceptance 4 (the real log): not yet read; the next real run's log is to be compared with run C's (about 110 lines
  before "Starting transitfit").
- Looked at in a terminal-free run of `priors('hatp26b')`: the table is 72 columns wide, t0 shows in full and the a/R\*
  line follows.
**Independent or regression:** formatting checks against the old wording and against TransitFit's own printed number.

## What would make this wrong
A summary that hides the one line someone needed (hence criterion 1); a filter that holds back text from a run that
looks frozen (it writes through on every write); parity weakened by the normaliser (hence the guards and the
self-test).

## Addendum (2026-12-07, after use): per-file lines, three warnings
Three things were reported from a real run on another machine, and one found in run C's log.
- **One line per sector.** `Quality mask ...` and `Cut N epochs ...` were printed once per TESS sector (eleven of
  each). They are now rewritten in place beside the firefly spinner while the sectors are read and cut
  (`console.progress`, terminal only) and leave **one** summary each: the totals, and which sector lost which epochs
  (`Cut 24 epochs from 3 files: kept 21, discarded 3 ... (sector 1: epochs 4; sector 2: epochs 3, 7).`). Off a terminal
  the progress shows nothing and the two summary lines are the whole output, so logs shrink too. The parity
  normaliser turns the legacy per-file lines into the same totals and epoch list.
- **pandas FutureWarning** ("concatenation with empty or all-NA entries", `archive.py` lines 233 and 248): fixed in the
  code, not hidden. The concat only gave each table the common columns, so it is now a reindex
  (`with_columns_of`); `load()` runs with FutureWarning turned into an error.
- **dynesty's "slice option" warning** was still printed twice for every pool of TransitFit batch workers in run C.
  The workers are new processes and do not inherit warning filters, only the environment, so the same filter is also
  put in `PYTHONWARNINGS` for the length of the run (any value the user had is kept and restored). Checked on a real
  multi-batch fit with `n_procs=2`: 8 warnings became 0. **Not checked: a run started with `python -I`**, which also
  makes spawned workers ignore `PYTHONWARNINGS`; the 4 left in that case are the workers'.
- Suppression and the animation are **not** applied by `import firefly`. They apply inside `firefly()`, `priors()` and
  `mast()` (the filters), and only on a terminal (the animation). The one warning an import can give, from `batman`
  importing `distutils`, is a DeprecationWarning that Python hides unless it is asked to show them.
- A copy of Firefly installed into site-packages (not editable) does not change when the repository does: fixes need a
  reinstall.

## Addendum (2026-12-07): LDTk is the spinner
LDTk (limb darkening) printed boilerplate, "Need to download 240 files, approximately 163.44 MB", two progress bars and,
silently, built its profiles for seconds after "Downloading complete.". On a terminal all of that is now one firefly
spinner line (`LdtkSpinner`, driven by `TransitFitOutput` from the lines TransitFit prints):
`Limb darkening (LDTk): setting up the filters`, then `downloading 240 files (163 MB)` if it has to, then
`building the profiles`, which goes on until the next line that is not LDTk's. If it downloaded, one line stays:
`Limb darkening (LDTk): downloaded 240 files (163 MB).` A cached run leaves nothing. ldtk's own two tqdm bars are
silenced for the fit (`quiet_ldtk_bars`) on a terminal or not. Off a terminal there is no spinner, and the one line that
says how much will be downloaded is kept, since a log has no other way to say it.
- Checked on a real coupled-limb-darkening fit with LDTk's cache, in a pseudo-terminal: the spinner shows both texts, no
  LDTk text or bar is left, no traceback. Four tests were broken in turn (summary, size line, bars, stop at close) and
  each failed a test.
- **Not checked: a real download** (160 MB from the LDTk server), so the `downloading` text and the summary line were
  tested with LDTk's real message text but not with the real download. The first uncached run should show them.
- `_clean_ldtk_cache` still prints a line when it deletes a corrupt cache file: that is a repair notice, not a wait.

## Addendum (2026-12-07): every tqdm bar
"LDTk" in the request above was tqdm: the user meant every progress bar. They are now the firefly spinner:
- **dynesty's sampling bar** (the one that wrote a line per update, 255 of them in run C's log) is a `FireflyBar`
  (`transitfit_output` swaps dynesty's `tqdm` for it): `✦ Sampling 38% · 2,901 it · 0:05 elapsed · 0:09 left · dlogz
  4.51e+03 → 0.41`, rewritten in place and short enough for 80 columns, with dlogz, the number that says how near the
  end is. It leaves one line when it closes (`Sampling done: 4,001 iterations in 0:08, logz 1413.044.`), also in a log.
  dynesty's own total is wild early on (132 million), so no percent or time left is shown below 500 iterations.
- **The batch workers' bars**: `TQDM_DISABLE=1` for the length of the fit, which a new (spawned) worker reads when it
  imports tqdm. A forked worker has the patched module too, so a `FireflyBar` draws only in the process that owns the
  terminal. The line "TransitFit is spawning n_procs = N processes. Dynesty output might look scrambled!" becomes
  "Sampling the batches in N processes (the progress of each is not shown)." **The workers' own printed lines (not
  bars) still go straight to the terminal**, as before; capturing them was not attempted.
- **LDTk's two bars**: silenced (above). **The quick-plot bar** and the **archive product count** are `progress`
  spinner lines (`Plotting the split curves: 12 of 85`, `Counting the TESS light curves on MAST: 40 of 5000 planets`).
- Checked in a pseudo-terminal on real fits: single process (bar rewritten in place, 0 `it/s`) and a four-batch fit in
  two worker processes (0 bars from workers). Five breaks of the new code each failed a test. **Not checked: a long
  fit on a wide terminal, and the product-count loop on MAST** (about 15 minutes).

## Correction (2026-12-07, found by counting a captured run)
The decision above says each per-filter "Priors:" block becomes one line. **That holds only in the process that owns the
terminal.** In a fit whose batches run in worker processes (`nprocs > 1` and more than one batch), the workers print
their own "Priors:" blocks and "Total N fitting parameters" lines straight to the terminal, because `TransitFitOutput`
exists only in the parent. In a two-process, four-batch capture, 2 blocks were condensed (the parent's) and 2 were printed
in full (the workers'). Condensing the workers' blocks would need their stdout captured or the filter installed in each
worker, which was not attempted. The same is true of the workers' "Running dynesty on N cores" lines. So for batched fits the
volume of worker text is larger than the earlier acceptance test (4) assumed; it was measured on single-process runs.
