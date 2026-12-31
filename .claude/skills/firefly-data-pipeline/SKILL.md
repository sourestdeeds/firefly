---
name: firefly-data-pipeline
description: Use when adding, changing or auditing a source of light curves in Firefly - a new telescope or product, a Mission, FilterSet or CurveSet, cutting and normalising curves, what is written to the run folder or a cache, a fixture, what happens when one file is bad, or proving with dry_run and post_process_compare that a change left the other inputs alone. Not for a single astropy, MAST or FITS question (firefly-astropy) or for judging a finished fit (firefly-verify-fit).
---

# A data source in Firefly, from the archive to TransitFit

The order of a run is `MultiRetrieval.run`: priors, `prepare_curves` (each mission's `fetch`, then `presplit`), fitting mode, data file, `adapt_priors`,
`check_transit`, fit. A mission only finds, reads and describes curves; everything after that is shared (ADR 0029).

## The contracts

**`Mission`** (`firefly/missions/base.py`). `fetch(filters)` is a generator of `(filter index, absolute csv path)`; it registers its filter first and yields each curve as it arrives.
`presplit(filters)` is the same for curves that must not be cut (an HST visit). Registering in `MISSIONS` fixes the fetch order. What the run's defaults read are class attributes: `timed`,
`exposure`, `alone_as_before`, `ldtk_multiplier`. `curve_info(csv)` gives a curve its own detrending model or epoch; `settings()` goes into the zip.

**Two column layouts, one character apart.** `fetch` writes `Time, Flux, Flux err`. The splitter turns that into `Flux_err`, and `presplit` must write `Flux_err` itself, or `normalise` raises `KeyError`.

**`FilterSet.add(key, low, high, label, owner)`**. A new `key` is a new Rp/R\* and new limb darkening. Limits are boxcar nm, or a transmission file and `''`. Only the first registration of a key is kept, so everything
that changes the band belongs in the key: the JWST key holds the detector when only one could be used, since NRS2 alone is 3829 to 5172 nm and not 2900 to 5200.

**`CurveSet`**. `split` writes `split_curve_<n>.csv` **beside the source**, so each file needs a folder of its own or the second overwrites the first. `compact_filters` renumbers filters that lost all their curves; never keep an index from before it.

```python
import os, shutil, tempfile
import pandas as pd
from firefly.curves import CurveSet
from firefly.missions.base import FilterSet, Mission

class Demo(Mission):
    name = 'demo'
    def fetch(self, filters):
        idx = filters.add('demo', 600, 1000, 'Demo', self)
        folder = f'{self.exo_folder}/mastDownload/s0002'                    # one folder for each file to cut
        os.makedirs(folder, exist_ok=True)
        yield idx, shutil.copy(FIX / 'wasp18b_tess' / 's0002_first5d_every4th.csv', f'{folder}/s0002.csv')

filters = FilterSet()
curves = CurveSet(2460009.5311835967, 0.9414523676521477, 132., cutoff=0.25, window=12, window_phase=0.15)
for idx, csv in Demo('WASP-18 b', tempfile.mkdtemp()).fetch(filters):
    curves.split(csv, idx, normalised=True, label='sector 2')
assert len(curves) == 5 and round(curves.window, 3) == 3.081                # +-3.4 h, not +-13.2 h
assert list(pd.read_csv(curves.paths[0]).columns) == ['Time', 'Flux', 'Flux_err']
```

## Cutting and normalising

- The window is 12 durations in all, capped at 0.15 of the period either side and never under 1.5 durations (ADR 0037): the eclipse and phase curve must stay out.
- `cutoff=0.25` asks for data near the predicted centre and **not for a baseline on both sides** (known gap, ADR 0033).
- Every curve is divided by its own median, except TESS alone without `level_bound`, which stays in e-/s with limits of +-1000. Limits follow the convention: +-1 on normalised flux cost
  KELT-11 b and WASP-127 b their transit where +-1000 e-/s as a fraction of the star's flux did not (ADR 0047, 0055).
- When the time is uncertain by over a quarter of the duration, TESS alone looks for the transit **before** the cut (ADR 0060). A source that yields one file at a time does not get this.

## Exposure

One filter has one exposure: `note_exposure` refuses two, and Kepler long and short cadence are never mixed. Take it from the header (`INT_TIME * NUM_FRM`: 27.1 min, about 0.92 of the cadence), never from the median time step, which is seconds once a
curve is folded. Anything over 2 minutes is integrated with a factor that depends on the transit (`supersample.py`, ADR 0028).

## Where files go

- The run folder `firefly_runs/<planet>/` is zipped whole and then deleted. Small csv files belong there. **Raw data, reductions and big products do not**: they go to `firefly_runs/data/<kind>/<planet>/<tool>-<version>/` through `Reduction`
  (`missions/reduction.py`), which keys the cache by the software's version and skips what is done.
- For products of 100 MB and more: hold in memory, extract the light curve and its errors, discard the rest (the owner, roadmap 0c).
- An archive table replaces a cached one only if `check_table` finds 50 rows and the columns: a short error page parses as a csv.

## When something is wrong

- **One bad observation:** say which and why in one line, skip it, go on (`JwstMission.fetch`). No observation at all: a sentence, and the run raises only if no mission has a curve.
- **Never guess** a time system, a band or an exposure: raise `ValueError` with what was found and what was expected; `fetch` turns it into the skip.
- **After the sampler nothing may lose the fit.** Checks and plots are in `try` and print `Could not ...` or `Unable to ...`; `None` or NaN from a check must not become a verdict.
- Downloads: bounded attempts and the real error. A bare retry loop once ran forever.

## Auditing a source before trusting it

`validation/jwst/audit.py` is the pattern: it uses the package's own search and reader on **every** public observation of every host, and writes one row for each with a `state` (`read`, `no bandpass`, `not read: <error>`), what it `holds`
(`transit`, `part of a transit`, `no transit in it`, `about half an orbit from a transit`), the S/N and depth over the expected (ADR 0054), points, hours and scatter. It found what two fitted planets never showed: the NRS1 flux of all 114 G395H and all 24
G395M products is unusable (2026-12-22, `~/DEV/firefly-runs/jwst_audit2_1222`). Copy it for a new source: save after each host, split by `<part> <parts>`, keep the failures as rows. An observation that is read is not one that holds a transit.

## Showing that nothing else moved

```bash
S=<worktree>/validation/scoreboard
D=$HOME/DEV/firefly-runs/dry; A="--data $D/data_exoclock --cache $D/cache"          # the same tables and curves for both
python -I $S/dry_run.py --code ~/DEV/firefly-snap-<release> --out old $=A --planets 'WASP-43 b,WASP-4 b,TrES-2 b'
python -I $S/dry_run.py --code <worktree> --out new $=A --planets 'WASP-43 b,WASP-4 b,TrES-2 b'
python -I $S/dry_run.py --compare old new
```

(`$=A` is zsh.) No fit is made; a planet takes about 30 s. **Give the two folders names of one length**: with `base` and `new` a console line wraps elsewhere and the planet is reported as changed. Repeat with `--kwargs '{"fit_ttv": true}'`, `'{"edit_priors": true}'` and a joint fit (`'{"mission": ["tess", "jwst"], "jwst_instruments": ["NIRISS"]}'` on WASP-39 b). `curve_sample` without a `seed` differs between two runs of the same code (ADR 0029).
The dry run stops at TransitFit: `post_process_compare.py --code --zip --planet --out` replays the end of a finished run. Break a line on purpose and see both report it.

## Tests, fixtures, test fits

- A fixture is small (3 to 170 kB so far), cut from a **real** file with its header kept, one for each layout met. Its row in `tests/fixtures/README.md` says source, licence, what was done and the paper, under "Independent data" or "Earlier Firefly output": a test on
  the second kind is a regression check and proves no value.
- Test the times against something Firefly did not make, then mutate: offset, mask, filter key.
- A new mission needs its row in `docs/reference/missions.md`, a new message or output file its line there (`tests/test_docs.py`).
- A fit that shows a mechanism works needs about 32 curves: `curve_sample=32/N, seed=1`, the same in every arm (`firefly-release`). Not for shallow planets, nor for the last check against published values.
