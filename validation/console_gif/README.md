# The README's console gif

How `docs/images/console_wasp43b.gif` was made, so that it can be made again when the console output changes.

1. **Record.** `record.py raw.jsonl` runs `run.py` in a pseudo-terminal of 100 columns by 30 rows (`TERM=xterm-256color`, BLAS threads 1) and saves every chunk of output with its time. Run it from a folder that holds `firefly/data` with fresh archive caches (so that no archive is downloaded) and use the default single process: with `nprocs` above 1 the worker processes write TransitFit's priors blocks straight to the terminal. `run.py` must name a clone of Firefly (`SNAP`) and the version it asserts.
2. **Render.** `render.py raw.jsonl out.gif` (pyte and Pillow, in a throwaway venv: `python3 -m venv v; v/bin/pip install pyte pillow`; not project dependencies) feeds the recording to a terminal emulator, draws each screen with Menlo (macOS), draws the two typed lines (a recording starts after the call), squeezes any wait of over 1.5 seconds in which only a few cells change (a download, the sampler) to a couple of seconds, and holds the last screen. The home folder of the run, `HOME` in `render.py`, is replaced by `~/transits` in the output.
3. **Check.** Look at a few frames (`PIL.Image.seek`) before using it.

The 2026-12-18 gif: `firefly('wasp43b', curve_sample=0.1, seed=43, nlive=500)`, firefly 0.32.0, 46 minutes recorded, 31 seconds, 3.5 MB.
