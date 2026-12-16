# Test C of ADR 0031: run-to-run scatter (written 2026-12-15, before any run)

**What is measured.** Four independent runs each of WASP-39 b, 55 Cnc e, GJ 436 b and KOI-94 d with
`firefly('<planet>', nlive=800, nprocs=8)`, nothing else set, so the same call as the 0.22.1 baseline of ADR 0023.
16 jobs in rounds (round 1 = the four planets, then round 2, ...), one at a time, so that a stop part way still
leaves equal numbers of runs. The sampler is unseeded; the runs differ only by that.

**Fixed inputs.** Code: main 0.28.3, commit `6c8cebe20a36606c5f1749de6f54fc71550ac3a4`, the frozen snapshot
`~/DEV/firefly-snap-c-0283` (asserted in each driver). TransitFit: https://github.com/sourestdeeds/TransitFit-firefly.git 2f38e2f49406acee4e5e5bf349b1a57805f8a965 (the driver asserts the folding fix).
Archive tables: the copy of `exoclock_1213/WASP-39_b_1/firefly/data` (NASA, OEC, ORG, ExoClock as downloaded on
2026-12-13), copied into every job so all see the same tables; the copy makes them younger than the 7-day
refresh limit for the whole queue. MAST is live: a new sector appearing mid-queue would show as a change of the
`MAST:` line and the `data_paths.csv` row count; check both before reading the scatter.

**Read for each run.** No traceback; the fitting-mode, ephemeris and warning lines; then from
`Complete_results.csv` P, t0, a/R*, i, Rp/R*, and b computed from a/R* and i.

**Measurement (no pass or fail, as the ADR says).** For each planet and parameter: the sample standard deviation over
the four runs, and its ratio to the mean reported error. Roadmap item 0.4's criterion is a ratio of at most 0.5; a
ratio above it is reported with the factor by which the reported errors are too small. Four runs make a ratio
uncertain by about 40%; say so beside every number. Also report whether any run was flagged `NO TRANSIT` or
grazing (b above 1 or 1 + k) whatever its sigma (ADR 0031, "Score with b").

**Stop rule.** Three tracebacks in a row stops the queue (queue.sh). No package edits and no other fits while it runs.
Expected cost from the baselines: (0.8 + 0.5 + 0.8 + 1.4) h x 4, about 14 h.
