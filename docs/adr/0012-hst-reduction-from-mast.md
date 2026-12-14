# 0012: Reduce HST WFC3 visits from MAST with the user's own Iraclis

- Status: Accepted
- Date: 2026-12-07

## Revision 2026-12-13: Iraclis is a dependency and runs in this process
**What changed (the owner: Firefly now runs on their own machine, so the security constraint goes):** `iraclis` is in `pyproject.toml`; `reduce_hst(exoplanet, folder=None, archive='nasa', visits=None)` no longer takes `iraclis_python` or `cache`
(a breaking change of the signature, version 0.24.0); `run_iraclis(workdir, visit)` imports Iraclis, calls `iraclis.process_visit` in the work directory with its output sent to `iraclis_<visit>.log`, and reads the white-light
curve it extracts (`export_light_curve`, the old `_iraclis_export.py`). **Removed:** the separate interpreter and `IRACLIS_PYTHON`, the closed network (a dead proxy), the pickle opcode allowlist (`load_restricted`),
the checksummed prefetch of the calibration files over verified TLS (`prepare_calibration` and its trust-on-first-use record), `contained_environment` and `package_directories`. Iraclis fetches its own calibration files into the user's home on first use (about 530 MB).
**Kept:** the selection of visits (`select_visits`), the download from MAST by FILTER header, the completeness check (`check_download`), the Iraclis parameter file and the assembly of the external-curves json.
**What this gives up, stated plainly:** Iraclis' own downloader, which this ADR found falls back to turning certificate checking off and unpickles calibration files from Dropbox, now runs in the user's session with the user's rights, and Iraclis' result is unpickled. On a machine that runs Firefly for its owner and whose owner accepts that, that is the choice made; it is not suitable for a shared or a server installation.
**Licence, still open:** PyPI gives Iraclis 1.5.4 a Creative Commons Attribution 4.0 licence and its GitHub another (`docs/hst-support-notes.md`); depending on it through pip does not redistribute it, and Firefly's own licence is not changed, but the question to its authors (Tsiaras et al.) was never asked.
**Checked:** the unit tests run `run_iraclis` against a stand-in module (the arguments, the working directory and `MPLBACKEND` restored, the log, the curve written exactly, the failure messages); `pip install --dry-run iraclis` against the installed stack would add `docopt`, `emcee`, `iraclis` 1.5.4 and `pylightcurve` 4.0.4 and change nothing else. **Not checked:** a real reduction of the three WASP-43 b visits in process (20.8 minutes, 530 MB) and the identity of its curves with the earlier isolated ones (identical to the last digit, 225 rows, in the first version); that is the next run.

## Revision 2026-12-13 (ADR 0032): HST is a mission and the reductions are cached
`reduce_hst` no longer writes an external-curves json: it returns the folder of the reduced visits (`<visit>.csv`, `<visit>.json`), and `firefly(mission='hst')` uses the same code and the same cache, `firefly/data/hst/<planet>/iraclis-<version>/` (outside the run folder, which is zipped and may be deleted; keyed by the Iraclis version). The automatic choice of visits keeps at most five orbits (`hst_visits` overrides), so the two WASP-43 b phase-curve visits that this ADR's default selected are now left out. An unrun item above is run in ADR 0032's acceptance test.

## Feature
`reduce_hst('wasp43b', iraclis_python=...)` finds the WFC3/IR G141 transit visits of a
planet on MAST, downloads them, reduces them with an Iraclis the user installed, and
writes an `external_curves` JSON (ADR 0009) with `systematics: 'wfc3'` (ADR 0011) that
`firefly(mission='external', ...)` fits. Before this, the user had to download and reduce
every visit by hand.

## Scientific basis
- Tsiaras et al., [arXiv:1511.07796](https://arxiv.org/abs/1511.07796), "A new approach to
  analysing HST spatial scans: the transmission spectrum of HD 209458 b" (id, title and
  first author checked against the arXiv API 2026-12-07; the method section was read from the raw
  text on 2026-12-07 for the reference register, the rest was not). It describes the reduction that Iraclis
  implements; its light-curve model (a linear and an exponential ramp per orbit) is not Eq. 29. The TransitFit paper's WASP-43 b
  section (Hayes et al., 2103.12139, ADR 0011) used reduced curves from Kreidberg et al.;
  it does not say that Iraclis made them, so **no published check of Iraclis against the
  curves the TransitFit paper used was found.**
- The reduction is not Firefly's method. What Firefly adds, and what has no published
  support, is the glue: visit selection, the contained subprocess and the conversion. Those
  are checked against the hand-run reduction of ADR 0011 (below), not against a paper.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| **Firefly never imports Iraclis and does not depend on it.** The user installs it and passes the interpreter (`iraclis_python`); Firefly runs it as a subprocess | Its licence is unresolved (the `LICENSE` file is CC BY 4.0, the metadata says GPLv3, and the authors were not asked). Running a program the user installed neither depends on it nor redistributes it, so the open question does not block this. It also runs on Python 3.12 while Firefly is tested on 3.11 | A dependency; vendoring; installing it for the user |
| **Firefly fetches the calibration files itself, over verified TLS, and runs Iraclis with the network dead** (`HTTP(S)_PROXY` at a closed port, `NO_PROXY` empty) and `HOME` set to a Firefly cache | Read from `pylightcurve/processes/files.py`: on any failure its `download` retries with `ssl.CERT_NONE`, and at import `open_dict_online` does `pickle.load` straight from a Dropbox URL. Both are removed by having no network. The home is the cache, so the 530 MB does not go in the user's real home. **This works only because `urllib` honours the proxy variables and pylightcurve and Iraclis install no opener of their own (grepped: no `ProxyHandler`, `build_opener`); it is not a sandbox** | Letting Iraclis download; patching it |
| Only the databases extraction needs are fetched: Iraclis `hstwfc3` (42 files) and pylightcurve `ephemerides` (3 files), 531 MB | Tested: with only those two present and the network dead, `iccz30` reduced in 4.3 minutes to exactly the same times, scan directions and white light as the full home. The other three databases (exotethys, photometry, catalogues) print "features cannot be used" and are not needed | The full 640 MB |
| **What guards the calibration files, layer by layer.** FITS files are checked to start with `SIMPLE` (a FITS file cannot run code). Every pickle, the manifests and the three ephemeris tables that Iraclis loads at run time, is read with a `find_class` allowlist: the manifests may use no globals, the tables only `numpy.core.multiarray._reconstruct`, `numpy.ndarray`, `numpy.dtype` and `_codecs.encode` (the four those files use). The allowlist is in `find_class` and not on opcodes because every import, call and construction goes through it, whatever the opcode (the first design, an opcode scan, refused the real tables, which use numpy). The SHA-256 of each file is recorded the first time and checked on every run: it detects a change, it does not show the first copy was right, because there are no upstream hashes (trust on first use) | The files come from Dropbox links in the packages' built-in manifests, with no signature. A dead network does not stop a malicious pickle that is already on disk from running code against the filesystem, so the allowlist is what protects that; it is a screen on these files on this day, not a sandbox | Loading with `pickle.load`; an opcode scan |
| The reduction and the conversion to csv happen in the subprocess; Firefly reads the csv | Firefly never unpickles Iraclis output | Reading `extracted_light_curves.pickle` in Firefly |
| Selection uses MAST metadata only. A visit is kept if it has a second orbit and a transit with half its duration of baseline on each side lies between the start of the second orbit and the end of the visit; it is left out if a secondary eclipse (half a period after a transit, circular orbit assumed) falls in that stretch. WASP-43 b gives five visits: `iccz30`, `iccz31`, `iccz32` (four orbits) and the phase-curve visits `iccza7` and `iccza9` (eight orbits); `icczb8` is left out because its transit falls in the first orbit, which the fit drops | The first orbit is discarded (ADR 0011), so the window must not depend on it. MAST `t_min` and `t_max` are MJD (UTC), up to minutes from BJD_TDB, which is fine for choosing and is never used in a fit: the fitted times are Iraclis' BJD_TDB. Eq. 29 has no term for a phase-curve slope or an eclipse; ADR 0011 validated it on the four-orbit transit visits only, so the long visits are included by the default and labelled as unvalidated in the results below | Naming visits by hand (still possible with `visits=`); fitting MAST times |
| Download chooses files by the FILTER header (raw for G141, flt for the direct image) and drops the `hst_*` products; before reducing, the number of raw files must equal the exposures MAST lists | The first attempt took only `_flt` files and the next took extra products; this gave the 79 files per visit that Iraclis ran on. A resumed run would otherwise reduce an interrupted copy | Choosing by file name alone |
| Iraclis runs in the visit's parent folder with relative names, and `parameters_text` refuses a folder with a space | Iraclis reads each parameter line with `split()`, so a path with a space is cut short; Firefly's run folders have spaces | Quoting |
| The package's built-in `__databases__.pickle` is the source of the links | The copies in a home that has been online were updated (they differ for pylightcurve 4.0's photometry, not for the two databases used here) | Whatever Iraclis last downloaded |
| White light only, 1100 to 1650 nm (Iraclis' default), one curve per visit | The spectral bins need a per-bin fit and the paper's band is narrower; not in scope | Spectral bins |
| The output is an ordinary `external_curves` JSON and csv | Nothing new in the fit path | A new mission |

## Expected behaviour
`reduce_hst` prints the visits it kept and why the others were left out, the files it
fetched, and each visit's progress. It raises, before downloading anything large, if
`iraclis_python` cannot import Iraclis, or if a calibration file fails its check. Running it
again reuses the visits and the home.

## Verification
- `tests/test_hst_reduction.py`, 35 tests with no network and no Iraclis. Selection against the
  real MAST table for programme 13467 (6421 G141 rows, other targets and `hst_` composites
  included; the kept and left-out lists are pinned) and synthetic visits (transit in the
  dropped first orbit; secondary eclipse). The pickle allowlist (a numpy array allowed, a
  `Decimal` and a `__reduce__` that opens a file refused before it runs, protocols 2 and 4).
  The calibration fetch with a fake session (layout, link file exactly equal to the link,
  second run fetches nothing, a changed file, a web page in place of a FITS file, a manifest
  that is not a pickle or can run code, retries, no `verify=False`). The subprocess
  environment (a real `urlopen` is refused by the proxy, not by DNS), the run command, the
  export script on a synthetic pickle, the joined entry accepted by the external reader.
  Each of these was broken deliberately and the tests failed; one gap found that way (an
  unreadable manifest) got a test.
- Real run, 2026-12-07, from the planet name and an empty cache: 45 calibration files
  (529 MB) fetched over verified TLS, three visits downloaded (79 files each, no `hst_`
  files, after a first attempt that copied four `hst_` files and was stopped: 83 files), each
  reduced with Iraclis 1.5.4 in Python 3.12 with the network closed. 20.8 minutes in all.
  The generated `visits.csv` equals the hand-made one of ADR 0011 in all 225 rows and five
  columns, exactly.
- The fit of the generated file (nlive 800, folded, no traceback): a/R* 4.47 (+0.056,
  -0.047), i 80.86 (+0.18, -0.16), Rp/R* 0.15922 (+0.00068, -0.00043), against 4.53, 81.04
  and 0.15914 for the hand-made file: the same data and a different sampler run, agreeing
  within the errors.
- A second planet, HAT-P-26 b (2026-12-07): the automatic selection kept both G141 visits of
  programme 14260 (`icy020`, `icy021`), so the selection rule is not too strict for a transit
  longer than WASP-43 b's. 75 files each (74 spectra of the visit's exposures and 1 direct
  image), 12.9 minutes to download and reduce both, four orbits each, **forward scans only** (the
  reverse-scan offset s is then unconstrained). These feed the all-missions run of ADR 0014.
- Not verified: the five-visit default selection (the two phase-curve visits were selected
  but not reduced or fitted); any planet but WASP-43 b; WFC3 data older or newer than
  programme 13467; a Windows or Linux interpreter; the licence of Iraclis (unresolved, which
  this route does not need); that the Dropbox calibration files are the ones the Iraclis
  authors intend (trust on first use); that the paper's six transits are these.
