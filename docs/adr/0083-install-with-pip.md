# 0083: Install Firefly with pip, with TransitFit inside it

- Status: Proposed (2026-12-25): the test below was written before the code
- Date: 2026-12-25

## Feature
`pip install firefly-transitfit` gives a working Firefly. At present it must be cloned, as PyPI does not accept a package that depends on an address at GitHub, and Firefly depends on a fork of TransitFit there (ADR 0022). `firefly-tess` on PyPI (0.9.3, June 2025) installs, but is the old code with the old TransitFit.

## Scientific basis
None is needed: nothing about a fit may change, and the test below is that it does not.

## Decisions
| Decision | Why | Rejected |
|---|---|---|
| The name on PyPI is `firefly-transitfit`, and `firefly-tess` stays as it is, as legacy | The owner, 2026-12-25: Firefly is no longer for TESS alone. The import is still `firefly` | A new version of `firefly-tess`, which would change what those who have it get |
| The fork is copied into the package, as `firefly.transitfit` | One package to install and to release; always the version that was tested; no clash with the `transitfit` 3.4.1 of PyPI, which `firefly-tess` installs under the same import name | Publishing the fork by itself: a second package with nearly the same name (`transitfit-firefly`), whose files would overwrite those of `transitfit` in the same environment |
| The copy is made by a script from a commit of the fork, and changes only the lines that import `transitfit` by its full name | So that it can be made again when the fork moves, and a test can say that nobody edited it by hand | Editing the copy, which would hide a change to the fitting |
| Both licences are GPL-3.0; the copy keeps its licence, the names of its authors and the notice of what was changed | The GPL asks for it, and the work is theirs | |
| `exotic-ld` is not a dependency | Only the limb darkening methods `exotik` and `exoctk` use it. Firefly does not offer them and they already fail to import | |
| Uploads are made by a GitHub workflow when a release is published, with PyPI's trusted publishing | No password or token is kept anywhere | Uploading by hand |

**To be settled by the owner before a release:** whether the authors of TransitFit agree. The licence allows it, but they should be asked. If SPEARNET releases a version with the fix of ADR 0022 on PyPI, Firefly should depend on that and drop the copy.

## Acceptance test (written before the code)
1. **The same fit.** `validation/scoreboard/dry_run.py` gives the same as 0.70.1, and a retrieval with a fixed seed gives the same samples, to the last digit, with the installed fork and with the copy.
2. **The same code.** A test fails if a file of the copy differs from the fork's commit in anything but the listed lines.
3. **A clean install.** The wheel installs with pip alone, without git, into empty environments of Python 3.10 to 3.13, `import firefly` works in each, and in one of them a small fit runs to its end.
4. **Beside the old one.** With `transitfit` 3.4.1 of PyPI in the same environment Firefly still uses its own.
5. **The files.** `twine check` passes for the wheel and the source archive; both hold the two licences and every data file that the code reads, and no caches, results or notes.
6. All tests pass, the slow ones included.

## What would make this wrong
- TransitFit's authors would rather that it is not copied.
- A script of a user that imports `transitfit` itself, as the guide on running the stages by hand does, must import `firefly.transitfit` instead. The guide and the example are changed; a note goes into the release.
