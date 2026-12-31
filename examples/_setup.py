"""
Shared start of every example: a work directory outside the repository, single-threaded
BLAS, and a short wait for the first exoplanet.eu download.

Call start() before anything imports numpy or firefly.
"""
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_ROOT = '~/firefly-examples'


def start(name):
    """
    Make and enter the work directory for example `name` (default
    ~/firefly-examples/<name>; FIREFLY_EXAMPLES changes the root) and return it.

    firefly() writes everything to ./firefly_runs/ in the current directory, so a directory inside
    the repository is refused: the output would land in the package source. The BLAS threads
    are set to 1 because forked TransitFit workers hang otherwise (CLAUDE.md, "Multiprocess
    hang"); this only works before numpy is imported. ARCHIVE_FIRST_TIMEOUT stops the first
    run waiting for exoplanet.eu, which streams at about 7 KB/s.
    """
    for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
        os.environ[variable] = '1'
    work = Path(os.environ.get('FIREFLY_EXAMPLES', DEFAULT_ROOT)).expanduser().resolve() / name
    if work == REPO or REPO in work.parents:
        sys.exit(f'{work} is inside the repository; choose another FIREFLY_EXAMPLES.')
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    import firefly.prior.archive
    firefly.prior.archive.ARCHIVE_FIRST_TIMEOUT = 5
    print(f'Working in {work}')
    return work
