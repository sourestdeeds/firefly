"""
The wording of the console (ADR 0070): no message holds the number of a design record, which means nothing in the middle of a run, and a message whose words changed keeps its colour.
"""
import ast
import re
from pathlib import Path

import pytest

from firefly.console.styling import ROLES, LineStyler

PACKAGE = Path(__file__).resolve().parents[1] / 'firefly'


def spoken(path):
    """The pieces of text in the file that are not docstrings: what it can print, raise or hand on to be printed."""
    tree, docs = ast.parse(path.read_text(encoding='utf-8')), set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.ClassDef, ast.Module)):
            for first in node.body:             # any bare string in a body is a comment to the reader
                if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant):
                    docs.add(id(first.value))
    return [(node.lineno, node.value) for node in ast.walk(tree) if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docs]


def test_no_message_has_the_number_of_a_design_record():
    said = [(path.name, line, text) for path in PACKAGE.rglob('*.py') for line, text in spoken(path)]
    assert len(said) > 1000 and [s for s in said if re.search(r'\bADRs?\b', s[2])] == []


@pytest.mark.parametrize('role, line', [
    ('warn_text', 'Unable to read the posterior (OSError: x), so the values below are the single best sample.'),
    ('warn_text', 'Unable to search for the transit (OSError: x), so the ephemeris is unchanged.'),
    ('warn_text', 'No data ephemeris: 0 distinct epochs could be timed, at least 3 are needed (0 of 3 lightcurves could be timed). The archive values are used.'),
    ('warn_text', 'Widened the prior on the period to 1.0e-05 d, and on t0 to 1.0e-03 d, so that the values measured from the data are not excluded.'),
    ('warn_text', 'The period measured from the data is no more precise than that of the archive, so the archive is used.'),
    ('note', 'Window: 4.8 h (0.15 of the orbit) is kept on either side of each transit, rather than 13.0 h, so that the secondary eclipse and phase curve are not included.'),
    ('note', 'Levels: each lightcurve is kept within 5% of 1, with detrending limits, as a fraction of the flux per day, of TESS +-0.2.'),
    ('note', 'The predicted time of the transit is uncertain by 89 min. The transit was found 80 min later than predicted (S/N 9, and 1.0 at the predicted time), so t0 has been moved.'),
    ('note', 'Ephemeris priors: P fixed at the archive value, as no error is given; t0 moved by 3 epochs, from 1.0 to 2.0, to the transit closest to the data.'),
    ('note', 'Ephemeris from NASA, as the error of ExoClock has grown to 148 min today, compared with 5 min for NASA (after increasing the errors).'),
    ('note', 'NASA predicts the transit 1.6 min from ExoClock at the time of the data (0.8 sigma, after increasing the errors). ExoClock is used.'),
    ('note', 'Priors on P and t0 centred on the ephemeris from the data, with widths of 2.3e-07 d and 1.9e-04 d (5 times its errors, or a minimum value).'),
    ('bold', 'Priors generated from the NASA Archive for WASP-4 b (TIC 402026209).'),
    ('dim', 'Sampling the batches using 8 processes. Their output is saved in firefly_runs/WASP-4 b/worker_logs.')])
def test_a_message_keeps_its_colour(role, line):
    assert LineStyler().style(line) == ROLES[role]
