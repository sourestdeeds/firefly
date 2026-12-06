"""
Old and new Firefly must behave identically. No network and no TransitFit fits.

    python -I -m pytest <repo>/tests/parity

Run folders are left in ~/DEV/firefly-runs/parity/<case>/{a,b} (a = legacy,
b = current) so the output can be inspected.
"""
import ast
import hashlib
from pathlib import Path

import pytest

import sys
sys.path.insert(0, str(Path(__file__).parent))
from harness import CURRENT, LEGACY, differences, run_case  # noqa: E402

DRIVER = ast.parse((Path(__file__).parent / 'driver.py').read_text())
CASES = next(
    [k.value for k in node.value.keys] for node in DRIVER.body
    if isinstance(node, ast.Assign) and getattr(node.targets[0], 'id', '') == 'CASES')


def test_legacy_archive_is_untouched():
    digest = hashlib.sha256(LEGACY.read_bytes()).hexdigest()
    assert digest == (Path(__file__).parent / 'legacy.sha256').read_text().strip()


# Bugs fixed after the rewrite (docs/adr/0002): these cases are meant to differ.
FIXED = {
    'tess_ttv': 'fit_ttv runs under pandas 3',
    'priors_all': "archive='all' runs under pandas 3",
    'priors_spearnet': "archive='spearnet' runs under pandas 3",
    'priors_unloaded': 'priors(user=False) loads the archives itself',
    'oc_fold': 'oc_fold runs under pandas 3',
    'jwst_ttv': 'an early failure records the real error',
    'tess_no_products': 'an early failure records the real error',
    'joint_no_perr': 'a period without uncertainty can be fixed',
    'tess_no_transits': 'no transits stops before TransitFit',
    'tess_no_density': 'the density plot error is reported as itself',
    'tess_ttv_pandas2': 'a failed short-term O-C no longer loses the TTV summary',
    'tess_ttv_twice_pandas2': 'SPEARNET duration estimate (ADR 0003); failed O-C is NaN',
    'priors_gaps_pandas2': 'SPEARNET duration estimate (ADR 0003)',
}


def _as_fixed(old):
    """
    The one fix that touches every TESS fit: the user's `plot` setting is no
    longer replaced by None on its way to TransitFit.
    """
    return {k: v.replace('"plot": null', '"plot": true') if k.endswith('kwargs.json') else v
            for k, v in old.items()}


@pytest.mark.parametrize('case', CASES)
def test_parity(case):
    found = differences(_as_fixed(run_case(LEGACY, case, 'a')),
                        run_case(CURRENT, case, 'b'))
    if case in FIXED:
        assert found, f'listed as differing ({FIXED[case]}) but identical'
    else:
        assert not found, f'{len(found)} difference(s):\n' + '\n'.join(found[:12])
