"""
Old and new Firefly must behave identically. No network and no TransitFit fits.

    python -I -m pytest <repo>/tests/parity

Run folders are left in ~/DEV/firefly-runs/parity/<case>/{a,b} (a = legacy,
b = current) so the output can be inspected.
"""
import ast
import hashlib
import re
from pathlib import Path

import pytest

import sys
sys.path.insert(0, str(Path(__file__).parent))
from console_forms import canonical  # noqa: E402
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
    'tess_ttv_twice_pandas2': 'SPEARNET duration estimate (ADR 0003)',
    'priors_gaps_pandas2': 'SPEARNET duration estimate (ADR 0003)',
}


_WHERE = re.compile(r'(Data location: \S*/firefly/)(?:ttv/)?(?:folded|all|individual)/')


def _as_fixed(old):
    """
    Two fixes that touch every TESS fit. The user's `plot` setting is no longer
    replaced by None on its way to TransitFit. The success message names the
    folder the zip is really in: the old one printed a path without the
    fitting-mode subfolder, which does not exist. The folder is removed from the
    current output so that is the only difference ignored.
    """
    return {k: v.replace('"plot": null', '"plot": true') if k.endswith('kwargs.json') else v
            for k, v in old.items()}


_MODES = re.compile(r'\nJWST observations used in the fit[^\n]*\n(?:  [^\n]*\n)*'
                    r'(?:Warning: several JWST observations[^\n]*\n)?')


# The density plot changed on purpose (ADR 0013): the figures, and the binned scatter with the two
# sensitivities made from it (the bins are 10 minutes, not the cadence)
_BINNED = ('Binned Sigma', 'Binned Sensitivity', 'Binned Observation Sensitivity')


def _without_density_figures(files):
    return {k: v for k, v in files.items() if not ('density' in k and k.endswith('.png'))}


def _without_new_columns(text):
    """Drop the asymmetric-error columns (ADR 0008) from a csv that has them."""
    lines = text.split('\n')
    header = lines[0].split(',')
    drop = {i for i, name in enumerate(header) if name.endswith(('_lower', '_upper'))}
    drop |= {i for i, name in enumerate(header) if name in _BINNED}
    if not drop or not ('a_rs_lower' in header or 'Binned Sigma' in header):
        return text
    return '\n'.join(','.join(c for i, c in enumerate(line.split(',')) if i not in drop)
                     for line in lines)


def _without_mode_folder(files):
    """
    Remove what the old code did not write, so the rest is still compared: the
    fitting-mode folder in the success message's zip path, the list of JWST
    observations (with its warning), the `seed=` line of variables.txt (ADR 0007),
    the asymmetric-error columns of the summary tables (ADR 0008) and 'external'
    in the list of known missions (ADR 0009).
    """
    # a run that could not fold says so, and then passes 'all' to TransitFit (ADR 0010)
    overridden = any(isinstance(v, str) and 'No filter has 3 curves' in v
                     for v in files.values())

    def clean(name, text):
        text = _MODES.sub('', _WHERE.sub(r'\1', text))
        if overridden:
            text = re.sub(r'No filter has 3 curves.*?\(fitting_mode=\'all\'\)\.\n', '',
                          text, flags=re.S)
            if name.endswith('kwargs.json'):
                text = text.replace('"fitting_mode": "all"', '"fitting_mode": "folded"')
        # the fake TransitFit writes no per-filter results to compare (ADR 0010)
        text = re.sub(r"Could not compare the filters' own fits.*?to read\.\n", '', text, flags=re.S)
        if name.endswith('result.txt'):       # the list of known missions (ADR 0009)
            text = text.replace("and/or 'jwst' and/or 'external'.", "and/or 'jwst'.")
        if name.endswith('variables.txt'):
            text = '\n'.join(l for l in text.split('\n')
                             if l not in ('seed=None', 'data_ephemeris=False', 'fit_eccentricity=None',
                                          'ephemeris_source=auto'))
        if name.endswith('.csv'):
            text = _without_new_columns(text)
        return text
    # a multi-mission run records the mode it used (ADR 0010); the old code did not
    return {k: clean(k, v) if isinstance(v, str) else v for k, v in files.items()
            if not k.endswith('fitting_mode.json')}


def _without_binned(files):
    """The same columns removed from the old output."""
    return {k: _without_new_columns(v) if isinstance(v, str) and k.endswith('.csv') else v
            for k, v in files.items()}


def _in_facts(files):
    """Reword stdout to the facts it carries (ADR 0018); see console_forms.py."""
    return {k: canonical(v) if k == 'stdout' else v for k, v in files.items()}


@pytest.mark.parametrize('case', CASES)
def test_parity(case):
    found = differences(_in_facts(_without_density_figures(_without_binned(_as_fixed(run_case(LEGACY, case, 'a'))))),
                        _in_facts(_without_density_figures(_without_mode_folder(run_case(CURRENT, case, 'b')))))
    if case in FIXED:
        assert found, f'listed as differing ({FIXED[case]}) but identical'
    else:
        assert not found, f'{len(found)} difference(s):\n' + '\n'.join(found[:12])


def test_tess_success_message_names_the_real_zip_folder():
    """The old message left the fitting-mode folder out; the new one must not."""
    out = run_case(CURRENT, 'tess', 'c')['stdout']
    line = next(l for l in out.splitlines() if l.startswith('Data location:'))
    assert '/firefly/folded/' in line


def test_the_new_output_that_parity_ignores_is_really_there():
    """So that ignoring it cannot hide its removal."""
    out = run_case(CURRENT, 'tess', 'd')
    variables = next(v for k, v in out.items() if k.endswith('variables.txt'))
    assert 'seed=None' in variables.split('\n')
    assert 'data_ephemeris=False' in variables.split('\n')          # ADR 0015
    assert 'fit_eccentricity=None' in variables.split('\n')         # ADR 0020
    assert 'ephemeris_source=auto' in variables.split('\n')       # ADR 0025
    summary = next(v for k, v in out.items() if k.endswith('data/spear.csv'))
    assert 'a_rs_lower' in summary.split('\n')[0].split(',')
    # the density figures that parity ignores are still written (ADR 0013)
    assert any('density' in k and k.endswith('.png') for k in out)
    assert 'Binned Sigma' in summary.split('\n')[0].split(',')


def test_the_unknown_mission_message_now_lists_external():
    out = run_case(CURRENT, 'bad_mission', 'e')
    result = next(v for k, v in out.items() if k.endswith('result.txt'))
    assert "and/or 'external'" in result


def test_a_jwst_run_without_enough_curves_per_filter_really_uses_all():
    """So that the parity normaliser cannot hide the override disappearing."""
    out = run_case(CURRENT, 'jwst', 'f')
    kwargs = next(v for k, v in out.items() if k.endswith('call0/kwargs.json'))
    assert '"fitting_mode": "all"' in kwargs
    assert "No filter has 3 curves" in out['stdout']


def test_a_folded_joint_run_checks_its_filters():
    """So that the parity normaliser cannot hide the check disappearing."""
    out = run_case(CURRENT, 'joint', 'g')
    assert "Could not compare the filters' own fits" in ' '.join(out['stdout'].split())


def test_a_multi_mission_run_records_its_fitting_mode():
    """So that the parity normaliser cannot hide the file disappearing."""
    out = run_case(CURRENT, 'jwst', 'h')
    record = next(v for k, v in out.items() if k.endswith('fitting_mode.json'))
    assert '"used": "all"' in record and '"requested": "folded"' in record
