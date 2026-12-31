"""ADR 0050, criterion 5: the injection tool itself. The fits are not run here; their results are in the ADR."""
import importlib.util
import json
import math
import zipfile
from pathlib import Path

import numpy as np
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'validation' / 'injection' / 'inject.py'


@pytest.fixture(scope='module')
def tool():
    spec = importlib.util.spec_from_file_location('inject', SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_an_injection_is_fixed_by_its_number_and_always_transits(tool):
    shapes = [tool.shape(n, 0.1, 8.) for n in range(400)]
    assert shapes[7] == tool.shape(7, 0.1, 8.) and shapes[7] != shapes[8]
    k, a, b = (np.array([s[x] for s in shapes]) for x in ('k', 'a', 'b'))
    assert 0.07 <= k.min() < 0.075 and 0.125 < k.max() <= 0.13 and 0 <= b.min() and b.max() <= 0.9
    assert abs(a.mean() / 8 - 1) < 0.01 and abs(a.std() / 8 - 0.045) < 0.006
    assert all(s['a'] * math.cos(math.radians(s['inc'])) == pytest.approx(s['b']) for s in shapes)


def test_the_transit_has_its_depth_and_place_and_none_behind_the_star(tool):
    truth, P, t0 = {'k': 0.1, 'a': 8., 'b': 0.3, 'inc': math.degrees(math.acos(0.3 / 8))}, 3., 100.
    t = np.linspace(99, 109, 200001)
    f = tool.transit(t, t0, P, truth, [0., 0.])
    assert f[np.argmin(abs(t - t0))] == pytest.approx(1 - 0.1 ** 2, abs=1e-9)
    assert f[np.argmin(abs(t - t0 - 1.5))] == 1 and f[np.argmin(abs(t - t0 - 3))] == pytest.approx(0.99, abs=1e-9)
    t14 = P / math.pi * math.asin(math.sqrt(1.1 ** 2 - 0.3 ** 2) / 8 / math.sin(math.radians(truth['inc'])))
    inside = t[(f < 1) & (abs(t - t0) < 1)]
    assert inside.max() - inside.min() == pytest.approx(t14, abs=2e-4)


def test_the_window_holds_neither_the_real_transit_nor_the_eclipse(tool):
    from firefly.curves import capped_window
    import inspect
    window, longest = inspect.signature(capped_window).parameters['phase'].default, 0.044                # of a period: ADR 0037's cap, and half the transit of 55 Cnc e, the longest for its orbit of the eight
    assert window == 0.15 and tool.SHIFT - window > longest and tool.SHIFT + window + longest < 0.5


def row(tool, tmp_path, number, k, b, grade, truth_k=0.1, err=0.001):
    folder = tmp_path / f'{number:04d}'
    (folder / 'firefly_runs' / 'folded').mkdir(parents=True)
    truth = dict(k=truth_k, a=8., b=0.3, inc=math.degrees(math.acos(0.3 / 8)), star='X b', minutes=1., number=number)
    (folder / 'truth.json').write_text(json.dumps(truth))
    inc = math.degrees(math.acos(b / 8))
    text = f'Parameter,Telescope,Filter,Epoch,Best,Error\nrp/r*,-,0,-,{k},{err}\na/r*,-,-,-,8.0,0.1\ninc,-,-,-,{inc},0.5\n'
    with zipfile.ZipFile(folder / 'firefly_runs' / 'folded' / 'x.zip', 'w') as z:
        z.writestr('X b/output_parameters/Complete_results.csv', text)
        z.writestr('X b/verdict.json', json.dumps({'grade': grade, 'reasons': [], 'facts': {}}))
    return tool.recovered(str(folder))


def test_the_summary_counts_what_it_says(tool, tmp_path):
    rows = [row(tool, tmp_path, 1, 0.1005, 0.3, 'no problem found'), row(tool, tmp_path, 2, 0.0985, 0.3, 'caution'), row(tool, tmp_path, 3, 0.11, 0.3, 'caution'), row(tool, tmp_path, 4, 0.05, 2., 'do not use')]
    assert rows[0]['true_k'] == 0.1 and rows[0]['b'] == pytest.approx(0.3)
    text = '\n'.join(tool.summary(rows))
    assert '4 injections, 4 fits' in text and 'Rp/R*  n=  3  |z|<1 33%  <2 67%  <3 67%' in text
    assert 'no transit found     1: no valid solution 1' in text and 'over 3 errors off    1: no valid solution 0, questionable solution 1' in text and 'within 3 errors      2: no valid solution 0, questionable solution 1, no inconsistency found 1' in text       # written with the words of 0.38 to 0.49: read as the new ones


def test_a_run_that_left_nothing_is_counted_and_an_unfinished_one_is_not(tool, tmp_path):
    folder = tmp_path / '0009'
    folder.mkdir()
    assert tool.recovered(str(folder)) is None
    (folder / 'truth.json').write_text(json.dumps(dict(k=.1, a=8., b=.3, inc=87., star='X b', minutes=1.)))
    assert tool.recovered(str(folder))['grade'] == 'no result'
    assert tool.summary([tool.recovered(str(folder))]) == ['1 injections, 0 fits; grades: no result 1']
