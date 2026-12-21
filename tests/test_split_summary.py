"""The split step says once what it cut, instead of one 'Light curve N discarded' line per epoch."""
import numpy as np
import pandas as pd

from firefly.curves import CurveSet
from firefly.utils.text import ranges


def test_ranges_write_runs_compactly():
    assert ranges([]) == ''
    assert ranges([4]) == '4'
    assert ranges([6, 0, 1, 2, 3, 3]) == '0-3, 6'
    assert ranges([0, 2, 4, 5, 9]) == '0, 2, 4-5, 9'


def _data(tmp_path):
    P, t0 = 2.0, 1.0
    t = np.concatenate([np.linspace(0.5, 3.5, 1500), np.linspace(13.0, 16.0, 1500)])
    path = tmp_path / 'lc.csv'
    pd.DataFrame({'Time': t, 'Flux': 1.0, 'Flux_err': 1e-3}).to_csv(path, index=False)
    return str(path), CurveSet(t0=t0, P=P, t14=144., cutoff=0.25, window=None, seed=1)    # t14 in minutes


def test_split_prints_nothing_and_the_summary_names_what_was_cut(tmp_path, capsys):
    """A real TransitFit split: transits near 1, 3, 13, 15 have data and the epochs between fall in a gap."""
    path, curves = _data(tmp_path)
    curves.split(path, label='sector 5')
    assert capsys.readouterr().out == ''            # no 'Light curve N discarded', no line of its own
    line = curves.cut_summary()
    kept = len(curves)
    dropped = int(line.split('discarded ')[1].split()[0])
    assert dropped >= 1 and line.startswith(f'Cut {kept + dropped} epochs: kept {kept}, discarded {dropped}') and '\n' not in line
    assert 'sector 5: epochs ' in line and 'of a predicted transit' in line


def test_many_files_give_one_line(tmp_path):
    path, curves = _data(tmp_path)
    curves.cuts = [('sector 1', 8, [4]), ('sector 2', 6, [3, 7]), ('sector 3', 7, [])]
    line = curves.cut_summary()
    assert line == ('Cut 24 epochs from 3 files: kept 21, discarded 3 with no data within 0.25 x T14 of a predicted '
                    'transit (sector 1: epochs 4; sector 2: epochs 3, 7).')
    curves.cuts = [('sector 1', 8, [])]
    assert curves.cut_summary() == ''


def test_a_split_without_discards_says_nothing(tmp_path):
    path, curves = _data(tmp_path)
    curves.split(path)
    curves.cuts = [(None, 5, [])]
    assert curves.cut_summary() == ''
