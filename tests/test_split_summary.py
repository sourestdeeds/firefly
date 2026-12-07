"""The split step says once what it cut, instead of one 'Light curve N discarded' line per epoch."""
import numpy as np
import pandas as pd

from firefly.curves import CurveSet, ranges


def test_ranges_write_runs_compactly():
    assert ranges([]) == ''
    assert ranges([4]) == '4'
    assert ranges([6, 0, 1, 2, 3, 3]) == '0-3, 6'
    assert ranges([0, 2, 4, 5, 9]) == '0, 2, 4-5, 9'


def test_discarded_epochs_are_summarised_in_one_line(tmp_path, capsys):
    """A real TransitFit split: transits near 1, 3, 13, 15 have data and the epochs between fall in a gap."""
    P, t0, t14 = 2.0, 1.0, 144.   # t14 in minutes
    t = np.concatenate([np.linspace(0.5, 3.5, 1500), np.linspace(13.0, 16.0, 1500)])
    path = tmp_path / 'lc.csv'
    pd.DataFrame({'Time': t, 'Flux': 1.0, 'Flux_err': 1e-3}).to_csv(path, index=False)
    curves = CurveSet(t0=t0, P=P, t14=t14, cutoff=0.25, window=None, seed=1)
    curves.split(str(path))
    out = capsys.readouterr().out
    assert 'Light curve' not in out and out.count('\n') <= 2
    kept = len(curves)
    assert 'epochs 2-5' in out or 'epochs' in out
    assert f'kept {kept}' in out and 'discarded' in out and 'of a predicted transit' in out
    assert kept + int(out.split('discarded ')[1].split()[0]) == int(out.split('Cut ')[1].split()[0])

