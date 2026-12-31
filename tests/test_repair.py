"""ADR 0057: a fit that failed for a known reason is made once more with the remedy, and both are kept."""
import json
import os
from dataclasses import replace

import pytest

from firefly import runner
from firefly.analysis.repair import LEVEL_BOUND, lost_the_transit, remedy
from firefly.analysis.verdict import CAUTION, CLEAR, FAILED
from firefly.config import FitConfig

LOST = dict(b=1.72, radii=[(0.0326, 0.0147)], wrong_level=20, curves=21, snr_before=143.)         # KELT-11 b without a bound (ADR 0047)


def ask(facts=LOST, grade=FAILED, priors_edited=False, **settings):
    given = FitConfig(**dict(dict(level_bound=False), **settings))          # without the bound, which is TESS's default since 0.66
    config = replace(given)
    config.resolve()
    return remedy(dict(grade=grade, reasons=[], facts=facts), config, given, priors_edited)


def test_a_transit_that_was_lost_though_it_is_in_the_data_gets_the_bound():
    changes, why = ask()
    assert changes == {'level_bound': 0.05} and LEVEL_BOUND == 0.05 and 'S/N 143' in why
    assert ask({**LOST, 'wrong_level': 0}) and ask({**LOST, 'b': 0.4})            # either sign is enough


@pytest.mark.parametrize('case', [
    dict(facts={**LOST, 'snr_before': 7.0}), dict(facts={k: v for k, v in LOST.items() if k != 'snr_before'}), dict(facts={**LOST, 'b': 0.4, 'wrong_level': 0}),
    dict(grade=CAUTION), dict(grade=CLEAR), dict(repair=False), dict(edit_priors=True), dict(priors_edited=True), dict(fit_ttv=True), dict(detrending_limits=[[-500, 500]]), dict(normalise=False),
    dict(level_bound=0.1), dict(level_bound=None), dict(mission=['tess', 'jwst']), dict(mission='jwst')])
def test_nothing_else_does(case):
    assert ask(**case) is None


def test_no_verdict_is_no_reason():
    config = FitConfig()
    config.resolve()
    assert remedy(None, config, FitConfig()) is None
    assert not lost_the_transit({}) and lost_the_transit(dict(b=1.2, radii=[(0.1, 0), (0.15, 0)])) and not lost_the_transit(dict(b=1.12, radii=[(0.1, 0), (0.15, 0)]))


class Fit:
    '''Stands in for Retrieval: each fit writes a zip and gives the next verdict of `script`.'''
    script, made = [], []

    def __init__(self, exoplanet, config):
        self.config, self.priors_edited, self.verdict, self.repaired = config, False, None, None
        Fit.made.append(self)

    def run(self):
        what = Fit.script[len(Fit.made) - 1]
        if isinstance(what, BaseException):
            raise what
        os.makedirs('firefly_runs/folded', exist_ok=True)
        name = f'folded/X b {len(Fit.made)}'
        with open(f'firefly_runs/{name}.zip', 'w') as f:
            f.write(str(len(Fit.made)))
        self.verdict = dict(grade=what, reasons=['No transit was fitted.'] if what == FAILED else [], facts=LOST)
        return name


def play(tmp_path, monkeypatch, *script, **settings):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(runner, 'Retrieval', Fit)
    Fit.script, Fit.made = list(script), []
    runner.FireflyRun('X b', FitConfig(**dict(dict(level_bound=False), **settings))).run()
    return sorted(str(p.relative_to(tmp_path / 'firefly_runs')) for p in (tmp_path / 'firefly_runs').rglob('*.zip'))


def test_a_failed_fit_is_made_again_and_both_are_kept(tmp_path, monkeypatch, capsys):
    zips = play(tmp_path, monkeypatch, FAILED, CLEAR, nlive=300)
    out = ' '.join(capsys.readouterr().out.split())
    assert zips == ['folded/X b 1 failed.zip', 'folded/X b 2.zip'] and (tmp_path / 'firefly_runs' / 'folded' / 'X b 1 failed.zip').read_text() == '1'
    first, second = Fit.made
    assert first.config.level_bound is False and first.config.detrending_limits == [[-1000, 1000]] and first.repaired is None
    assert second.config.level_bound == 0.05 and second.config.detrending_limits is None and second.config.nlive == 300          # the limits follow the star: the first fit's are not handed on
    assert second.repaired == dict(failed_fit='folded/X b 1 failed.zip', reasons=['No transit was fitted.'], changed={'level_bound': 0.05}, why=second.repaired['why'])
    assert out.index('It will be repeated with level_bound=0.05') < out.index('X b 2.zip') < out.index('This is a repaired fit') and 'verdict: no inconsistency found' in out
    assert 'X b 1.zip' not in out.replace('X b 1 failed.zip', '')                       # the zip that no longer has that name is not announced


def test_there_is_never_a_third(tmp_path, monkeypatch, capsys):
    assert play(tmp_path, monkeypatch, FAILED, FAILED, CLEAR) == ['folded/X b 1 failed.zip', 'folded/X b 2.zip'] and len(Fit.made) == 2
    out = ' '.join(capsys.readouterr().out.split())
    assert 'The second fit also failed to find a valid solution' in out and 'This is a repaired fit' not in out


def test_a_second_fit_that_crashes_leaves_the_first(tmp_path, monkeypatch, capsys):
    zips = play(tmp_path, monkeypatch, FAILED, RuntimeError('no memory'))
    assert zips[-1] == 'folded/X b 1 failed.zip' and len(zips) == 2 and zips[0].startswith('Exception/X b') and 'RuntimeError: no memory' in capsys.readouterr().out


@pytest.mark.parametrize('grade, settings', [(CLEAR, {}), (CAUTION, {}), (FAILED, dict(repair=False)), (FAILED, dict(level_bound=None))])
def test_any_other_run_is_as_it_was(tmp_path, monkeypatch, capsys, grade, settings):
    assert play(tmp_path, monkeypatch, grade, CLEAR, **settings) == ['folded/X b 1.zip'] and len(Fit.made) == 1
    out = ' '.join(capsys.readouterr().out.split())
    assert 'X b 1.zip' in out and 'again' not in out and 'repaired' not in out


def test_the_second_fit_says_in_its_folder_what_it_is(tmp_path, monkeypatch):
    from firefly.retrieval import Retrieval
    monkeypatch.chdir(tmp_path)
    config = FitConfig(level_bound=0.05)
    config.resolve()
    r = Retrieval('X b', config)
    assert r.repaired is None and r.verdict is None
    r.repaired = dict(failed_fit='a failed.zip', reasons=['x'], changed={'level_bound': 0.05}, why='y')
    monkeypatch.setattr(r, 'load_priors', lambda *a, **k: 1 / 0)               # stop there
    with pytest.raises(ZeroDivisionError):
        r.run()
    assert json.load(open(tmp_path / 'firefly_runs' / 'X b' / 'repair.json')) == r.repaired
