"""ADR 0049: the verdict on a finished fit. The two run folders are cut-down real runs (tests/fixtures/README.md); the rules are tried one at a time on numbers."""
import json
import os
import shutil

import pytest

from firefly.analysis.verdict import (ALWAYS_UNCHECKED, AT_LIMIT, BATCHES, BATCHES_FAILED, BETA, CAUTION, CHI2, CLEAR, DEPTH_ERRORS, FAILED,
                                      NARROW, PULL, gather, judge)
from firefly.retrieval import MultiRetrieval

FIXTURES = os.path.join(os.path.dirname(__file__), 'fixtures', 'verdict')
SOUND = dict(a=11.4, inc=87.8, b=0.44, radii=[(0.145, 0.0002)], chi2=0.95, beta=1.05, batches=1.2, batches_parameter='inc', inc_width=0.02, inc_pull=0.1,
             a_width=0.25, a_pull=0.2, at_limit=0., curves=8, wrong_level=0, out_of_line=False)


def test_a_sound_fit_has_no_problem_found_and_is_never_called_right():
    v = judge(SOUND)
    assert v == {'grade': CLEAR, 'reasons': [], 'unchecked': [ALWAYS_UNCHECKED]}
    assert 'trust' not in CLEAR and 'good' not in CLEAR


@pytest.mark.parametrize('change, grade, words', [
    (dict(b=1.2), FAILED, 'does not transit, as b = 1.20 is greater than'), (dict(radii=[(0.1, 0.1 / (DEPTH_ERRORS - .1))]), FAILED, 'times its error, below the 5 required'), (dict(radii=[(0.1, 0.1 / (DEPTH_ERRORS + .1))]), CLEAR, ''),
    (dict(wrong_level=3), FAILED, '3 of 8 lightcurves'), (dict(batches=BATCHES_FAILED * 1.1), FAILED, 'found different solutions. The reduced chi-squared between them is 110'), (dict(a=float('nan'), b=float('nan')), FAILED, 'not finite'), (dict(radii=[]), FAILED, 'not finite'),
    (dict(chi2=CHI2 * 1.1), CAUTION, 'is larger than its errors (chi-squared per point 2.2), so the errors on the results are too small by a factor of around 1.5'), (dict(beta=BETA * 1.1), CAUTION, 'correlated noise. In 10 minute bins the scatter is 2.2 times'), (dict(batches=BATCHES * 1.1), CAUTION, 'The batches disagree by more than their errors. The reduced chi-squared between them is 9 for the inclination'),
    (dict(inc_width=NARROW['inc'] * 1.1), CAUTION, 'The inclination is poorly constrained'), (dict(a_width=NARROW['a'] * 1.1), CAUTION, 'a/R* is poorly constrained'),
    (dict(inc_pull=PULL * 1.1), CAUTION, 'The inclination is 2.2 prior widths from the centre'), (dict(at_limit=AT_LIMIT * 1.1), CAUTION, 'at their limits'), (dict(out_of_line=True), CAUTION, 'does not agree with the ephemeris used to fold it'),
    (dict(chi2=CHI2 * .9, beta=BETA * .9, batches=BATCHES * .9, inc_width=NARROW['inc'] * .9, a_width=NARROW['a'] * .9, a_pull=PULL * .9, at_limit=AT_LIMIT * .9), CLEAR, '')])
def test_each_rule_gives_its_grade_and_its_sentence(change, grade, words):
    v = judge({**SOUND, **change})
    assert v['grade'] == grade and len(v['reasons']) == (0 if grade == CLEAR else 1) and all(words in r for r in v['reasons']), v


def test_a_failure_hides_the_cautions_and_one_weak_filter_of_two_is_named():
    v = judge({**SOUND, 'b': 1.3, 'chi2': 50.})
    assert v['grade'] == FAILED and len(v['reasons']) == 1
    v = judge({**SOUND, 'radii': [(0.145, 0.0002), (0.1, 0.09)]})
    assert v['grade'] == FAILED and 'of filter 1 is 1.1 times' in v['reasons'][0]


def test_what_could_not_be_looked_at_is_said():
    few = {k: v for k, v in SOUND.items() if k not in ('chi2', 'inc_width')}
    v = judge(few)
    assert v['grade'] == CLEAR and v['unchecked'] == ['whether the scatter of the data matches its errors', 'how much of the geometry comes from the prior', ALWAYS_UNCHECKED]


def test_a_real_run_that_fitted_no_transit_and_a_real_one_that_did():
    """KELT-11 b without a bound on the normalisation (arms_1221/KELT-11_b_B0) and with it (KELT-11_b_E1): the same star and data."""
    failed, sound = (judge(gather(os.path.join(FIXTURES, name, 'KELT-11 b'), detrending_limit=limit)) for name, limit in (('no_transit', 1.), ('transit', 0.00527)))
    assert failed['grade'] == FAILED and any('does not transit' in r for r in failed['reasons']) and any('did not converge' in r for r in failed['reasons'])
    assert sound['grade'] == CLEAR


def test_the_numbers_of_the_real_run_are_those_of_its_files():
    facts = gather(os.path.join(FIXTURES, 'transit', 'KELT-11 b'), detrending_limit=0.00527)
    assert facts['a'] == pytest.approx(4.9464, abs=1e-3) and facts['b'] == pytest.approx(0.412, abs=2e-3) and facts['radii'][0][0] == pytest.approx(0.046348, abs=1e-5)
    assert facts['wrong_level'] == 0 and 0.5 < facts['chi2'] < 2 and facts['inc_width'] < 0.05 and facts['batches'] < BATCHES
    assert 'chi2' not in gather(os.path.join(FIXTURES, 'transit', 'KELT-11 b'), jitter=True)          # the saved errors do not hold the jitter term
    assert 'at_limit' not in gather(os.path.join(FIXTURES, 'transit', 'KELT-11 b'))


def run_on(tmp_path, monkeypatch, name, **settings):
    monkeypatch.chdir(tmp_path)
    shutil.copytree(os.path.join(FIXTURES, name, 'KELT-11 b'), tmp_path / 'firefly' / 'KELT-11 b')
    from firefly.config import FitConfig
    config = FitConfig(**settings)
    config.resolve()
    return MultiRetrieval('KELT-11 b', config)


def test_a_run_says_its_verdict_and_keeps_it_in_the_zip_folder(tmp_path, monkeypatch, capsys):
    run = run_on(tmp_path, monkeypatch, 'no_transit')
    found = run.show_verdict()
    out = ' '.join(capsys.readouterr().out.split())
    assert 'Verdict: no valid solution.' in out and 'does not transit' in out and f'Not tested: {ALWAYS_UNCHECKED}.' in out
    kept = json.load(open(tmp_path / 'firefly' / 'KELT-11 b' / 'verdict.json'))
    assert kept['grade'] == found['grade'] == FAILED and kept['facts']['wrong_level'] > 0


def test_a_joint_run_does_not_compare_the_scatter_with_errors_that_lack_its_jitter(tmp_path, monkeypatch, capsys):
    run = run_on(tmp_path, monkeypatch, 'transit', mission=['tess', 'jwst'])
    run.out_of_line = True
    found = run.show_verdict()
    assert found['grade'] == CAUTION and 'does not agree with the ephemeris used to fold it' in found['reasons'][0] and found['unchecked'][0].startswith('whether the scatter')


def test_a_verdict_that_cannot_be_made_never_stops_a_run(tmp_path, monkeypatch, capsys):
    run = run_on(tmp_path, monkeypatch, 'transit')
    os.remove(tmp_path / 'firefly' / 'KELT-11 b' / 'output_parameters' / 'Complete_results.csv')
    assert run.show_verdict() is None
    assert 'Unable to give a verdict on the fit (FileNotFoundError' in capsys.readouterr().out


def test_the_run_gives_its_verdict_after_the_results_and_before_the_zip():
    import inspect
    source = inspect.getsource(MultiRetrieval.run)
    assert source.index('self.show_results(') < source.index('self.show_verdict(') < source.index('self.post_process(')


def test_a_prior_from_the_star_is_said_and_is_not_a_fault_but_a_posterior_far_from_it_is():
    v = judge({**SOUND, 'star_prior': True, 'a_width': 0.95})
    assert v['grade'] == CLEAR and "comes mostly from the mass and radius of the star" in v['unchecked'][0]
    v = judge({**SOUND, 'star_prior': True, 'a_width': 0.95, 'a_pull': 2.5})
    assert v['grade'] == CAUTION and v['reasons'] == ['a/R* is 2.5 prior widths from the centre of its prior.']
    assert judge({**SOUND, 'a_width': 0.95})['grade'] == CAUTION


def test_the_words_of_older_runs_are_known():
    from firefly.analysis.verdict import BEFORE_050
    assert BEFORE_050 == {'do not use': FAILED, 'caution': CAUTION, 'no problem found': CLEAR} and (FAILED, CAUTION, CLEAR) == ('no valid solution', 'questionable solution', 'no inconsistency found')
