"""
What to change when a fit has failed for a reason whose remedy is known (ADR 0057). One remedy has evidence behind it so far.
"""
from .preflight import MIN_SNR
from .verdict import FAILED

LEVEL_BOUND = 0.05          # ADR 0047: gave the transit back in five runs of five


def lost_the_transit(facts):
    '''True if a fit's numbers (`verdict.gather`) say that its transit is gone: the planet misses the star, or curves are at a wrong level.'''
    radii = [k for k, _ in facts.get('radii', [])]
    return bool(facts.get('wrong_level')) or bool(radii) and facts.get('b', 0) > 1 + max(radii)


def remedy(verdict, config, given, priors_edited=False):
    '''
    The settings to fit once more with, and why: ({name: value}, sentence), or None if the fit did not fail or nothing is known to help.

    `verdict` is what `show_verdict` returned (with its `facts`) or None, `config` the FitConfig the fit was made with and `given` the same as the user gave it, before its
    defaults were filled in. `priors_edited` says that the user edited the priors, which a second fit would not have.
    '''
    if not verdict or verdict['grade'] != FAILED or not config.repair:
        return None
    facts = verdict['facts']
    hands_off = priors_edited or config.edit_priors or config.fit_ttv or given.detrending_limits is not None or not config.normalise
    if hands_off or not config.as_before or config.level_bound is not None:
        return None
    if not lost_the_transit(facts) or not facts.get('snr_before', 0) >= MIN_SNR:
        return None
    return {'level_bound': LEVEL_BOUND}, (f"The fit missed a transit which is present in the data (S/N {facts['snr_before']:.0f}). It will be repeated with level_bound={LEVEL_BOUND}, "
                                              "which restricts the level of each lightcurve.")
