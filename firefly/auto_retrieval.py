#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Automated version of retrieval.

@author: Stephen Charles
"""

from .config import FitConfig
from .console import say, match_line, pinned_status, quiet_known_warnings, stage, waiting
from .runner import FireflyRun
from . import archive as archives

import sys



def _auto_input_check(targets, curve_sample):
    '''
    Check curve_sample and turn the user's `targets` (a string, or a sequence
    of strings that is joined) into the closest NASA planet name, warning if
    it was not an exact match. Returns that name. Exits (SystemExit) if
    curve_sample is not in 0 < curve_sample <= 1.
    '''
    if not (0 < curve_sample <= 1):
        sys.exit('The curve sample must be in the range 0 < curve_sample <= 1.')
    with waiting('Reading the exoplanet archives'):
        archives.catalog.load()
    targets = ''.join(targets)
    highest, ratios = archives.catalog.search(targets)
    exoplanet = highest[0]
    stage(exoplanet)          # the rule first, then how the name was matched under it
    say(match_line(targets, highest, ratios))
    return exoplanet


def firefly(
        # Firefly Interface
        targets,
        archive='nasa',
        curve_sample=1,
        seed=None,
        clean=True,
        cache=True,
        edit_priors=False,
        data_ephemeris=True,
        fit_eccentricity=None,
        ephemeris_source='auto',
        # MAST Search
        hlsp=['SPOC'],
        cadence=120,
        bitmask='default',
        # TransitFit Variables
        walks=100,
        slices=10,
        cutoff=0.25,
        window=12,
        window_phase=0.15,
        nlive=800,
        fit_ttv=False,
        detrending_list=[['nth order', 2]],
        dynesty_sample='rslice',
        fitting_mode='folded',
        limb_darkening_model='quadratic',
        ld_fit_method='coupled',
        max_batch_parameters=25,
        batch_overlap=2,
        dlogz=None,
        maxiter=None,
        maxcall=None,
        dynesty_bounding='multi',
        normalise=True,
        detrend=True,
        detrending_limits=None,
        # Plotting
        plot=True,
        marker_color='dimgray',
        line_color='black',
        bin_data=True,
        binned_color='red',
        nprocs=None,
        # Mission selection
        mission='tess',
        jwst_instruments=None,
        kepler_cadence='long',
        hst_visits=None,
        inclination_prior='wide',
        a_prior_width=0.2,
        prior_start='archive',
        level_bound=None,
        repair=True,
        ldtk_uncertainty_multiplier=None,
        error_scaling=None,
        external_curves=None,
):
    '''
    Fit one planet's transit light curves with TransitFit.

        >>> from firefly import firefly
        >>> firefly('wasp43b')

    The target name is matched to the closest NASA Exoplanet Archive name, with a
    warning if it is not exact. Priors come from the archives, light curves from
    MAST. The curves are split into single epochs and passed to TransitFit, and
    the output is zipped. Archives are re-downloaded when older than 7 days.

    Output goes under ./firefly/ in the current directory. TESS-only runs zip to
    firefly/<fitting_mode>/ (firefly/ttv/<fitting_mode>/ with fit_ttv) and add a
    row to firefly/data/spear.csv. Other runs zip to firefly/. Nothing is
    returned. An error while fitting does not raise: the traceback is printed
    and the run is zipped to firefly/Exception/, so check the output rather
    than the exit code. An invalid curve_sample or an unknown mission raises
    SystemExit before anything is archived.

    Parameters
    ----------
    targets : str
        One planet, e.g. 'WASP-43 b'.
    archive : {'nasa', 'eu', 'org', 'all', 'spearnet'}
        Where the priors come from.
    curve_sample : float, 0 < curve_sample <= 1
        Fraction of the split curves to fit, chosen at random (at least one).
    seed : int, optional
        Seeds the choice of curves (Python's `random`, which Firefly and
        TransitFit's batch trimming use), so a run picks the same curves again.
        The nested sampling inside TransitFit has no seed argument and is not
        affected, so two runs with one seed still give slightly different fits.
        None leaves the choice unseeded.
    clean : bool
        Remove TransitFit's quicksaves (TESS) or the run folder (JWST) once
        zipped.
    cache : bool
        Let astropy cache downloaded FITS files.
    edit_priors : bool
        True: stop once the priors file is written, wait for you to edit it, and use it as you leave it.
        False (default) does not wait, unless a prior value is missing.
    data_ephemeris : bool
        Centre the period and t0 priors on an ephemeris measured from the curves
        themselves (a mid-time each and a linear fit) when they can measure it better
        than the archive; False uses the archive's values (ADR 0015).
    fit_eccentricity : bool, optional
        None (default) never fits it in a TESS-only fit, because transits alone cannot measure the eccentricity: a circle is fitted, and its a/R* and inclination are converted to the NASA
        archive's e and omega where e is at least 2.45 times its error, does not look like a tide on the star and a circle would change a/R* by 3% or more (ADR 0066); the
        orbit is a circle otherwise (ADR 0039). In a fit with JWST, HST or external curves it is circular when the NASA archive's eccentricity is
        under 2.45 times its error, so not a detection, and fitted otherwise (ADR 0020; the other archives give no measured error, so
        with them it is fitted); the run prints which, and why. True takes the archive's eccentricity and omega priors whatever
        their errors, False fixes a circular orbit. A priors file that already exists is used as it is. See ADR 0020, 0039 and 0066.
    ephemeris_source : {'auto', 'exoclock', 'nasa'}
        Whose period and mid-time the priors start from (NASA archive only). 'auto' (default) uses ExoClock's
        ephemeris where it has the planet (Kokori et al. 2025, arXiv:2511.14407), which was closer to TESS transits
        from 2024 on than NASA's for 85% of 318 planets, and keeps NASA's only when the planet's own timings favour
        it and the two disagree beyond 3 sigma. 'exoclock' never switches, 'nasa' is the earlier behaviour. The run
        prints which source it used and why. The data ephemeris (data_ephemeris) can still replace either. See ADR 0025.
    hlsp : list of str
        TESS data providers, e.g. ['SPOC'].
    cadence : int
        TESS exposure time in seconds.
    bitmask : str
        'default', 'hard', or anything else to keep every cadence.
    walks, slices, nlive, dynesty_sample, dynesty_bounding : sampler settings
        Passed to TransitFit.
    cutoff, window : float
        Passed to TransitFit's split_lightcurve_file to cut out each transit.
    window_phase : float, optional
        Caps the window at this fraction of the orbital period either side of each transit (but never below 1.5
        transit durations): a window of 12 is six transit durations, the whole orbit for the shortest periods, where
        the secondary eclipse and the phase curve bias the fit (WASP-18 b's Rp/R* was 1.8% high). 0.15 by default;
        None keeps `window` as given. A run says when it caps the window. See ADR 0037.
    fit_ttv : bool
        Fit transit timing variations (TESS only; forces the SPEARNET archive).
    detrending_list : list
        TransitFit detrending models.
    detrending_limits : list, optional
        Bounds on the detrending coefficients. None gives [[-1000, 1000]] for TESS
        alone and [[-1, 1]] when other missions are included.
    fitting_mode, limb_darkening_model, ld_fit_method, max_batch_parameters, batch_overlap, dlogz, maxiter, maxcall, normalise, detrend
        Passed to TransitFit.
    plot, marker_color, line_color, bin_data, binned_color
        Passed to TransitFit.
    nprocs : int, optional
        Processes for TransitFit. None (default) takes the cores this process may use less 2, at most 8, and 1 if `detrending_list` holds a model defined in your own
        script or if `firefly()` is called from a worker process of yours (ADR 0068). Above 1, the script that calls `firefly()` needs no `if __name__ == '__main__':` guard
        and no BLAS variables: Firefly's worker processes do not import the script, and have the BLAS thread variables
        set to 1 unless they are already set (ADR 0044). A script that defines its own detrending model still needs the guard.
    mission : str or list
        'tess', 'jwst', 'hst', 'kepler', 'k2', 'cheops', 'external' or a list such as ['tess', 'jwst'].
        'hst' fits the WFC3/IR G141 transit visits of the planet, found on MAST and reduced with Iraclis (ADR 0032).
        'cheops' takes the public visits from the DACE archive (needs dace-query; BJD in TT, the
        pipeline's default aperture, the newest version of each visit).
        'kepler' and 'k2' take the public light curves from MAST (PDCSAP flux, quality
        0; `kepler_cadence` chooses the cadence) and model the 30 minute
        points as integrated over their exposure (ADR 0028). With JWST,
        public white-light curves are used, each instrument mode is its own
        filter, and P, t0, a and inc are shared. JWST fitting is experimental:
        flux errors are estimated and fit_ttv is not supported. 'external' fits
        the curves in `external_curves` and needs them; they need 'external'
        here too.
    kepler_cadence : str
        'long' (about 29.4 minutes, every quarter; modelled as integrated over its
        exposure) or 'short' (about 1 minute, only the quarters that have it) for
        mission 'kepler'. One cadence per fit, so that a filter has one exposure.
    a_prior_width : float or 'star'
        Width of the Gaussian prior on the semi-major axis, as a fraction of the archive value: 0.2 (default) is the original rule. The host's density goes
        as the cube of a/R*, so a smaller width is a tighter density prior (ADR 0026).
        'star' centres the prior on Kepler's third law for the host's mass and makes it as wide as the host is uncertain, at least
        4.5% (published floors on stellar masses and radii; ADR 0051). Not yet tested on enough planets to be the default.
    inclination_prior : {'wide', 'scatter'}
        Width of the Gaussian prior on the inclination: 'wide' is 20% of the archive value (the
        original rule, 17.7 degrees for HAT-P-26 b); 'scatter' is the larger of three times the
        archive's error and 3 degrees, from the scatter between published solutions (ADR 0026).
        A run says if the fitted inclination ends more than two widths from the archive value.
    prior_start : {'archive', 'fit'}
        Where the priors on a/R* and the inclination start (TESS alone). 'archive' (default) uses the archive's values. 'fit' fits the folded curves in a few seconds
        first and centres both priors on that, five times its errors wide and never wider than the archive's; if the fit cannot be trusted (no clear transit, two solutions,
        far from the archive) the archive's are kept and the run says why (ADR 0045). Not yet tested on enough fits to be the default.
    level_bound : float, optional
        A fraction, for example 0.05: each curve is divided by its median, its normalisation is held within that fraction of 1, and the detrending limits
        follow the curves: for TESS 1000 e-/s as a fraction of the star's flux, for the others 0.02 over the length of a curve from its transit (its square, below a day), never over 1; each filter has
        its own (ADR 0062; not yet tried in a fit for missions other than TESS). It keeps a flat model from winning for a precise light curve, which is how a fit of a bright star can end with no transit
        (KELT-11 b, WASP-127 b; ADR 0055). None (default) leaves TransitFit's own wide prior. `detrending_limits` you give are then fractions of the flux per day.
    repair : bool
        True (default): if the fit fails, so that its verdict is 'no valid solution', for a reason whose remedy has been shown to work, fit the planet once more with that remedy. The run says so,
        and both fits are kept. The one case so far is a fit of TESS alone that lost a transit which is plainly in the data: it is fitted again with `level_bound=0.05` (ADR 0057).
    jwst_instruments : list of str, optional
        Restrict JWST data, e.g. ['NIRISS'].
    hst_visits : list of str, optional
        The WFC3/IR G141 visits to fit for mission 'hst', e.g. ['iccz30', 'iccz31']. None chooses the dedicated
        transit visits on MAST (a whole transit after the first orbit, no secondary eclipse, at most five orbits);
        a visit you name is used as it is (ADR 0032).
    ldtk_uncertainty_multiplier : float, optional
        Inflates the LDTk limb-darkening uncertainty. None means 10 when JWST or HST is in the fit and 1 otherwise. The TransitFit
        paper uses 10 for all of its systems, TESS and ground-based ones included; to use it only for JWST and HST is Firefly's choice.
    error_scaling : bool, optional
        Runs other than TESS alone: fit a jitter term per curve. None means True.
    external_curves : list of dict or str, optional
        Light curves you supply (ground telescopes, HST, anything reduced), as
        a list of dicts or the path of a JSON file holding one. Needs 'external'
        in `mission`, e.g. mission=['tess', 'external']. Each entry names a file,
        its format ('csv' or 'mrt'), `time_system` (only 'BJD_TDB') and the band
        of each filter; `exposure` (minutes) is for long exposures, which the model is then integrated over. See firefly.missions.ExternalMission for all the fields.
    '''
    arguments = dict(locals())
    with quiet_known_warnings(), pinned_status():
        exoplanet = _auto_input_check(arguments.pop('targets'), curve_sample)
        FireflyRun(exoplanet, FitConfig(**arguments)).run()
