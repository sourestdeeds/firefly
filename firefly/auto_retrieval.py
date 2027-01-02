#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Automated version of retrieval.

@author: Stephen Charles
"""

from .config import FitConfig
from .console import say, match_line, pinned_status, quiet_known_warnings, stage, waiting
from .runner import FireflyRun
from .prior import archive as archives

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
        sampler='nested',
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
        remove_outliers=False,
        cross_check=False,
        ldtk_uncertainty_multiplier=None,
        error_scaling=None,
        external_curves=None,
):
    '''
    Fit the transits of a planet with TransitFit.

        >>> from firefly import firefly
        >>> firefly('wasp43b')

    The procedure is as follows:

    - Targets passed are corrected for basic user input, such that 'wasp43b' is
      interpreted as 'WASP-43 b'.
    - The priors are generated from the exoplanet archives, which are downloaded
      again once they are more than 7 days old.
    - The lightcurves are downloaded and split into separate epochs.
    - The epochs are fitted with TransitFit, and the results are zipped up and
      time stamped.

    All output is saved to a folder named firefly in the current directory. Fits
    which use only TESS are saved to firefly_runs/<fitting_mode>/, and a row is added to
    firefly_runs/data/spear.csv. All other fits are saved to firefly_runs/.

    Errors which occur during the fit are printed and saved to firefly_runs/Exception/,
    rather than raised. For this reason, the output should always be checked. If
    curve_sample or mission is not valid, SystemExit is raised before the fit begins.

    Parameters
    ----------
    targets : str
        The name of a planet, for example 'WASP-43 b'.
    archive : {'nasa', 'eu', 'org', 'all', 'spearnet'}
        The archive used to generate the priors. The default is 'nasa'.
    curve_sample : float, 0 < curve_sample <= 1
        The fraction of the lightcurves to fit, chosen at random. At least one is
        always used. The default is 1.
    seed : int, optional
        Ensures that the same lightcurves are chosen each time. The sampler itself
        does not accept a seed, so the results of two fits will still differ slightly.
        The default is None.
    clean : bool
        If True, delete the working files at the end of the fit. The posterior samples and
        corner plot of the final fit are always kept. If False, those of every batch are kept
        as well, which makes the zip file several times larger. The default is True. See
        ADR 0075.
    cache : bool
        If True, keep the downloaded FITS files for later use. The default is True.
    edit_priors : bool
        If True, pause once the priors have been generated so that the user can change
        them. The values are then used exactly as given. The default is False, which
        only pauses if a value is missing.
    data_ephemeris : bool
        If True, measure the period and t0 from the lightcurves, and use these in place
        of the archive values where they are more precise. The default is True. See
        ADR 0015.
    fit_eccentricity : bool, optional
        Whether to fit the eccentricity.

        - None, the default, assumes a circular orbit in most cases, as the eccentricity
          cannot be measured from transits alone. For fits which use only TESS, if the
          planet is known to be eccentric, the result is converted to the eccentric orbit
          in the NASA archive. This requires an eccentricity of at least 2.45 times its
          error, which changes a/R* by 3% or more, and does not look like a tide on the
          star. For all other fits, the eccentricity is fitted if it is at least 2.45
          times its error.
        - True fits the eccentricity, using the archive value as a prior.
        - False always assumes a circular orbit.

        See ADR 0020, 0039 and 0066.
    ephemeris_source : {'auto', 'exoclock', 'nasa'}
        The source of the period and t0, when the NASA archive is used. The default is
        'auto', which uses ExoClock (Kokori et al. 2025, arXiv:2511.14407) where
        available, unless the transit times of the planet favour NASA. See ADR 0025.
    hlsp : list of str
        The providers of the TESS lightcurves. The default is ['SPOC'].
    cadence : int
        The exposure time of the TESS lightcurves in seconds. The default is 120.
    bitmask : str
        Which poor quality TESS data to remove, either 'default' or 'hard'. Any other
        value keeps all data. The default is 'default'.
    walks : int
        The number of steps taken by the sampler, if dynesty_sample is 'rwalk'. The default
        is 100.
    slices : int
        The number of slices taken by the sampler, if dynesty_sample is 'slice' or 'rslice'.
        The default is 10.
    nlive : int
        The number of live points. The default is 800.
    dynesty_sample : str
        The method used by the sampler to choose each new point. The default is 'rslice'.
    dynesty_bounding : str
        The way in which the sampler encloses the live points. The default is 'multi'.
    sampler : str
        How the posterior is sampled. The default is 'nested', which is nested sampling with
        dynesty. With 'chains', an optimiser finds the peak of the posterior, and four Markov
        chains then explore it until they agree, which takes less time. `nlive`, `slices` and
        `dlogz` are then not used, unless the chains do not agree, in which case the batch is
        sampled with 'nested'. See ADR 0097.
    cutoff : float
        A transit is discarded if there is no data within t14 * cutoff of its predicted time,
        where t14 is the duration. The default is 0.25.
    window : float
        Data further than 0.5 * t14 * window from the predicted time of a transit is removed.
        The default is 12.
    window_phase : float, optional
        The maximum amount of data to keep on either side of a transit, as a fraction of
        the period. This prevents the secondary eclipse and phase curve from being
        included for planets with short periods. It is never less than 1.5 transit
        durations. The default is 0.15, and None removes the limit. See ADR 0037.
    fit_ttv : bool
        If True, fit the time of each transit separately, to search for transit timing
        variations. This is only possible with TESS, and always uses the SPEARNET
        archive. The default is False.
    detrending_list : list
        The detrending models passed to TransitFit. The default is a quadratic,
        [['nth order', 2]].
    detrending_limits : list, optional
        The limits on the detrending coefficients. The default is None, which calculates them
        from the flux of the star for TESS alone, as described in level_bound, and uses
        [[-1, 1]] otherwise.
    fitting_mode : str
        The mode in which TransitFit fits the lightcurves, either 'folded', 'all', 'batched',
        '2_stage' or 'auto'. The default is 'folded'.
    limb_darkening_model : str
        The limb darkening law. The default is 'quadratic'.
    ld_fit_method : str
        How the limb darkening is fitted, either 'coupled', 'single', 'independent', 'custom'
        or 'off'. The default is 'coupled', which uses stellar models for all of the filters.
    max_batch_parameters : int
        The largest number of parameters in each batch. The default is 25.
    batch_overlap : int
        The number of filters or lightcurves shared between one batch and the next, where
        possible. The default is 2.
    dlogz : float, optional
        The change in the evidence at which the sampler stops. The default is None, which
        leaves this to TransitFit.
    maxiter : int, optional
        The largest number of iterations. The default is None, for no limit.
    maxcall : int, optional
        The largest number of times the likelihood is calculated. The default is None, for no
        limit.
    normalise : bool
        If True, fit the level of each lightcurve. The default is True.
    detrend : bool
        If True, fit a baseline to each lightcurve. The default is True.
    plot : bool
        If True, create the plots of TransitFit. The default is True.
    marker_color : str
        The colour of the points in these plots. The default is 'dimgray'.
    line_color : str
        The colour of the model in these plots. The default is 'black'.
    bin_data : bool
        If True, add averages of the points to these plots. The default is True.
    binned_color : str
        The colour of the averages. The default is 'red'.
    nprocs : int, optional
        The number of processes to use. The default is None, which uses two fewer cores
        than are available, up to 8. If the script defines its own detrending function,
        the default is 1. To use more, the script must be placed within
        if __name__ == '__main__':, which is not otherwise required. See ADR 0044 and
        0068.
    mission : str or list
        The source of the lightcurves, either as a single name or as a list, such as
        ['tess', 'jwst']. The default is 'tess'.

        - 'tess' uses the lightcurves from MAST.
        - 'jwst' uses the public white-light curves from MAST, with each mode treated as
          a separate filter. This is experimental.
        - 'hst' uses WFC3 G141 observations from MAST, which are reduced with Iraclis.
        - 'kepler' and 'k2' use the PDCSAP lightcurves from MAST, with the model averaged
          over each exposure. K2 is experimental.
        - 'cheops' uses the public lightcurves from DACE, and requires dace-query.
        - 'external' uses the lightcurves given in external_curves.
    kepler_cadence : str
        The cadence used for Kepler. 'long' has an exposure of around 29.4 minutes and
        is available for every quarter, and 'short' has an exposure of around 1 minute
        for only some. The default is 'long'.
    a_prior_width : float or 'star'
        The width of the prior on the semi-major axis, as a fraction of its value. The
        default is 0.2. If 'star', the prior is calculated from the mass and radius of
        the star using Kepler's third law. This is still being tested. See ADR 0051.
    inclination_prior : {'wide', 'scatter'}
        The width of the prior on the inclination. 'wide' is 20% of its value, and
        'scatter' is three times the error in the archive, or 3 degrees if this is
        larger. The default is 'wide'. See ADR 0026.
    prior_start : {'archive', 'fit'}
        How the priors on a/R* and the inclination are centred, for fits which use only
        TESS. 'archive' uses the archive values, and 'fit' first makes a simple fit of
        the folded lightcurves. The default is 'archive'. See ADR 0045.
    level_bound : float, optional
        Restricts the level of each lightcurve to within this fraction of its median. This
        prevents a flat line from being fitted instead of the transit, which can occur for
        bright stars. The detrending limits are then calculated from the lightcurves, unless
        given by the user as a fraction of the flux per day. The default is None, which uses
        0.05 for all fits which include TESS, unless detrending_limits, normalise=False, fit_ttv or a
        baseline which is not a polynomial is used, and applies no restriction otherwise. To turn it off, use False. See ADR 0055
        and 0062.
    repair : bool
        If True, repeat the fit once if it fails for a reason which can be corrected.
        Currently this applies to fits which use only TESS with level_bound=False, and have
        missed a transit which is present in the data. These are repeated with
        level_bound=0.05, and both fits are kept. The default is True. See ADR 0057.
    remove_outliers : bool
        If True, leave out the points of JWST and CHEOPS lightcurves which are far from their
        neighbours, and list them in bad_points.csv. Firefly always reports these points, and
        gives a warning if there are many. In tests this improved some lightcurves and made
        others worse, so the default is False. See ADR 0080.
    cross_check : bool
        If True, and the result is converted to an eccentric orbit, compare the eccentricity in
        the archive with that found by velocities(). This downloads 45 MB the first time, and
        takes around half a minute. The fit itself is not changed. The default is False. See
        ADR 0071.
    jwst_instruments : list of str, optional
        The JWST instruments to use, for example ['NIRISS']. The default is None, which
        uses all of them.
    hst_visits : list of str, optional
        The HST visits to use, for example ['iccz30', 'iccz31']. The default is None,
        which uses all visits dedicated to a transit. See ADR 0032.
    ldtk_uncertainty_multiplier : float, optional
        Multiplies the uncertainty on the limb darkening. The default is None, which uses
        10 for TESS alone and if JWST or HST is included, and 1 otherwise. The TransitFit
        paper uses 10 for all of its systems.
    error_scaling : bool, optional
        If True, fit an additional scatter term for each lightcurve, for data which scatter
        more than their errors allow. The default is None, which uses False for TESS alone
        and True for all other fits.
    external_curves : list of dict or str, optional
        Lightcurves provided by the user, either as a list of dictionaries or as the
        location of a JSON file containing one. 'external' must also be included in
        mission. Each entry describes a file, including its format, time system and
        filters. The fields are listed in firefly.missions.ExternalMission.
    '''
    arguments = dict(locals())
    with quiet_known_warnings(), pinned_status():
        exoplanet = _auto_input_check(arguments.pop('targets'), curve_sample)
        FireflyRun(exoplanet, FitConfig(**arguments)).run()
