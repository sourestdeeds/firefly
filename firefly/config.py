"""
The settings of one firefly() run.
"""
from dataclasses import dataclass, field, fields

from rich import print

from .utils.constants import LEVEL_BOUND
from .utils.processes import default_processes

# The limit of TESS's detrending coefficients in raw flux, e-/s per day: large because the flux is (ADR 0030)
TESS_LIMIT = 1000
TESS_ALONE_LDTK = 10.          # how much wider than LDTk states the limb darkening of a fit with TESS alone may be (ADR 0090)
# With `level_bound`, how much one detrending term may change the flux at the end of a curve that is not TESS's (ADR 0062)
TREND_SHARE = 0.02


@dataclass
class FitConfig:
    '''
    The arguments of firefly() other than the target, with the same defaults.
    See the firefly() docstring for what each one does.
    '''
    # Firefly interface
    archive: str = 'nasa'
    curve_sample: float = 1
    seed: int = None
    clean: bool = True
    cache: bool = True
    edit_priors: bool = False
    data_ephemeris: bool = True
    fit_eccentricity: bool = None
    ephemeris_source: str = 'auto'
    # MAST search
    hlsp: list = field(default_factory=lambda: ['SPOC'])
    cadence: int = 120
    bitmask: str = 'default'
    # TransitFit
    walks: int = 100
    slices: int = 10
    cutoff: float = 0.25
    window: float = 12
    window_phase: float = 0.15
    nlive: int = 800
    fit_ttv: bool = False
    detrending_list: list = field(default_factory=lambda: [['nth order', 2]])
    dynesty_sample: str = 'rslice'
    fitting_mode: str = 'folded'
    limb_darkening_model: str = 'quadratic'
    ld_fit_method: str = 'coupled'
    max_batch_parameters: int = 25
    batch_overlap: int = 2
    dlogz: float = None
    maxiter: int = None
    maxcall: int = None
    dynesty_bounding: str = 'multi'
    sampler: str = 'nested'
    normalise: bool = True
    detrend: bool = True
    detrending_limits: list = None
    # Plotting
    plot: bool = True
    marker_color: str = 'dimgray'
    line_color: str = 'black'
    bin_data: bool = True
    binned_color: str = 'red'
    nprocs: int = None
    # Mission selection
    mission: object = 'tess'
    jwst_instruments: list = None
    kepler_cadence: str = 'long'
    hst_visits: list = None
    inclination_prior: str = 'wide'
    a_prior_width: float = 0.2
    prior_start: str = 'archive'
    level_bound: float = None
    repair: bool = True
    remove_outliers: bool = False
    cross_check: bool = False
    ldtk_uncertainty_multiplier: float = None
    error_scaling: bool = None
    external_curves: object = None

    def record(self):
        '''
        Every setting of the run, as a list of (name, value) in the order of the fields: what variables.txt holds, so
        that a run (or a failed run) can be repeated from its zip. Returns a list.
        '''
        return [(f.name, getattr(self, f.name)) for f in fields(self)]

    @property
    def missions(self):
        '''The mission argument as a list of lower case names.'''
        if isinstance(self.mission, str):
            return [self.mission.lower()]
        return [m.lower() for m in self.mission]

    @property
    def tess_only(self):
        '''True when the original TESS pipeline is to be used.'''
        return self.missions == ['tess']

    @property
    def as_before(self):
        '''
        True when the earlier pipeline's settings hold: one mission, and that mission says it keeps them when it is alone (TESS;
        ADR 0029, step 4). The defaults that used to be read off `tess_only` are read off this, and off the missions' own attributes.
        '''
        from .missions import MISSIONS
        return len(self.missions) == 1 and getattr(MISSIONS.get(self.missions[0]), 'alone_as_before', False)

    def resolve(self):
        '''
        Fill in the defaults that depend on the missions.

        Raises
        ------
        ValueError
            If fit_eccentricity is not None, True or False, ephemeris_source is not 'auto', 'exoclock'
            or 'nasa', or kepler_cadence is not 'long' or 'short'.
        '''
        if not any(self.fit_eccentricity is v for v in (None, True, False)):
            raise ValueError(f'fit_eccentricity must be None, True or False, not {self.fit_eccentricity!r}.')
        if self.ephemeris_source not in ('auto', 'exoclock', 'nasa'):
            raise ValueError(f"ephemeris_source must be 'auto', 'exoclock' or 'nasa', not {self.ephemeris_source!r}.")
        if self.kepler_cadence not in ('long', 'short'):
            raise ValueError(f"kepler_cadence must be 'long' or 'short', not {self.kepler_cadence!r}.")
        if self.inclination_prior not in ('wide', 'scatter'):
            raise ValueError(f"inclination_prior must be 'wide' or 'scatter', not {self.inclination_prior!r}.")
        if self.a_prior_width != 'star' and not (isinstance(self.a_prior_width, (int, float)) and 0 < self.a_prior_width <= 1):
            raise ValueError(f"a_prior_width must be 'star' or a fraction of a in (0, 1], not {self.a_prior_width!r}.")
        if self.prior_start not in ('archive', 'fit'):
            raise ValueError(f"prior_start must be 'archive' or 'fit', not {self.prior_start!r}.")
        if not isinstance(self.remove_outliers, bool):
            raise ValueError(f'remove_outliers must be True or False, not {self.remove_outliers!r}.')
        if not isinstance(self.cross_check, bool):
            raise ValueError(f'cross_check must be True or False, not {self.cross_check!r}.')
        fraction = isinstance(self.level_bound, (int, float)) and not isinstance(self.level_bound, bool) and 0 < self.level_bound < 1
        if not (self.level_bound is None or self.level_bound is False or fraction):
            raise ValueError(f'level_bound must be None, False or a fraction in (0, 1), not {self.level_bound!r}.')
        if self.sampler not in ('nested', 'chains'):
            raise ValueError(f"sampler must be 'nested' or 'chains', not {self.sampler!r}.")
        if self.level_bound is None:            # held by default where that was tested: TESS, alone (ADR 0055) or with another mission (0062), a polynomial baseline with its own limits, no timing fit. From here on a fraction or False
            tested = 'tess' in self.missions and self.normalise and self.detrending_limits is None and not self.fit_ttv and all(m[0] == 'nth order' for m in self.detrending_list)
            self.level_bound = LEVEL_BOUND if tested else False
        if self.nprocs is None:         # a detrending model of the user's own script needs that script guarded if there are workers (ADR 0044): not by a default (ADR 0068)
            from .console.workers import defined_in_main
            self.nprocs = 1 if defined_in_main(self.detrending_list) else default_processes()
        for name in ('hst_visits', 'jwst_instruments'):        # one name is one visit, not a string of letters
            if isinstance(getattr(self, name), str):
                setattr(self, name, [getattr(self, name)])
        if self.detrending_limits is None and not self.level_bound:       # with level_bound they follow the curves, known once those are cut (ADR 0055, 0062)
            # TESS flux is in e-/s so large coefficients are needed. Multi-mission
            # fits median-normalise every curve to ~1, which needs tight limits;
            # loose ones let the detrending polynomial run away.
            self.detrending_limits = [[-TESS_LIMIT, TESS_LIMIT]] if self.as_before \
                else [[-1, 1]]
        if self.as_before:
            self.error_scaling = bool(self.error_scaling)           # an option for TESS alone (ADR 0084)
            if self.ldtk_uncertainty_multiplier is None:            # 10 since 0.80.0: the fourteen planets came closer to the published values (ADR 0090)
                self.ldtk_uncertainty_multiplier = TESS_ALONE_LDTK
        else:
            if self.ldtk_uncertainty_multiplier is None:
                # the TransitFit paper used 10 for all five of its systems, ground-based and TESS included
                # (docs/literature-notes-2026-12-13.md); the 10 here only for JWST and HST is Firefly's choice
                from .missions import MISSIONS
                self.ldtk_uncertainty_multiplier = max(getattr(MISSIONS.get(m), 'ldtk_multiplier', 1.0) for m in self.missions)
            if self.error_scaling is None:
                self.error_scaling = True
