"""
The settings of one firefly() run.
"""
from dataclasses import dataclass, field

from rich import print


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
    auto: bool = True
    # MAST search
    hlsp: list = field(default_factory=lambda: ['SPOC'])
    cadence: int = 120
    bitmask: str = 'default'
    # TransitFit
    walks: int = 100
    slices: int = 10
    cutoff: float = 0.25
    window: float = 12
    nlive: int = 2000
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
    normalise: bool = True
    detrend: bool = True
    detrending_limits: list = None
    # Plotting
    plot: bool = True
    marker_color: str = 'dimgray'
    line_color: str = 'black'
    bin_data: bool = True
    binned_color: str = 'red'
    nprocs: int = 1
    # Mission selection
    mission: object = 'tess'
    jwst_instruments: list = None
    ldtk_uncertainty_multiplier: float = None
    error_scaling: bool = None
    external_curves: object = None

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

    def check_wfc3(self):
        '''
        Returns whether any external curve entry has `systematics: 'wfc3'`.

        Raises
        ------
        ValueError
            If one has, and the fit also has another mission or an entry without it:
            visits years apart need an ephemeris of their own (ADR 0011).
        '''
        from .missions.external import load_entries
        entries = load_entries(self.external_curves) if 'external' in self.missions else []
        wfc3 = [e.get('systematics') == 'wfc3' for e in entries]
        if any(wfc3) and (self.missions != ['external'] or not all(wfc3)):
            raise ValueError("Curves with systematics 'wfc3' have to be fitted on their own: "
                             "mission='external' and every entry with that systematics. "
                             'HST visits are years from TESS and JWST data, and a shared '
                             'ephemeris that nothing in the fit measures bends the geometry '
                             '(ADR 0010, ADR 0011). Fit them separately and compare.')
        return any(wfc3)

    def resolve(self):
        '''Fill in the defaults that depend on the missions.'''
        hst = self.check_wfc3()
        if self.detrending_limits is None:
            # TESS flux is in e-/s so large coefficients are needed. Multi-mission
            # fits median-normalise every curve to ~1, which needs tight limits;
            # loose ones let the detrending polynomial run away.
            self.detrending_limits = [[-1000, 1000]] if self.tess_only \
                else [[-1, 1]]
        if self.tess_only:
            if self.ldtk_uncertainty_multiplier is not None or self.error_scaling is not None:
                print('ldtk_uncertainty_multiplier and error_scaling only apply '
                      "when the mission includes 'jwst'; ignoring them.")
        else:
            if self.ldtk_uncertainty_multiplier is None:
                # the TransitFit paper inflates it for JWST and HST only
                self.ldtk_uncertainty_multiplier = 10. if 'jwst' in self.missions or hst \
                    else 1.
            if self.error_scaling is None:
                self.error_scaling = True
