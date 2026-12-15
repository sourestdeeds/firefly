"""
The telescopes Firefly can fit. Register new ones here.
"""
from .base import FilterSet, Mission
from .cheops import CheopsMission
from .external import ExternalMission
from .hst import HstMission
from .jwst import JwstMission
from .kepler import K2Mission, KeplerMission
from .tess import TessMission

# Missions are fetched in this order, whatever order the user names them in
MISSIONS = {m.name: m for m in (TessMission, JwstMission, HstMission, KeplerMission, K2Mission, CheopsMission, ExternalMission)}
