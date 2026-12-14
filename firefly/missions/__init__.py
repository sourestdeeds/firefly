"""
The telescopes Firefly can fit. Register new ones here.
"""
from .base import FilterSet, Mission
from .external import ExternalMission
from .hst import HstMission
from .jwst import JwstMission
from .tess import TessMission

# Missions are fetched in this order, whatever order the user names them in
MISSIONS = {m.name: m for m in (TessMission, JwstMission, HstMission, ExternalMission)}
