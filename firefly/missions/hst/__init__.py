"""
HST WFC3/IR G141 spatial-scan transits as a mission (ADR 0032): `mission.py` is the mission, `reduction.py` finds,
downloads and reduces the visits with Iraclis, and `systematics.py` is the WFC3 model of the TransitFit paper (Eq. 29).
"""
from .mission import HstMission
