"""
Numbers that a JSON file can hold.
"""
import math


def finite(value):
    '''
    `value` (nested dicts and lists of plain values) with every NaN and infinity as None. Python writes those as NaN and Infinity, which are
    not JSON, so that other readers refuse the whole file. Returns a new object.
    '''
    if isinstance(value, dict):
        return {k: finite(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [finite(v) for v in value]
    if isinstance(value, float) and not math.isfinite(value):       # numpy's float64 is a float
        return None
    return value
