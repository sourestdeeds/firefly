"""
Python's global random stream, borrowed and given back.
"""
import random
from contextlib import contextmanager


@contextmanager
def seeded_random(seed):
    '''
    Within the block Python's global `random` is seeded with `seed` (TransitFit trims batches with it), and put
    back as it was on exit, so a seeded run does not change the random numbers of the caller. None changes nothing.
    '''
    if seed is None:
        yield
        return
    state = random.getstate()
    random.seed(int(seed))
    try:
        yield
    finally:
        random.setstate(state)
