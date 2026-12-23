"""
How many worker processes a run gets when the user does not say (ADR 0068).
"""
import multiprocessing
import os

LEFT_FREE = 2       # cores for the user's own work
MOST = 8            # the most that was tested; each process holds a batch's curves and samples in memory


def usable_cores():
    '''The number of cores this process may use: what a container or a queue allows where the system tells it, otherwise what the machine has.'''
    try:
        return len(os.sched_getaffinity(0)) or 1
    except (AttributeError, OSError):          # macOS and Windows do not say
        return os.cpu_count() or 1


def default_processes():
    '''The cores this process may use less LEFT_FREE, from 1 to MOST; 1 in a worker process of the user's own, which may not start others.'''
    if multiprocessing.current_process().daemon:
        return 1
    return min(max(usable_cores() - LEFT_FREE, 1), MOST)
