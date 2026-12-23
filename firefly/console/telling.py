"""
What a fit that runs in a queue is doing now, for the queue to show (ADR 0069): the text its own pinned line would have, written to the file that FIREFLY_STATUS names. Nothing without that variable.
"""
import os
import time

STATUS = 'FIREFLY_STATUS'
EVERY = 1.0             # seconds between two writes
_last = [0.0]


def tell(text, now=False):
    '''Write `text`, a string or a function that gives it, for the queue: at most every EVERY seconds unless `now`. A write that fails is given up: a fit never stops for its progress.'''
    path = os.environ.get(STATUS)
    if not path or (not now and time.monotonic() - _last[0] < EVERY):
        return
    _last[0] = time.monotonic()
    try:
        with open(f'{path}.part', 'w', encoding='utf-8') as f:
            f.write(text() if callable(text) else text)
        os.replace(f'{path}.part', path)
    except OSError:
        pass


def last_told(path):
    '''What was last written to `path`, '' if nothing was.'''
    try:
        with open(path, encoding='utf-8') as f:
            return f.read().strip()
    except OSError:
        return ''
