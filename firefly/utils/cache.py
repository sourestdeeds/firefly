'''
The cache of downloads which run folders share (ADR 0094): archive tables and the limb darkening files of LDTk. It is `.firefly` in the
user's home folder, on every system. FIREFLY_CACHE names another folder, and `off` or an empty value turns it off.
'''
import os
import shutil

VARIABLE = 'FIREFLY_CACHE'


def shared_dir():
    '''The folder shared between runs (str), or None if that is turned off.'''
    given = os.environ.get(VARIABLE)
    if given is not None:
        return None if given.strip().lower() in ('', 'off') else os.path.abspath(os.path.expanduser(given))
    return os.path.join(os.path.expanduser('~'), '.firefly')


def usable_dir(name, fallback):
    '''`<shared>/name`, made if need be, or `fallback` if nothing is shared or it cannot be written.'''
    shared = shared_dir()
    if shared is None:
        return fallback
    path = os.path.join(shared, name)
    try:
        os.makedirs(path, exist_ok=True)
    except OSError:
        return fallback
    return path if os.access(path, os.W_OK) else fallback


def copy(source, destination):
    '''
    Copy `source` to `destination` with its modification time, by which the age of a table is judged, never leaving half a file
    there. Returns True if it was done; a cache which cannot be read or written does not stop a run.
    '''
    part = f'{destination}.{os.getpid()}.tmp'
    try:
        os.makedirs(os.path.dirname(destination) or '.', exist_ok=True)
        shutil.copy2(source, part)
        os.replace(part, destination)
        return True
    except OSError:
        try:
            os.remove(part)
        except OSError:
            pass
        return False
