'''No test reads or writes the cache which the user's run folders share (ADR 0094).'''
import os

os.environ['FIREFLY_CACHE'] = 'off'       # before anything of Firefly is imported, and inherited by the processes tests start
