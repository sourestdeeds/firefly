"""Ask an archive again when it does not answer: MAST's server sometimes fails for a moment."""
import time


def asked(call, *args, attempts=3, name='MAST', **kwargs):
    '''
    What `call(*args, **kwargs)` returns, trying up to `attempts` times with a pause of 5 s, then 10 s, after a failure and a line that says so. `name` is who is asked.
    The last error is raised if every attempt fails.
    '''
    for attempt in range(attempts):
        try:
            return call(*args, **kwargs)
        except Exception as e:
            if attempt == attempts - 1:
                raise
            print(f'{name} query attempt {attempt + 1}/{attempts} failed: {e}')
            time.sleep(5 * (attempt + 1))
