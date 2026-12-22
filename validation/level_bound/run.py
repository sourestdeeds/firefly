"""
The runs that ADR 0062 lists. SMOKE=1 stops at TransitFit and prints the limits it would be given.

    python -I run.py fit   <code> <work folder> <planet> <keyword arguments as JSON>           # one fit of a planet
    python -I run.py plato <code> <plato.py of ADR 0059> <its store> <out> <n>                 # its planet n with level_bound=0.05 and the 10-minute exposure stated; read with `plato.py read <store> <out>` (as arm A)

<code> is a frozen checkout. Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and VECLIB_MAXIMUM_THREADS to 1.
"""
import importlib.util
import json
import os
import sys
import time


def smoke():
    import firefly.retrieval as retrieval

    def stop(*args, **kwargs):
        print('SMOKE', json.dumps({k: kwargs.get(k) for k in ('normalise_limits', 'detrending_limits', 'nlive', 'n_procs')}), 'exposures', os.environ.get('FIREFLY_EXPOSURES'), flush=True)
        os._exit(0)
    retrieval.run_retrieval = stop


def fit(code, folder, planet, kwargs):
    import firefly
    os.makedirs(folder, exist_ok=True)
    os.chdir(folder)
    began = time.time()
    firefly.firefly(planet, **{'nlive': 800, 'nprocs': 8, **json.loads(kwargs)})
    print(f'DRIVER DONE after {(time.time() - began) / 60:.1f} min', flush=True)


def plato(code, script, store, out, n):
    import firefly
    spec = importlib.util.spec_from_file_location('plato', script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    original = firefly.firefly
    firefly.firefly = lambda *args, external_curves, **kwargs: original(*args, external_curves=[{**e, 'exposure': 10} for e in external_curves], level_bound=0.05, **kwargs)
    module.run(code, store, out, 'A', int(n))


if __name__ == '__main__':
    what, *rest = sys.argv[1:]
    rest = [os.path.abspath(os.path.expanduser(r)) if r[:1] in '~/.' else r for r in rest]
    sys.path.insert(0, rest[0])
    import firefly
    assert firefly.__file__.startswith(rest[0]), firefly.__file__
    if os.environ.get('SMOKE'):
        smoke()
    {'fit': fit, 'plato': plato}[what](*rest)
