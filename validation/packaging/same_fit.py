"""The same small fit with every random stream fixed: dynesty asks numpy for an unseeded generator, which here is always the same one."""
import sys
sys.path.insert(0, sys.argv[1])
if __name__ == '__main__':
    import numpy as np
    real = np.random.default_rng
    np.random.default_rng = lambda seed=None: real(20261225 if seed is None else seed)
    import dynesty.utils, dynesty.dynesty
    for m in (dynesty.utils, dynesty.dynesty):
        if hasattr(m, 'get_random_generator'):
            m.get_random_generator = lambda seed=None: real(20261225 if seed is None else seed)
    np.random.seed(20261225)          # TransitFit shuffles the curves with numpy's own stream
    import firefly
    assert firefly.__file__.startswith(sys.argv[1]), firefly.__file__
    firefly.firefly('HAT-P-26 b', nlive=60, nprocs=1, seed=7)
