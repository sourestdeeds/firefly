import sys
SNAP = 'REPLACE-WITH-A-CLONE-OF-FIREFLY'
sys.path.insert(0, SNAP)
import firefly
assert firefly.__file__.startswith(SNAP) and firefly.__version__ == '0.33.0', (firefly.__file__, firefly.__version__)
if __name__ == '__main__':
    from firefly import firefly as fit
    fit('wasp43b', curve_sample=0.25, seed=43, nlive=500, nprocs=2)
