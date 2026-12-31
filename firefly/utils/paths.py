"""
Locations of the data shipped inside the package.

Use DATA_DIR rather than a module's own __file__, so code can move between
subpackages. Run output goes to ./firefly_runs/ relative to the current directory and
is not defined here.
"""
import os

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data')
