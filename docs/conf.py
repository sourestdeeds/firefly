"""Sphinx configuration of the Firefly documentation (ADR 0043)."""
import os
import re
import sys

sys.path.insert(0, os.path.abspath('..'))

project = 'Firefly'
author = 'Stephen Charles'
copyright = '2020 to 2026, Stephen Charles, Joshua Hayes and Eamonn Kerins (GPL-3.0)'


def _version():
    with open(os.path.join(os.path.dirname(__file__), '..', 'firefly', '__init__.py')) as f:
        return re.search(r"__version__ = '([^']+)'", f.read())[1]


release = version = _version()          # read from the source, so that building needs no import of the package for the number

extensions = [
    'myst_parser',
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    'sphinx.ext.napoleon',
    'sphinx.ext.viewcode',
    'sphinx.ext.intersphinx',
]

source_suffix = {'.md': 'markdown', '.rst': 'restructuredtext'}
root_doc = 'index'
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'adr/template.md', 'requirements.txt', 'reference-values.csv']

myst_enable_extensions = ['colon_fence', 'deflist', 'tasklist', 'attrs_inline', 'linkify', 'substitution']
myst_substitutions = {'release': release}
myst_heading_anchors = 3
myst_linkify_fuzzy_links = False

highlight_language = 'none'     # console output is plain text; python blocks are labelled
autodoc_member_order = 'bysource'
autodoc_default_options = {'members': True, 'show-inheritance': True}
autodoc_typehints = 'none'
napoleon_numpy_docstring = True
napoleon_google_docstring = False
autosummary_generate = False
# numpy-style parameter types are prose in these docstrings ('optional', "{'nasa', 'eu'}"), not classes to link
nitpick_ignore_regex = [('py:class', r'.*')]

intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'pandas': ('https://pandas.pydata.org/docs', None),
    'numpy': ('https://numpy.org/doc/stable', None),
}

html_theme = 'sphinx_rtd_theme'
html_title = f'Firefly {release}'
html_static_path = ['_static']
html_css_files = ['custom.css']
html_js_files = ['sidebar.js']
html_logo = '_static/stars.svg'      # flickering stars on the firefly's timings (validation/docs_banner/make_stars.py)
html_favicon = '_static/favicon.svg'
html_theme_options = {
    'navigation_depth': 2,
    'collapse_navigation': True,
    'sticky_navigation': True,
    'includehidden': True,
    'titles_only': False,
}
html_context = {
    'display_github': True,
    'github_user': 'sourestdeeds',
    'github_repo': 'firefly',
    'github_version': 'main',
    'conf_py_path': '/docs/',
}
