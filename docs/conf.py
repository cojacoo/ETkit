"""Sphinx configuration; build with ``pip install -e .[docs]`` and ``make html`` in docs/."""
import os
import sys

sys.path.insert(0, os.path.abspath(".."))
import etkit

project = "ETkit"
author = "Conrad Jackisch; pyet: M. Vremec, R. A. Collenteur, S. Birk"
copyright = "2026, " + author
release = etkit.__version__

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinxcontrib.bibtex",
    "myst_nb",
    "numpydoc",
]
exclude_patterns = ["_build", "**.ipynb_checkpoints", "examples/src", "examples/README.md"]
root_doc = "index"

bibtex_bibfiles = ["etkit_references.bib"]
bibtex_reference_style = "author_year"
autosummary_generate = True
autodoc_default_options = {"members": True}
numpydoc_show_class_members = False
suppress_warnings = ["mystnb.unknown_mime_type", "myst.xref_missing"]   # plotly is shown from its HTML; links to files outside docs
nb_execution_mode = "off"        # the notebooks are committed with their results
myst_enable_extensions = ["dollarmath"]
myst_heading_anchors = 3

html_theme = "pydata_sphinx_theme"
html_static_path = ["_static"]
html_logo = "_static/logo.png"
