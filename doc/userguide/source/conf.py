"""Sphinx configuration for the Detran user guide."""

from __future__ import annotations

import os
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
DETRAN_ROOT = HERE.parents[3]


def _prepend_existing_paths(paths):
    for path in reversed([Path(p).expanduser() for p in paths if p]):
        if path.exists():
            sys.path.insert(0, str(path.resolve()))


_prepend_existing_paths(
    [
        os.environ.get("PYDETRAN_DOCS_PATH"),
        DETRAN_ROOT / "pydetran",
        DETRAN_ROOT / "install" / "python",
        DETRAN_ROOT / "install-petsc-release" / "python",
        DETRAN_ROOT / "install-petsc" / "python",
    ]
)


# -- Project information -----------------------------------------------------

project = "Detran"
author = "Jeremy Roberts"
copyright = "2013-2026, Jeremy Roberts"
release = os.environ.get("DETRAN_DOCS_VERSION", "dev")
version = release


# -- General configuration ---------------------------------------------------

needs_sphinx = "7.0"
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
]

source_suffix = {".rst": "restructuredtext"}
master_doc = "index"
root_doc = "index"
exclude_patterns = []
pygments_style = "sphinx"
toc_object_entries = False

autodoc_member_order = "bysource"
autoclass_content = "both"
autodoc_typehints = "description"
autosummary_generate = False
napoleon_google_docstring = True
napoleon_numpy_docstring = True


# -- HTML output -------------------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 4,
}
html_title = "Detran Documentation"
html_short_title = "Detran"
html_static_path = []
htmlhelp_basename = "Detrandoc"


# -- LaTeX and manual page output -------------------------------------------

latex_documents = [
    ("index", "Detran.tex", "Detran Documentation", author, "manual"),
]

man_pages = [
    ("index", "detran", "Detran Documentation", [author], 1),
]
