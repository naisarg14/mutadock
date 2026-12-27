# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

# Make both source packages importable during the build.
sys.path.insert(0, os.path.abspath("../src"))

# -- Project information -----------------------------------------------------

project = "MutaDock"
copyright = "2026, Naisarg Patel"
author = "Naisarg Patel"

# Read the version from the installed package rather than restating it here,
# which had already drifted (conf.py said 2.2.2 while the package was 2.3.0).
try:
    from importlib.metadata import version as _pkg_version

    release = _pkg_version("mutadock")
except Exception:  # not installed, e.g. a bare `sphinx-build` from a checkout
    release = "0.0.0"
version = ".".join(release.split(".")[:2])

# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",  # Pull docstrings from source
    "sphinx.ext.napoleon",  # Support Google-style (Args/Returns/Raises) docstrings
    "sphinx.ext.viewcode",  # Add [source] links to API pages
    "sphinx.ext.intersphinx",  # Cross-reference to Python stdlib docs
]

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
}

# autodoc settings
autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
    "member-order": "bysource",
}
autodoc_typehints = "description"  # Render type hints in the description section
autodoc_typehints_description_target = "documented"

# PyRosetta is installed by pyrosetta_installer, not pip, so it can never be
# present on a Read the Docs builder -- and predict_ddG does `from pyrosetta
# import *` at module level, which takes the whole mutation package down with
# it. The Vina bindings have Linux-x86_64-only wheels. Mock both so autodoc
# can import the modules and read their docstrings.
autodoc_mock_imports = [
    "pyrosetta",
    "vina",
]

# napoleon settings (match the Google-style used in the codebase)
napoleon_google_docstring = True
napoleon_numpy_docstring = False
napoleon_include_init_with_doc = True
napoleon_attr_annotations = True

# templates_path intentionally omitted: there is no docs/_templates
# directory, and naming a missing one warns on every build.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# -- Options for HTML output -------------------------------------------------

html_theme = "alabaster"
html_theme_options = {
    "description": "Mutation analysis and multi-receptor docking toolkit",
    "github_user": "naisarg14",
    "github_repo": "mutadock",
    "fixed_sidebar": True,
}
