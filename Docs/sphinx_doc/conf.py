# Sphinx configuration for the FLUME documentation.
#
#     sphinx-build -W --keep-going -b html Docs/sphinx_doc Docs/sphinx_doc/_build/html

project = "FLUME"
author = "FLUME and ERF developers"
copyright = (
    "2022, The Regents of the University of California, through Lawrence Berkeley National "
    "Laboratory, Lawrence Livermore National Laboratory, Argonne National Laboratory and "
    "Alliance for Energy Innovation, LLC"
)
version = ""
release = ""
language = "en"

extensions = [
    "sphinx.ext.mathjax",
    "sphinx_copybutton",
    "sphinx_design",
]

master_doc = "index"
source_suffix = ".rst"
exclude_patterns = ["_build"]

# Number figures and tables, so they can be cited with :numref:`label`.
numfig = True
numfig_format = {"figure": "Figure %s", "table": "Table %s", "code-block": "Listing %s"}

html_theme = "furo"
html_title = "FLUME"
html_static_path = ["_static"]
html_css_files = ["flume.css"]
html_theme_options = {
    "source_repository": "https://github.com/erf-model/FLUME/",
    "source_branch": "development",
    "source_directory": "Docs/sphinx_doc/",
    "navigation_with_keys": True,
    "light_css_variables": {
        "color-brand-primary": "#1f5f99",
        "color-brand-content": "#1f5f99",
    },
    "dark_css_variables": {
        "color-brand-primary": "#6fb1e8",
        "color-brand-content": "#6fb1e8",
    },
}
