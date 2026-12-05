"""Preprocessing for FLUME: the modules behind the command-line tools of
tools/ (prepare_rasters.py, prepare_rain.py, prepare_site.py and the others).

They write the files FLUME reads (Docs/sphinx_doc/InputFiles.rst) on the
grid of a run (grid: the grid and the ESRI ASCII reader and writer), and
read its output back. tools/README.md, section Files, lists every module
and command. Every check that fails raises PrepError with a message that
names the option or the file.
"""
from .grid import Grid, PrepError, read_asc, write_asc  # noqa: F401
