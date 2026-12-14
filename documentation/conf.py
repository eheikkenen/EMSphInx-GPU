"""Sphinx configuration for the EMSphInx user guide."""

project = "EMSphInx"
author = "De Graef Group, Carnegie Mellon University"
copyright = "2019, " + author
version = release = "development"
master_doc = "index"
exclude_patterns = ["_build"]

html_theme = "classic"
htmlhelp_basename = project
man_pages = [("index", "emsphinx", "Diffraction pattern indexing", [author], 1)]
