# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'ccAFv2'
copyright = 'Christopher Plaisier'
author = 'Christopher Plaisier'
release = '2.0'


# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ['myst_parser', 'autodoc2']

autodoc2_packages = [
        '../ccAFv2'
        ]

autodoc2_module_all_regexes = [r"ccAFv2"]
#autodoc2_hidden_regexes = [r"ccAFv2\.ccAFv2"]
autodoc2_hidden_objects = {"private", "dunder", "inherited"}

templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
