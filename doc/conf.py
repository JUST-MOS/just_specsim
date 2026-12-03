"""Build the bilingual guides without loading the simulation stack."""
from pathlib import Path
from runpy import run_path

project = "just_specsim"
copyright = "2014-2026, DESI Collaboration and JUST Collaboration"
version = release = run_path(
    str(Path(__file__).resolve().parents[1] / "py/just_specsim/_version.py")
)["__version__"]

master_doc = "index"
exclude_patterns = ["_build"]
html_theme = "sphinx_rtd_theme"
