"""Build the user guides without importing the native CosmoTherm extension."""

from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[2]
with (ROOT / "pyproject.toml").open("rb") as metadata:
    release = tomllib.load(metadata)["project"]["version"]

project = "CosmoTherm"
author = "The CosmoTherm contributors"
extensions = ["myst_parser"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build"]
myst_enable_extensions = ["dollarmath", "amsmath"]
myst_heading_anchors = 3
html_theme = "sphinx_rtd_theme"
html_title = "CosmoTherm python documentation"
