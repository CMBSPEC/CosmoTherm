# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

"""Build the guides and API reference from the installed Python interface."""

from pathlib import Path
import re
import tomllib

ROOT = Path(__file__).resolve().parents[2]
with (ROOT / "pyproject.toml").open("rb") as metadata:
    release = tomllib.load(metadata)["project"]["version"]

project = "CosmoTherm"
author = "The CosmoTherm contributors"
extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.napoleon"]
autodoc_member_order = "alphabetical"
autodoc_typehints = "signature"
autodoc_typehints_format = "short"
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build"]
myst_enable_extensions = ["dollarmath", "amsmath"]
myst_heading_anchors = 3
html_theme = "sphinx_rtd_theme"
html_title = "CosmoTherm Python documentation"
templates_path = ["_templates"]
# Default for the separate preview in Documentation/_build/html/.
# build_website.py sets the link for the combined site's python/ directory.
html_context = {"cpp_documentation_url": "../../html/index.html"}


def parameter_defaults_and_result_docs(app, what, name, obj, options, lines):
    """Show live parameter defaults and avoid repeating the console output list."""
    import cosmotherm as ct

    parameter_classes = {
        "cosmotherm." + cls: getattr(ct, cls)
        for cls in ("SolverParameters", "CosmologyParameters", "HeatingParameters", "FHParameters")
    }
    parent, _, attribute = name.rpartition(".")
    if parent in parameter_classes and isinstance(obj, property):
        value = getattr(parameter_classes[parent](), attribute)
        lines.extend(["", f"Default: ``{value!r}``."])
    if what == "class" and obj in (ct.CTSolution, ct.FHSolution) and "Outputs:" in lines:
        # help(result) has a compact list; autodoc renders the methods below it.
        del lines[lines.index("Outputs:"):]


def public_api_signature(app, what, name, obj, options, signature, return_annotation):
    """Use public type names for both Python and pybind11 signatures."""
    def clean(annotation):
        if annotation is None:
            return None
        annotation = re.sub(r"\bcosmotherm\.(?:_core\.|fh\.)?", "", annotation)
        annotation = re.sub(r"\b(?:typing\.)?SupportsInt\b", "int", annotation)
        # pybind11's generic object annotations carry no useful type information.
        return re.sub(r": object(?=\s*[=,)])", "", annotation)

    return clean(signature), clean(return_annotation)


def setup(app):
    app.connect("autodoc-process-docstring", parameter_defaults_and_result_docs)
    app.connect("autodoc-process-signature", public_api_signature)
