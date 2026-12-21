# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

"""Build the linked Doxygen and Sphinx sites using the current Python environment."""

from pathlib import Path
import os
import re
import shutil
import subprocess
import sys


def copy_runfiles(root, site):
    """Include the maintained runfiles linked from the homepage."""
    destination = site / "runfiles"
    destination.mkdir(parents=True, exist_ok=True)
    source = root / "runfiles"
    for folder in (source, source / "FH-examples", source / "pytest"):
        for runfile in folder.glob("*.ini"):
            target = destination / runfile.relative_to(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(runfile, target)


def copy_notebooks(root, site):
    """Copy notebook downloads and map their Markdown links to the built paths."""
    notebooks = sorted((root / "example_notebooks").glob("*.ipynb"))
    notebooks.append(root / "runfiles/pytest/pytest.ipynb")
    links = {}
    for notebook in notebooks:
        relative = notebook.relative_to(root)
        target = site / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(notebook, target)
        for source in (notebook.name, relative.as_posix(), "../" + relative.as_posix()):
            links[source] = relative.as_posix()
    return links


def main():
    root = Path(__file__).resolve().parents[1]
    site = root / "Documentation/html"
    # Doxygen leaves obsolete pages behind; rebuild the generated site from scratch.
    if site.exists():
        shutil.rmtree(site)
    subprocess.run(["doxygen", "Documentation/Doxyfile"], cwd=root, check=True)
    subprocess.run(
        [
            sys.executable, "-m", "sphinx", "-W", "--keep-going", "-b", "html",
            "-A", "cpp_documentation_url=../index.html",
            "Documentation/sphinx", "Documentation/html/python",
        ],
        cwd=root,
        check=True,
    )
    # Source links remain useful on GitHub; in the built site they open Sphinx pages.
    python_pages = {
        "Documentation/sphinx/installation.md": "installation.html",
        "Documentation/sphinx/documentation.rst": "documentation.html",
        "Documentation/sphinx/tutorials.rst": "tutorials.html",
        "sphinx/documentation.rst": "documentation.html",
    }
    notebook_links = copy_notebooks(root, site)

    # Doxygen links "More..." to #details even for types with only a brief description.
    def details_link(match):
        target = site / match[1]
        if 'id="details"' in target.read_text(encoding="utf-8"):
            return match[0]
        return f'href="{target.name}"'

    for page in site.glob("*.html"):
        html = page.read_text(encoding="utf-8")
        html = re.sub(r'href="((?:class|struct)\w+\.html)#details"', details_link, html)
        for source, destination in python_pages.items():
            target = os.path.relpath(site / "python" / destination, page.parent)
            html = html.replace(f'href="{source}"', f'href="{target}"')
        for source, destination in notebook_links.items():
            html = html.replace(f'href="{source}"', f'href="{destination}"')
        page.write_text(html, encoding="utf-8")
    copy_runfiles(root, site)
    # Keep figure downloads available at the paths used by the Markdown pages.
    shutil.copytree(root / "Documentation/flowchart", site / "flowchart", dirs_exist_ok=True)
    (site / ".nojekyll").touch()
    print(f"Open {site / 'index.html'} in a browser to preview the complete site.")


if __name__ == "__main__":
    main()
