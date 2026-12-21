"""Resolve GitHub-style links in the Markdown input to Doxygen."""

from pathlib import Path
import re
import sys

text = Path(sys.argv[1]).read_text(encoding="utf-8")

# TOC_INCLUDE_HEADINGS is zero to keep headings out of the sidebar. Give just
# the linked sections anchors and let Doxygen find their generated pages.
for heading in ("Scattering packages", "Photon-conversion names"):
    anchor = heading.lower().replace(" ", "-")
    title = f"### {heading}\n"
    text = text.replace(title, f'<a id="{anchor}"></a>\n\n{title}')
    text = re.sub(rf"\]\([\w./-]+\.md#{anchor}\)", f"](@ref {anchor})", text)

# Doxygen looks up headers relative to the repository root, not the guide.
text = re.sub(r"\]\(\.\./([\w./-]+\.h(?:pp)?)\)", r"](@ref \1)", text)
sys.stdout.write(text)
