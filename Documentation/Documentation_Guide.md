# Documentation guide

CosmoTherm's website combines Markdown guides with a C++ reference generated from
source comments by Doxygen. Update the relevant documentation whenever you change
the code, and add explanations where working with it reveals a gap.

## Where information belongs

| Information | Where to write it |
|---|---|
| Installation and first steps | [README](../README.md), which is also the website home page. |
| Adding parameters, source terms and compiled files | [Developers guide](Developers_Guide.md). |
| Module responsibilities, dependencies and execution flow | [Architecture](ARCHITECTURE.md), or a module guide for a longer explanation. |
| Runfile settings: meaning, allowed values, defaults and sensible ranges | The [runfile guide](../runfiles/Runfile_Guide.md) for explanations; `runfiles/parameters-ref.ini` for assignments, option lists and short practical notes. |
| Maintaining examples and organising research runfiles | [Runfile guide](../runfiles/Runfile_Guide.md). |

For comments in the code:

- **Put Doxygen documentation in the header (`.h` or `.hpp`) whenever possible**,
  beside the declarations. If there is no corresponding header, document it in
  the source file, as for `CosmoTherm.cpp`.
- **Do not repeat the runfile reference's explanations of runfile keys.** Refer to
  the key when needed to connect it to the code.
- **Use ordinary comments in the `.cpp` to explain how the implementation works**
  where this needs explanation. These are for someone reading the code, not for
  Doxygen; use `//` or `/* ... */` rather than Doxygen comment blocks.

## Comment style

Write in plain language. Start with what the function, class or file does, then
explain anything a reader needs to use it correctly: units, normalisation,
assumptions, validity limits, modified arguments or files written. Avoid restating
what is already clear from the name and signature.

Use `/** ... */` blocks before declarations and `///<` for short field comments.
Give each documented field its own declaration and comment. For example, avoid
combining two fields like this:

```cpp
double z_start, z_end;  ///< Initial and final redshift.
```

That trailing comment documents `z_end`, not both fields. Write instead:

```cpp
double z_start;  ///< Initial redshift.
double z_end;    ///< Final redshift.
```

These examples illustrate the syntax; fields that simply store runfile keys do
not need to repeat the runfile reference's descriptions.

**The opening sentence is the preview.** With our Doxygen settings, the first
sentence of a `/** ... */` comment becomes the brief description shown beside
the function or member name in the page's summary list. The remaining text appears
in its detailed documentation. It is the first **sentence**, not necessarily the
first source line, so keep it short and end it with a full stop.

For example, this illustrative comment for `Cosmos::H()` gives a short summary
followed by the additional detail:

```cpp
/**
 * Hubble expansion rate at a given redshift.
 *
 * Uses an injected expansion history if one was set with init_Hubble().
 *
 * @param z Redshift.
 * @return Expansion rate in inverse seconds.
 * @see init_Hubble()
 */
double H(double z);
```

The preview reads "Hubble expansion rate at a given redshift." The explanation
of the injected history and the parameter and return information appear in the
details. Our configuration does not repeat the brief at the start of the details.

You can also mark the summary explicitly with `@brief`, followed by a blank line
before the detailed explanation. Use `@param`, `@return` and `@see` where they add
useful information.

- Use `@file` for the file overview, following the header-first rule above.
- Name a runfile key when it differs from the C++ member name. Explain shared
  prefixes, such as `FH:`, once for the relevant group of settings.
- Cite the paper and, where helpful, the equation behind a physical model. State
  conventions and distinguish verified behaviour from an uncertain interpretation.
- Keep existing author acknowledgements. Do not add "last modified" dates or
  lists of past changes to Doxygen comments; Git records the edits.

### Grouping related functions

When several functions share an explanation, use a named Doxygen group. This
gives them a heading and a shared description in the generated reference. We
already use these blocks in `frequency_hierarchy_module/freq_hierarchy.hpp`,
for example for "Line-of-sight sources" and "Access to the ODE system".

The pattern looks like this (a shortened example from the line-of-sight group):

```cpp
/**
 * @name Line-of-sight sources
 * Source terms integrated along the line of sight in a power-spectrum run.
 * These return zero unless the derived system overrides them.
 */
///@{
virtual double get_j_00_source(PS_request) { return 0.0; }
virtual double get_j_10_source(PS_request) { return 0.0; }
///@}
```

`@name` supplies the heading; `@{` starts the group and `@}` ends it. Put the
shared explanation in the group comment, and add individual function comments
only where there is something more to explain. Always close the group after
the intended members so unrelated declarations are not included.

See the [Doxygen grouping guide](https://www.doxygen.nl/manual/grouping.html)
for more detail.

The [Doxygen comment reference](https://www.doxygen.nl/manual/docblocks.html)
describes the available comment forms.

## Markdown pages and links

Markdown pages can live where they are useful: the README at the repository root,
general guides in `Documentation/`, and module-specific explanations alongside
the code. Doxygen finds `.md` files throughout the repository automatically,
except for files and directories excluded in `Documentation/Doxyfile`. There is
no need to register each new page or add Doxygen commands to it; rebuild the site
to include it.

Python guide pages under `Documentation/sphinx/` belong to the Sphinx site and
are excluded from Doxygen. Internal planning notes and the archived build guide
are also excluded.

To link to another page, use an ordinary Markdown link. For example, in the README:

```markdown
[Architecture](Documentation/ARCHITECTURE.md)
```

The path is relative to the file containing the link. From this guide, which is
already in `Documentation/`, the same link is `[Architecture](ARCHITECTURE.md)`.
Writing only the filename in backticks does not reliably link to the page's
contents. No additional Doxygen syntax is needed for these links.

## Build the documentation sites locally

To build the complete website with links between the C++ and Python documentation,
use your usual Python environment with CosmoTherm and the dependencies in
`Documentation/sphinx/requirements.txt` installed. Doxygen and Graphviz must also
be installed. From the repository root, run:

```sh
python Documentation/build_website.py
```

Open `Documentation/html/index.html`. The **Python documentation** link opens
the Python guides; their sidebar has a **C++ documentation** link back. Both
sites keep their current themes. The complete website is in `Documentation/html/`,
with the Python pages in its `python/` subfolder. This layout can be hosted as
one static website, including under a repository path such as `/CosmoTherm/`.
The build also copies the maintained `.ini` files into the site's `runfiles/`
folder so the homepage links provide the example inputs.
Building locally does not publish it.
The complete build recreates the generated `Documentation/html/` folder so
pages removed from the documentation do not remain in the website.

### Building the sites separately

Install Doxygen and Graphviz. Graphviz provides `dot`, the program Doxygen calls
automatically to draw dependency and class diagrams. 

The current layout and HTML header were generated with Doxygen
1.16.0. You do not need to compile CosmoTherm to build its documentation.

From the repository root, run:

```sh
doxygen Documentation/Doxyfile
```

Open `Documentation/html/index.html` in your browser. Re-run the command after
editing documentation, then refresh the page. The generated files are ignored by
Git; edit the Markdown, source comments or configuration rather than the HTML.

To also build the Python documentation, use your usual Python environment with
CosmoTherm installed. Install the documentation dependencies listed in
`Documentation/sphinx/requirements.txt`, then run from the repository root:

```sh
python -m sphinx -W --keep-going -b html Documentation/sphinx Documentation/_build/html
```

Open `Documentation/_build/html/index.html` for the separate Python preview.
Use the complete build above to refresh the Python pages linked from Doxygen.
For more about updating the Python pages, see the
[Python documentation guide](sphinx/documentation.rst).

For ordinary documentation changes, edit the Markdown or source comments and
rebuild. The files below are for maintaining the website itself; you normally
only edit them when changing how the site is built or presented.

| File | What it controls |
|---|---|
| `Documentation/Doxyfile` | The main build configuration: which source and Markdown files Doxygen reads or excludes, what it shows (for example, private members or diagrams), which page is the home page, and where it saves the generated website. |
| `Documentation/DoxygenLayout.xml` | Which navigation entries appear, such as Files and Classes, and the order of sections on reference pages—for example, placing the detailed description before the dependency graph. |
| `Documentation/header.html` | The HTML template used at the top of every page. It places the project title and description and loads the styles and scripts, including the light/dark-mode switch. The title text itself is set in `Doxyfile`. |
| `Documentation/doxygen-awesome.css` | The visual theme: colours, fonts, spacing, tables and other appearance details. It changes how the pages look. |

`Doxyfile` is intended to be read and edited directly: its settings have comments
explaining their purpose. `DoxygenLayout.xml` is longer because it contains the
layout generated by Doxygen, with a few custom changes. Start with its
**LOCAL CHANGES** comment, which explains exactly what was changed and why;
you do not need to understand the whole XML file to adjust one section.

The header and stylesheet need some familiarity with HTML and CSS. An AI assistant
can help edit these files or the layout, but none is an AI-only file or requires
an AI tool. Their comments are there to help whoever maintains the website.

## Check your changes

Before committing, rebuild and open the pages you changed. Check that comments
attach to the intended declarations, summaries are useful, links reach the right
pages, and code blocks, tables and diagrams render correctly. A successful build
alone does not establish this.

Investigate new warnings. The current build already warns about
`RF_Lam2s1sH`, whose declaration is in the excluded Recfast++ code, and skips the
large included-by graphs for `Cosmos.h` and `routines.h`. These existing warnings
do not prevent the site from building.

## Publishing the website — open

The website has not been published yet. How and where to publish it is still
to be decided; instructions will be added once those decisions are made.
