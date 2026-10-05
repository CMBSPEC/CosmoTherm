Building and maintaining the documentation
============================================================

Local preview
-------------

Use Python 3.12 or newer and the compiler and libraries listed in
:doc:`installation`. From the repository root, install the Python interface
and documentation dependencies in a separate environment:

.. code-block:: sh

   python3 -m venv .venv-docs
   git submodule update --init --recursive
   .venv-docs/bin/python -m pip install -r Documentation/sphinx/requirements.txt
   .venv-docs/bin/python -m pip install .
   .venv-docs/bin/python -m sphinx -W --keep-going -b html Documentation/sphinx Documentation/_build/html

Open ``Documentation/_build/html/index.html`` in a browser. Warnings fail the
build so broken document references are caught before publication. Sphinx imports
the installed Python interface to read its API docstrings; it does not run any
simulations. After changing bindings or Python docstrings, reinstall with
``.venv-docs/bin/python -m pip install --force-reinstall --no-deps .`` before
rebuilding the site.

Editing pages
-------------

Sphinx sources live in ``Documentation/sphinx/``. Both reStructuredText and
Markdown (through MyST) are supported. Add new pages to a toctree in
``index.rst`` so readers can find them in the navigation.

Edit Python installation instructions in ``installation.md``. The repository
README points Python users to that page and keeps the C++ executable's
build instructions separate. The runfile page includes
``runfiles/Runfile_Guide.md``; edit the
guide there. The tutorial page directs users to the notebooks included in their
clone under ``python notebooks/``.

Keep generated HTML and documentation environments out of Git. Internal plans
and the existing generated Doxygen directory are outside the Sphinx source
directory and are not published by this build.

Read the Docs
-------------

The repository's ``.readthedocs.yaml`` selects Python 3.12, obtains the pybind11
submodule, installs the compiler and libraries, builds the Python package and
runs Sphinx with warnings treated as errors.
After committing and pushing these files, import the repository into Read the
Docs, select the branch containing this configuration, and trigger its first
build. Repository access and the hosted project must be configured in the
Read the Docs account; adding the configuration alone does not publish a site.

See the `Read the Docs configuration reference
<https://docs.readthedocs.com/platform/stable/config-file/v2.html>`_ for hosting
options.

Functions and objects
---------------------

The :doc:`api/index` pages read docstrings with Sphinx autodoc. Edit descriptions
of C++ objects in ``python/CT_python_bindings*.h`` and
``python/CT_python_bindings.cpp``, next to their pybind11 definitions. Edit Python
function and class docstrings in ``python/cosmotherm/``. Use NumPy-style
``Parameters`` and ``Returns`` sections for functions; Sphinx's Napoleon
extension formats them for the website.

The pages under ``api/`` select and group the public objects. Parameter defaults
are read from fresh objects during the build, so they follow the code. Add a new
public object to the appropriate API page when exposing it through
``cosmotherm.__init__``. Keep scientific explanations in the parameter guide and
worked examples in the tutorials.

See the `Sphinx autodoc documentation
<https://www.sphinx-doc.org/en/master/usage/extensions/autodoc.html>`_ for the
directives used by these pages.

The C++ API, architecture and developer guide belong in the separate Doxygen
site. Build it from the repository root with
``doxygen Documentation/Doxyfile``; the configuration uses repository-relative
paths. Once hosting locations are chosen, add reciprocal links
between the Sphinx and Doxygen sites. The architecture and developer guide can
remain in Doxygen.
