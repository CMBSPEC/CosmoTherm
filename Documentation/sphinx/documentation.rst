Building and maintaining the documentation
============================================================

Local preview
-------------

Use Python 3.12 or newer. From the repository root, create a separate environment
and install the documentation dependencies:

.. code-block:: sh

   python3 -m venv .venv-docs
   .venv-docs/bin/python -m pip install -r Documentation/sphinx/requirements.txt
   .venv-docs/bin/python -m sphinx -W --keep-going -b html Documentation/sphinx Documentation/_build/html

Open ``Documentation/_build/html/index.html`` in a browser. Warnings fail the
build so broken document references are caught before publication. The build
does not require the CosmoTherm extension, C++ compiler or simulation libraries.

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

The repository's ``.readthedocs.yaml`` selects Python 3.12, installs the
documentation requirements and runs Sphinx with warnings treated as errors.
After committing and pushing these files, import the repository into Read the
Docs, select the branch containing this configuration, and trigger its first
build. Repository access and the hosted project must be configured in the
Read the Docs account; adding the configuration alone does not publish a site.

See the `Read the Docs configuration reference
<https://docs.readthedocs.com/platform/stable/config-file/v2.html>`_ for hosting
options.

API reference
-------------

This initial Sphinx site covers Python installation, runfile settings and running
the tutorials locally. Python API reference generation is a future addition.

The C++ API, architecture and developer guide belong in the separate Doxygen
site. ``Documentation/Doxyfile`` is its legacy configuration and contains
machine-specific paths. Once hosting locations are chosen, add reciprocal links
between the Sphinx and Doxygen sites. The architecture and developer guide can
remain in Doxygen.
