Updating the Python documentation
=================================

This page explains where to edit the Python documentation and how to preview it.
For the complete website, C++ comments and Read the Docs publishing instructions,
see the `main documentation guide
<https://github.com/CMBSPEC/CosmoTherm/blob/main/Documentation/Documentation_Guide.md>`_.

Where to edit
-------------

The files under ``Documentation/sphinx/`` define the Python documentation pages:

* **Home page and navigation:** ``index.rst``. Its page lists (``toctree`` blocks)
  determine what appears in the sidebar.
* **Installation:** ``installation.md``.
* **Tutorial listing and instructions:** ``tutorials.rst``.
* **API page introductions and lists of documented objects:** ``api/index.rst``,
  ``api/parameters.rst``, ``api/solvers.rst``, ``api/results.rst`` and
  ``api/files.rst``.
* **This contributor guide:** ``documentation.rst``.
* **Runfile page:** ``runfiles.md`` includes ``runfiles/Runfile_Guide.md`` from
  the repository root. Edit that shared guide to change the explanations.

Some page content comes from elsewhere in the repository:

* **Tutorial cells and examples:** notebooks in ``example_notebooks/``.
  The manual Python/C++ comparison is in ``runfiles/pytest/pytest.ipynb``.
* **Descriptions of Python objects implemented in C++:** docstrings in
  ``python/CT_python_bindings.cpp`` and ``python/CT_python_bindings_*.h``.
* **Descriptions of Python objects implemented in Python:** docstrings in
  ``python/cosmotherm/fh.py``, ``results.py`` and ``output_files.py``.
  ``python/cosmotherm/__init__.py`` defines which objects the package exposes.

The API pages collect descriptions from the installed CosmoTherm package, so
change the docstring in the code to change a function or class description.

For build or appearance changes, ``conf.py`` controls Sphinx settings,
``requirements.txt`` lists its Python dependencies, and ``_templates/layout.html``
adds the sidebar link to the C++ section. The main documentation guide covers
the complete-site build and Read the Docs configuration.

Preview your changes
--------------------

Run these commands from the main CosmoTherm folder, using a Python environment
with Python 3.12 or newer and CosmoTherm installed (see :doc:`installation`).
Install the documentation dependencies once:

.. code-block:: sh

   python -m pip install -r Documentation/sphinx/requirements.txt

If you edited descriptions in the bindings or Python package, reinstall
CosmoTherm before building:

.. code-block:: sh

   python -m pip install .

Build the Python pages:

.. code-block:: sh

   python -m sphinx -W --keep-going -b html Documentation/sphinx Documentation/_build/html

Open ``Documentation/_build/html/index.html`` in a browser and check the pages
you changed. Re-run the build and refresh after further edits. Fix any warnings
reported by Sphinx.

This preview builds only the Python section. To check the complete website and
the links between its C++ and Python sections, follow the main documentation
guide. Neither preview publishes anything or runs simulations.

Adding a page or a Python object
--------------------------------

For a new guide page, create a ``.md`` or ``.rst`` file in
``Documentation/sphinx/``. Add its name to a page list (``toctree``) in
``index.rst`` so it appears in the navigation.

For a new public function or class exported by ``cosmotherm.__init__``, add an
entry to the appropriate reference page in ``Documentation/sphinx/api/``.
Follow the existing docstring style, including ``Parameters`` and ``Returns``
where useful. Parameter defaults are read from the code during the build.

How changes reach the website
-----------------------------

The repository is connected to Read the Docs. Its ``latest`` documentation
follows ``main``. A build is the process that turns the documentation sources
into website pages.

1. Commit your edited source files and open a pull request. A repository
   administrator reviews and merges it into ``main``.
2. Read the Docs fetches that revision and uses ``.readthedocs.yaml`` to build
   both the C++ and Python sections.
3. After the build succeeds, visit the `latest Python documentation
   <https://cosmotherm.readthedocs.io/en/latest/python/index.html>`_ and check
   that your edits appear correctly. If they do not appear, ask a Read the Docs
   maintainer to check the build result.

You do not upload the HTML from your local preview or commit it to Git.
Read the Docs generates its own copy from the committed sources.

Contributing and automatic publishing after a merge do not require a Read the
Docs account. Manual rebuilds, version activation and project settings require
Read the Docs maintainer access, which is separate from GitHub repository
permissions. See `Read the Docs maintainer access
<https://github.com/CMBSPEC/CosmoTherm/blob/main/Documentation/Documentation_Guide.md#read-the-docs-maintainer-access>`_
for managing that access.

The ``stable`` documentation describes the newest official release, currently
CosmoTherm v4.0. Changes pushed to ``main`` update ``latest``; they do not change
``stable`` until they are included in the release tag used for that manual.
For the difference between these names and how to keep manuals for older
releases, see `Keep manuals for released versions
<https://github.com/CMBSPEC/CosmoTherm/blob/main/Documentation/Documentation_Guide.md#keep-manuals-for-released-versions-maintainers>`_.
