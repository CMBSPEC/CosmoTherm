Updating the documentation
==========================

You can help by correcting a typo, clarifying an explanation, adding an example,
or checking that a description agrees with the code. You do not need to understand
the documentation tools to start editing.

CosmoTherm has two documentation sites. **Sphinx** builds the Python guides and
reference pages you are reading now. **Doxygen** builds the C++ reference,
architecture overview and developer guide from comments in the code and Markdown
pages. For instructions on updating and building that site, see the
`documentation guide
<https://github.com/CMBSPEC/CosmoTherm/blob/dev/Documentation/Documentation_Guide.md>`_.

The rest of this page covers the Python documentation.

Where to make a change
----------------------

The following files cover the different parts of the documentation:

* **Python installation:** ``Documentation/sphinx/installation.md``.
* **Runfile explanations:** ``runfiles/Runfile_Guide.md``. The Python site includes
  this file automatically, so there is only one copy to maintain.
* **Tutorial examples:** the notebooks in ``example_notebooks/``.
* **Other Python guide pages:** ``Documentation/sphinx/``.
* **Python function and parameter descriptions:** the documentation comments next
  to the definitions in ``python/CT_python_bindings*.h`` and
  ``python/CT_python_bindings.cpp``, or the function and class descriptions in
  ``python/cosmotherm/``.

Keep explanations close to the material they describe. For example, explain a
runfile setting in the runfile guide and put a worked example in a tutorial.
When changing a name or default in the code, check the examples and descriptions
that mention it too.

Preview the Python documentation
--------------------------------

A preview lets you check links, formatting and navigation before sharing a
change. Run the commands below from the main CosmoTherm folder.

Requirements
~~~~~~~~~~~~

Use your usual environment with Python 3.12 or newer and CosmoTherm installed
(see :doc:`installation`). The documentation dependencies are listed
in ``Documentation/sphinx/requirements.txt``; install them in your chosen
environment.

Build after editing
~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

   python -m sphinx -W --keep-going -b html Documentation/sphinx Documentation/_build/html

Open ``Documentation/_build/html/index.html`` in a browser and visit the page
you changed. Re-run this command after further edits, then refresh the browser.
The build reports broken links and other documentation warnings; fix these
before submitting the change.

If you changed function or parameter descriptions in the code, install CosmoTherm
again from the main repository folder so the preview uses the updated descriptions:

.. code-block:: sh

   python -m pip install .

The documentation build reads the installed CosmoTherm package but does not run
simulations. Keep the environment and generated HTML out of Git; commit the
source files you edited.

Adding pages or documenting new Python objects
----------------------------------------------

For a new guide page, create a Markdown (``.md``) or reStructuredText (``.rst``)
file in ``Documentation/sphinx/``. Add its name to the appropriate page list
(the ``toctree``) in ``index.rst`` so it appears in the navigation.

The Python reference pages in ``Documentation/sphinx/api/`` collect descriptions
from the installed CosmoTherm package. When adding a public function or class exported
through ``cosmotherm.__init__``, include it on the appropriate reference page.
Use ``Parameters`` and ``Returns`` sections like those in existing function
descriptions. Parameter defaults are read from the code during the build.

For more detail on reference pages, see the `Sphinx documentation
<https://www.sphinx-doc.org/en/master/usage/extensions/autodoc.html>`_.

Publishing the Python site
--------------------------

Instructions for publishing the Python documentation will be added later.
