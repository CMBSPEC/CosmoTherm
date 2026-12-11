Python tutorials
================

Install the Python interface as described in :doc:`installation`.

Inside your CosmoTherm folder, open ``example_notebooks/`` and choose one of the
notebooks below. Select the environment with the installed Python interface as
the kernel and run the cells from the top. The examples define their parameters
directly in Python. Outputs are saved relative to the kernel's current working
directory, normally the folder containing the notebook. Each notebook defines
its own ``outputs-*`` folder in the first code cell and creates it automatically.
NPZ archives and any enabled native text outputs go inside that folder, which is
ignored by Git. Run the first cell again after changing the output location.

* ``thermalization_tutorial.ipynb``:
  run a calculation, inspect results, save and load NPZ files, and read native
  outputs.
* ``frequency_hierarchy_tutorial.ipynb``:
  run background, anisotropy and angular power-spectrum calculations, inspect
  their result objects, and save and load NPZ files.

Two further notebooks cover checks and a visibility scan:

* ``python_interface_checks.ipynb``:
  check result getters, NPZ roundtrips, reionization models and the global 21cm
  signal. The repeated-run check is optional.
* ``thermalization_visibility.ipynb``:
  run a short delta-z heating scan, save its summary table and check the
  reloaded values. Its final section explains the scientific checks still needed.

The existing manual Python/C++ comparison stays in
``runfiles/pytest/pytest.ipynb``, alongside its runfile and reference data.
