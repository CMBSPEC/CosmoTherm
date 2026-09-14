"""Run with the installed package's Python interpreter.

This checks installation and native data access, not scientific accuracy.
"""

from importlib.metadata import version
from pathlib import Path
import os
import tempfile

import cosmotherm as ct
import numpy as np
import scipy.interpolate


def main():
    print("cosmotherm", version("cosmotherm"), "from", ct.__file__)
    # A short evolution still initializes cosmology and loads native data tables.
    solver = ct.SolverParameters(zs=1.0e5, ze=9.99e4, npts=2000, write_outputs=0)
    with tempfile.TemporaryDirectory() as workdir:
        previous = Path.cwd()
        try:
            os.chdir(workdir)
            result = ct.solve_thermalization_problem(
                solver, ct.CosmologyParameters(), ct.HeatingParameters(), verbosity=-1
            )
            z, x, dnx = result.get_z(), result.get_x(), result.get_Dnx()
            assert len(z) > 0 and len(x) > 0
            assert dnx.shape == (len(z), len(x))
            assert np.isfinite(dnx).all()
            assert np.isfinite(result.get_Te()).all()
            assert not list(Path(workdir).iterdir()), "Unexpected solver output files"
        finally:
            os.chdir(previous)
    print("Installed package, array access and native data smoke check passed")


if __name__ == "__main__":
    main()
