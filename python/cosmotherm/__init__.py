# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

"""CosmoTherm thermalization, frequency-hierarchy solvers and result handling."""

from ._core import (
    CosmologyParameters,
    CTSolution,
    HeatingParameters,
    FHParameters,
    SolverParameters,
    read_parameter_file,
    solve_thermalization_problem,
)

# Public functions implemented in Python; the solver/getters above come from C++.
from .fh import (FHSolution, FHPowerSpectrumSolution, solve_frequency_hierarchy,
                 solve_frequency_hierarchy_power_spectrum)
from .output_files import read_run, read_table
from .results import load_results, save_results

__all__ = [
    "load_results",
    "read_run",
    "read_table",
    "save_results",
    "CosmologyParameters",
    "CTSolution",
    "FHSolution",
    "FHPowerSpectrumSolution",
    "HeatingParameters",
    "FHParameters",
    "SolverParameters",
    "read_parameter_file",
    "solve_thermalization_problem",
    "solve_frequency_hierarchy",
    "solve_frequency_hierarchy_power_spectrum",
]
