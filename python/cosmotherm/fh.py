"""Frequency-hierarchy (FH) results.

The C++ solver returns plain tables (dictionaries of NumPy columns). FHSolution
wraps them with get_ methods, following CTSolution, so users never need the
internal table names. save_results/load_results store the same tables, so the
file format does not change.
"""

import copy
import re

import numpy as np
from scipy.interpolate import CubicSpline

from . import _core

_BASES = ("computation", "scattering", "observer")
# Native full_state column name for the scale factor.
_SCALE_FACTOR = "a=1/(1+z)"
# Internal table names, e.g. "observer-basis_2" or "observer-basis_rmax6_2".
# The "_rmax6" part only records that all six residual modes were used.
_TABLE_NAME = re.compile(r"(computation|scattering|observer)-basis(?:_rmax\d+)?(?:_(\d+))?")


def _index_tables(group):
    """Map (basis, ell) to each table; ell is None for the background."""
    index = {}
    for name, table in group.items():
        match = _TABLE_NAME.fullmatch(name)
        if match:
            ell = None if match.group(2) is None else int(match.group(2))
            index[(match.group(1), ell)] = table
    return index


def _query(values, name):
    """Return the query as a 1D array, and whether it was a single number."""
    query = np.asarray(values, dtype=float)
    if query.ndim > 1:
        raise ValueError(f"{name} must be a number or a one-dimensional array.")
    return np.atleast_1d(query), query.ndim == 0


def _check_range(query, grid, name):
    low, high = grid.min(), grid.max()
    if not np.all(np.isfinite(query)) or np.any(query < low) or np.any(query > high):
        raise ValueError(f"{name} must be finite and within the stored range [{low:g}, {high:g}].")


class FHSolution:
    """Result of solve_frequency_hierarchy.

    Arrays come from the get_ methods; each call returns a new copy.
    Where z or x is optional, leaving it out returns the stored grid;
    supplying values interpolates within the stored range. A single number
    instead of an array drops that axis from the answer.

    Coefficient and state histories interpolate in z. Spectra are stored only
    at the final redshift and interpolate in x.
    basis is "computation" (default), "scattering" or "observer".
    ell=None selects the background; ell=0, 1, 2, ... selects a multipole.
    Unavailable multipoles raise an error listing the available values for
    that basis and table type.

    Example: f.get_coefficients("y", basis="observer", ell=0) returns the
    observer-basis y of multipole 0 on the stored grid; add z=... to interpolate.
    """

    def __init__(self, tables):
        # tables: the dictionary returned by the C++ solver or read from a file.
        self._tables = tables
        self._states = _index_tables(tables["state"])
        self._spectra = _index_tables(tables["spectra"])
        full = tables["state"]["full"]
        # Files saved before the exact z column existed only have the scale factor.
        self._z = full["z"] if "z" in full else 1.0 / full[_SCALE_FACTOR] - 1.0
        # Raw variables that get_coefficients already gives (computation basis),
        # mapped to that call, so each quantity has exactly one way to reach it.
        self._coefficient_calls = {}
        for (basis, ell), table in self._states.items():
            if basis != "computation":
                continue
            suffix = "_bg" if ell is None else f"_{ell}"
            for name in table:
                if name == _SCALE_FACTOR:
                    continue
                # Computation names theta, y, y1, y2, ..., mu are raw theta, y_0, y_1, ..., mu.
                raw = "y_0" if name == "y" else f"y_{name[1:]}" if re.fullmatch(r"y\d+", name) else name
                self._coefficient_calls[raw + suffix] = f'get_coefficients("{name}", ell={ell})'

    @property
    def final_z(self):
        """Redshift at which the solver stopped."""
        return self._tables["final_z"]

    @property
    def run_configuration(self):
        """Settings passed to the solver."""
        return copy.deepcopy(self._tables["run_configuration"])

    def __repr__(self):
        ells = sorted({ell for _, ell in self._states if ell is not None})
        multipoles = f", multipoles {ells[0]}-{ells[-1]}" if ells else ""
        return f"<cosmotherm.FHSolution: {len(self._z)} redshifts{multipoles}>"

    # --- stored grids ---

    def get_z(self):
        """Redshift of every stored step, in solver order (decreasing)."""
        return np.array(self._z)

    def get_a(self):
        """Scale factor 1/(1+z) of every stored step."""
        return np.array(self._tables["state"]["full"][_SCALE_FACTOR])

    # --- coefficients in one basis ---

    def get_names(self, basis="computation", ell=None):
        """Coefficient names in the order get_coefficients returns them."""
        return [name for name in self._state_table(basis, ell) if name != _SCALE_FACTOR]

    def get_coefficients(self, names=None, basis="computation", ell=None, z=None):
        """Distortion coefficients over redshift.

        names: None for all (in get_names order), one name, or a list of names.
        Shape (len(z), len(names)); a single name or single z drops that axis.
        """
        table = self._state_table(basis, ell)
        available = self.get_names(basis, ell)
        chosen = available if names is None else [names] if isinstance(names, str) else list(names)
        unknown = [name for name in chosen if name not in available]
        if unknown:
            raise ValueError(f"Unknown {basis}-basis coefficients {unknown}; available: {available}.")
        values, single_z = self._interpolate_z(np.column_stack([table[n] for n in chosen]), z)
        return values[0 if single_z else slice(None), 0 if isinstance(names, str) else slice(None)]

    # --- raw solver variables ---

    def get_state_names(self):
        """Raw solver variables other than the distortion coefficients, e.g. "phi", "delta_b".

        Names follow the native full_state file. Distortion coefficients come from
        get_coefficients instead.
        """
        skip = {_SCALE_FACTOR, "z"} | set(self._coefficient_calls)
        return [name for name in self._tables["state"]["full"] if name not in skip]

    def get_state(self, name, z=None):
        """One raw solver variable over redshift, e.g. "delta_b"."""
        if name in self._coefficient_calls:
            raise ValueError(f"{name!r} is a distortion coefficient; use {self._coefficient_calls[name]}.")
        if name not in self.get_state_names():
            raise ValueError(f"Unknown FH state variable {name!r}; see get_state_names().")
        values, single_z = self._interpolate_z(self._tables["state"]["full"][name][:, None], z)
        return values[0 if single_z else slice(None), 0]

    # --- final spectra ---

    def get_x(self, basis="computation"):
        """Frequency grid x of the final spectra in this basis."""
        return np.array(self._spectrum_table(basis, None)["x"])

    def get_DI(self, basis="computation", ell=None, x=None):
        """Final spectrum [Jy/sr] on get_x(basis), or interpolated at x."""
        table = self._spectrum_table(basis, ell)
        if x is None:
            return np.array(table["DI"])
        query, single = _query(x, "x")
        _check_range(query, table["x"], "x")
        order = np.argsort(table["x"])
        values = CubicSpline(table["x"][order], table["DI"][order])(query)
        return values[0] if single else values

    # --- helpers ---

    def _lookup(self, index, kind, basis, ell):
        if basis not in _BASES:
            raise ValueError(f"basis must be one of {_BASES}, not {basis!r}.")
        if (basis, ell) not in index:
            ells = sorted(e for b, e in index if b == basis and e is not None)
            available = ["None (background)"] + [str(e) for e in ells]
            raise ValueError(f"No {basis}-basis {kind} for ell={ell}; available ell: {', '.join(available)}.")
        return index[(basis, ell)]

    def _state_table(self, basis, ell):
        return self._lookup(self._states, "coefficients", basis, ell)

    def _spectrum_table(self, basis, ell):
        return self._lookup(self._spectra, "spectrum", basis, ell)

    def _interpolate_z(self, columns, z):
        """Columns (n_z, n) at the stored steps, or cubic-spline interpolated in ln(1+z)."""
        if z is None:
            return np.array(columns), False
        query, single = _query(z, "z")
        _check_range(query, self._z, "z")
        order = np.argsort(self._z)
        spline = CubicSpline(np.log1p(self._z[order]), columns[order], axis=0)
        return spline(np.log1p(query)), single


def solve_frequency_hierarchy(fh_parameters, cosmology_parameters, verbosity=-1,
                              save_to=None, overwrite=False):
    """Solve a native yn hierarchy and return an FHSolution.

    save_to writes the result to an NPZ file as soon as the run ends; an existing
    file is only replaced with overwrite=True, and this is checked before solving.
    FH output switches (state_file, spectrum_file) independently control native files.
    """
    # Imported here because results.py itself imports this module.
    from . import results
    results._check_save_request(save_to, overwrite=overwrite)
    solution = FHSolution(_core.solve_frequency_hierarchy(fh_parameters, cosmology_parameters, verbosity))
    results._save_after_solve(solution, save_to, "all")
    return solution


class FHPowerSpectrumSolution:

    def __init__(self, tables):
        self._tables = tables

    @property
    def final_z(self):
        return self._tables["final_z"]

    @property
    def run_configuration(self):
        return copy.deepcopy(self._tables["run_configuration"])

    def get_ell(self):
        return self._tables["power_spectra"]["ell"].copy()

    def get_names(self):
        return [name for name in self._tables["power_spectra"] if name != "ell"]

    def get_power_spectrum(self, name):
        if name not in self.get_names():
            raise ValueError(f"Unknown spectrum {name!r}. Available spectra: {self.get_names()}")
        return self._tables["power_spectra"][name].copy()

    def __repr__(self):
        return (f"<cosmotherm.FHPowerSpectrumSolution: {len(self.get_ell())} multipoles, "
                f"{len(self.get_names())} spectra>")


def solve_frequency_hierarchy_power_spectrum(
        fh_parameters: _core.FHParameters,
        cosmology_parameters: _core.CosmologyParameters,
        verbosity: int = -1, save_to=None,
        overwrite: bool = False) -> FHPowerSpectrumSolution:
    from . import results
    results._check_save_request(save_to, overwrite=overwrite)
    solution = FHPowerSpectrumSolution(
        _core.solve_frequency_hierarchy_power_spectrum(
            fh_parameters, cosmology_parameters, verbosity))
    results._save_after_solve(solution, save_to, "all")
    return solution
