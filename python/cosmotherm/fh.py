# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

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
_RAW_COEFFICIENT = re.compile(r"(theta|y_(\d+)|mu)_(bg|\d+)")


def _index_tables(group):
    """Map (basis, ell) to each table; ell is None for the background."""
    index = {}
    for name, table in group.items():
        match = _TABLE_NAME.fullmatch(name)
        if match:
            ell = None if match.group(2) is None else int(match.group(2))
            index[(match.group(1), ell)] = table
    return index


def _computation_tables(full):
    """Collect evolved coefficients, including blocks with unequal cutoffs.

    Arrays remain shared with the full state for NPZ storage. Missing theta or
    distortion multipoles are left out; they are not replaced with zeros.
    """
    tables = {}
    for raw_name, values in full.items():
        match = _RAW_COEFFICIENT.fullmatch(raw_name)
        if match is None:
            continue
        variable, order, component = match.groups()
        label = "computation-basis" + ("" if component == "bg" else f"_{component}")
        table = tables.setdefault(label, {_SCALE_FACTOR: full[_SCALE_FACTOR]})
        name = ("y" if order == "0" else f"y{order}") if order is not None else variable
        table[name] = values
    return tables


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

    Arrays come from the ``get_`` methods; each call returns a new copy.
    Leave optional z or x out to return values at the stored points.
    Supply redshifts or frequencies to interpolate within the stored range.
    A single number returns the result at one point; a list keeps the
    corresponding array dimension.

    Coefficient and state histories interpolate in z. Spectra are stored only
    at the final redshift and interpolate in x.
    basis is "computation" (default), "scattering" or "observer".
    ell=None selects the background; ell=0, 1, 2, ... selects a multipole.
    Unavailable multipoles raise an error listing the available values for
    that basis and table type.

    Computation-basis coefficients follow their own hierarchy cutoffs.
    get_names(ell=...) lists only the coefficients evolved at that multipole;
    for example y and mu can be available beyond the temperature cutoff.
    Converted bases require a complete stored block, including theta.

    Example: f.get_coefficients("y", basis="observer", ell=0) returns the
    observer-basis y of multipole 0 on the stored grid; add z=... to interpolate.
    """

    def __init__(self, tables):
        # tables: the dictionary returned by the C++ solver or read from a file.
        full = tables["state"]["full"]
        # Recover partial coefficient blocks from solves and older NPZ archives.
        # Copy mappings so constructing a result does not change the input tables.
        states = dict(tables["state"])
        for label, columns in _computation_tables(full).items():
            states[label] = {**states.get(label, {}), **columns}
        self._tables = {**tables, "state": states}
        self._states = _index_tables(states)
        self._spectra = _index_tables(tables["spectra"])
        self._z = full["z"]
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
        """Available coefficient names in the order get_coefficients returns them.

        With unequal cutoffs, computation-basis blocks can omit theta or contain
        only theta. Requesting an absent coefficient raises ValueError.
        """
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


def solve_frequency_hierarchy(fh_parameters: _core.FHParameters,
                              cosmology_parameters: _core.CosmologyParameters,
                              verbosity: int = -1, save_to=None,
                              overwrite: bool = False) -> FHSolution:
    """Solve a frequency-hierarchy problem and return an FHSolution.

    Parameters
    ----------
    fh_parameters : FHParameters
        Evolution, heating and photon-source settings.
    cosmology_parameters : CosmologyParameters
        Cosmology and recombination settings.
    verbosity : int, optional
        C++ progress-output level.
    save_to : str or pathlib.Path, optional
        Save an NPZ archive when the run finishes. The parent folder must exist.
    overwrite : bool, optional
        Allow replacing an existing archive. Defaults to False.
        True requires ``save_to``. The destination is checked before solving.

    Returns
    -------
    FHSolution
        Coefficient and state histories, final spectra and the run settings.

    Notes
    -----
    ``ode_def="yn_system"`` evolves the background; ``"yn_T_aniso_system"``
    evolves anisotropies at the wavenumber ``ksing``. Supported sources are
    ``no_source``, ``Inject_T_shift`` and ``Dp_p_conversion``; heating is
    ``no_heating``, ``Gaussian_heating`` or ``Decay_heating``.
    Reionization models 0--5 are supported, without global 21cm output.

    ``state_file`` and ``spectrum_file`` independently control C++ files.
    """
    # Imported here because results.py itself imports this module.
    from . import results
    results._check_save_request(save_to, overwrite=overwrite)
    solution = FHSolution(_core.solve_frequency_hierarchy(fh_parameters, cosmology_parameters, verbosity))
    results._save_after_solve(solution, save_to, "all")
    return solution


class FHPowerSpectrumSolution:
    """Angular power spectra returned by solve_frequency_hierarchy_power_spectrum.

    Use ``get_names()`` to list the spectra, ``get_ell()`` for their multipoles,
    and ``get_power_spectrum(name)`` for a spectrum. Arrays are returned as copies.
    Values are D_ell = ell*(ell+1)*C_ell/(2*pi), in microK squared using the
    C++ present-day CMB temperature scaling.
    """

    def __init__(self, tables):
        self._tables = tables

    @property
    def final_z(self):
        """Redshift at which the solver stopped."""
        return self._tables["final_z"]

    @property
    def run_configuration(self):
        """Settings used by the solver, including its overrides."""
        return copy.deepcopy(self._tables["run_configuration"])

    def get_ell(self):
        """Return the stored angular multipoles."""
        return self._tables["power_spectra"]["ell"].copy()

    def get_names(self):
        """Return the available spectrum names in C++ column order."""
        return [name for name in self._tables["power_spectra"] if name != "ell"]

    def get_power_spectrum(self, name):
        """Return the named D_ell spectrum on the stored multipoles, in microK squared."""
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
    """Compute scalar angular power spectra and return an FHPowerSpectrumSolution.

    Parameters
    ----------
    fh_parameters : FHParameters
        Evolution, heating and photon-source settings, and primordial
        power-spectrum parameters.
    cosmology_parameters : CosmologyParameters
        Cosmology and recombination settings.
    verbosity : int, optional
        C++ progress-output level.
    save_to : str or pathlib.Path, optional
        Save an NPZ archive when the run finishes. The parent folder must exist.
    overwrite : bool, optional
        Allow replacing an existing archive. Defaults to False.
        True requires ``save_to``. The destination is checked before solving.

    Returns
    -------
    FHPowerSpectrumSolution
        Angular power spectra, final redshift and the run settings.

    Notes
    -----
    Only ``ode_def="yn_T_aniso_system"`` is supported. As in the C++ executable,
    the calculation uses wavenumbers from 1e-5 to 0.5 inverse Mpc and overrides
    ``zs=1e7`` and ``ze=1e-2``. Reionization models 0--5 are supported, without
    global 21cm output.

    ``power_spectrum_file`` controls the C++ output table independently.
    The primordial spectrum uses ``A0``, ``k0``, ``nS`` and ``nrun``. The driver
    constructs its own wavenumber grid within the fixed limits above.
    """
    from . import results
    results._check_save_request(save_to, overwrite=overwrite)
    solution = FHPowerSpectrumSolution(
        _core.solve_frequency_hierarchy_power_spectrum(
            fh_parameters, cosmology_parameters, verbosity))
    results._save_after_solve(solution, save_to, "all")
    return solution
