"""NPZ archives of completed runs, with the usual result getters after loading.

Where each part lives:
  CT_python_bindings_eval.h   : py_Solution, exposed to Python as CTSolution.
  CT_python_bindings_output.h : native getters and the array-copy/restore helpers.
  CT_python_bindings.cpp      : registers those C++ definitions in Python's _core.
  This file                  : chooses archive contents, writes/reads NPZ, and
                               forwards loaded-result getter calls to CTSolution.
  __init__.py                : exposes save_results/load_results as ct functions.

Saving:  CTSolution -> _result_arrays -> named arrays -> NumPy NPZ file.
Loading: NPZ file -> named arrays -> SavedSolution -> _restore_result -> CTSolution.

The C++ helpers handle native storage (including read-only Python properties).
Python handles the file format, so the native solver does not depend on NPZ.
SavedSolution reuses the existing native getters rather than reimplementing their
interpolation and spectral formulas. It is a Python wrapper, not a CTSolution subclass.
"""

from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from . import _core

# These groups choose WHICH quantities belong to each saved output level.
# The C++ py_history_fields list instead says WHERE each named quantity is stored.
# Always retain the reference temperatures needed to interpret raw spectra.
_REFERENCE = ("z", "Tz", "Tg", "DTg_Tg_N")
_TEMPERATURES = ("Te", "Drho", "Tg_N", "Tg_rho", "DTg_Tg_rho", "Te_bg", "Idc")
_RATES = tuple("drhodlnz_" + name for name in (
    "external", "Hubble", "CS", "em", "Lyc", "reion", "low", "high_heat"))
_ENERGIES = ("DG21_G21", "DG31_G31", "DT_Tg_shift_tot", "DTg_Tz_rho_in", "DTg_Tz_N_in")
_IONIZATION = ("Xe", "XHI", "XHII", "XHeI", "XHeII", "XHeIII", "Xe_bg", "Te", "Drho")
_PHOTOIONIZATION = ("dXHI1s_dz_phot", "dXHeI1s_dz_phot", "dXHeII1s_dz_phot")
# These attributes/getters use the saved spectral grid; other getters use histories.
_SPECTRAL = {"x", "Dnx", "get_x", "get_Dnx", "get_DIx", "get_DI_N", "get_DI_G",
             "get_DI_GD", "get_DI_MY", "get_DI_GMY", "get_GMY"}


def save_results(result, filename, *, write_outputs=2, spectra="final"):
    """Save a live CTSolution to NPZ and return its path.

    Levels 1/2/3 follow available native spectrum/thermal/energy outputs;
    levels above 3 retain level-3 content (special tables are unavailable).
    Reference histories and native final summaries are always included.
    Conditional ionization and available 21cm histories are retained as enabled.
    Only the final raw spectrum is saved unless spectra='all'.
    The parameter settings passed to the solver after startup are included.
    This is an analysis archive, not a solver checkpoint; external files are not embedded.
    """
    if not isinstance(write_outputs, int) or write_outputs < 1:
        raise ValueError("write_outputs must be a positive integer; no archive is written for level 0.")
    if spectra not in ("final", "all"):
        raise ValueError("spectra must be 'final' or 'all'.")
    fields = set(_REFERENCE)
    if write_outputs >= 2:
        fields.update(_TEMPERATURES + ("ye", "Dye", "yg") + _RATES)
    if write_outputs >= 3:
        fields.update(_ENERGIES + ("Xe", "Xe_bg", "Te_Tg_bg"))
    # Copy small conditional histories, then select using the run's actual flags.
    # The C++ helper copies Dnx.back() for a final-only save. Reading result.Dnx
    # here would first convert the entire native spectral history to Python lists.
    data = _core._result_arrays(result, sorted(fields | set(_IONIZATION + _PHOTOIONIZATION)),
                                spectra == "all")
    if data["evolve_Xe"]:
        fields.update(_IONIZATION)
    if data["include_Lyc_absorption"] and data["evolve_Xe"]:
        fields.update(_PHOTOIONIZATION)
    for name in set(_IONIZATION + _PHOTOIONIZATION) - fields:
        data.pop(name, None)
    signal = result.get_21cm()
    if len(signal["z"]):
        data.update(("21cm_" + name, values) for name, values in signal.items())
    metadata = {
        "format": "cosmotherm-results", "format_version": 1,
        "package_version": version("cosmotherm"), "native_version": str(_core._native_version),
        "write_outputs": write_outputs, "spectra": spectra,
        "history_fields": sorted(fields),
        "units": {"temperatures": "K", "nu": "GHz", "DI": "Jy/sr", "21cm_dTb": "mK"},
        "DI_reference": "CMB", "Dnx_reference": "Tg",
        "run_configuration": json.loads(data.pop("run_configuration_json")),
        "coverage": "Available main histories and parameter snapshots; initial spectrum, special tables and external file contents are absent.",
    }
    # Store metadata as text alongside numeric arrays; no Python object is pickled.
    data["metadata"] = json.dumps(metadata)
    path = Path(filename)
    if path.suffix != ".npz":
        path = Path(str(path) + ".npz")
    np.savez_compressed(path, **data)
    return path


class SavedSolution:
    """Loaded result using native getters; spectrum_z identifies saved spectral epochs.

    A final-only archive has full selected histories but one spectral row.
    Spectral interpolation requires an archive saved with spectra='all'.
    Quantities omitted by the saved output level raise AttributeError.
    """

    def __init__(self, data, metadata):
        # Called after load_results has read and checked the archive arrays.
        # _fields records what was saved, so an omitted quantity is reported as
        # unavailable instead of exposing the empty/default native member.
        self.metadata = metadata
        self._fields = set(data)
        if metadata["spectra"] == "all":
            # Both names refer to ONE object: histories and spectra share z.
            self._history = self._spectra = _core._restore_result(data)
        else:
            # Example: 1,000 temperature samples but only one saved spectrum.
            # Native getters assume their arrays share the object's z grid. A single
            # CTSolution cannot represent these two lengths with those getters.
            # _history holds the full histories; _spectra holds one spectral row
            # and its reference values. Only a few reference values are repeated;
            # Dnx is stored once. This does not change the live solver result.
            spectrum = {name: data[name][-1:] for name in _REFERENCE}
            spectrum.update(x=data["x"], Dnx=data["Dnx"])
            self._spectra = _core._restore_result(spectrum)
            self._history = _core._restore_result(
                {name: value for name, value in data.items() if name not in ("x", "Dnx")})

    @property
    def run_configuration(self):
        """Settings captured at solve time; None for archives predating this feature."""
        # As on live results, return a detached copy of the recorded settings.
        return json.loads(json.dumps(self.metadata.get("run_configuration")))

    @property
    def spectrum_z(self):
        """Redshifts corresponding to rows returned by spectral getters."""
        return self._spectra.get_z()

    def __getattr__(self, name):
        # Python calls this when an attribute is not defined on SavedSolution.
        # For loaded.get_Te(), return _history.get_Te (a method bound to that
        # native object); Python then calls it with the user's arguments.
        # Likewise, loaded.get_DI_N() calls _spectra.get_DI_N(). This is why
        # we do not need to define a second copy of every getter in this class.
        if name in _SPECTRAL:
            return getattr(self._spectra, name)
        # 21cm already has its own grid inside the native history container.
        if name == "get_21cm":
            return self._history.get_21cm
        field = name.removeprefix("get_")
        if field not in self._fields:
            raise AttributeError(f"{name} is not available in this saved result.")
        return getattr(self._history, name)


def load_results(filename):
    """Load an NPZ archive without pickle and return a SavedSolution."""
    # Read the arrays while the archive is open; native containers will own their
    # restored data, so getters remain usable after this file has closed.
    with np.load(filename, allow_pickle=False) as archive:
        metadata = json.loads(str(archive["metadata"].item()))
        if metadata.get("format") != "cosmotherm-results" or metadata.get("format_version") != 1:
            raise ValueError("Unsupported CosmoTherm result archive format.")
        if metadata.get("spectra") not in ("final", "all"):
            raise ValueError("Invalid saved spectrum selection.")
        data = {name: archive[name] for name in archive.files if name != "metadata"}
    # Check array lengths before constructing objects whose getters index them.
    for name in _REFERENCE:
        if name not in data:
            raise ValueError(f"Missing required saved history: {name}")
    z = data["z"]
    if z.ndim != 1 or not z.size:
        raise ValueError("Saved redshift history must be a nonempty vector.")
    for name in set(metadata["history_fields"]) | set(_REFERENCE):
        if name not in data or data[name].shape != z.shape:
            raise ValueError(f"Saved history {name} does not match z.")
    rows = len(z) if metadata["spectra"] == "all" else 1
    if data["x"].ndim != 1 or data["Dnx"].shape != (rows, len(data["x"])):
        raise ValueError("Saved spectrum dimensions do not match its grids.")
    signal_names = ("z", "TR", "TM", "TS", "dTb")
    if any("21cm_" + name in data for name in signal_names):
        signal_z = data.get("21cm_z")
        if signal_z is None or signal_z.ndim != 1 or any(
                "21cm_" + name not in data or data["21cm_" + name].shape != signal_z.shape
                for name in signal_names):
            raise ValueError("Saved 21cm histories must share their own redshift grid.")
    data = {name: value.item() if value.ndim == 0 else value for name, value in data.items()}
    return SavedSolution(data, metadata)
