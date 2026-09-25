"""NPZ archives of completed CosmoTherm runs.

Where each part lives:
  CT_python_bindings_eval.h   : py_Solution, exposed to Python as CTSolution.
  CT_python_bindings_output.h : the small Python result and archive helpers.
  CT_python_bindings.cpp      : registers those C++ definitions in Python's _core.
  This file                  : chooses archive contents and writes/reads NPZ files.
  __init__.py                : exposes save_results/load_results as ct functions.

Saving:  CTSolution -> _result_arrays -> named arrays -> NumPy NPZ file.
Loading: NPZ file -> named arrays -> _restore_result -> CTSolution.
FH results are already dictionaries of arrays: save/load preserves that structure
directly in Python, using a JSON table map alongside the NPZ arrays.

The Python thermalization archive contains exactly the small public CTSolution,
not a selection of the native C++ diagnostic tables or file-output levels.
"""

from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from . import _core
from .fh import FHSolution

_THERMAL_FIELDS = ("z", "x", "Dnx", "Tg", "Te", "Xe", "nu", "DI")


def save_results(result, filename):
    """Save a thermalization solution or FH result to NPZ and return its path.

    Thermalization archives contain the complete small Python result. Native
    write_outputs settings control C++ text files only. FH archive behaviour is
    unchanged and preserves all returned FH tables.
    """
    if isinstance(result, FHSolution):
        # Save the solver's own tables; FHSolution only adds get_ methods.
        return _save_fh_results(result._tables, filename)
    if isinstance(result, dict) and "fh" in result.get("run_configuration", {}):
        return _save_fh_results(result, filename)
    data = _core._result_arrays(result)
    metadata = {
        "format": "cosmotherm-results", "format_version": 2,
        "package_version": version("cosmotherm"), "native_version": str(_core._native_version),
        "fields": list(_THERMAL_FIELDS) + ["Drho_rho_d", "Jd", "signal_21cm"],
        "units": {"temperatures": "K", "nu": "GHz", "DI": "Jy/sr", "21cm_dTb": "mK"},
        "Dnx_reference": "Tg",
        "run_configuration": json.loads(data.pop("run_configuration_json")),
        "coverage": "Complete public Python result; native diagnostic tables and external file contents are absent.",
    }
    # Store metadata as text alongside numeric arrays; no Python object is pickled.
    data["metadata"] = json.dumps(metadata)
    path = Path(filename)
    if path.suffix != ".npz":
        path = Path(str(path) + ".npz")
    np.savez_compressed(path, **data)
    return path


def _save_fh_results(result, filename):
    # NPZ stores flat arrays. The small JSON table map preserves the nested names
    # and column order. Shared full/computation/custom columns are stored once.
    data, tables, array_names = {}, {}, {}
    for group in ("state", "spectra", "power_spectra"):
        if group not in result:
            continue
        tables[group] = {}
        # Angular PS is one flat table; other groups contain one table per basis.
        group_tables = {"angular": result[group]} if group == "power_spectra" else result[group]
        for label, columns in group_tables.items():
            tables[group][label] = {}
            for name, values in columns.items():
                identity = id(values)
                if identity not in array_names:
                    key = f"array_{len(data)}"
                    array_names[identity] = key
                    data[key] = values
                tables[group][label][name] = array_names[identity]
    metadata = {
        "format": "cosmotherm-fh-results", "format_version": 1,
        "package_version": version("cosmotherm"), "native_version": str(_core._native_version),
        "run_configuration": result["run_configuration"], "final_z": result["final_z"],
        "tables": tables,
    }
    data["metadata"] = json.dumps(metadata)
    path = Path(filename)
    if path.suffix != ".npz":
        path = Path(str(path) + ".npz")
    np.savez_compressed(path, **data)
    return path


def _load_fh_results(archive, metadata):
    # Read each array once so shared columns remain shared after the file closes.
    data = {name: archive[name] for name in archive.files if name != "metadata"}
    result = {"run_configuration": metadata["run_configuration"], "final_z": metadata["final_z"]}
    for group, tables in metadata["tables"].items():
        result[group] = {}
        for label, columns in tables.items():
            table = {name: data[key] for name, key in columns.items()}
            if any(values.ndim != 1 for values in table.values()) or len({len(v) for v in table.values()}) > 1:
                raise ValueError("Saved FH table columns must be vectors of equal length.")
            if group == "power_spectra":
                result[group] = table
            else:
                result[group][label] = table
    return result


def load_results(filename):
    """Load without pickle: CTSolution, FHSolution, or a dictionary for FH power spectra."""
    with np.load(filename, allow_pickle=False) as archive:
        metadata = json.loads(str(archive["metadata"].item()))
        if metadata.get("format") == "cosmotherm-fh-results" and metadata.get("format_version") == 1:
            result = _load_fh_results(archive, metadata)
            # Power-spectrum results have no state tables and stay dictionaries.
            return FHSolution(result) if "state" in result else result
        if metadata.get("format") != "cosmotherm-results" or metadata.get("format_version") != 2:
            raise ValueError("Unsupported CosmoTherm result archive format.")
        data = {name: archive[name] for name in archive.files if name != "metadata"}
    for name in _THERMAL_FIELDS:
        if name not in data:
            raise ValueError(f"Missing required result field: {name}")
    z = data["z"]
    if z.ndim != 1 or not z.size:
        raise ValueError("Saved redshift history must be a nonempty vector.")
    for name in ("Tg", "Te", "Xe"):
        if data[name].shape != z.shape:
            raise ValueError(f"Saved history {name} does not match z.")
    if data["x"].ndim != 1 or data["Dnx"].shape != (len(z), len(data["x"])):
        raise ValueError("Saved spectrum dimensions do not match its grids.")
    if data["nu"].ndim != 1 or data["DI"].shape != data["nu"].shape:
        raise ValueError("Saved final nu and DI must be vectors with the same shape.")
    if "21cm_z" not in data or "21cm_dTb" not in data or data["21cm_z"].shape != data["21cm_dTb"].shape:
        raise ValueError("Saved 21cm z and dTb histories must have the same shape.")
    data = {name: value.item() if value.ndim == 0 else value for name, value in data.items()}
    data["run_configuration_json"] = json.dumps(metadata["run_configuration"])
    return _core._restore_result(data)
