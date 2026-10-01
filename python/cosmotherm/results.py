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
import inspect
import json
import warnings
from pathlib import Path

import numpy as np

from . import _core
from .fh import FHSolution, FHPowerSpectrumSolution

_THERMAL_FIELDS = ("z", "x", "Dnx", "Tg", "Te", "Xe")


def _add_output_list(cls):
    """Append the list of outputs to the class description, for print(result.__doc__).

    help(result) also shows Python internals (__copy__, __init__, ...). The list is
    built from the method and property descriptions, so it cannot go out of date.
    """
    rows = []
    for name in sorted(n for n in dir(cls) if n.startswith("get_")):
        method = getattr(cls, name)
        if inspect.isfunction(method):
            # Written in Python (FHSolution): signature without self, first paragraph of the description.
            params = list(inspect.signature(method).parameters.values())[1:]
            args = ", ".join(str(p) for p in params)
            text = " ".join(inspect.getdoc(method).split("\n\n")[0].split())
        else:
            # pybind11 descriptions read "get_Te(self: ..., z: object = None) -> object\n\nText"
            signature, _, text = method.__doc__.partition("\n\n")
            params = signature[signature.index("(") + 1:signature.rindex(")")].split(", ")[1:]
            args = ", ".join(p.split(":")[0] + ("=" + p.split(" = ")[1] if " = " in p else "") for p in params)
        rows.append((f"{name}({args})", text.strip()))
    for name, value in vars(cls).items():
        if isinstance(value, property) and not name.startswith("_"):
            rows.append((name, (value.__doc__ or "").strip()))
    width = max(len(label) for label, _ in rows)
    cls.__doc__ = inspect.cleandoc(cls.__doc__) + "\n\nOutputs:\n" + "\n".join(
        f"  {label:<{width}}  {text}" for label, text in rows)


_add_output_list(_core.CTSolution)
_add_output_list(FHSolution)


def _npz_path(filename):
    """The file name actually written: '.npz' is added when missing."""
    path = Path(filename)
    return path if path.suffix == ".npz" else Path(str(path) + ".npz")


def _check_writable(filename, overwrite):
    """Fail early (e.g. before a long solve) instead of after the work is done."""
    path = _npz_path(filename)
    if path.exists() and not overwrite:
        raise FileExistsError(f"{path} already exists; pass overwrite=True to replace it.")
    if not path.parent.exists():
        raise FileNotFoundError(f"Folder {path.parent} does not exist.")
    return path


def _spectrum_rows(z_spectra, spectra):
    """Which stored spectra to save: all, the final one, or the steps nearest to given redshifts."""
    if isinstance(spectra, str):
        if spectra == "all":
            return np.arange(len(z_spectra))
        if spectra == "final":
            # The solver stores steps from high to low redshift; the last one is final.
            return np.array([len(z_spectra) - 1])
        raise ValueError('spectra must be "all", "final" or a list of redshifts.')
    requested = np.atleast_1d(np.asarray(spectra, dtype=float))
    low, high = z_spectra.min(), z_spectra.max()
    if requested.ndim != 1 or not requested.size or np.any(requested < low) or np.any(requested > high):
        raise ValueError(f"spectra redshifts must lie within the stored range [{low:g}, {high:g}].")
    # Nearest stored step in ln(1+z); saved spectra are always real solver output.
    nearest = np.abs(np.log1p(z_spectra)[None, :] - np.log1p(requested)[:, None]).argmin(axis=1)
    return np.unique(nearest)


def _check_save_request(save_to, spectra="all", overwrite=False):
    """Checks made before a solve, so a long run is not lost to a bad save setting."""
    if save_to is None:
        if not isinstance(spectra, str) or spectra != "all":
            raise ValueError("spectra only applies when save_to is provided.")
        if overwrite:
            raise ValueError("overwrite only applies when save_to is provided.")
        return "all"
    _check_writable(save_to, overwrite)
    if isinstance(spectra, str):
        if spectra not in ("all", "final"):
            raise ValueError('spectra must be "all", "final" or a list of redshifts.')
        return spectra
    requested = np.asarray(spectra, dtype=float)
    if requested.ndim > 1 or not requested.size or not np.all(np.isfinite(requested)):
        raise ValueError("spectra redshifts must be a nonempty list of finite numbers.")
    return spectra


def _save_after_solve(result, save_to, spectra):
    """Save a finished run. A failure warns instead of raising, so the result is still returned."""
    if save_to is None:
        return
    try:
        save_results(result, save_to, spectra=spectra)
    except Exception as error:
        warnings.warn(f"The run finished but could not be saved to {save_to}: {error} "
                      "The result is returned unsaved; call save_results to try again.")


def save_results(result, filename, spectra="all", overwrite=True):
    """Save a thermalization solution or FH result to NPZ and return its path.

    spectra (thermalization only) chooses which spectra Dnx go into the file:
      "all"    every stored step (default);
      "final"  only the final spectrum;
      [z, ...] the stored steps nearest to these redshifts.
    Histories (Tg, Te, Xe, ...) are always saved in full.
    overwrite=False refuses to replace an existing file.

    Native write_outputs settings control C++ text files only. FH archives
    preserve all returned FH tables.
    """
    _check_writable(filename, overwrite)
    if isinstance(result, (FHSolution, FHPowerSpectrumSolution)) or isinstance(result, dict):
        if not (isinstance(spectra, str) and spectra == "all"):
            raise ValueError("spectra= applies to thermalization results only.")
    if isinstance(result, (FHSolution, FHPowerSpectrumSolution)):
        # Save the solver's own tables; FHSolution only adds get_ methods.
        return _save_fh_results(result._tables, filename)
    if isinstance(result, dict) and "fh" in result.get("run_configuration", {}):
        return _save_fh_results(result, filename)
    data = dict(_core._result_arrays(result))
    rows = _spectrum_rows(data["z_spectra"], spectra)
    data["z_spectra"] = data["z_spectra"][rows]
    data["Dnx"] = data["Dnx"][rows]
    metadata = {
        "format": "cosmotherm-results", "format_version": 4,
        "package_version": version("cosmotherm"), "native_version": str(_core._native_version),
        "fields": list(_THERMAL_FIELDS) + ["Tz", "Drho", "XHI", "XHII", "XHeI", "XHeII", "XHeIII", "DI_N",
                                           "z_spectra", "Drho_rho_d", "Jd", "signal_21cm"],
        "spectra": spectra if isinstance(spectra, str) else [float(z) for z in np.atleast_1d(spectra)],
        "units": {"temperatures": "K", "DI_N": "Jy/sr", "21cm_dTb": "mK"},
        "Dnx_reference": "Tg",
        "run_configuration": json.loads(data.pop("run_configuration_json")),
        "coverage": "Complete public Python result; native diagnostic tables and external file contents are absent.",
    }
    # Store metadata as text alongside numeric arrays; no Python object is pickled.
    data["metadata"] = json.dumps(metadata)
    path = _npz_path(filename)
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
    path = _npz_path(filename)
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
            return FHSolution(result) if "state" in result else FHPowerSpectrumSolution(result)
        # Version 2 files have no z_spectra: they kept a spectrum for every z.
        # Versions 2-3 hold a final CMB-relative DI, now ignored, and no DI_N.
        if metadata.get("format") != "cosmotherm-results" or metadata.get("format_version") not in (2, 3, 4):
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
    # Optional: absent (or empty) in files saved before these histories were kept.
    for name in ("Tz", "Drho", "XHI", "XHII", "XHeI", "XHeII", "XHeIII"):
        if name in data and data[name].size and data[name].shape != z.shape:
            raise ValueError(f"Saved history {name} does not match z.")
    if "DI_N" in data and data["DI_N"].size and data["DI_N"].shape != data["x"].shape:
        raise ValueError("Saved DI_N does not match x.")
    z_spectra = data.get("z_spectra", z)
    if data["x"].ndim != 1 or data["Dnx"].shape != (len(z_spectra), len(data["x"])):
        raise ValueError("Saved spectrum dimensions do not match its grids.")
    if "21cm_z" not in data or "21cm_dTb" not in data or data["21cm_z"].shape != data["21cm_dTb"].shape:
        raise ValueError("Saved 21cm z and dTb histories must have the same shape.")
    data = {name: value.item() if value.ndim == 0 else value for name, value in data.items()}
    data["run_configuration_json"] = json.dumps(metadata["run_configuration"])
    return _core._restore_result(data)
