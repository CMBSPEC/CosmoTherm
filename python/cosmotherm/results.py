# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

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
    """Validate save settings before solving."""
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
    """Save a completed Python result as a compressed NPZ archive.

    Parameters
    ----------
    result : CTSolution, FHSolution or FHPowerSpectrumSolution
        A thermalization result, frequency-hierarchy result or power-spectrum
        result returned by a CosmoTherm solver.
    filename : str or pathlib.Path
        Destination file. The suffix is changed to ``.npz`` if needed.
        The parent folder must exist.
    spectra : str or array-like, optional
        For thermalization: ``"all"`` keeps every stored spectrum, ``"final"``
        keeps only the final spectrum, and a sequence of redshifts selects the
        nearest stored steps. Histories are always saved in full. FH results
        require ``"all"`` and preserve all returned tables.
    overwrite : bool, optional
        Whether to replace an existing archive. Defaults to True here, unlike
        the solver functions' ``save_to`` option, which defaults to False.

    Returns
    -------
    pathlib.Path
        Path to the saved archive.

    Notes
    -----
    C++ file-output settings do not control this archive. The archive stores the
    public Python result, not all C++ diagnostic files or external input files.
    """
    if not isinstance(result, (_core.CTSolution, FHSolution, FHPowerSpectrumSolution)):
        raise TypeError("result must be a CTSolution, FHSolution or FHPowerSpectrumSolution.")
    _check_writable(filename, overwrite)
    if isinstance(result, (FHSolution, FHPowerSpectrumSolution)):
        if not (isinstance(spectra, str) and spectra == "all"):
            raise ValueError("spectra= applies to thermalization results only.")
    if isinstance(result, (FHSolution, FHPowerSpectrumSolution)):
        # Save the solver's own tables; FHSolution only adds get_ methods.
        return _save_fh_results(result._tables, filename)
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
    """Load a result saved by ``save_results`` or a solver's ``save_to`` option.

    Parameters
    ----------
    filename : str or pathlib.Path
        Path to a CosmoTherm NPZ archive.

    Returns
    -------
    CTSolution, FHSolution or FHPowerSpectrumSolution
        The saved result type. No new calculation is run.
        Only spectra retained when saving are available.

    Notes
    -----
    Archives are loaded without pickle. An arbitrary NPZ table is not a
    CosmoTherm result archive.
    """
    with np.load(filename, allow_pickle=False) as archive:
        metadata = json.loads(str(archive["metadata"].item()))
        if metadata.get("format") == "cosmotherm-fh-results" and metadata.get("format_version") == 1:
            result = _load_fh_results(archive, metadata)
            return FHSolution(result) if "state" in result else FHPowerSpectrumSolution(result)
        if metadata.get("format") != "cosmotherm-results" or metadata.get("format_version") != 4:
            raise ValueError("Unsupported CosmoTherm result archive format.")
        data = {name: archive[name] for name in archive.files if name != "metadata"}
    for name in _THERMAL_FIELDS + ("z_spectra", "DI_N", "Tz", "Drho", "XHI", "XHII",
                                  "XHeI", "XHeII", "XHeIII", "Drho_rho_d", "Jd",
                                  "21cm_z", "21cm_dTb"):
        if name not in data:
            raise ValueError(f"Missing required result field: {name}")
    z = data["z"]
    if z.ndim != 1 or not z.size:
        raise ValueError("Saved redshift history must be a nonempty vector.")
    for name in ("Tg", "Te", "Xe"):
        if data[name].shape != z.shape:
            raise ValueError(f"Saved history {name} does not match z.")
    # Manually constructed results may contain empty optional histories.
    for name in ("Tz", "Drho", "XHI", "XHII", "XHeI", "XHeII", "XHeIII"):
        if data[name].size and data[name].shape != z.shape:
            raise ValueError(f"Saved history {name} does not match z.")
    if data["DI_N"].size and data["DI_N"].shape != data["x"].shape:
        raise ValueError("Saved DI_N does not match x.")
    z_spectra = data["z_spectra"]
    if data["x"].ndim != 1 or data["Dnx"].shape != (len(z_spectra), len(data["x"])):
        raise ValueError("Saved spectrum dimensions do not match its grids.")
    if "21cm_z" not in data or "21cm_dTb" not in data or data["21cm_z"].shape != data["21cm_dTb"].shape:
        raise ValueError("Saved 21cm z and dTb histories must have the same shape.")
    data = {name: value.item() if value.ndim == 0 else value for name, value in data.items()}
    data["run_configuration_json"] = json.dumps(metadata["run_configuration"])
    return _core._restore_result(data)
