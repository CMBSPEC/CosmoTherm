# Author: Sara Evangelista
# Copyright (C) 2026 Sara Evangelista

"""Read the text files that the C++ code writes, from a run's output folder.

    run = ct.read_run("path/for/output", "FH")                         # a single FH run
    run = ct.read_run("path/for/output", "FH", batch="kv", index=3)    # run 3 of a batch
    run = ct.read_run("path/for/output", "default")                    # thermalization
    run = ct.read_run("path/for/output", "default", heating="decay")   # when several runs share the folder
    run = ct.read_run("path/for/output", "Greens", index=0)            # Greens runmode, k = 0
    list(run)                    # the table names
    run["observer_2"]["mu"]      # a pandas DataFrame, columns named from the header
    ct.read_table("any/file.dat")   # one file

The folder is the runfile's "path for output". read_run only builds the file
names; each table is read when you open it. The names follow the block below:
edit it if the C++ convention changes.
"""

from collections.abc import Mapping
from pathlib import Path
import re

import pandas as pd

# ---------------------------------------------------------------------------
# How the C++ names its files. EDIT HERE if the convention changes.
#
# A batch run writes into "batch/" inside the path for output, and gives run
# number n (from 1) of parameter <name> this addname (run_CosmoTherm_batch in
# CosmoTherm.cpp). n is padded with zeros to 3 digits, or 4 above 999 runs and
# 5 above 9999; each is tried in turn. Info_file_<name><addname> in the path for
# output lists n and the parameter value.
BATCH = "batch"
BATCH_ADDNAME = "_{name}_{index}{addname}"
BATCH_DIGITS = [3, 4, 5]

# --- Frequency hierarchy: run types "FH" and "power_spectrum" ---
# Folder: FH/<ode_def>/ inside the path for output (create_path in freq_hierarchy.cpp).
FH_FOLDER = "FH/{ode_def}"

# File names, from the observers in observers.cpp and freq_hierarchy_PS_macros.cpp:
#   {A}      the addname, e.g. ".dat", or "_kv_003.dat" in a batch run
#   {L}      the label from set_file_label, e.g. "_ymax15_lmax50_adiabatic"
#   {basis}  one of BASES;  {ell}  one of ELLS
FH_FILES = {
    "FH": {
        "full_state":                 "full_state{A}{L}.dat",
        "{basis}_{ell}":              "full_state{A}{L}_{basis}-basis_{ell}.dat",
        "spectrum_computation_{ell}": "full_spectrum{A}{L}_computation-basis_{ell}.dat",
        "spectrum_{basis}_{ell}":     "full_spectrum{A}{L}_{basis}-basis_rmax6_{ell}.dat",
        "custom_state":               "custom_state{A}{L}.dat",
        "redshift_info":              "custom_redshift_info{A}{L}.dat",
    },
    "power_spectrum": {
        "power_spectra":              "power_spectra{L}{A}",
        "custom_state":               "custom_state{A}{L}.dat",
        "redshift_info":              "custom_redshift_info{A}{L}.dat",
    },
}
BASES = ["computation", "scattering", "observer"]
ELLS = ["bg", "0", "1", "2"]

# The label is read off the first of these files that exists. custom_state is
# written only when custom outputs are requested (and by every power-spectrum run),
# the others with state_file or spectrum_file.
FH_LABEL_FROM = ["custom_state{A}{L}.dat",
                 "full_state{A}{L}_computation-basis_bg.dat",
                 "full_spectrum{A}{L}_computation-basis_bg.dat"]

# --- Thermalization: run types "default" and "Greens" ---
# Files go to <solver>/ (e.g. PDE-non-linear/) inside the path for output, and
# the parameter report to run_info/ (Solve_Thermalization_Problem in Solve_PDE.cpp).
#   {E}  "." + heating label + addname, e.g. ".delta-z.dat" or ".decay.dat"
# The Greens runmode gives its k-th heating redshift this addname
# (compute_Greens_function_z in CosmoTherm.cpp):
GREENS_ADDNAME = ".k_{index:03d}{addname}"

# Which files exist depends on "write output" (Solve_PDE.cpp) and on the physics.
THERMAL_FILES = {
    "Dn_initial":            "{solver}/Dn_initial{E}",              # write output >= 1
    "Dn_final":              "{solver}/Dn_final{E}",                # write output >= 1
    "Xe_Xp_etc":             "{solver}/Xe_Xp_etc{E}",               # >= 1, if Xe is evolved
    "Lyc_Info":              "{solver}/Lyc_Info{E}",                # >= 1, with Lyc absorption
    "Global_21cm_modelling": "{solver}/Global_21cm_modelling{E}",   # >= 1, with 21cm modelling
    "21cm_z":                "{solver}/21cm_z{E}",                  # >= 1, with 21cm modelling
    "Cosmic_string_info":    "{solver}/Cosmic_string_info{E}",      # >= 1, heating mode 9
    "Temperatures":          "{solver}/Temperatures{E}",            # write output >= 2
    "ye":                    "{solver}/ye{E}",                      # write output >= 2
    "Heating_rates":         "{solver}/Heating_rates{E}",           # write output >= 2
    "Energies":              "{solver}/Energies{E}",                # write output >= 3
    "Xi":                    "{solver}/Xi{E}",                      # write output >= 3
    "functions_z":           "{solver}/functions_z{E}",             # write output >= 4
    "energetics":            "energetics{E}",                       # write output >= 4
    "Greens":                "{solver}/Greens/Dn_0{E}",             # special outputs = Greens
    "parameter_info":        "run_info/parameter_info{E}",          # write output >= 1
}
# The heating label and solver are read off this file.
THERMAL_KEY = "{solver}/Dn_final{E}"

# Files written without a usable header: their column names, in the order the
# C++ writes them. Words inside the rows (e.g. "Drho=") are dropped.
COLUMNS = {
    # output_Xi_solution_full, Solve_PDE_outputs.cpp. The C++ labels the
    # column Te/Tg-1 as "Drho=".
    "Xe_Xp_etc": ["z", "XHI", "Xp", "XHeI", "XHeII", "XHeIII", "Xe", "cosm->Xe", "Te", "Te/Tg",
                  "Te/Tg-1", "dXHI1s_dz_phot", "dXHeI1s_dz_phot", "dXHeII1s_dz_phot"],
    # output_Lyc_info, define_PDE_Ly_continuua.cpp: for each ion muc = ln(N1s/N1s_eq) - xec
    "Lyc_Info":  ["z", "muc_HI", "muc+xec_HI", "muc_HeI", "muc+xec_HeI", "muc_HeII", "muc+xec_HeII",
                  "XHI+Xp", "XHeI+XHeII+XHeIII", "XHeI", "XHeII", "XHeIII"],
}
# Written for people, not as tables: returned as text.
TEXT_FILES = ["parameter_info"]
# ---------------------------------------------------------------------------


# --- reading one file ---

# A header line made only of #, =, - and spaces: decoration, skipped.
_DECORATION = re.compile(r"^[#=\-\s]*$")
# A number as the C++ writes it: 1, -3.5, .5, 2.7e+07.
_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def _column_line(header):
    """Where the column names start in the header, and their text.

    "columns are:" (or "columns below are:") may be followed by names on the
    same line and the lines after it. Otherwise the names are on the last line.
    """
    for i, line in enumerate(header):
        low = line.lower()
        if "columns" in low and "are:" in low:
            rest = line[low.index("are:") + len("are:"):]
            return i, " ".join([rest] + header[i + 1:])
    return len(header) - 1, header[-1] if header else ""


def _column_names(text):
    """Column names from header text, in the formats the C++ writes."""
    text = text.replace("#", " ")
    # Commas first: names may contain | as absolute value, e.g. "|DH/H|".
    if "," in text:                                   # "x, x^3*Dn_x, DI [Jy/sr]"
        return [name.strip() for name in text.split(",") if name.strip()]
    if "|" in text:                                   # "z | Tz | Te"
        return [name.strip() for name in text.split("|") if name.strip()]
    # "a=1/(1+z) [1]  theta_bg [2]" or "ell  T_T  T_E": drop the [n] column numbers
    return [token for token in text.split() if not re.fullmatch(r"\[\d+\]", token)]


def _header_values(lines):
    """Numbers stated in the header, by name.

    "Final redshifts: 1.0" and "spectral distortion at z= 5e4" give one value
    (named "Final redshifts" and "z"); "zs || zh || ze" followed by a line of
    numbers gives one value per name.
    """
    values = {}
    for i, line in enumerate(lines):
        if "||" in line and i + 1 < len(lines):
            names = [re.sub(r"\[.*?\]", "", name).strip() for name in line.split("||")]
            numbers = lines[i + 1].split()
            if len(names) == len(numbers) and all(re.fullmatch(_NUMBER, n) for n in numbers):
                values.update({name: float(n) for name, n in zip(names, numbers)})
            continue
        match = re.match(rf"^(.*?)\s*[:=]\s*((?:{_NUMBER}\s*)+)$", line)
        if match and match.group(1):
            numbers = [float(n) for n in match.group(2).split()]
            # "spectral distortion at z" -> "z", "and      yg" -> "yg"
            key = " ".join(match.group(1).split()).rsplit(" at ", 1)[-1]
            key = key.removeprefix("and ")
            values[key] = numbers[0] if len(numbers) == 1 else numbers
    return values


def read_table(path, names=None):
    """Read one C++ output file into a pandas DataFrame.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a whitespace-separated C++ output table.
    names : sequence of str, optional
        Explicit column names for files without a usable column header.

    Returns
    -------
    pandas.DataFrame
        Numeric table with file and header information in ``attrs``.

    Notes
    -----
    Column names come from the header, or from names= for files without one
    (then columns of words inside the rows are dropped). Numbers stated in the
    header go into df.attrs, with the header text under "header". If the names
    do not fit the columns, the columns are called col1, col2, ...
    """
    path = Path(path).expanduser()
    header = []
    with open(path) as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            text = line[1:].strip()
            if not _DECORATION.match(text):
                header.append(text)
    # round_trip: numbers exactly as written (the fast default can be off in the last digit).
    data = pd.read_csv(path, sep=r"\s+", comment="#", header=None, float_precision="round_trip")
    first, text = _column_line(header)
    if names is not None:
        data = data.select_dtypes("number")
        data.columns = range(data.shape[1])
    else:
        names = _column_names(text)
    if len(names) == data.shape[1] and len(set(names)) == len(names):
        data.columns = names
    else:
        data.columns = [f"col{i + 1}" for i in range(data.shape[1])]
    data.attrs = {"file": str(path), "header": header, **_header_values(header[:first])}
    return data


# --- one run ---

class Run(Mapping):
    """The tables of one run, read when opened.

    Returned by ``read_run``. Works like a dictionary: ``list(run)`` gives the
    table names and ``run["name"]`` reads a pandas DataFrame (or text for the
    parameter report). ``run.files`` maps each table name to its file path.
    """

    def __init__(self, files, description):
        self.files = files
        self._description = description

    def __getitem__(self, name):
        if name not in self.files:
            raise KeyError(f"No table {name!r} in this run; tables: {', '.join(self.files)}.")
        if name in TEXT_FILES:
            return self.files[name].read_text()
        return read_table(self.files[name], names=COLUMNS.get(name))

    def __iter__(self):
        return iter(self.files)

    def __len__(self):
        return len(self.files)

    def __repr__(self):
        return f"<cosmotherm.Run {self._description}: {len(self)} tables>"


def _only_subfolder(parent):
    """The ode_def folder, when there is exactly one."""
    if not parent.is_dir():
        raise FileNotFoundError(f"No folder {parent}.")
    folders = sorted(p.name for p in parent.iterdir() if p.is_dir())
    if len(folders) != 1:
        raise ValueError(f"{parent} has the FH systems {folders}; choose one with ode_def=.")
    return folders[0]


def _batch_hint(root):
    """If the folder holds a batch run, say how to choose one of its runs."""
    if (root / BATCH).is_dir():
        scans = sorted(p.name for p in root.glob("Info_file_*"))
        return f" It holds a batch run: give batch= and index= (batch info: {', '.join(scans) or 'none'})."
    return ""


def _batch_addnames(batch, index, addname):
    """The possible addnames of batch run number index, one per padding width."""
    return [BATCH_ADDNAME.format(name=batch, index=f"{index:0{digits}d}", addname=addname)
            for digits in BATCH_DIGITS]


def _read_fh_run(root, run_type, batch, index, addname, ode_def):
    if (batch is None) != (index is None):
        raise ValueError("For a batch run give both batch= (e.g. 'kv') and index= (e.g. 3).")
    parent = root if batch is None else root / BATCH
    if batch is None and not (root / FH_FOLDER.format(ode_def="")).is_dir():
        raise FileNotFoundError(f"No folder {root / FH_FOLDER.format(ode_def='')}.{_batch_hint(root)}")
    if ode_def is None:
        ode_def = _only_subfolder(parent / FH_FOLDER.format(ode_def=""))
    place = parent / FH_FOLDER.format(ode_def=ode_def)
    options = [addname] if batch is None else _batch_addnames(batch, index, addname)

    # The label (e.g. "_ymax15_lmax50_adiabatic") is the one part not given.
    def find_label():
        for A in options:
            for template in FH_LABEL_FROM:
                start, end = template.split("{L}")
                start = start.format(A=A)
                candidates = [p.name for p in place.glob(f"{start}*{end}")] if place.is_dir() else []
                if len(candidates) == 1:
                    return A, candidates[0][len(start):len(candidates[0]) - len(end)]
        looked = ", ".join(t.replace("{A}", options[0]).replace("{L}", "...") for t in FH_LABEL_FROM)
        raise FileNotFoundError(f"No run with addname {options[0]!r} in {place} (looked for one of: {looked}).")
    A, L = find_label()

    files = {}
    for table, template in FH_FILES[run_type].items():
        for basis in (BASES if "{basis}" in template else [None]):
            for ell in (ELLS if "{ell}" in template else [None]):
                path = place / template.format(A=A, L=L, basis=basis, ell=ell)
                name = table.format(basis=basis, ell=ell)
                if path.is_file() and name not in files:
                    files[name] = path
    run = f"{batch} {index}" if batch else "single run"
    return Run(files, f"{run_type}, {run}, {place}")


def _read_thermal_run(root, run_type, batch, index, addname, heating):
    if run_type == "Greens":
        if index is None or batch is not None:
            raise ValueError("For a Greens run give index= (the number k of the heating redshift, from 0).")
        parent, options = root, [GREENS_ADDNAME.format(index=index, addname=addname)]
        run = f"k = {index}"
    elif batch is not None or index is not None:
        if batch is None or index is None:
            raise ValueError("For a batch run give both batch= (e.g. 'z_heat') and index= (e.g. 3).")
        parent, options = root / BATCH, _batch_addnames(batch, index, addname)
        run = f"{batch} {index}"
    else:
        parent, options, run = root, [addname], "single run"

    # The solver folder is read off the key file. Without heating=, discover its
    # label too; with heating=, match the native suffix exactly.
    for A in options:
        if heating is None:
            candidates = sorted(parent.glob(THERMAL_KEY.format(solver="*", E=".*" + A))) if parent.is_dir() else []
        else:
            filename = THERMAL_KEY.format(solver="", E="." + heating + A).lstrip("/")
            candidates = sorted(p / filename for p in parent.iterdir() if p.is_dir() and (p / filename).is_file()) if parent.is_dir() else []
        if len(candidates) == 1:
            break
    else:
        A = options[0]
    if len(candidates) != 1:
        found = ", ".join(str(p.relative_to(parent)) for p in candidates) or "none"
        hint = _batch_hint(root) if batch is None and run_type == "default" else ""
        if len(candidates) > 1:
            raise ValueError(f"Several thermalization runs match in {parent}: {found}. "
                             "Pass heating= with the filename label, e.g. heating='decay'.")
        label = heating if heating is not None else "<heating>"
        raise FileNotFoundError(f"Need {THERMAL_KEY.format(solver='<solver>', E='.' + label + A)} "
                                f"in {parent}; found: {found}.{hint}")
    key = candidates[0]
    solver = key.parent.name
    E = key.name[len(THERMAL_KEY.format(solver="", E="").lstrip("/")):]

    files = {}
    for table, template in THERMAL_FILES.items():
        path = parent / template.format(solver=solver, E=E)
        if path.is_file():
            files[table] = path
    return Run(files, f"{run_type}, {run}, {parent / solver}")


def read_run(folder, run_type, batch=None, index=None, addname=".dat", ode_def=None, heating=None):
    """Read the C++ output files from a calculation.

    Parameters
    ----------
    folder : str or pathlib.Path
        The runfile's ``path for output`` directory.
    run_type : str
        ``"FH"``, ``"power_spectrum"``, ``"default"`` (thermalization) or ``"Greens"``.
    batch : str, optional
        Scanned parameter name for a batch run, e.g. ``"kv"``.
    index : int, optional
        Batch run number, as in the batch's Info file. For a Greens run, the
        heating-redshift index without a ``batch`` argument.
    addname : str, optional
        The runfile's ``addition to filename at end`` (default ``".dat"``).
    ode_def : str, optional
        FH system folder, e.g. ``"yn_T_aniso_system"``; needed when the output
        folder holds more than one system.
    heating : str, optional
        Thermalization filename label without its leading dot, e.g. ``"decay"``,
        ``"delta-z"`` or ``"decay.photon_inj"``. Needed when several
        heating modes share the same output folder and addname.

    Returns
    -------
    cosmotherm.output_files.Run
        Mapping from names to tables, read when accessed. C++ output files must
        already exist; this function does not run a solver.
    """
    root = Path(folder).expanduser()
    if run_type in FH_FILES:
        if heating is not None:
            raise ValueError("heating= applies to thermalization runs only.")
        return _read_fh_run(root, run_type, batch, index, addname, ode_def)
    if run_type in ("default", "Greens"):
        if heating is not None and (not isinstance(heating, str) or not heating or heating.startswith(".")):
            raise ValueError("heating= must be a native filename label without its leading dot, e.g. 'decay'.")
        return _read_thermal_run(root, run_type, batch, index, addname, heating)
    raise ValueError(f"run_type must be one of {list(FH_FILES) + ['default', 'Greens']}, not {run_type!r}.")
