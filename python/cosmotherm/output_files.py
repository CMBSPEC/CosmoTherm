"""Read the text files that the C++ frequency-hierarchy (FH) code writes.

    run = ct.read_run("path/for/output", "FH")                         # a single run
    run = ct.read_run("path/for/output", "FH", batch="kv", index=3)    # run 3 of a batch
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
# How the C++ names its FH files. EDIT HERE if the convention changes.
#
# Folders inside the runfile's "path for output" (create_path in
# freq_hierarchy.cpp; a batch run adds "batch/", run_CosmoTherm_batch in CosmoTherm.cpp).
FOLDER = "FH/{ode_def}"
BATCH_FOLDER = "batch/FH/{ode_def}"

# A batch run gives run number n of parameter <name> this addname
# (run_CosmoTherm_batch; 4 digits instead of 3 for batches of more than 999 runs).
BATCH_ADDNAME = "_{name}_{index:03d}{addname}"

# File names, from the observers in observers.cpp and freq_hierarchy_PS_macros.cpp:
#   {A}      the addname, e.g. ".dat", or "_kv_003.dat" in a batch run
#   {L}      the label from set_file_label, e.g. "_ymax15_lmax50_adiabatic"
#   {basis}  one of BASES;  {ell}  one of ELLS
FILES = {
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

# The label is read off this file, which every FH and power-spectrum run writes.
LABEL_FROM = "custom_state{A}{L}.dat"
# ---------------------------------------------------------------------------


# --- reading one file ---

_DECORATION = re.compile(r"^[#=\-\s]*$")
_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def _column_names(line):
    """Column names from a header line, in the formats the C++ writes."""
    if "|" in line:                                   # "z | Tz | Te"
        return [name.strip() for name in line.split("|") if name.strip()]
    if "columns are:" in line.lower():                # "columns are: x , I(x) [Jy/sr]"
        text = line[line.lower().index("columns are:") + len("columns are:"):]
        return [name.strip() for name in text.split(",") if name.strip()]
    # "a=1/(1+z) [1]  theta_bg [2]" or "ell  T_T  T_E": drop the [n] column numbers
    return [token for token in line.split() if not re.fullmatch(r"\[\d+\]", token)]


def read_table(path):
    """Read one C++ output file into a pandas DataFrame.

    Column names come from the last header line. Numbers stated in earlier
    header lines (e.g. "Final redshifts: 1.0") go into df.attrs, with the
    header text under "header". If the names do not fit the columns, the
    columns are called col1, col2, ...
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
    names = _column_names(header[-1]) if header else []
    if len(names) == data.shape[1] and len(set(names)) == len(names):
        data.columns = names
    else:
        data.columns = [f"col{i + 1}" for i in range(data.shape[1])]
    data.attrs = {"file": str(path), "header": header}
    for line in header[:-1]:
        match = re.match(rf"^(.*?)\s*[:=]\s*((?:{_NUMBER}\s*)+)$", line)
        if match and match.group(1):
            numbers = [float(n) for n in match.group(2).split()]
            data.attrs[" ".join(match.group(1).split())] = numbers[0] if len(numbers) == 1 else numbers
    return data


# --- one run ---

class Run(Mapping):
    """The tables of one FH or power-spectrum run, read when opened.

    Works like a dictionary: list(run) gives the table names, run["name"] reads
    that table. run.files gives the file behind each name.
    """

    def __init__(self, files, description):
        self.files = files
        self._description = description

    def __getitem__(self, name):
        if name not in self.files:
            raise KeyError(f"No table {name!r} in this run; tables: {', '.join(self.files)}.")
        return read_table(self.files[name])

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


def read_run(folder, run_type, batch=None, index=None, addname=".dat", ode_def=None):
    """The tables of one run, from the runfile's "path for output".

    run_type: "FH" or "power_spectrum".
    batch, index: for a batch run, the parameter name and run number, e.g.
        batch="kv", index=3 (as in the Info_file_<name> file of the batch).
    addname: the runfile's "addition to filename at end" (default ".dat").
    ode_def: the FH system folder, e.g. "yn_T_aniso_system"; needed only if
        the output path holds more than one.
    """
    if run_type not in FILES:
        raise ValueError(f"run_type must be one of {list(FILES)}, not {run_type!r}.")
    if (batch is None) != (index is None):
        raise ValueError("For a batch run give both batch= (e.g. 'kv') and index= (e.g. 3).")
    root = Path(folder).expanduser()
    subfolder = FOLDER if batch is None else BATCH_FOLDER
    if batch is None and not (root / FOLDER.format(ode_def="")).is_dir() \
            and (root / BATCH_FOLDER.format(ode_def="")).is_dir():
        scans = sorted(p.name for p in root.glob("Info_file_*"))
        raise ValueError(f"{root} holds a batch run; give batch= and index= (batch info: {', '.join(scans) or 'none'}).")
    if ode_def is None:
        ode_def = _only_subfolder(root / subfolder.format(ode_def=""))
    place = root / subfolder.format(ode_def=ode_def)
    A = addname if batch is None else BATCH_ADDNAME.format(name=batch, index=index, addname=addname)

    # The label (e.g. "_ymax15_lmax50_adiabatic") is the one part not given.
    start, end = LABEL_FROM.split("{L}")
    start = start.format(A=A)
    candidates = [p.name for p in place.glob(f"{start}*{end}")] if place.is_dir() else []
    if len(candidates) != 1:
        raise FileNotFoundError(f"No run with addname {A!r} in {place} (looked for {start}...{end}); "
                                f"found {len(candidates)} matching files.")
    L = candidates[0][len(start):len(candidates[0]) - len(end)]

    files = {}
    for table, template in FILES[run_type].items():
        for basis in (BASES if "{basis}" in template else [None]):
            for ell in (ELLS if "{ell}" in template else [None]):
                path = place / template.format(A=A, L=L, basis=basis, ell=ell)
                name = table.format(basis=basis, ell=ell)
                if path.is_file() and name not in files:
                    files[name] = path
    run = f"{batch} {index}" if batch else "single run"
    return Run(files, f"{run_type}, {run}, {place}")
