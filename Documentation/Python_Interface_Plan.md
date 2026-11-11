# Python interface: improvements and remaining work

Updated 11 November 2026. The improvement summary and validation record were
copied from `8c77bda5` on `dark-photons-isocurvature` into `pyhton-interface`.
The branch context below distinguishes completed work elsewhere from the code
currently checked out. The unequal-cutoff getter fix and its tests were then
implemented locally on this branch. The comparison starts with the legacy
`Python-wrapper`/Makefile setup before the February 2026 build update
(`2281ea4c^`). That update introduced scikit-build-core, CMake and `pyproject.toml`
for the Python interface; they are part of the improvements summarized here.
The focused checks recorded below reran two short FH calculations; the broader
historical validation campaign was not repeated. Numerical convergence remains
separate work.

The interface has grown from a thermalization wrapper into a Python package for
thermalization, supported frequency-hierarchy (FH) calculations and scalar angular
power spectra. Users can configure runs, inspect results, save and reload them,
and read native C++ output files. The main remaining work is reproducible
validation and closing the gaps identified below.

## Working branch and scope

The working branch is **`pyhton-interface`**, based on `19fdcb85` (2 October),
with the local unequal-cutoff getter fix. Only the plan text was copied from the
newer branch; its native code, bindings, readers and tests were not imported.
The new getter code and regression tests were written on this branch.

| Work | Status on this branch |
|---|---|
| Core thermalization, supported FH transfer functions and scalar angular power spectra, NPZ persistence and native-file readers | Present. |
| Sphinx installation, runfile and API sources | Present; the later combined Doxygen/Sphinx website links are on the newer branch. |
| Dark-photon evolution and dedicated output tables added in November | Native implementation and reader updates are absent here. Existing photon-conversion support remains. |
| First Python fix: `evolve_dark_photons`, persistence and regression tests | Completed and tested in `8c77bda5` on `dark-photons-isocurvature`; absent here. The native field it binds is also absent. |
| Unequal-cutoff coefficient getters | Fixed here in `FHSolution`, using every evolved coefficient in the full state. Five regression tests pass, including a C++ output comparison and older NPZ recovery. |

The project-wide improvements below describe the updated interface on
`dark-photons-isocurvature`, including work newer than this branch. They do not
mean those later changes have been imported into this checkout.

Next on this branch: extend regression coverage, finish the parameter/documentation
audit and address recoverable errors within the supported workflows.
Dark-photon follow-up needs its native implementation before its
wrapper/tests can be applied here; copying the plans does not supply that code.

The installed `.venv-docs` package and Sphinx HTML were rebuilt from this branch
with the getter fix for the checks below. After future branch changes, rebuild
before treating either as evidence for that branch's behavior. Generated
`build-no-cmake/` files are local compilation artifacts and are ignored by Git.

## What improved compared with the original interface

| Area | Previously | Now |
|---|---|---|
| Installation | A custom `make Python` target produced `cosmotherm.so`, using a Python-header path hard-coded to a developer's Python 3.9 installation. | Introduced scikit-build-core and `pyproject.toml` to connect Python installation with CMake. Now `python -m pip install .` builds the native core and pybind11 extension together and installs the `cosmotherm` package into the chosen Python environment. Installing Python does not overwrite the standalone executable. |
| Native setup | Python maintained its own parameter-reading and cosmology/setup logic, with opportunities for differences from the executable. | Runfiles use the native parser; solves reuse native startup and normalization. Setup works on copies of Python inputs. FH cosmology caches are refreshed between solves. |
| Thermalization coverage | Heating modes 0–7 and reionization models 0–2 were accepted. | Heating modes 0–10, decay photon injection and reionization models 0–5 are exposed, together with source settings and optional global 21cm results. |
| Frequency hierarchy | No FH solver was exposed. | Background and single-wavenumber scalar anisotropy runs are available, with supported heating and photon sources, basis conversions and final spectra. |
| Angular power spectra | No Python angular power-spectrum workflow. | A scalar power-spectrum solver returns an `FHPowerSpectrumSolution` with named spectra and multipoles, and supports NPZ saving/loading. |
| Parameter handling | Parameter objects and help were more limited; some initialization was duplicated in Python. | Keyword construction, attribute assignment, printing, copy/deepcopy and pickling are supported. Defaults come from native structures, with deliberate Python choices such as thermalization files being off by default. Results record exposed run settings, including the dark-photon evolution switch. |
| Result access | Thermalization results exposed mutable fields and older overloaded getters, including `get_DIx`. | `CTSolution`, `FHSolution` and `FHPowerSpectrumSolution` provide named getters returning independent NumPy arrays. Thermalization and FH getters support interpolation within stored ranges. Spectral references and array shapes are documented. |
| Saving and output files | `save_solution` exported a text table without a matching result loader; thermalization native files were forcibly disabled. | `save_results`/`load_results` preserve public results and configuration in NPZ archives. Every public solver accepts `save_to`. Native file switches are independent, and `read_run`/`read_table` read existing files into named pandas tables. |
| Documentation | Binding help and the earlier general notebook were the main Python reference. | Sphinx installation, runfile and API pages exist, with parameter defaults read from the installed package. Thermalization and FH tutorials replace the older general notebook; a heating-response example is also tracked. A combined local website links Sphinx and Doxygen. |

These changes expose and reuse the native physics routines. They do not imply that
every C++ driver or every combination of settings has been validated through Python.

## Changes since the previous plan

The previous plan was dated 30 September, with later API notes added in October.
Several items it still described as future work are now implemented:

- **Sphinx documentation exists:** installation, runfile explanations, solvers,
  parameters, results and file readers are covered under
  [Documentation/sphinx](sphinx/index.rst). The combined build and its
  `Documentation/Documentation_Guide.md` instructions exist on the newer branch.
- **Power-spectrum results use the same public pattern as other solves:** an
  `FHPowerSpectrumSolution` replaces the earlier public dictionary, and all three
  solvers can save on completion. Invalid save options are checked before solving.
- **Legacy compatibility has been removed:** `get_DIx`, direct thermalization array
  attributes and the old `save_solution` export are absent from the public API.
  Thermalization archives use version 4; versions 1–3 are not loaded. FH archives
  use version 1. Older notebooks and archives may need updating or regeneration.
- **Dark-photon native output is connected:** the 2 November changes pass the
  evolution switch to FH file observers and add coefficient/spectrum tables to
  `read_run`. This is file-output support; dedicated dark-photon spectrum getters
  have not been added to `FHSolution`.
- **The native hierarchy cutoffs changed on 10 November:** neutrino and temperature
  cutoffs are independent again, while distortions and dark photons share
  `ell_max_FH`. Existing Python cutoff attributes still apply; numerical checks
  predating these changes do not validate the new implementation.
- **The dark-photon switch is exposed and preserved (11 November):**
  `FHParameters.evolve_dark_photons` supports keyword construction and assignment,
  matches the runfile setting, and survives copy/deepcopy, pickling and NPZ run
  configuration. Its default remains `False`.

## Current supported workflows

| Workflow | Coverage and boundaries |
|---|---|
| Thermalization | `solve_thermalization_problem` returns `CTSolution`: spectra, temperature/ionization histories, final distortion energy, visibility and optional 21cm signal. Detailed native diagnostics remain available through files. |
| FH single runs | `solve_frequency_hierarchy` supports `yn_system` and `yn_T_aniso_system`; heating is `no_heating`, `Gaussian_heating` or `Decay_heating`; sources are `no_source`, `Inject_T_shift` or `Dp_p_conversion`. FH supports reionization 0–5, without global 21cm output. |
| Scalar angular power spectra | `solve_frequency_hierarchy_power_spectrum` supports `yn_T_aniso_system` and returns native D_ell spectra in microK squared. Like the executable, it fixes k to 1e-5–0.5 inverse Mpc and overrides `zs=1e7`, `ze=1e-2`. |
| Runfiles | `read_parameter_file` dispatches `default`, `Freq_hierarchy_sing` and `Freq_hierarchy_power_spectrum`. Reading an FH system does not guarantee that a Python solver supports it. Native batch drivers are rejected; use explicit Python loops for supported single runs. |
| Native outputs | `read_run` supports thermalization, heating Green's scan members, FH and power-spectrum folders, including supported batch filenames. Reading batch files does not execute their drivers. `read_table` reads individual numeric tables and header metadata. |
| Local installation | Python 3.12+, C++17, OpenMP, GSL and Boost are required. Grace plotting is optional and off by default in Python. Runtime data still belongs to the source checkout; reinstall after moving it or changing C++ code. |

Important result conventions:

- `CTSolution.get_DI` uses the stored reference temperature `Tg`; final
  `get_DI_N` removes the number-conserving temperature shift. The native `DI_CMB`
  column uses a different reference. `get_Drho()` means `Te/Tg - 1`, whereas
  `Drho_rho_d` is the final fractional distortion energy.
- FH coefficient/state histories interpolate in redshift; spectra are stored at
  the final redshift and interpolate in frequency. Bases are computation,
  scattering and observer; `ell=None` selects the background. Final photon spectra
  cover multipoles 0–2, while histories can contain higher multipoles. Unavailable
  multipoles raise an error listing available values.
- On this branch, computation-basis `get_names(ell=...)` and `get_coefficients`
  follow each coefficient's cutoff. A block can contain y/mu without theta, or
  theta alone; absent coefficients raise `ValueError`. This is recovered from the
  full state for new solves and older NPZ files. Converted bases retain their
  stored coverage and still require a complete block including theta.
- Thermalization `write_outputs < 0` disables main native files, 0 writes the
  parameter report, and positive levels add spectra/histories. Python defaults to
  -1 and disables `special_outputs` when main output is off. `special_outputs="Greens"`
  enables the supported single-run Green's file; accepting the native `Greens-nu`
  label does not provide a photon-scan interface or a named reader entry.
- Archives store the public result, exposed configuration, units and versions.
  They are not checkpoints and do not embed external input files or every native
  diagnostic. Thermalization `spectra="final"` or a redshift list reduces saved
  spectra while retaining full histories; redshift lists choose nearest stored
  steps. FH saves all returned tables. Solver `save_to` defaults to
  `overwrite=False`; direct `save_results` defaults to `overwrite=True`.

For examples, see the [thermalization tutorial](../python%20notebooks/thermalization_tutorial.ipynb),
[FH tutorial](../python%20notebooks/frequency_hierarchy_tutorial.ipynb) and
[heating-response notebook](../python%20notebooks/heating_response.ipynb).

## Missing or incomplete work

### Completed elsewhere and remaining work

- [x] **Expose and preserve the dark-photon evolution switch — completed on
  `dark-photons-isocurvature`, not on this branch.** Added
  `FHParameters.evolve_dark_photons`, matching `FH: evolve dark photons`.
  Constructor, assignment, runfile parsing, copy/deepcopy, pickle and NPZ
  configuration checks pass, including short native runs with production off/on.
  See the 11 November regression record below.
- [x] **Handle unequal cutoffs in FH coefficient getters on this branch.**
  `FHSolution` recovers computation-basis tables from the full state, including
  y/mu beyond the temperature cutoff and theta beyond the distortion cutoff.
  Missing coefficients stay absent. The same getters work for solves and older
  NPZ archives, and coefficient arrays remain shared internally for saving.
  Raw coefficient requests through `get_state` direct users to `get_coefficients`,
  consistently with the lower multipoles. Converted-basis coverage is unchanged.
  Five tests pass; see the validation record below.
- [ ] **Extend reproducible regression coverage.** This branch now contains
  `python/tests/test_fh_getters.py`. The dark-photon-specific tests remain in
  `python/tests/test_fh_parameters.py` in `8c77bda5`, outside this branch.
  A broader regression suite and CI workflow remain to be added.
  Earlier comparison scripts and outputs are
  local or ignored. Preserve representative thermalization, FH, scalar
  power-spectrum and reader checks, with inputs, revisions and tolerances.
- [ ] **Validate the native/Python behavior of the branch under test.** Rebuild
  from its source. The getter fix has one short Gaussian-heating comparison
  against native output; broader representative cases remain. On the newer
  dark-photon branch, extend comparisons of
  representative dark-photon runs, output tables and saved results.
  Include unequal neutrino/temperature/FH cutoffs and sequential changed-cosmology
  runs. The September validation record predates the November native changes.
- [ ] **Establish scientific convergence for research cases.** Vary the relevant
  frequency, redshift, multipole and wavenumber resolutions. Extend comparisons
  as cosmology, heating, 21cm, atomic-source and temperature-shift cases are used.
  Agreement between entry points is not a convergence study.
- [ ] **Finish recoverable error handling.** Selected Python checks already raise
  exceptions, but native `throw_error()`/`exit()` paths can still terminate a
  notebook process. Exercise malformed inputs, missing data and recovery between
  runs; the shared native cleanup is tracked in [TIDY.md](../TIDY.md#deferred-shared-validation-and-output-handling-for-c-and-python).
- [ ] **Finish the documentation audit.** Check parameter names, effective native
  overrides, spectral conventions and unsupported drivers against the bindings.
  Add the heating-response notebook to the Sphinx tutorial index. Reconcile stale
  roadmap/TIDY statements: Sphinx now exists, and output level 0 writes the
  parameter report. Build API docs against an installation matching current source.

### Optional additions, chosen by research need

These are missing capabilities or deferred checks, rather than prerequisites for
using the supported workflows:

- [ ] Dedicated in-memory dark-photon spectrum access. Raw `alpha_bg`, `alpha_ell`
  and `beta_ell` histories are collected with the full state and can be accessed
  through `get_state`; `get_DI` only reconstructs photon spectra in the three
  existing bases. Dark-photon spectra can currently be read from native files.
- [ ] Dedicated heating Green's scans, photon-injection `Greens-nu`/`Greens-nu-z`
  scans and a native visibility driver. Explicit thermalization loops and the
  heating-response notebook already cover some scan use cases. Native Green's
  spectra are not divided by injected energy fraction; the notebook uses
  `Drho_rho_d / heating.f_h` for the native visibility convention. Its scan NPZ is
  read with `np.load`, rather than the single-run `load_results` format.
- [ ] Additional FH systems, FH acoustic-heating/transfer/database workflows,
  tensor power spectra, native batch/loop drivers and specialised anisotropy/GW/PCA
  drivers. FH acoustic heating needs database inputs and resource cleanup;
  thermalization's approximate acoustic-heating mode is already exposed.
- [ ] Linux installation/runtime validation, deferred by decision; handle reported
  problems as they arise. Native Windows support is a separate build decision.
- [ ] Public wheels/PyPI, release CI, relocatable runtime data, hosted documentation,
  solver checkpoints, plotting redesign and safe concurrent execution. The
  process-wide native state still prevents a thread-safety guarantee.
- [ ] Optional `exact` solver timing/validation and visibility injection-redshift
  sensitivity checks, parked in [TIDY.md](../TIDY.md#optional-validation--only-when-needed).

## Existing validation evidence

### Unequal-cutoff getter regression, 11 November 2026 — this branch

Rebuilt `pyhton-interface` (`19fdcb85` plus the local getter fix) into `.venv-docs`
and ran:

```sh
OMP_NUM_THREADS=2 .venv-docs/bin/python -m unittest discover -s python/tests -p test_fh_getters.py -v
```

All five tests pass. Constructed result tables check both cutoff directions,
available names, missing-coefficient errors, scalar/array interpolation, unchanged
converted tables, independent returned arrays and new/older NPZ archives.
The archive check also verifies that recovered coefficients share stored arrays
with the full state instead of duplicating them in the NPZ file.

A short native solve uses `yn_T_aniso_system`, Gaussian heating with Drho/rho=1e-5,
z_heat=9.5e4, relative width 0.01, z=1e5 to 9e4, k=0.001 inverse Mpc, yn_max=0,
ell_max_neutrino=4, ell_max_theta=4, ell_max_FH=8 and zpts=8. Returned y/mu at
ell=8 are finite and agree with the C++ full-state file at rtol=5e-6 (its text
precision), with atol=1e-50. The same histories survive NPZ loading exactly.
This checks result access and file consistency, not scientific convergence.
Native evolution and file writers were unchanged.

The Sphinx build passed with warnings treated as errors, using this branch's
rebuilt package. Its result reference explains partial coefficient blocks and
older-archive recovery.

### Dark-photon switch regression, 11 November 2026 — newer branch only

These checks ran on `dark-photons-isocurvature` with the changes now committed
as `8c77bda5`. The test file and native implementation are not present on
`pyhton-interface`, so this is retained evidence for the newer branch, not a
command that currently runs here. Its source was rebuilt into `.venv-docs`:


```sh
OMP_NUM_THREADS=2 .venv-docs/bin/python -m unittest discover -s python/tests -p test_fh_parameters.py -v
```

All four tests pass: default/assignment, keyword construction with copy/deepcopy
and pickle, runfile reading with pickle, and native evolution with NPZ saving and
loading. Both switch values are checked. The short runs use `yn_T_aniso_system`,
no heating, `Dp_p_conversion`, z=1e5 to 9e4, zcon=9.5e4, gamma_X=1e-6,
relative width 0.01, k=0.001 inverse Mpc, yn_max=0, all ell cutoffs=4 and zpts=8.
The returned `alpha_bg` is finite and nonzero when production is enabled and zero
when disabled; run configuration and NPZ metadata preserve the switch. Loaded
histories agree exactly with the saved result. This verifies the interface and
serialization, not convergence or the unequal-cutoff issue.

The Sphinx HTML build also passed with warnings treated as errors. The generated
parameter reference includes the new property and its `False` default.

### Earlier recorded checks

The following records are retained from the earlier plan. They establish specific
consistency checks at earlier revisions, rather than validation of the current
checkout or every supported setting.

| Recorded check | Evidence and limits |
|---|---|
| Thermalization and cosmology, 16 September | Short runs covered heating 0–10, decay photon injection, reionization 0–5, temperature shifting and global 21cm. Model 3 agreed with standalone C++ histories/final spectra at relative tolerance 1e-10. PDE, PDE-non-linear and exact-Msc were checked; `exact` was incomplete. Some checks used older API/archive versions. |
| FH and repeated solves, September | Short comparisons covered no/Gaussian/normalized-decay heating, numerical M treatment, state/basis/spectrum tables and changed-cosmology A–B–A runs. These checks predate dark-photon evolution changes. |
| Separate scalar-PS runs, 30 September | At `22e377b8`, Python and the executable used matching Gaussian-heating runfiles, `yn_max=0`, all ell cutoffs 5 and `OMP_NUM_THREADS=4`. All 15 spectra over ell 2–4000 were finite; output text files were byte-identical. Full-precision Python values matched native text at eight significant digits; largest peak-normalized difference was 3.24e-8. |
| Tutorial archive replay, 30 September | All 20 thermalization and 17 FH code cells passed in fresh processes using matching existing NPZ results in place of solver calls. Save/load, getters, interpolation, readers and figures were checked. This was not a fresh solver/notebook integration run. |
| Single-run Green's output, 30 September | A short injection run produced a 1,543-row, 12-column Green's file. Reader x, DI and DI_N matched the corresponding final-spectrum file with rtol=1e-12. This checked output consistency, not convergence. |

The scalar-PS runfiles, provenance, comparison results and repeat scripts remain
locally under `outputs-pytest/ps-native-comparison/` (Git-ignored). The recorded
comparison uses rtol=5e-8 and atol=1e-12 times each native column's peak; its
runfiles contain local output paths. Preserve portable inputs/scripts in Git
before relying on this as a regression check. The longer historical record is
available in the previous version of this file (`577fd5a9`).

Reionization models 3–4 also rely on the fixed
`Tools/Global_21cm_modelling/Data/dFcoll_dz.dat` table: changing cosmology in Python
does not regenerate its precomputed cosmology assumptions. This remains a model
limitation when choosing scientific validation cases.

## Sources checked for this summary

The review used the versions on `dark-photons-isocurvature` through `8c77bda5`.
The links below open this checkout's versions, which can differ.

- [Build and packaging](../pyproject.toml), [CMake targets](../CMakeLists.txt) and
  [public exports](../python/cosmotherm/__init__.py).
- [Parameter bindings/parser](../python/CT_python_bindings_input.h),
  [thermalization setup](../python/CT_python_bindings_eval.h) and
  [FH bindings/collection](../python/CT_python_bindings_fh.h).
- [Thermalization getters](../python/CT_python_bindings_output.h),
  [FH result objects](../python/cosmotherm/fh.py),
  [archives](../python/cosmotherm/results.py) and
  [native-file readers](../python/cosmotherm/output_files.py).
- [Current runfile conventions](../runfiles/Runfile_Guide.md), Sphinx sources,
  tracked notebooks and the existing scalar-PS comparison artifacts.
