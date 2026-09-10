# Python interface: audit and work plan

Audit date: 10 September 2026. Examined branch: `pyhton-interface`, at `6c719a8a`.
Companion: [project roadmap](../CosmoTherm_Roadmap.md), Phase 4.

The existing interface is worth retaining. Jiten Dhandha's bindings already provide
a complete basic thermalization workflow, and Sara's scikit-build-core packaging
provides the route to installing it. The agreed priority is a reliable local build,
then extending physics coverage and all associated parameters, with correctness
checks and Python/C++ comparisons alongside each extension. Public distribution
is deferred until the interface is finished.

This is an implementation plan, not a claim that the interface has passed numerical
validation. No solver or build configuration was changed during this audit.

## 1. Establish which build we are extending

### Build follow-up, 10 September 2026

The build branch has now been merged into `pyhton-interface`. Local packaging was
then repaired and verified on macOS with GCC 15.2 and Python 3.14:

- Fixed the missing bindings include directory and automatic GCC selection when
  scikit-build-core supplies Python's default compiler. Explicit `CXX` and CMake
  compiler choices remain respected; toolchain files bypass automatic selection.
- Added the importable `cosmotherm` package and installed plotting helpers.
  NumPy, SciPy and Matplotlib are direct dependencies; plotting is part of the
  intended workflow.
  CMake is discovered/provisioned by the build backend, not a runtime requirement.
- Limited Python builds to `_core` and its library dependencies, preserving the
  standalone executable. Corrected ignore rules hiding the package and tests.
- A clean temporary environment installed the package with plotting dependencies
  and `CXX` unset (using the then-existing `plot` extra). The installed
  API performed a short default evolution from a temporary working directory,
  loaded native data and returned finite arrays without creating output files.
- Automatic compiler selection, explicit override rejection for incompatible
  AppleClang, and standalone C++ configuration checks passed. Linux build and
  numerical accuracy validation remain outstanding.

See `README.md` for current installation commands and
`python/tests/check_installed_package.py` for the smoke check. The audit below records the
pre-merge state; the completed build work supersedes its corresponding gaps.

### State at the original audit

The roadmap and the checked-out source describe different build states:

| Location | Actual state |
|---|---|
| Current branch, `CMakeLists.txt` | Builds `_core` against pre-existing `libCosmoTherm.a` and `Tools/CSpack/libCSpack.a`; forces `/opt/homebrew/bin/g++-15`; requires Grace and OpenMP; does not discover Boost. |
| Current branch, `pyproject.toml` | Uses scikit-build-core, package name `cosmotherm`, version `0.0.1`, Python >=3.12; installs the extension under `cosmotherm`. |
| `build-cmake` at `f93f7a7f` | Compiles the libraries from source, enables position-independent code, discovers dependencies, makes Grace optional, and builds `_core` under `if(SKBUILD)`. This work is not yet in the current branch. |
| Local roadmap | Records the portable CMake work, but still describes OpenMP as optional. The actual `build-cmake` branch requires it. |

**First implementation step:** integrate the reviewed `build-cmake` changes into
this branch by merging `build-cmake`, then continue the Python work here while
preserving the C++ build. Its Python target already exists; it needs validation
and enough package completion for reliable local installation and import.
Verify runtime data access for that installation now; relocating a distributed
wheel independently of the source checkout is deferred.

`README.md` exists on `build-cmake`; this checkout instead contains `README.rst`.
The roadmap is locally excluded from Git, so this tracked-plan candidate is also
useful as a shareable record of the Python work.

## 2. What already exists

| Component | What it provides | Evidence |
|---|---|---|
| Extension module | `_core`, three functions: `read_parameter_file`, `solve_thermalization_problem`, `save_solution` | `python/CT_python_bindings.cpp` |
| Inputs | `SolverParameters`, `CosmologyParameters`, `HeatingParameters`; keyword constructors, copying and writable properties | `python/CT_python_bindings_input.h` |
| Runfile reading | A separate Python-side parser returning the three parameter objects as a dictionary | Same input header |
| Solver adapter | Validation, cosmology setup, verbosity forwarding, `write_outputs=-1`, one thermalization solve | `python/CT_python_bindings_eval.h` |
| Results | `CTSolution`: redshift/frequency grids, spectral distortion, temperatures, ionization fractions; array getters, interpolation, intensity conversion and text export | `python/CT_python_bindings_output.h` |
| Native result capture | `py_Results` is populated inside the current PDE evolution loop | `Thermalization_Module/Solve_PDE.h`, `Solve_PDE.cpp` |
| Plotting | Spectrum plots and animations | `python/plotting_functions.py` |
| Examples | Substantial API documentation notebook, a test runfile, and a smaller exploratory notebook | `python/cosmotherm - documentation.ipynb`, `python/parameters-testing-py.ini`, `Testing.ipynb` |

Keep these as starting points. There is no need to replace pybind11 or write a new
solver. Tests and a small importable Python package are more valuable than a wholesale
rewrite of the binding classes.

## 3. Confirmed gaps and defects

### Installation and package layout

- No `cosmotherm/__init__.py` or equivalent public Python package is tracked.
  CMake installs `cosmotherm._core`, while the notebooks call
  `import cosmotherm as ct; ct.read_parameter_file(...)`. Public re-exports are missing.
- The pybind11 submodule is uninitialized in this checkout. An isolated CMake
  configure attempt reached the explicit missing-submodule error; compilation and
  import were therefore not verified.
- The current CMake file requires prebuilt archives. The portable branch fixes
  this dependency, but has not yet been integrated here.
- NumPy is imported by result helpers and plotting, but is not a direct runtime
  dependency. SciPy is imported by interpolation and is not declared at all.
  Matplotlib remains mandatory by project choice; CMake was
  declared as a runtime dependency although its role is building the package.
- The apparent UV build-dependency configuration is actually a
  `[dependency-groups]` entry named `cosmotherm`, not a UV configuration table.
- Python >=3.12 conflicts with classifiers advertising 3.9–3.11. Author metadata
  still contains placeholders. The Beta classifier is not supported by a test suite.
- No install rules package the runtime tables. Compile-time source paths occur in
  CosmoTherm, Bremsstrahlung and Recfast++; some paths are initialized in global
  variables before a Python function could set them. A wheel built in a temporary
  source tree can install successfully yet fail when it needs data. Verify the
  chosen local install workflow now, including any temporary build paths. Full
  data bundling for public distribution is deferred.
- No tracked Python test suite or CI workflow was found. Commented pytest and
  wheel-build examples in `pyproject.toml` are not active checks.

### Scientific and API correctness

- **`get_Drho()` reverses its arguments.** `calc_Drho(Te, Tg)` calculates
  `Te/Tg - 1`, but both getters call `calc_Drho(self.Tg, self.Te)`. Text export
  instead uses the stored native `Drho`. These paths need to agree.
- **The no-argument `get_DIx()` does not call `get_Dnx()`.** It casts the bound
  method itself to an array. The other overloads invoke the method correctly.
- **Runfile parsing has drifted.** A literal-key comparison found 53 distinct keys
  in the Python parser and 211 in the main C++ parser. These counts span different
  runmode coverage, so they are not a percentage-complete measure. Concrete drift
  within shared functionality includes the six old atomic keys: the Python parser
  reads `include Atomic emission terms`, for example, while the C++ parser uses
  the `atomic trans:` namespace. Python also omits `solver T shift eps dis`.
- **Defaults depend on how parameters are created.** The Python cosmology
  constructor sets `Omega_m=0.31`, while the C++ constructor used by the Python
  runfile reader defaults to `0.26` if that key is absent.
- **Startup logic differs.** Python always assigns `HeatingPars.f_ann` to
  recombination parameters; C++ startup applies it only for heating mode 1.
  The Python solve also mutates the caller's solver and cosmology objects.
- Validation covers only a few enums. Invalid grids, non-finite values, inconsistent
  inputs and invalid data paths need predictable handling before entering numerics.
- Native `throw_error()` calls `exit()`, and the low-level parser also has an
  exit path. A pybind11 exception translator cannot catch process termination.
  Failures reachable from Python can therefore terminate a notebook kernel.
- The result comment says `Dnx` is frequency-major, but accumulation and getters
  use `[redshift, frequency]`. Fix the contract and documentation together.
- Interpolation always takes logarithms of 1D values, including `Drho` and species
  fractions that can be zero or negative. The 2D helper assumes enough samples for
  its default spline. Define signed/zero handling, small-grid behavior, sorting and
  out-of-range policy explicitly.
- Export accepts writable, potentially inconsistent result arrays; it does not
  check output-file opening, and its NumPy index input is traversed as contiguous
  memory without requesting contiguous layout. Check shape and index handling.

### Reliability and usability to investigate

These are audit targets, not experimentally demonstrated failures:

- Sequential runs with changed cosmology/heating may encounter retained global
  state or caches. Test A–B–A results against independent fresh-process runs.
- The solve retains the GIL and redirects C++ stdout into Python. Review global
  state and stream safety before releasing the GIL or allowing concurrent calls;
  releasing it alone does not make the solver safe for threads.
- Verify NumPy ownership/copy behavior and result lifetime. Do not assume that a
  pointer-based array constructor creates a dangling view without checking the
  pinned pybind11 implementation. Prefer a clear owned-array contract initially.
- Full spectra are appended during every evolution output step, including C++
  runs. Measure memory and later offer final-only or sampled-history output.
- Check the fixed `270.0e+6` intensity conversion against the chosen temperature
  and units convention, including changed cosmologies and temperature shifting.
- Plotting changes global Matplotlib settings and requires LaTeX; animation saving
  requests ffmpeg. Make these optional conveniences and test ordinary headless plots.
- `Testing.ipynb` points at `runfiles/parameters-testing-py.ini` although the file
  is under `python/`, and references an undefined `results2`. It is not a regression test.

## 4. Physics coverage map

| C++ capability | Current Python coverage | Proposed stage |
|---|---|---|
| Default thermalization, heating modes 0–7 | Bound, but not regression-validated | Initial validated workflow |
| PDE, nonlinear PDE, exact and exact-Msc solver selection | Accepted by the validator | Verify each claimed solver; keep costly cases in a slower suite |
| Atomic sources and recombination controls | Partial, with parser drift | Initial parameter audit |
| Heating mode 8: soft emission | Rejected by Python validation; parameters not exposed | First physics extension |
| Heating mode 9: cosmic strings | Rejected; nested parameters not exposed | First physics extension |
| Heating mode 10: photon conversion | Rejected; nested parameters not exposed | First physics extension |
| Greens, Greens-nu, Greens-nu-z, visibility | Rejected by Python runfile reader | Dedicated adapters and result contracts |
| Frequency hierarchy and FH power-spectrum workflows | No Python runmode entry point | Separate milestone after the default workflow |
| Anisotropy workflows | No Python runmode entry point | Separate milestone with its own reference cases |
| Batch/loop execution, 21cm and PCA controls, callbacks/restarts | No complete public API | Prioritize by research use; record supported scope explicitly |

The compact Greens/FH/FH-PS examples in the roadmap cannot serve as the first
Python solve tests: the current reader rejects their runmodes. Start with a small
`default` case, then add these examples when their adapters exist. Cosmic-string
and PCA tutorials likewise depend on adding the required API coverage.

## 5. Ordered implementation milestones

The build is essential now. Extending physics and its linked parameters is the
main implementation work once local installation is reliable. Public distribution
is outside the current scope until the interface is finished.

| Order | Work | Completion check |
|---|---|---|
| 1 — Local build and import | Merge `build-cmake` into `pyhton-interface`; complete package re-exports; correct build/runtime dependencies and Python requirements; initialize the pinned pybind11 dependency; verify runtime data lookup for the chosen local installation. | A fresh checkout builds and installs locally without manual archives; the documented API imports and a data-dependent calculation runs from another working directory with the checkout retained. C++ configure/build still works. Validate the build on macOS and Linux. |
| 2 — Physics and parameter map | Compare current C++ settings against bindings for each workflow, including nested structures, defaults, runfile names, units, valid ranges, conditional requirements and derived startup settings. | A coverage checklist identifies each missing or mismatched setting and its connection to the physics; unsupported combinations are explicit. |
| 3 — Extend default thermalization | Bring modes 0–7 and shared atomic/recombination settings up to date; expose modes 8–10 with their complete nested parameters and startup logic. Fix known accessor, parsing and default mismatches as part of establishing a trusted baseline. | A small default baseline and each newly supported mode agree between CLI and Python within defined tolerances. File-based and programmatic configurations agree; outputs have documented shapes and units. |
| 4 — Extend other workflows | Expose Greens/visibility, frequency hierarchy and anisotropy drivers through callable native functions. Set their order by research need and track remaining batch/loop, 21cm and PCA coverage explicitly. | Each supported workflow has its complete parameter setup, defined results, an executable example and a CLI comparison test. |
| 5 — Reliability throughout | As each path is exposed, replace reachable fatal exits with recoverable errors and CLI boundary handling; validate input/export and interpolation; test state reset, output suppression and array ownership. | Invalid input or missing data raises an exception without terminating Python; A–B–A runs agree with fresh-process results; input mutation is eliminated or explicitly documented and tested. |
| 6 — Examples, documentation and regression coverage | Maintain the thin Python API, usable NumPy results, plotting and working notebooks alongside the physics changes. Expand regression checks and macOS/Linux CI as coverage grows. | Local install → configure → solve → inspect → save → plot works for documented workflows. Reference outputs record configuration and provenance; optimization has a trustworthy regression suite. |

Milestones 5–6 apply throughout implementation, not only after all physics is
exposed. Start with a small default comparison in milestone 3, then add tests for
each extension. Packaging polish must not delay physics work once the local build,
installation and data access are dependable.

For the API, retain the existing three parameter classes and function names where
practical, extending the structure for additional physics settings. A later
`run(...)` convenience wrapper can be added without making existing notebooks
migrate immediately. Keep native binding details in `cosmotherm._core`, with
interpolation and plotting maintained in Python where appropriate.

### Deferred until the interface is finished

- Public wheels, PyPI publication and a public release process.
- Standalone distribution without the source checkout, including full runtime-data
  bundling and native-library dependency packaging. Local installation must still
  resolve data reliably now; temporary build paths are not an acceptable dependency.
- Source-distribution release checks, broad distribution build matrices and final
  publication metadata/licensing preparation.
- Hosted API documentation and tutorial publication. Local documentation and
  executable examples remain part of the current work.

## 6. Verification performed for this audit

- Read the roadmap, packaging files, all four binding files, plotting helper and
  both notebooks; inspected the native result collection, current parser/startup,
  fatal-error helpers and runtime data paths.
- Compared local branch contents with `build-cmake`; no branches were merged.
- Compared literal runfile keys and inspected specific default/startup mismatches.
- Ran CMake configure in `/private/tmp/cosmotherm-python-audit-20260910` with the
  packaging project name/version supplied. GCC 15.2.0 was detected, then configure
  failed at the missing pybind11 submodule check in `CMakeLists.txt:26`.
- No wheel, import, solver run, numerical comparison or Linux build was performed.
  Import, solver comparisons and Linux build checks remain current work; public
  distribution checks are deferred. None is an inferred success.
