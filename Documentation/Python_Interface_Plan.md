# Python interface: current status and remaining work

This is the current backlog after the decay-injection normalization fix. The original
10 September audit is retained below as history; its gap list is not current.
Priority remains native C++ reuse, consistent parameter meanings, small reviewable
changes, and a working local interface. FH and public distribution are deferred.

## Completed foundation

- [x] Local CMake/scikit-build-core build, importable package, required numerical and
  plotting dependencies; macOS build and short data-dependent runs checked.
- [x] Default thermalization entry point accepts heating modes 0–10 and decay photon
  injection. Flat heating properties cover the five nested physics parameter objects.
  Derived quantities and caches are intentionally not configurable inputs.
- [x] Reuse native `convert_entries` for runfiles and `set_startup_data` for setup.
  Old runfile aliases and Python-only runfile keys were removed.
- [x] Native parameter defaults are reused, with the intentional Python output default
  of 0. Explicit runfile/constructor values override it. Setup uses local copies.
- [x] One output control: solver `write_outputs`. Python 0 means no files/directories
  (translated to native -1); positive levels use native formats, paths and suffixes.
  The notebook chooses `.python.dat`; this is not a library naming rule.
- [x] Fixed missing getter call, reversed temperature arguments, result shape/index
  checks, contiguous index conversion and export stream checks; reduced spline order
  for small grids. Log interpolation now rejects nonpositive values explicitly.
- [x] Keyword-constructor cleanup on exceptions, basic grid validation and checked
  output-directory creation. Shared native follow-ups are recorded in `TIDY.md`.
- [x] Fixed native decay setup rejecting `f_dec`/`DN_N` when `Drho_rho` is zero.
  Short runs succeeded with each normalization; the energy-normalized case matched
  the pre-fix result within numerical tolerance.
- [x] Notebook example: saved-step animation, native final-spectrum output, terminal
  instructions for the user's C++ run and loading that reference for comparison.
  Plotting helper remains essentially original, with external LaTeX disabled.

These are implementation and limited-check milestones, not a claim that every
physics combination, solver or platform has been scientifically validated.

## 1. Small remaining work in the existing interface

| Priority | Item | What is missing / completion check |
|---|---|---|
| Follow-up | Audit remaining editable parameter coverage | `Fb`, `sigma_b` and `eps_dis` now have Python properties, constructor keywords and printed summaries, using native defaults and the existing runfile reader. Audit any remaining public configuration fields by intended use, rather than exposing internal caches. |
| Done | Remove the partial extra parameter class | Removed the unused `_core.PhotonInjectionParameters` prototype. Photon-injection settings remain available through flat `HeatingParameters` properties; the native `Photon_Injection_pars` object is unchanged. |
| Small/medium | Interpolation policy | The 1D helper now retains log-log interpolation for positive histories and uses linear values against log(redshift) for histories containing zero/negative values. Queries remain restricted to the stored positive redshift range and at least two distinct samples. Further policy changes, including z=0 or single-step interpolation, require separate review. Audit 2D ordering, duplicate grids and extrapolation explicitly. Keep raw getters usable. |
| Done; broader validation later | Intensity convention | `get_DIx()` now uses native physical constants and the stored `Tg/(1+z)` reference temperature for each spectrum, replacing `270.0e6`. Requested-redshift overloads interpolate that reference temperature. Detailed comparisons across temperature-shifting runs remain part of the broader validation. |
| Small | Current user documentation | Update the API documentation notebook for the shared reader/setup, flat parameter names, output levels and supported scope. Keep runnable examples compact and preserve comments/credits. Remove obsolete limitations and distinguish native files from the text export. |

Scope clarification: the required ionization and temperature histories are the
post-run quantities available in `CTSolution` and the detailed native output. A
standalone background-history convenience function is not required and is excluded
from this work.

## 2. Agreed implementation work

### All native reionization models

Bindings and setup now cover the native model selectors 0–5. Numerical model
comparisons and full low-redshift runs remain deferred, at the user's request.

| Model | Native prescription | Additional configurable source inputs |
|---|---|---|
| 0 | No reionization | None |
| 1 | Poulin | Native prescription has fixed coefficients |
| 2 | JC | Native prescription has fixed coefficients |
| 3 | Complete reionization with the native star-formation source | Five `reion_` properties below |
| 4 | Slow reionization adaptation | Same five properties |
| 5 | Native tanh switch in the recombination history | Fixed native transition; no runfile controls for its centre/width |

- [x] Expose `reion_f_star`, `reion_N_ion`, `reion_f_esc`, `reion_f_X`,
  `reion_f_alpha` on `CosmologyParameters`, including keywords and printed summaries.
- [x] Preserve native `Cosmos_parameters` and `Pars21cm` together in the Python
  cosmology object, and copy them into the native layout before each solve.
  Reset the native 21cm parameter state for each solve, including models 0–2 and 5.
- [x] Reuse the existing native runfile reader, retaining its parsed `P21cm` settings.
  No duplicate parsing or legacy aliases were added. Source keys are read for
  models 3–4, following native behaviour.
- [x] Initialize `Pars21cm` with current-runfile defaults in its native header;
  it previously left its fields uninitialized. Both switches default to false;
  source defaults are 0.1, 4000, 0.1, 1, 1 respectively.
- [x] Keep standalone `Model 21cm signal` output unsupported. `reion_f_alpha` is
  preserved for consistency with the native source object; the reionization terms
  themselves use the other four settings.
- [ ] Compare post-run histories for the models during subsequent validation.

Example direct configuration (existing solve API unchanged):

```python
cosmology = ct.CosmologyParameters(
    reion_model=3,
    reion_f_star=0.1,
    reion_N_ion=4000,
    reion_f_esc=0.1,
    reion_f_X=1.0,
    reion_f_alpha=1.0,
)
results = ct.solve_thermalization_problem(solver, cosmology, heating)
# Select a run ending at low redshift to see reionization in the returned histories.
```

Native runfile equivalents retain their current names: `Reionization model` and
`21cm modelling: f_star`, `N_ion`, `f_esc`, `f_X`, `f_alpha` (each with the prefix).
`reion_f_X` is separate from particle-decay `HeatingParameters.f_X`.
Models 3–4 reuse `Tools/Global_21cm_modelling/Data/dFcoll_dz.dat` through the native
runtime data path. That table is precomputed for the assumptions of the accompanying
native generation script; changing Python cosmology does not regenerate it.
No standalone background-history function is added.

### Save and reload complete Python results

The user wants to retain expensive completed runs without repeatedly parsing native
text files with different layouts. Native final-spectrum output remains useful, but
is no longer the only requested persistence mechanism.

- [ ] Add one consistent save/load format that reconstructs a usable `CTSolution`,
  including all stored spectra, grids, temperatures and ionization histories.
- [ ] Preserve input parameters and format version, plus the code version where
  available. Decide how to attach this metadata: the current result object does not
  yet retain the complete input configuration.
- [ ] Consider a NumPy `.npz` archive with explicit arrays and structured metadata;
  choose the final schema and API before implementation. Avoid requiring pickle.
- [ ] Ensure loaded results support the same getters, interpolation and plotting as
  in-memory results. Check a save/load round trip, including signed/zero histories
  and the temperature information required by `get_DIx()`.
- [ ] Offer optional automatic saving after a successful calculation. Write through
  a temporary file and finalize on success so an incomplete write does not replace
  an existing complete archive. Make overwrite behaviour explicit.
- [ ] Preserve existing native text outputs and distinguish the archive from the
  existing `save_solution` text exporter; avoid silently changing its format.

Illustrative API only, not implemented or finalized:

```python
results.save("my_run.npz")
results = ct.load_solution("my_run.npz")
results.get_Xe()
results.get_DIx()
```

Saving completed results protects analysis across kernel restarts. It does not
recover a calculation interrupted before saving, and is not a solver checkpoint.
Interrupted-run recovery is separate, unrequested work.

### Compact examples and documentation

- [ ] Basic run from a current native runfile, with post-run spectrum and histories.
- [ ] Direct Python parameter configuration for representative heating mechanisms.
- [ ] Reionization model selection and its associated parameters/file inputs.
- [ ] Native output levels, output paths and distinct Python/C++ filename suffixes.
- [ ] Save, restart, reload and continue analysis once persistence is implemented.
- [ ] Extend the existing comparison notebook where practical rather than creating
  many files. The user launches native reference runs from the terminal; examples
  import those outputs. Explain stored getters versus interpolated queries and units.

### Additional native drivers

- [ ] **Heating Green's function (`Greens`)**: adapt the existing driver into a callable
  path that returns injection-redshift grids and final spectra/normalizations. It
  currently loops over solves and writes files. Reuse its physics settings; decide
  how to expose results without duplicating the driver. This is more than one binding.
- [ ] **Photon-injection Green's functions (`Greens-nu`, `Greens-nu-z`)**: separate from
  the heating Green's function, with injection-frequency and possibly redshift axes.
  Define array shapes and normalization before implementation.
- [ ] **Thermalization visibility**: expose its native calculation and returned
  visibility quantities. Do not confuse this with a background ionization history
  or Thomson-scattering visibility. Confirm which quantity is wanted first.

For each addition: one native path, the necessary input fields, explicit result
meaning/units, a compact notebook example, and a comparison with a trusted native run.
Avoid implementing all three merely because they are available in the executable.

## 3. Reliability and scientific comparisons — broader work deferred

The user prefers broader validation during actual use, rather than a dedicated
reliability phase now. Keep focused checks for each implementation change and
record unresolved limits; the items below are not all prerequisites for proceeding.
For the current batch, reinstall, restart the kernel and rerun the existing
comparison notebook as the final user-side integration check (not yet confirmed).


- [ ] Representative Python/native comparisons for the supported modes and solver
  choices, including non-linear/exact cases, atomic sources, reionization and
  temperature shifting. The single short mode-6 comparison and other smoke runs
  are not a complete reference set. Let the user launch C++ reference runs from
  the terminal; Python examples should load their files.
- [ ] A–B–A calculations with changed cosmology/heating versus fresh-process results,
  to check global state and cache reset. No claim of thread safety or concurrent
  solves; GIL release is not an isolated performance fix.
- [ ] Shared recoverable errors: native `exit()` paths can still kill Python.
  Selected wrapper checks are not comprehensive. Shared grid checks, directory
  errors and output-level conventions are deferred in `TIDY.md`.
- [ ] Missing/malformed runfiles and missing runtime data: make failures predictable
  without duplicating the complete native parser in the wrapper.
- [ ] Broader array/interpolation/export checks as those behaviours change. Keep the
  existing installation check and notebook; do not add many narrow test files.
- [ ] Verify the local build and runtime-data lookup on Linux. macOS/GCC is checked;
  retain the source checkout for data access under the current installation model.

## 4. Larger or optional scope — not required for the next small fixes

- [ ] **FH**: its own settings, execution paths and result types; includes multiple
  workflows, not just another heating mode. Do not start in the current small-fix pass.
- [ ] **Standalone 21cm workflows**: separate scope beyond the dependencies required
  to support all native reionization models above.
- [ ] **Anisotropy, gravitational-wave, power-spectrum/PCA and other specialised
  drivers**: select by research need rather than promising complete executable parity.
- [ ] **Batch/loop orchestration**: ordinary Python loops are already possible, but
  native scan drivers and safe parallel execution are not exposed as a complete API.
- [ ] **Solver checkpoints and interrupted-run recovery**: separate from the requested
  completed-result save/load feature; not currently requested.
- [ ] **Plotting-library redesign**: deferred by user preference; keep styling and
  animation experiments in the notebook rather than expanding the helper API now.
- [ ] **Public wheels/PyPI, relocatable runtime data, release CI and hosted docs**:
  deferred until the interface is finished; local build reliability remains in scope.

## Suggested next order

1. Finish the current batch: user reinstalls and reruns the existing notebook when
   ready; review and commit only when requested. Parameter additions, redundant-class
   removal, signed/zero interpolation and native intensity conversion are implemented
   and have focused checks. Broader interpolation edge cases remain above.
2. Implemented: bindings/setup for native reionization models 0–5 and their source inputs.
   Numerical checks remain for later use.
3. Add complete-result save/load and an example; agree the archive schema and metadata
   handling first. This is now requested scope, unlike the earlier final-file-only plan.
4. Build compact examples alongside features and finish the current-runfile parameter audit.
5. Select the needed Green's-function and thermalization-visibility drivers; FH follows
   as a separate larger stage. Public distribution remains deferred.

The native intensity formula currently remains inline in C++ and is reproduced in
the wrapper using the same constants. A shared conversion helper was discussed but
has not been introduced; it is optional code organization, not missing physics.

## Historical audit

<details>
<summary>Original audit and build notes (superseded by the status above)</summary>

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

</details>
