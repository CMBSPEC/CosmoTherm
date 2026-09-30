# Python interface work plan

Updated 30 September 2026 after checking the current bindings, Python package,
tracked tutorials and previous validation records. This update is a source/status
review, not a new numerical validation campaign.

## Scope and completion status

The current local Python workflows are implemented: thermalization, supported FH
background/anisotropy systems, scalar angular power spectra, NPZ persistence and
native output reading. Remaining work consists of documentation and validation. Additional native drivers are deferred by research need;
they do not all have to be bound before the current milestone can close.

Reuse native C++ defaults, parsing and setup. Keep interface changes in the wrapper
unless a native correctness or resource-management fix is necessary. Public
packaging, publication and safe concurrent execution remain separate work.

## Implemented functionality

| Area | Current coverage |
|---|---|
| Local build | CMake/scikit-build-core, pybind11, macOS installation/import and source-tree runtime data |
| Runfile dispatch | `default`, `Freq_hierarchy_sing`, `Freq_hierarchy_power_spectrum`; unsupported drivers are rejected |
| Parameters | Constructor keywords, assignment, copy/pickle and captured run configuration; native setup uses copies |
| Thermalization | Heating modes 0–10, decay photon injection, native startup and normalization |
| Cosmology | Reionization 0–5, source parameters and optional global 21cm `z`/`dTb` |
| FH single runs | `yn_system` and `yn_T_aniso_system`; no/Gaussian/decay heating; `no_source`, `Inject_T_shift`, `Dp_p_conversion` |
| Scalar angular PS | `solve_frequency_hierarchy_power_spectrum`, native D_ell table and NPZ persistence |
| Results | `CTSolution` and `FHSolution` getters, interpolation, independent array copies and configuration snapshots |
| Persistence | `save_results`, `load_results`, and `save_to` on thermalization/FH single solves |
| Native files | Lazy `read_run` mappings and `read_table`, named columns, numeric header metadata and parameter-report text |
| Special heating Green's output | `SolverParameters.special_outputs="Greens"`, `run["Greens"]`, integrated into the existing thermalization tutorial run |

The earlier audit covered 98 single-run input properties at that time; that number
is historical, not the current API count. `Fb`, `sigma_b`, `eps_dis` and the newly
exposed `special_outputs` are present. The unused partial photon-injection class
was removed. `solver.zlate` supplies both native late-time switches.

Native output levels retain their meaning: <0 disables main outputs, 0 writes the
parameter report, positive levels add spectra/histories. Python defaults to -1.
`special_outputs` is disabled by the wrapper when main output is off. Its binding
also accepts the native `Greens-nu` label, but that does not provide a photon-scan
workflow or a named `Greens-nu` entry in `read_run`.

## Current result and archive contract

### Thermalization

`CTSolution` exposes grids and spectra through `get_z`, `get_z_spectra`, `get_x`,
`get_Dnx`, `get_DI` and final `get_DI_N`. Histories include `Tg`, `Te`, `Xe`, `Tz`,
`Drho` (= Te/Tg - 1), `XHI`, `XHII`, `XHeI`, `XHeII` and `XHeIII` through getters.
`Drho_rho_d`, `Jd` and `run_configuration` are properties. `get_21cm()` returns
optional `z` and `dTb` arrays. Detailed heating rates, effective temperatures,
decompositions and other diagnostics remain available from native files.

`get_DI` uses native constants and Tg/(1+z); `get_DI_N` removes the final
number-conserving temperature shift. These are different spectral references.
The CMB-relative spectrum is available in the native `DI_CMB` column.
Native file switches do not select the returned Python histories.

Thermalization NPZ format is now **version 4**; the loader accepts versions 2–4.
`save_results(..., spectra="all")` saves every stored spectrum by default;
`"final"` or a redshift list selects stored spectral rows while preserving full
histories. Redshift lists select nearest stored steps, not interpolated spectra.
Loading returns `CTSolution`. Archives retain configuration, units and versions,
but are not solver checkpoints and do not embed external input files.

`save_to` saves after a successful thermalization or FH single solve; its default
`overwrite=False` checks the destination before running. Direct `save_results`
currently defaults to `overwrite=True`. The scalar PS driver returns a dictionary
and is saved explicitly with `save_results`.

### Frequency hierarchy

`solve_frequency_hierarchy` returns `FHSolution`, wrapping the native named tables.
Use `get_coefficients`, `get_names`, `get_state`, `get_state_names`, `get_z`,
`get_a`, `get_x` and `get_DI`; ordinary users need not address internal table keys.
Coefficient/state histories interpolate in redshift. Spectra are final-redshift
outputs and interpolate in frequency. Bases are computation/scattering/observer;
`ell=None` denotes the background. Final anisotropy spectra cover multipoles 0–2;
state histories can contain more multipoles. Requesting an unavailable multipole
raises `ValueError` listing the available values for that basis and table type.
This is the chosen interface; no separate `get_ells` helper is planned.

FH NPZ format remains version 1, retaining all returned tables and configuration.
Single-run loads return `FHSolution`; angular-PS loads retain their dictionary
representation. Shared columns are stored once. `state_file`, `spectrum_file` and
`power_spectrum_file` control native files independently of returned tables.

Dark-photon setup records derived strength in configuration. Native cosmology
caches are refreshed between solves; numerical M-template and scalar-PS resources
have cleanup fixes. These changes do not constitute a thread-safety guarantee.

### Native output readers and examples

`read_run` supports thermalization (`default`), heating scan members (`Greens`,
with `index`), FH and power-spectrum output folders, including supported batch
filename conventions. Reading existing batch files does not execute batch drivers.
A default run with `special_outputs="Greens"` is still read as `"default"`.
`read_table` reads individual numeric files; header values go into DataFrame attrs.

Tracked working examples:

- [Thermalization tutorial](../pyhton%20notebooks/thermalization_tutorial.ipynb): run,
  save/load, getters, native tables and a short Green's readout from the same run.
- [FH tutorial](../pyhton%20notebooks/frequency_hierarchy_tutorial.ipynb): supported
  hierarchy workflows and results.
- [Heating response](../pyhton%20notebooks/heating_response.ipynb): explicit scan and
  visibility normalization conventions.

The former general documentation notebook was removed in favour of these tutorials.
Full documentation is planned in Sphinx; the README links the current examples.

## Remaining work for the current milestone

### Documentation

- [x] Align `CTSolution` and `FHSolution` class help: shared wording for copies,
  stored grids, interpolation and scalar/array shapes, followed by class-specific
  spectrum behavior and an example. FH help includes bases, background selection
  and unavailable-multipole errors. Both retain generated output listings.
- [x] Retire the older documentation notebook and update README tutorial links;
  remove references to the absent installation-check script and missing guides.
- [ ] Develop the full documentation in Sphinx using the current tutorials and
  API descriptions, including getters, archive version 4 and output readers.
- [ ] Audit parameter documentation against current bindings/runfile names,
  including output switches, supported systems/sources and omitted drivers.
- [ ] Execute the final tracked tutorials end to end after documentation edits;
  keep examples short and avoid duplicate runs for optional output demonstrations.
- [ ] Preserve a reproducible, tracked regression check for the supported workflows.
  Earlier records refer to local installation checks and ignored notebooks; no
  tracked project test suite was found in `tests/` in this checkout.

### Outstanding validation

- [ ] Verify Linux C++ build, Python installation/import and runtime data lookup.
- [ ] Complete a tractable `exact` solver check; previous probes timed out during
  matrix preparation. Do not treat this as validated because exact-Msc passed.
- [ ] Compare scalar angular PS independently with native/reference output and
  check convergence beyond the recorded yn_max=0 execution/roundtrip case.
- [ ] Investigate visibility sensitivity to tiny changes in injection redshift.
  The earlier mismatch was reproduced by changing 110000.0 to
  110000.00000000001; identical grids agreed within 4e-11 relative. This is an
  unresolved numerical sensitivity, not evidence of scan-state contamination.
- [ ] Extend representative native/Python and convergence checks during use:
  cosmology, heating, 21cm, atomic sources and temperature shifts.
- [ ] Keep checking sequential runs against fresh processes and recoverable errors
  for malformed inputs/missing runtime data. Native `exit()` paths and common
  validation cleanup remain in `TIDY.md`; safe concurrency is not claimed.

## Deferred drivers and research extensions

- [ ] Dedicated heating Green's scan interface, if needed. Single-run output and
  explicit Python loops are available; agree on axes and normalization before
  adding another abstraction. Native Green's spectra are not divided by injected
  energy fraction. This is a scope decision, not a sign-off blocker for current code.
- [ ] Photon-injection `Greens-nu` / `Greens-nu-z` scans and result shapes.
- [ ] Dedicated native visibility driver, if needed beyond the explicit notebook.
  The notebook uses ordinary `Jd` by default and `Drho_rho_d / heating.f_h` for
  the native visibility convention. Its six-column scan NPZ uses `np.load`, not
  the single-run `load_results` format.
- [ ] Additional FH systems, acoustic heating, transfer/database workflows, tensor
  power spectra and native batch/loop drivers. Supported scalar anisotropies and
  scalar angular PS are already implemented and must not remain on this missing list.
  Acoustic heating needs the native database/setup inputs and resource cleanup;
  the earlier audit found no `Transfer_Database` in this checkout.
- [ ] Other specialised Anisotropy_Module/GW/PCA drivers and corresponding examples.
- [ ] Public wheels/PyPI, release CI, relocatable data, hosted documentation,
  plotting redesign, solver checkpoints and safe parallel execution.

Choose these by research need; they are not prerequisites for using current workflows.

## Validation evidence and its limits

### Checks performed during the Green's-output work, 30 September 2026

- Rebuilt and installed the local package with `special_outputs` exposed.
- Constructor, copy and pickle checks preserve the new setting.
- A short delta-injection run (z=1e5 to 9e4, z_h=9.5e4, npts=2000) produced a
  Green's file with 1,543 rows and 12 named columns; header metadata was readable.
- The reader check compared x, DI and DI_N against the matching rows of Dn_final
  with rtol=1e-12. This verifies reading and consistency, not convergence.
- The tutorial was simplified to enable the output on its existing run; the full
  long tutorial was not rerun as part of the roadmap review.

### Earlier recorded checks, 16 September 2026

The following results are retained from the earlier plan. Some checks exercised
older API/archive versions; they are historical evidence, not certification that
the current interface has rerun the entire matrix.


| Check | Result / scope |
|---|---|
| Existing installed-package check | Pass; configuration roundtrip, native levels -1/0, NPZ levels 1–4, final/all spectra, derived getters and native columns |
| Reionization 0–5 | Pass; z=100→0.1, npts=2000, finite temperature/ionization histories and final spectra |
| Repeated runs | Model 3→0→3 agrees; model 3 agrees with a fresh process; notebook also repeats custom source settings and full spectra |
| Standalone C++ model 3 | Python temperatures, Xe and final spectrum agree with native text output (relative tolerance 1e-10) |
| Heating modes 0–10 + decay photon injection | Short PDE-non-linear runs pass; returned fields compared with same-run native files and NPZ roundtrips |
| Decay heating mode 2 | Fixed direct `Drho_rho` input: seed `f_X=z_X` as the native reader does; regression passes |
| Solvers | PDE, PDE-non-linear and exact-Msc pass short nonzero-mu checks; exact-Msc uses npts=500 |
| `exact` solver | Incomplete: npts=500 exceeded 180 s during matrix preparation; npts=100 probe also stopped after several minutes |
| Temperature-shift setting | Short enabled-setting run passes; not a convergence study |
| Global 21cm | Notebook model 3, z=100→5, returns 583 finite signal samples |
| Notebook execution | Local `test.ipynb` code cells and tracked documentation section 5 executed with installed package; figures rendered using Agg |


### Earlier recorded FH and scalar-PS checks

- Short native comparisons passed for Gaussian, no-heating, normalized decay and
  numerical M treatment, including Gaussian state/basis/custom/spectrum tables.
- Changed-cosmology A-B-A and local installation checks were recorded as passing.
- Scalar PS runfile dispatch and build checks passed. Dense-ell interpolation
  bounds and source/mediator cleanup were fixed.
- A full scalar integration with yn_max=0 and Gaussian heating returned ell 2–4000,
  all 15 finite auto/cross columns, and exact NPZ roundtrip agreement. Independent
  reference comparison and physics convergence remain open.

These are consistency checks, not validation of every parameter combination.
Earlier matrix scripts/logs were temporary; local `test.ipynb` is ignored by Git.

### Reionization reference

| Model | Native prescription | Extra inputs |
|---|---|---|
| 0 | None | None |
| 1 | Poulin | Fixed native coefficients |
| 2 | JC | Fixed native coefficients |
| 3 | Complete reionization with star-formation sources | Five source properties below |
| 4 | Slow reionization adaptation | Same source properties |
| 5 | Tanh switch in the native recombination history | Fixed native transition |

`CosmologyParameters` exposes `f_star_21cm`, `N_ion_21cm`, `f_esc_21cm`,
`f_X_21cm`, `f_alpha_21cm`. Shared native defaults are 0.1, 4000, 0.1, 1, 1.
The small Python container inherits `Cosmos_parameters` and retains native
`Pars21cm` alongside it, avoiding another Python solver argument. Both are supplied
to native setup on every run. `Pars21cm` previously lacked field initialization;
its defaults now match current runfiles.

Runfiles retain `Reionization model` and `21cm modelling: ...` keys. The native
reader applies source keys only to models 3–4. `f_X_21cm` is distinct from decay
`HeatingParameters.f_X`. `f_alpha_21cm` is retained with the native source settings
but is not used in the reionization source terms; it participates in the enabled
21cm signal calculation. The `model_21cm` switch now enables native global 21cm signal calculation and output.
It is incompatible with models 1 and 2, as in C++.

Models 3–4 use `Tools/Global_21cm_modelling/Data/dFcoll_dz.dat`. Its precomputed
cosmology assumptions are not updated automatically when Python cosmology changes.
The main electron fraction is available through `CTSolution`; detailed native
background and species histories remain file diagnostics.
