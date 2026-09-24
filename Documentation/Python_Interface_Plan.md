# Python interface work plan

Updated 16 September 2026. This file describes current work; earlier audits are in
Git history. Reuse native C++ objects, defaults, runfile parsing and setup. Keep the
Python API simple and preserve current native runfile names. Prefer intuitive named
data over indirect mappings when the memory cost is small. Make the smallest change
needed for the agreed task; do not add unrequested generalizations. Keep interface-only
changes in the wrapper. Extend the purpose-built native `Solution_History` to retain
already computed quantities, as explicitly agreed. Other native changes need a
concrete necessity, such as a bug fix. Public distribution
is deferred until the interface is finished.

## Implemented

- Local CMake/scikit-build-core installation, package imports and runtime data access.
- Default thermalization workflow, heating modes 0–10 and decay photon injection.
  Flat heating properties expose the nested native physics settings.
- Native runfile conversion and startup; setup works on copies of Python inputs.
  `solver.zlate` supplies both native late-time switches, matching the single runfile key.
  Exposed inputs follow the supported native runfile reader; internal-only string beta
  and conversion redshift/width/verbosity have no separate Python properties.
- Python uses native output levels unchanged: <0 main output off, 0 parameter report,
  positive levels add spectra/histories. Python defaults to -1.
  The comparison notebook uses separate Python/C++ suffixes.
- Missing `Fb`, `sigma_b`, `eps_dis` properties, keywords and printed summaries.
- Removal of the unused partial `PhotonInjectionParameters` binding.
- Getter/export fixes, input grid checks and checked output-directory creation.
- 1D interpolation: log-log for positive histories; linear values against log(z)
  for histories containing zeros/negative values. Raw getters return stored samples.
- `get_DIx()` uses native physical constants and stored `Tg/(1+z)`, replacing `270e6`.
- Native decay normalization accepts `f_dec` or `DN_N` without requiring `Drho_rho`.
- Reionization models 0–5: bindings and native setup implemented; compiled successfully.

## Current interface: completed checks

- [x] Save cosmology, heating and solver configuration with NPZ results.
  `run_configuration` contains public settings passed to the solver after startup,
  selected native controls, verbosity and working directory. Caller edits cannot
  change the captured snapshot. External file contents are not embedded.
- [x] Execute save/load examples: final spectrum + full small histories, optional
  full spectra, plotting and reconstruction of parameter objects.
  See section 5 of [the documentation notebook](../pyhton%20notebooks/cosmotherm%20-%20documentation.ipynb).
- [x] Audit current native single-run inputs: 98 properties, all constructor
  keywords, assignment/copy checks. Input documentation is deferred pending the
  supplied runfile documentation.
- [x] Run all six reionization models to low redshift; check repeated runs and
  compare model 3 with a separate native executable run.

### Validation recorded on 16 September 2026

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

These are consistency and regression checks, not a scientific convergence study
or validation of every parameter combination. Temporary matrix scripts/logs were
kept outside the repository; durable regressions reuse the existing installation
check. No new test files. The local `test.ipynb` is ignored by Git; the tracked
notebook contains the reusable save/load example.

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
Post-run histories are available through `CTSolution`; no standalone background
history function is requested.

### Global 21cm signal

- [x] Expose `model_21cm` as a property, constructor keyword and printed setting.
- [x] Preserve the native runfile switch and check incompatible models 1/2 before
  the native reader can terminate the process.
- [x] Return `results.get_21cm()` with owning NumPy arrays for the five fields already
  returned in native `Results_Data::Sol21cm`: `z`, `TR`, `TM`, `TS`, `dTb`.
  Temperatures are K except `dTb` (mK). A wrapper-only `py_Solution` groups the
  existing `history` and `Sol21cm` members. Native result structures and solver
  collection are unchanged; ionization getters remain on the main result grid.
- [x] Retain results independently of file output. Arrays use the native z<1000 grid
  and are empty when disabled or there are no eligible steps. No interpolation added.
- [x] Reuse native `Global_21cm_modelling` and `21cm_z` outputs at positive output levels;
  the global-signal text file contains only z<200. Initialize its spectrum-output flag.
- [x] Add a simple example at the end of `test.ipynb` (executed in the current validation).
- [x] Compile and short z=35→34 smoke check: finite arrays, the five returned columns agree
  with native output from the same solve, no files when output is off, empty arrays
  when disabled, preserved runfile switch, and rejection of incompatible models.
  This is not an independent command-line physics comparison.
- [ ] Broader redshift, cosmology, heating and solver comparisons during subsequent use.

The native routines use the collapse-fraction and HH/eH/pH collision tables from
`Tools/Global_21cm_modelling/Data`. Their existing physical approximations are unchanged.

## Save and reload completed results

The user wants to keep expensive runs without parsing multiple native text formats.
Start with the thermalization workflow already supported by the interface, including
its heating, ionization and 21cm results. FH and other drivers, and readers for old
native text files, are deferred.

The intended path is: solve into memory, save selected data, reload for plotting.
NPZ is the agreed format. Save arrays and JSON metadata without pickle. Loaded
results provide the same getter names as live results.

### Content audit: native outputs versus returned memory

Levels below are cumulative. They describe native file content, not a promise that
the current Python result contains every column.

| Level | Files added | Coverage in returned memory |
|---|---|---|
| <0 | Main outputs disabled (including the large-energetics diagnostic) | Native collection still retains all spectral and basic temperature/ionization samples |
| 0 | Parameter report and output directories | Same in-memory collection |
| 1 | Initial and final spectra, parameter information | Final raw spectrum and reference temperatures available; initial spectrum absent; public input configuration captured |
| 2 | Temperatures, ye, Heating_rates | All main temperature, y and heating-rate quantities now retained or derivable |
| 3 | Energies, Xi | Energy/number bookkeeping, evolved Xe and background comparisons now retained |
| >3 | functions_z; energetics when the ordinary preliminary solve runs | Separate background and preliminary-solve tables not returned; large-energetics diagnostic `./temp/test_Hubble.dat` also follows this level |

Positive levels also add physics-dependent files: Xe_Xp_etc, Lyc_Info,
Global_21cm_modelling, 21cm_z and Cosmic_string_info. Evolved ionization fractions
and the five global 21cm fields are available; several diagnostic columns are not.
The global 21cm return has its own z<1000 grid; its text output selects z<200.
The 21cm_z spectral diagnostic can be derived from stored spectral samples using
the native sampling rule. Spectral snapshots use the separate Grace_file_save
switch; level >3 does not itself request full spectral history.

Native Results_Data also returns final nu/DI and scalar summaries, now exposed
by the wrapper as read-only properties with their native names. Its DI is relative to the CMB blackbody, whereas get_DIx() is
relative to the stored reference blackbody. Preserve that distinction. Likewise,
get_Drho() means Te/Tg-1, not the radiation energy density written in Energies.

Sources: Thermalization_Module/Solve_PDE.cpp, Solve_PDE.h,
Solve_PDE_Plugins/Solve_PDE_outputs.cpp, and python/CT_python_bindings_{eval,output}.h.

### Agreed output priorities

- [x] Extend `Solution_History` with 27 small histories: effective temperatures and precise
  shifts, y quantities, number/energy moments and bookkeeping, eight heating rates,
  background comparisons, Idc and three photoionization contributions. Direct readonly
  Python attributes on the existing z grid; expose stored Drho too. No extra spectra.
- [x] Rebuild and run the existing installation check: finite aligned histories with
  output disabled; level-3 native column comparisons with nonzero mu, including
  temperatures, y, rates, moments, background values, Idc and enabled Ly-c rates.
  This is a short PDE-non-linear consistency check, not validation of every mode.


- [x] Expose all existing final Results_Data fields previously discarded by the wrapper:
  solver_mode, Drho_rho_inj, Drho_rho_d, f_X, Jmu, Jd, JN, Jrho, JrhoN, Tg_Tz,
  Te_Tg, nu and DI. Native names retained; DI means CMB-relative final intensity.
  Wrapper-only change; no extra native collection or spectral-grid changes.
- [x] Build and check existing installation script: native no-file smoke run, final
  property access, and returned nu/DI agreement with native final-file columns from
  the same solve. Other scalar assignments checked for access and temperature-ratio
  consistency, not independently scientifically validated.
- [x] Trace derivability of T_N/T_rho, DI_N/DI_G and G/mu/y decomposition. Existing
  spectrum arrays and native routines contain the ingredients.
- [x] Add `get_DI_N()`, `get_DI_G()`, `get_DI_GD()`, `get_DI_MY()`, `get_DI_GMY()`
  and `get_GMY()` in the wrapper using existing native spectral routines. Spectra
  have shape (Nz,Nx), matching get_DIx(); GMY returns named coefficient histories.
  Calculation is on request at stored epochs; no new retained spectra, interpolation
  options or storage-format decision.
- [x] Rebuild and pass the existing installation check: all five derived final spectra
  and GMY coefficients agree with native output in the short nonzero-mu run;
  synthetic mixed/zero spectra recover signed coefficients across stored epochs.
  Malformed spectrum dimensions are rejected. No new test files.

### NPZ saving and loading

```python
path = ct.save_results(result, "run.npz")  # write_outputs=2, spectra="final"
loaded = ct.load_results(path)
loaded.get_Te()             # full saved temperature history
loaded.get_DI_N()           # one spectral row for a final-only archive
loaded.spectrum_z           # redshift(s) of saved spectra
```

- `ct.save_results(result, filename, write_outputs=2, spectra="final")` saves directly
  from live native memory. Use `spectra="all"` explicitly for full spectral history.
- Positive output levels select available native content; values >3 save the available
  level-3 content. Unavailable special tables and initial spectrum remain absent.
- Always retain z/Tz/Tg/DTg_Tg_N reference histories, x, selected raw Dnx, native final
  nu/DI and scalar summaries. Derived spectral variants are recalculated by getters.
- Level 2 adds thermal/y/heating histories; level 3 adds energy/Xi histories.
  Enabled ionization/photoionization and available 21cm histories are included at
  all positive levels. The wrapper retains the two native ionization flags for selection.
- NPZ holds numeric arrays and JSON metadata: schema/package/native versions, saved
  level and spectrum selection, units, reference conventions and run configuration.
  The configuration covers all public settings, not every internal derived
  value. Older archives return `None` for configuration. This is not a checkpoint.
- `load_results` returns a `SavedSolution` with the same getter names. For final-only
  saves, full histories and the single spectral epoch use separate existing native
  containers so the current getters remain unchanged. The large spectrum is held once.
  With `spectra="all"`, one native container supplies both sets of getters.
- `get_z()` describes histories; `spectrum_z` describes spectral rows (including GMY
  coefficients). Missing output-level quantities raise AttributeError. Spectral
  interpolation requires saved spectral history; final-only getters take no queries.
- The existing `save_solution` text exporter remains available. NPZ saving/loading
  is implemented in the Python wrapper; the native solver is unchanged.
- [x] Build and existing installation check passed: levels 1–4, default final versus
  all spectra, exact raw/native-final roundtrips, derived getters, history interpolation
  and conditional ionization. A separate short z=35→34 run verified the five 21cm
  arrays, and a malformed archive check verified spectrum-shape rejection.

FH, other unsupported drivers, old-text readers, automatic saving and solver
checkpoints remain outside this first implementation.

## Remaining feature work

- [x] Finish the current-runfile parameter audit.
- [x] Update installation/usage documentation and execute result-reload examples;
  preserve existing notebook credits. Reionization/native comparisons remain in local `test.ipynb`.
- [ ] Ask Jens: should heating Green's functions (`Greens`) be a notebook loop using
  the existing Python solver, or a dedicated interface workflow? Confirm the desired
  normalization. A two-redshift comparison matched native spectra within 1.5e-11
  relative to each spectrum's peak; save/load also passed. Native spectra are not
  divided by the injected energy fraction. Defer implementation until discussed.
- [ ] Photon-injection Green's functions (`Greens-nu`, `Greens-nu-z`): define frequency/
  redshift axes and result shapes separately from heating Green's functions.
- [ ] Thermalization visibility: expose the native workflow and define returned quantities.
  Use ordinary results directly: `Jd` for visibility, unchanged `DI` for spectra.
  Only the distortion energy needs dividing for the alternative native visibility
  convention: `Drho_rho_d / heating.f_h`. Green's-function spectral normalization
  is a separate choice. The redundant `heating_response` helper was removed.
  See [the explicit scan example](../pyhton%20notebooks/heating_response.ipynb) for settings,
  spectral references and questions for Jens; no new native driver binding.
  The notebook saves only the six native delta-z visibility columns for the whole
  scan in one NumPy NPZ file, plus final redshift and normalization metadata.
  Default `Jd` is unchanged; `visibility_mode=True` selects the native file's
  denominator explicitly. Read with `np.load`; this is not the single-run
  `ct.save_results` format. No spectra, histories or per-run configurations retained.
  The short native/Python scan mismatch was reproduced by changing z_h from
  110000.0 to the native grid's 110000.00000000001. With identical redshifts the
  results agree within 4e-11 relative. This identifies input-rounding sensitivity,
  not evidence of scan-state contamination; its numerical origin/convergence
  remains to be investigated before scientific use.
- [x] First FH slice: `FHParameters`, `read_parameter_file`, and
  `solve_frequency_hierarchy` for native `Freq_hierarchy_sing` / `yn_system`.
  Supports no/Gaussian/decay heating and `no_source` / `Inject_T_shift`
  (delta, delta-initial, power-law), plus `Dp_p_conversion` using native
  mass/redshift and mixing/gamma/energy-change inputs. Other systems
  and sources are rejected explicitly. See [the FH example](../pyhton%20notebooks/frequency_hierarchy.ipynb).
  The wrapper collector uses native solver callbacks and always returns dictionaries
  of named state and spectrum arrays. `state_file` and `spectrum_file` independently
  control the corresponding native text files, as they do for command-line runs.
  Tables are grouped consistently under `result["state"]` and `result["spectra"]`;
  e.g. `result["state"]["computation-basis"]`. Raw/custom state tables use `full`/`custom`.
  Dark-photon source initialization also writes derived gamma back to the run
  settings, so `run_configuration` records the strength used for epsilon inputs.
  Acoustic-source inspection: background heating requires `isotropic` mode;
  native setup loads `Transfer_Database/Heating_rate_Database_ell_0<tag>_<PS-model>.dat`
  (with `_TC` before `.dat` for the approximation). This checkout has no `Transfer_Database`.
  A binding will need the native power-spectrum/database settings and cleanup
  of the allocated heater and power-spectrum objects between notebook runs.
  Native conversions/builders are reused; computation-basis columns alias raw
  state columns. `yn_system` has no custom-redshift diagnostic table.
  The native cosmology cache is refreshed for each call. FH data paths now use
  `THERMALIZEPATH`; the numerical M-template spline is freed with its builder.
  These native changes affect resource handling, not the evolution equations.
  Short native comparisons passed for Gaussian, no-heating, normalized decay and
  numerical M treatment; all Gaussian state/basis/custom/spectrum tables checked.
  A changed-cosmology A-B-A check and the existing installation check passed.
- [ ] Remaining FH: additional systems/sources, anisotropies, transfer functions,
  power spectra and batch drivers.
- [x] Single-run anisotropy inputs exposed on `FHParameters`: perturbation switches,
  multipole limits, initial mode, electron-fluctuation/moment settings, `ksing`,
  `r` and `nT`. The reader accepts native single-run systems. Solving supports `yn_system`
  and `yn_T_aniso_system` (the obsolete `yn_aniso_system` is rejected). `custom_outputs`
  accepts raw names and `scattering:` / `observer:` qualified columns, converting
  requested blocks during collection. Python always returns full state, basis and
  final spectrum tables. `state_file` independently writes native full/custom state
  and basis histories; `spectrum_file` independently writes native frequency spectra.
  Multipole basis keys end in `_0`, `_1`, etc.; Python theta includes the original
  temperature component, unlike native converted multipole text columns. Final
  anisotropy spectra cover the background and multipoles 0–2 in all three native bases.
  Multipole spectrum keys append `_0`, `_1`, `_2`; background keys are unchanged.
  Additional redshift diagnostics are not exposed yet.
  PS/scan inputs are exposed: `PS_model`, `A0`, `k0`, `nS`, `nrun`,
  `kp`, `Ap`, `np`, `kc`, `fNL`, `kmin`, `kmax`, `kpts` (plus existing `r`, `nT`).
  FH defaults now match native LCDM_PS/M1_PS defaults instead of uninitialized values.
  These settings are read and archived. The scalar angular-PS driver is exposed
  as `solve_frequency_hierarchy_power_spectrum` for `yn_T_aniso_system`, returning
  a flat `power_spectra` table with native D_ell columns and NPZ support. It preserves
  native integration limits and grids. Tensor PS and other scan drivers remain deferred.
  Ordinary single-mode runs do not use these parameters to compute angular spectra.
  Acoustic-source input expansion remains deferred.
- [x] FH NPZ save/load through `ct.save_results` / `ct.load_results`: retain the
  same nested dictionaries, configuration and final redshift; store shared
  columns once. Save all returned tables independently of the native file switches.

Choose driver order by research need. Add a compact example with each new workflow.

## Broader checks and maintenance — during use

- [x] Rebuilt wrapper and passed the existing installation check after spectral
  interpolation fixes: unordered/repeated queries, zero-redshift spectral samples,
  duplicate grids and invalid queries. Existing 1D restrictions also checked.
- [x] Large-energetics diagnostic now follows `write_outputs > 3`. Checked absence
  at -1 and 0, presence at 4, and identical final spectra between levels 0 and 4.
- Representative native/Python comparisons across heating modes, solvers, atomic
  sources, reionization and temperature shifts; convergence checks where needed.
- Repeated runs versus fresh processes, global/cache state and concurrency limits.
  No thread-safety claim.
- Spectral interpolation sorts stored axes with their data, preserves query order
  and repeated queries, and rejects duplicate grids/nonfinite data/out-of-range queries.
  1D log-redshift interpolation still requires positive redshifts and at least two
  distinct samples; zero-redshift and single-sample histories remain available raw.
- Native `exit()` paths, malformed/missing inputs, runtime data errors and shared
  validation. Common C++ follow-ups are recorded in `TIDY.md`.
- Linux local installation and runtime data lookup.

## Deferred or optional

Public wheels/PyPI, release CI, relocatable runtime data and hosted documentation;
plotting-library redesign; shared intensity-conversion helper; solver checkpoints;
anisotropy/GW/PCA and other specialised drivers; native batch scans
and safe parallel execution. Revisit these by research need, not as prerequisites
for using the current interface.

### Angular PS validation status

- Build and existing FH regression checks passed, including power-spectrum runfile dispatch.
- Scalar native driver always returns its table; `state_file` and the separate
  `power_spectrum_file` switch independently control its native state and angular
  power-spectrum files. Old runfiles inherit `spectrum_file` when the new key is absent.
- Fixed its dense-ell interpolation loop reading past the sampled multipole vector; free its source splines and line-of-sight mediators after use.
- A full scalar integration with `yn_max=0`, Gaussian heating and the native integration grids passed: ell 2–4000, all 15 auto/cross-spectrum columns finite, and exact NPZ save/load agreement. This checks execution and persistence; physics convergence and an independent reference comparison remain to be checked.
