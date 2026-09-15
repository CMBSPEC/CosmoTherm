# Python interface work plan

Updated 15 September 2026. This file describes current work; earlier audits are in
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
- Python output level 0 disables files; positive levels use native output formats.
  The comparison notebook uses separate Python/C++ suffixes.
- Missing `Fb`, `sigma_b`, `eps_dis` properties, keywords and printed summaries.
- Removal of the unused partial `PhotonInjectionParameters` binding.
- Getter/export fixes, input grid checks and checked output-directory creation.
- 1D interpolation: log-log for positive histories; linear values against log(z)
  for histories containing zeros/negative values. Raw getters return stored samples.
- `get_DIx()` uses native physical constants and stored `Tg/(1+z)`, replacing `270e6`.
- Native decay normalization accepts `f_dec` or `DN_N` without requiring `Drho_rho`.
- Reionization models 0–5: bindings and native setup implemented; compiled successfully.

Implementation does not imply full scientific validation. Earlier changes have
focused checks; the new reionization runs below have not yet been completed.

## Now: reionization checks in `test.ipynb`

- [ ] Reinstall the current source and restart the notebook kernel.
- [ ] Check defaults, constructor keywords, assignment, copying and native runfile reading.
- [ ] Run models 0–5 to low redshift; inspect returned temperatures and ionization histories.
- [ ] Compare model 3 → model 0 → model 3 to check for stale state between runs.
- [ ] Compare one model-3/4 run with native output, including histories and final spectrum.

The notebook has separate cells for these steps, starting with one model. It also
updates the older flat-parameter and intensity examples. Cells are prepared, not
recorded as passed. The user runs C++ references from the terminal; Python imports
the files. The existing native comparison example is in `runfiles/Testing.ipynb`.
Keep tests/examples in these notebooks and the existing installation check rather
than adding many narrow test files.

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
- [x] Add a simple example at the end of `test.ipynb` (not automatically executed).
- [x] Compile and short z=35→34 smoke check: finite arrays, the five returned columns agree
  with native output from the same solve, no files when output is off, empty arrays
  when disabled, preserved runfile switch, and rejection of incompatible models.
  This is not an independent command-line physics comparison.
- [ ] Broader redshift, cosmology, heating and solver comparisons during subsequent use.

The native routines use the collapse-fraction and HH/eH/pH collision tables from
`Tools/Global_21cm_modelling/Data`. Their existing physical approximations are unchanged.

## Next: save and reload completed results

The user wants to keep expensive runs without parsing multiple native text formats.
Start with the thermalization workflow already supported by the interface, including
its heating, ionization and 21cm results. FH and other drivers, and readers for old
native text files, are deferred.

The intended path is: solve into memory, save selected data, reload for plotting.
NPZ is the agreed format. Save arrays and JSON metadata without pickle. Loaded
results provide the same getter names as live results.

### Content audit: native outputs versus returned memory

The detailed, column-by-column reference is
[Python_Output_Inventory.md](Python_Output_Inventory.md), including conditional files,
preliminary energetics outputs, current Python getters and sampling/header caveats.

Levels below are cumulative. They describe native file content, not a promise that
the current Python result contains every column.

| Level | Files added | Coverage in returned memory |
|---|---|---|
| Python <=0 | Main outputs disabled; wrapper uses native -1 because native 0 still writes run information; large-energetics branch has an unconditional file side effect (see inventory) | Native collection still retains all spectral and basic temperature/ionization samples |
| 1 | Initial and final spectra, parameter information | Final raw spectrum and reference temperatures available; initial spectrum absent; full configuration absent from CTSolution |
| 2 | Temperatures, ye, Heating_rates | All main temperature, y and heating-rate quantities now retained or derivable |
| 3 | Energies, Xi | Energy/number bookkeeping, evolved Xe and background comparisons now retained |
| >3 | functions_z; energetics when the ordinary preliminary solve runs | Separate background and preliminary-solve tables not returned |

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
  spectrum arrays and native routines contain the ingredients; see inventory section 10.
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
  level and spectrum selection, units and reference conventions. Full input settings
  are not captured; this is an analysis archive, not a restart/checkpoint format.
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

- [ ] Finish the current-runfile parameter audit; expose configurable inputs, not caches.
- [ ] Compact examples: basic run, direct heating settings, reionization, output levels,
  native comparisons and result reload. Update API documentation and preserve credits.
- [ ] Heating Green's functions (`Greens`): reuse the native driver and return grids,
  spectra and normalizations. It currently loops over solves and writes files.
- [ ] Photon-injection Green's functions (`Greens-nu`, `Greens-nu-z`): define frequency/
  redshift axes and result shapes separately from heating Green's functions.
- [ ] Thermalization visibility: expose the native workflow and define returned quantities.
- [ ] FH: a separate larger stage with its settings, drivers and result types.

Choose driver order by research need. Add a compact example with each new workflow.

## Broader checks and maintenance — during use

- Representative native/Python comparisons across heating modes, solvers, atomic
  sources, reionization and temperature shifts; convergence checks where needed.
- Repeated runs versus fresh processes, global/cache state and concurrency limits.
  No thread-safety claim.
- Remaining interpolation edge cases: z=0, single-step histories, 2D ordering,
  duplicate grids and extrapolation. Current 1D queries require positive redshifts,
  at least two distinct samples and queries within the stored range.
- Native `exit()` paths, malformed/missing inputs, runtime data errors and shared
  validation. Common C++ follow-ups are recorded in `TIDY.md`.
- Linux local installation and runtime data lookup.

## Deferred or optional

Public wheels/PyPI, release CI, relocatable runtime data and hosted documentation;
plotting-library redesign; shared intensity-conversion helper; solver checkpoints;
anisotropy/GW/PCA and other specialised drivers; native batch scans
and safe parallel execution. Revisit these by research need, not as prerequisites
for using the current interface.
