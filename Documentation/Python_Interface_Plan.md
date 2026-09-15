# Python interface work plan

Updated 15 September 2026. This file describes current work; earlier audits are in
Git history. Reuse native C++ objects, defaults, runfile parsing and setup. Keep the
Python API simple and preserve current native runfile names. Keep interface-only
changes in the wrapper. Return data already returned by native C++; do not expand
the native solver solely for Python. Native changes need a concrete necessity,
such as a bug fix. Public distribution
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
  existing `pyRes` and `Sol21cm` members. Native result structures and solver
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

- [ ] Define one versioned archive containing all stored result arrays and input
  parameters, with code version where available. `.npz` plus structured metadata
  is a candidate; the schema/API is not finalized. Avoid requiring pickle.
- [ ] Capture input metadata: `CTSolution` does not currently retain the full configuration.
- [ ] Reconstruct a usable `CTSolution` with the same getters, interpolation and plotting.
- [ ] Check a round trip, including signed/zero histories and intensity temperatures.
- [ ] Offer optional automatic saving on successful completion, with safe file replacement
  and explicit overwrite behaviour.
- [ ] Add a save/restart/reload example. Preserve native text output and clearly distinguish
  the archive from the existing `save_solution` text exporter.

Proposed usage, not implemented:

```python
results.save("my_run.npz")
results = ct.load_solution("my_run.npz")
```

This saves completed results. Recovering interrupted calculations requires separate
solver checkpoints and is not currently requested.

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
