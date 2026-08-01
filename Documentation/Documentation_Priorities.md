# CosmoTherm — Documentation priorities

Which files and classes to document first, in order of importance, so effort goes where
it helps a new contributor (or the Python interface) most. Derived from the Phase 0
architecture map (`ARCHITECTURE.md`).

**Guiding principle** (roadmap Phase 1): document the *front door* first — what someone
actually touches first — not everything. A large part of the code (private internals,
dead code, niche corners) is deliberately left undocumented; that is a correct outcome,
not a gap to close. Coverage should track importance, not aim for uniformity.

---

## Done (documented to the house style)

House style: plain language, Doxygen `/** */` syntax, cross-references to the `.ini`
runfile keys, and no author/date data baked into the docstrings (git holds that).

Style-setters — the example the rest should follow:

- `Thermalization_Module/Solve_PDE.h` — the physics-core public entry point.
- `Tools/Cosmology/Cosmos.h` — the background-cosmology object everything evolves against.

Tier 1 point 1 (the top-level program, "how a parameter file becomes a run"):

- `CosmoTherm.cpp` — `@file` overview plus `main()` and every run-mode function
  (`run_CosmoTherm_default`, `_batch`, `_default_loop`, `compute_visibility`, the three
  `compute_Greens_function_*`).
- `CosmoTherm_Plugins/initial_setup.cpp` — `@file` overview plus the setup functions
  (`read_startup_data_parser`, `convert_entries`, `set_cosmology`, `update_settings`,
  `set_startup_data`, `reset_startup_data`, `show_settings`).

---

## Tier 1 — Entry points & core objects (do next)

The path a newcomer, or the Python interface, hits first.

1. **`CosmoTherm_Plugins/global_variables.h`** — defines `Parameters_from_initfile`, the
   master container holding every setting read from a runfile, plus the smaller per-mode
   structs that hang off it (`batch_info`, `Greens_info`, `Visibility_info`, `FH_info`).
   Documenting each member means documenting what each group of runfile keys does, and it
   is the reference for the parameter types that turn up all over the code. Natural
   continuation of the entry-point work already done (`initial_setup.cpp` fills this
   object). Scope note: keep it to the container and the simple structs — `FH_info` is
   large and belongs with the frequency-hierarchy module (Tier 3), and `cosm_pars`,
   `SPDE_pars`, `P21cm` are defined in their own headers, not here.
2. **`Thermalization_Module/define_PDE.h` (+ a `.cpp` overview)** — the PDE right-hand
   side, where every physical heating/source term is assembled. Also the natural home to
   document the **plugin pattern** (how to add a new heating/source term), which the
   contributor's guide needs.

## Tier 2 — Shared foundations (high reuse, broad reach)

Nearly everything builds on these, so a short overview plus the key classes pays off
across the whole codebase.

3. **`Tools/Simple_routines/`** — the `.ini` parameter-file parser and the
   interpolation / file-reading helpers used throughout.
4. **`Tools/ODE_PDE_Solver/`** — the reusable solver data structures (matrices,
   solution containers, stepper-control info).
5. **`Tools/Definitions/`** — physical & mathematical constants. Light touch: a file
   overview, not a line per constant.

## Tier 3 — Frequency-hierarchy module (+ its integration dependency)

Not a sweep over every module — the frequency-hierarchy code is the one remaining piece
worth a real overview here. Distillable from `ARCHITECTURE.md`.

- **`frequency_hierarchy_module/freq_hierarchy.hpp` (+ `.cpp`)** — the module's main
  file / hub: `FH_solver` and `create_ode_def()`, the per-run dispatch that picks which
  Boltzmann/spectral system (`FH: ode_def`) actually runs. Document this as the entry
  point; the individual `ODE_defs*` systems can stay undocumented for now.
- **`Tools/Integration/` (`Integration_routines.h`)** — the numerical-integration tool
  (GSL wrapper plus the Patterson and Chebyshev schemes). 
## Tier 4 — Defer / low value

Document opportunistically, by whoever already knows the code — not as a push.

- **Dead code** (e.g. `Solve_PDE_Ly-c.cpp`, `frequency_hierarchy_module/PS-old-setups.cpp`,
  `CosmoTherm_Plugins/functions_Aniso_runmodes.cpp`) — flagged in `ARCHITECTURE.md`.
- Private internals and deep numerical routines.

---

## Two things that are *not* solo-doable

Flagged so they're planned, not assumed:

- **Numerical-methods prose** (PDE stepping scheme, Compton-kernel treatment in CSpack)
  needs direct input from Jens / CMBSPEC alumni — it isn't derivable from the code alone.
- **Physics-purpose prose across modules** wants Jens's review before it's trusted;
  that's the layer where an unverified framing can hide.
