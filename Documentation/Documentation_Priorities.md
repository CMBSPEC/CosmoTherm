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

**What goes where.** Three homes, one fact in one of them:

| Belongs | Home |
|---|---|
| What to set: allowed values, defaults, sensible ranges | the commented runfile (`runfiles/parameters-ref.ini`) |
| How a setting behaves, what the code does with it | the function that acts on it |
| What a field *is* (one clause), units, and C++ facts you can't see elsewhere | the header |

The header is the key-to-code map, not a second parameter reference. Say what a field is,
then `@see` the function for behaviour and let the runfile carry the values.

**Naming the runfile key:** only when it is worded differently from the member it sets.
`int np;` needs no `(runfile: np)` after it — repeating the name adds noise. Where a whole
block shares a prefix (`batch: `, `Anisotropy: `), say that once in the struct's comment
instead of on every line.

**Where the comment goes:** on the *declaration*, so the header is the thing you read to
learn the interface. A function declared in a `.h` is documented there, not next to its
definition in the `.cpp`; the `@file` block also goes in the header. A `.cpp` gets its own
`@file` block only when it has no header (e.g. `CosmoTherm.cpp`). One comment per thing —
never the same text in both files.

Style-setters — the example the rest should follow:

- `Thermalization_Module/Solve_PDE.h` — the physics-core public entry point.
- `Tools/Cosmology/Cosmos.h` — the background-cosmology object everything evolves against.

Tier 1 point 1 (the top-level program, "how a parameter file becomes a run"):

- `CosmoTherm.cpp` — `@file` overview plus `main()` and every run-mode function
  (`run_CosmoTherm_default`, `_batch`, `_default_loop`, `compute_visibility`, the three
  `compute_Greens_function_*`).
- `CosmoTherm_Plugins/initial_setup.h` — `@file` overview plus the setup functions
  (`read_startup_data_parser`, `convert_entries`, `set_cosmology`, `update_settings`,
  `set_startup_data`, `reset_startup_data`, `show_settings`). `convert_entries` was added
  to the header while doing this: it is called from `CosmoTherm.cpp`, so it is part of the
  interface, not an internal helper.
- `CosmoTherm_Plugins/global_variables.h` — `@file` overview plus `Parameters_from_initfile`
  (the container for everything a runfile sets) and the per-mode structs `batch_info`,
  `Greens_info` and `Visibility_info`, each member cross-referenced to its runfile key.
  `FH_info` has a struct-level overview only; its members belong with the
  frequency-hierarchy module (Tier 3).
- `Tools/Simple_routines/` — the shared helper library (Tier 2 below). `parser.h` (the
  `.ini` reader that every run goes through), `File.h` (an `@file` block only — it is
  dead code, and the block says so), and `routines.h`: an `@file` overview plus the
  three parts of it that are not obvious from a name — the **spline memory** (splines
  live in a global table and are referred to by an `int` index), the data-file readers,
  and the grid setup. The `interp_1d` classes that wrap the spline memory are documented
  too. The rest of `routines.h` keeps its original one-line `//` comments, which are
  enough for a `Gaussian` or a `factorial`.

  Four Doxygen blocks that had been sitting on the definitions in `routines.cpp` (added
  during unrelated development work, commit `cdd20ea6`) were moved onto the declarations
  in the header and corrected — they described a return size, a throw and a file format
  that the code does not have.

- `Thermalization_Module/define_PDE.h` — the PDE right-hand side, where every physical
  heating/source term is assembled (Tier 1 point 1 below). An `@file` overview that gives the
  equation being solved, what each struct in the file is for, and how the solver calls
  `PDE_CODE_def()` once per step for either the right-hand side or one Jacobian column. Then
  the four structs a run is built from: `initial_def_PDE_vars` (the runfile's physics
  settings), `derived_def_PDE_vars` (what is worked out from them at startup),
  `define_PDE_runflags` (which terms are on), and `vars_PDE_def` — the working object, with
  its naming conventions and its three temperatures explained at struct level so the ~90
  members underneath can stay one line each.

  The **plugin pattern** lives in that `@file` block, as planned: how `define_PDE.cpp` is
  assembled by `#include`-ing the `define_PDE_Plugins/*.cpp` files, and why three of them also
  have headers. Adding a new heating or injection process is only *pointed at* there — five
  lines naming the places it touches — because four of the five are in other files, and a
  how-to does not belong in an interface reference. The step-by-step version is left for the
  contributor's guide.

  **No `@file` block in `define_PDE.cpp`**, despite the "+ a `.cpp` overview" in the old Tier 1
  wording: the house rule above is that a `.cpp` with a header is documented in the header, and
  `Solve_PDE.cpp` already follows it.

  Three existing comments were wrong and were corrected: `branching_ratios` said `'full'` where
  the code accepts `'heating'`; the `Cx_*`/`Dx_*` arrays were headed "Gaunt factor data" but are
  the Ly-c absorption terms; and the `emission_mode` list was missing modes 3 and 4 (the values
  now live only in the runfile, per the table above). Two things were flagged rather than
  changed — `solve_Idc_integral` reads backwards from its name (it is `0`, not `1`, that
  switches the explicit solve on), and a handful of members (`I4`, `DI4`, `H_DCBR`,
  `dH_DCBR_drho`, `rho_eq`, `zdum`, `drho_dy_l/u`) plus the `Distortion_solution` struct are
  dead and now say so.

  Multi-declarator lines were split throughout: Doxygen attaches a trailing `///<` to the last
  name in a comma list and a preceding `///` to the first, so `double Tz, Tg, Te;` would have
  documented one of the three. Verified by generating the page and checking that no member is
  left with an empty description.

- `Tools/Definitions/Definitions.h` and `physical_consts.h` — `@file` overviews only, as
  planned: units, naming, where the values come from, and the three `extern double`s that
  are not actually constants. No line-per-constant.

  These two are deliberately **not** in the Doxyfile `INPUT`, and the per-constant `//`
  comments are deliberately left as `//` rather than `///<`. A generated page would list the
  names without the `// gr | NIST 2008, ...` annotations that are the whole point of the
  file, and Doxygen does not reliably print a variable's value. The `@file` blocks are there
  to orient whoever opens the file, which is how a constants table actually gets read.

---

## Tier 1 — Entry points & core objects (done)

The path a newcomer, or the Python interface, hits first.

1. ~~**`Thermalization_Module/define_PDE.h`**~~ — done, see above.

## Tier 2 — Shared foundations (high reuse, broad reach)

Nearly everything builds on these, so a short overview plus the key classes pays off
across the whole codebase.

2. ~~**`Tools/Simple_routines/`**~~ — done, see above.
3. **`Tools/ODE_PDE_Solver/`** — the reusable solver data structures (matrices,
   solution containers, stepper-control info). **Undecided** — agree whether this is
   worth doing at all before starting it.

## Tier 3 — Frequency-hierarchy module (+ its integration dependency)

Not a sweep over every module — the frequency-hierarchy code is the one remaining piece
worth a real overview here. Distillable from `ARCHITECTURE.md`.

- **`frequency_hierarchy_module/freq_hierarchy.hpp` (+ `.cpp`)** — the module's main
  file / hub: `FH_solver` and `create_ode_def()`, the per-run dispatch that picks which
  Boltzmann/spectral system (`FH: ode_def`) actually runs. Document this as the entry
  point; the individual `ODE_defs*` systems can stay undocumented for now.
- **`Tools/Integration/` (`Integration_routines.h`)** — the numerical-integration tool
  (GSL wrapper plus the Patterson and Chebyshev schemes). **Undecided**, like
  `Tools/ODE_PDE_Solver/` above.

## Tier 4 — Defer / low value

Document opportunistically, by whoever already knows the code — not as a push.

- **Dead code** (e.g. `Solve_PDE_Ly-c.cpp`, `frequency_hierarchy_module/PS-old-setups.cpp`,
  `CosmoTherm_Plugins/functions_Aniso_runmodes.cpp`) — flagged in `ARCHITECTURE.md`.
- Private internals and deep numerical routines.

---

## For the guide, not a header

Things no single file can hold, because they span several:

- **"How a parameter file becomes a run"** — the path a setting takes from the `.ini` to the
  code that reads it. It crosses four files and three nested structs:
  `read_startup_data_parser()` writes runfile keys straight into
  `inp.SPDE_pars.def_PDE_vars`; `CosmoTherm.cpp` hands `SPDE_pars` to
  `Solve_Thermalization_Problem()`; `Solve_PDE.cpp` copies it into `startup.initial`;
  `vars_PDE_def::init()` adds the derived values and copies the lot into `DEF.inputs`, which
  is what every physics term reads. Each of those structs is documented in its own header
  already — what is missing is the chain joining them, and a header is the wrong place for it.

  Three containers carry runfile settings down through the layers, each nested in the one
  above:

  ```
  Parameters_from_initfile              global_variables.h   <- one whole runfile
    |- cosm_pars                                             -> becomes the Cosmos
    |- Greens / Vis / FH / P21cm / batch / loop              -> per-run-mode settings
    `- SPDE_pars : inputs_Solve_PDE     Solve_PDE.h          <- one thermalization run
         |- RP           : Solver_Run_parameters
         `- def_PDE_vars : initial_def_PDE_vars   define_PDE.h   <- the physics
  ```

  `inputs_def_PDE` is *not* in that tree, which is the thing that trips people up: it is built
  at runtime inside the solver, and only exists to staple `derived` onto a copy of `initial`.
  The rule to state up front is "if it comes from the runfile it is in the tree; `inputs_def_PDE`
  does not and is not". Four of these names are built from the same four words
  (`inputs_Solve_PDE`, `inputs_def_PDE`, `initial_def_PDE_vars`, `derived_def_PDE_vars`), so
  the guide should distinguish them explicitly rather than assume the names do it.

- **"Adding a new energy-release or photon-injection process"** — moved out of the
  `define_PDE.h` `@file` block, where it was too long and pointed almost entirely at other
  files. It touches five places, only the first in `define_PDE.h`: parameters on
  `initial_def_PDE_vars`; a `heating_mode` number and runfile keys in
  `read_startup_data_parser()` (`CosmoTherm_Plugins/initial_setup.cpp`) and
  `runfiles/parameters-ref.ini`; anything derived from those in
  `compute_derived_vars_and_update_settings()`; the physics in a new `define_PDE_Plugins/`
  file (listed as a dependency of `define_PDE.o` in `Makefile.in`, and `#include`d from
  `define_PDE.cpp`); and a branch calling it in `compute_heating_term()` or
  `add_photon_sources()`.

  Which of those two dispatch points you need decides how big the job is, and the guide should
  say so up front. A mode that only *heats the electrons* is one branch in the shared
  `define_PDE_heating.cpp` — that is where modes 1-7 all live, no new file needed. A mode that
  *injects photons into the frequency grid* needs its own plugin file and a branch in
  `add_photon_sources()`, which is why modes 8, 9 and 10 have one each. The remaining plugin
  files are not heating modes at all (Ly-c absorption, collisions, Xi evolution, the CSpack
  kernel, initialization, variable updates, energetics).

---

## Two things that are *not* solo-doable

Flagged so they're planned, not assumed:

- **Numerical-methods prose** (PDE stepping scheme, Compton-kernel treatment in CSpack)
  needs direct input from Jens / CMBSPEC alumni — it isn't derivable from the code alone.
- **Physics-purpose prose across modules** wants Jens's review before it's trusted;
  that's the layer where an unverified framing can hide.
- **What the `delta_e_model` parameters mean** (`FH: zeta_r`, `Deta_r`, `Deta_r_rs`,
  `tau_r`, `sigma_r`, `gamma`). The mechanics are settled and now in
  `runfiles/parameters-ref.ini`: all eight models set the same two quantities, `tau_c` and
  `sigma_e`, differing only in which keys you supply; `_r` means the value at recombination
  (z = 1100). What the quantities *are* physically, and when to prefer one model over
  another, is not derivable from the code and is a question for Jens. Add the per-parameter
  descriptions to the runfile once answered — not before.
