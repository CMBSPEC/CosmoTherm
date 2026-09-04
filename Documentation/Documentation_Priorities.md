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

- `Tools/Definitions/Definitions.h` and `physical_consts.h` — `@file` overviews only, as
  planned: units, naming, where the values come from, and the three `extern double`s that
  are not actually constants. No line-per-constant.

  These two are deliberately **not** in the Doxyfile `INPUT`, and the per-constant `//`
  comments are deliberately left as `//` rather than `///<`. A generated page would list the
  names without the `// gr | NIST 2008, ...` annotations that are the whole point of the
  file, and Doxygen does not reliably print a variable's value. The `@file` blocks are there
  to orient whoever opens the file, which is how a constants table actually gets read.

---

## Tier 1 — Entry points & core objects (do next)

The path a newcomer, or the Python interface, hits first.

1. **`Thermalization_Module/define_PDE.h` (+ a `.cpp` overview)** — the PDE right-hand
   side, where every physical heating/source term is assembled. Also the natural home to
   document the **plugin pattern** (how to add a new heating/source term), which the
   contributor's guide needs.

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

## Two things that are *not* solo-doable

Flagged so they're planned, not assumed:

- **Numerical-methods prose** (PDE stepping scheme, Compton-kernel treatment in CSpack)
  needs direct input from Jens / CMBSPEC alumni — it isn't derivable from the code alone.
- **Physics-purpose prose across modules** wants Jens's review before it's trusted;
  that's the layer where an unverified framing can hide.
