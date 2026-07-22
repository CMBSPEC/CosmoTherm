# CosmoTherm Architecture Map

Phase 0 deliverable (see `CosmoTherm_Roadmap.md`): a short map of what each top-level
module owns and what it depends on — enough to orient a new contributor and to tell
which modules are safe to touch first. This is a map, not a manual: one diagram plus
one paragraph (plus a compact table where a module has many internal pieces) per
module. It deliberately leaves out commit counts and last-modified dates — those go
stale fast and `git log`/`git blame` always have the current answer — but for now each
table below includes a plain list of historical contributors per sub-library (ordered
roughly by how much they've contributed), as a provisional addition; whether to keep,
drop, or replace this with something else is still to be decided. Currently standalone;
intended to become a page in the future Sphinx documentation site (Phase 1 of the
roadmap) once that exists. Built module by module; more sections will be added as later
modules are audited.

## Tools/ — shared base library

`Tools/` is CosmoTherm's foundation: 12 self-contained sub-libraries (numerics,
physical constants, cosmology, atomic physics, line-shape/spectral-line physics,
Compton scattering) that every physics module (`Thermalization_Module`,
`Anisotropy_Module`, `CosmoTherm_Plugins`, `frequency_hierarchy_module`,
`Atomic_Source_Module`) builds on top of. **Correction (found while auditing
`Thermalization_Module`, below): `Tools/` is not fully one-directional after all.**
`Tools/Global_21cm_modelling/solution_21cm_modelling.h` includes
`Thermalization_Module/define_PDE.h` — so that one sub-library reaches back up into a
physics module. Every other sub-library in `Tools/` is still confirmed one-directional
(no other upward includes found). `Definitions/`, `Simple_routines/`, and `Integration/`
form a base layer that
nearly every other sub-library depends on for constants, math helpers, and numerical
integration — that's omitted from the diagram below to keep it readable, since drawing
it explicitly would mean ~20 near-duplicate arrows. The one structural wrinkle: on top
of that base layer, `Cosmology/` and `Global_21cm_modelling/` depend on *each other* (a
two-way coupling), so those two are not independently separable despite being
different folders.

```mermaid
graph LR
    subgraph Base["base layer (used by nearly everything below)"]
        Definitions
        Simple_routines
        Integration
    end

    CSpack --> ODE_PDE_Solver
    CSpack --> Compton_Kernel
    Hydrogenic --> Line_profiles
    Cosmology --> Hydrogenic
    Cosmology <--> Global_21cm_modelling
    Xe_PCA --> Cosmology
    Xe_PCA --> ODE_PDE_Solver
```

| Sub-library | Owns | Depends on (beyond the base layer) | Historical contributors |
|---|---|---|---|
| `Definitions/` | Root of the dependency graph: raw numeric building blocks used everywhere else — mathematical constants (π, √2, ...) and physical constants (particle masses, decay rates, fundamental constants), as plain values, not classes | — (root of the graph) | Jens Chluba, Sara Evangelista, Bryce Cyr |
| `Simple_routines/` | General-purpose helper code used throughout the rest of the codebase, not tied to any specific physics: numerical interpolation, reading input files, and a **parser** for simple `key = value` config files — a parser is code that reads a structured text file (here, CosmoTherm's `.ini` parameter files) and turns it into values the rest of the program can look up | `Integration/` | Jens Chluba, Tom Kite, Sara Evangelista |
| `Integration/` | Numerical integration (computing definite integrals that don't have closed-form solutions) — wraps **GSL** (the GNU Scientific Library, a standard external C numerics library), plus two alternative integration schemes (Patterson, Chebyshev) with different speed/accuracy tradeoffs | — | Jens Chluba, Tom Kite |
| `ODE_PDE_Solver/` | The reusable numerical-solver toolkit — **data structures only** (matrices, solution containers, stepper-control info), not the physics equations or stepping logic itself. The code that actually *uses* this to solve CosmoTherm's specific equations lives in `Thermalization_Module/Solve_PDE.cpp` and `define_PDE.cpp` (see below) | — | Jens Chluba, Tom Kite |
| `Compton_Kernel/` | The basic physics of Compton scattering — how photons and free electrons exchange energy and redirect photons in frequency when they collide. Foundational; `CSpack/` (below) builds more elaborate calculations on top of it | — | Jens Chluba (sole contributor) |
| `CSpack/` | A more elaborate Compton-scattering package built on `Compton_Kernel/`: computes how scattering redistributes the CMB photon spectrum in frequency and angle, using "moments" (representing the scattering kernel by a few summary numbers rather than its full shape, a standard technique to make the calculation tractable) | `ODE_PDE_Solver/`, `Compton_Kernel/` | Jens Chluba (sole contributor) |
| `Bremsstrahlung/` | Bremsstrahlung is radiation emitted when charged particles are deflected by other charged particles — a significant photon-production process in the hot early-universe plasma. Computes that emission, including the "Gaunt factor," a quantum-mechanical correction to the classical formula | — | Jens Chluba, Tom Kite |
| `Hydrogenic/` | Models hydrogen's atomic physics as it recombines (electrons binding to nuclei) in the early universe: atomic energy levels, and the rates at which photons are absorbed/emitted during that process | `Line_profiles/` | Jens Chluba, Sara Evangelista, Tom Kite |
| `Line_profiles/` | A spectral line is the specific frequency at which an atom absorbs/emits a photon; a "line profile" is the actual shape of that absorption/emission vs. frequency (real lines aren't infinitely narrow). Computes those shapes, plus related two-photon and Raman-scattering processes and "oscillator strengths" (a quantum-mechanical measure of how strongly a transition absorbs/emits light) | — | Jens Chluba (sole contributor) |
| `Cosmology/` | The background cosmological model — the expanding universe's basic properties (expansion rate over time, density of matter/radiation/dark energy) that everything else in the code evolves against (main class: `Cosmos`). Also **vendors** a full Recfast++ recombination code tree, which computes how free electrons recombine with protons/helium nuclei as the universe cools — a key input the rest of the code needs. "Vendoring" means Recfast++'s source is copied wholesale into this repo rather than installed as a separate library, so upstream bug fixes don't arrive here automatically | `Hydrogenic/`, `Global_21cm_modelling/` (mutual) | Jens Chluba, Tom Kite, Sara Evangelista |
| `Global_21cm_modelling/` | "21cm" is the radio wavelength emitted/absorbed by neutral hydrogen; its sky-averaged ("global") strength over cosmic time is a way to probe the universe before the first stars formed. Models that signal, built on `Cosmology/`'s expansion/recombination history | `Cosmology/` (mutual); also `Thermalization_Module/define_PDE.h` — the one upward exception in `Tools/` | Jens Chluba, Sandeep Acharya |
| `Xe_PCA/` | "Xe" is the free-electron fraction — how ionized the universe's gas is at a given time, set by recombination. PCA (Principal Component Analysis) compactly represents possible *variations* in that quantity using a handful of standard "basis" shapes rather than tracking every possible detailed variation, backed by a ~1.75MB precomputed data table | `Cosmology/`, `ODE_PDE_Solver/` | Jens Chluba (sole contributor) |

## Thermalization_Module — physics core

The physics core: this is what `CosmoTherm.cpp` (the actual program entry point — the
`main()` that runs when you execute the `CosmoTherm` binary) calls into via
`Solve_Thermalization_Problem(...)`. This is where the generic numerical toolkit from
`Tools/ODE_PDE_Solver/` (data structures only, see above) actually gets used to solve
CosmoTherm's equations — the equations themselves, and the code that steps them
forward, live here, not in `Tools/`.

Two files drive everything: `Solve_PDE.cpp` (the solver driver: stepping, output) and
`define_PDE.cpp` (the PDE right-hand side — the function describing how the solution
changes at each step, gathering every physical heating/source term). I'll call these
two **"hub" files**, because a bunch of *other* `.cpp` files (the "plugins," below) get
`#include`d directly into them — so compiling `Solve_PDE.cpp` also compiles every
plugin pasted into it, as one file, with no separate build step and no registry or
function table wiring them in. `Thermalization_Tools/` is the exception: it has its own
headers and compiles independently, unlike the two `_Plugins/` directories, whose
contents are only reachable because their text ends up pasted into a hub file.

It uses most of `Tools/` (9 of its 12 sub-libraries — notably not `Line_profiles` or
`Xe_PCA`), including `Tools/Global_21cm_modelling`, which — as noted above — depends
back on this module in turn. Beyond `Tools/`, it consumes from `Atomic_Source_Module`
and `Measurements`, and is itself consumed by `CosmoTherm.cpp` and
`CosmoTherm_Plugins/`; it does not touch `Anisotropy_Module` or
`frequency_hierarchy_module` at all.

**How the plugin pattern actually works** (relevant to Phase 1's contributor guide):
adding a new physics term means (1) writing the `.cpp` file in `Solve_PDE_Plugins/` or
`define_PDE_Plugins/`, (2) adding an `#include` line for it at the right point inside
`Solve_PDE.cpp`/`define_PDE.cpp` — order matters, since later includes can use symbols
defined by earlier ones, because (as above) they're all pasted into the same file —
and (3) adding the file to `Makefile.in`'s **prerequisite list** for `Solve_PDE.o`/
`define_PDE.o`. A prerequisite, in a Makefile, is a file listed as something a build
target depends on — normally that's used to compile a file into its own `.o`, but here
the plugin files aren't compiled on their own at all; they're listed purely so `make`
knows to rebuild `Solve_PDE.o`/`define_PDE.o` (and only those) when a plugin file
changes. Skipping step 2 doesn't cause an error: the file still compiles and links (as
part of the hub file), it just silently does nothing, since nothing outside its own
text ever references it. That's not hypothetical — `Solve_PDE_Xi.cpp` is currently
disabled this way (its `#include` line is commented out), and `Solve_PDE_Ly-c.cpp` is
fully dead code, referenced nowhere at all.

```mermaid
graph TD
    CosmoThermCpp["CosmoTherm.cpp (entry point)"]
    CTPlugins["CosmoTherm_Plugins/"]

    subgraph TM["Thermalization_Module (hub + plugins compile as one file)"]
        SolvePDE["Solve_PDE (driver)"]
        SolvePDEPlugins["Solve_PDE_Plugins/ — 8 files, #include'd"]
        definePDE["define_PDE (RHS)"]
        definePDEPlugins["define_PDE_Plugins/ — 12 files, #include'd"]
        ThermTools["Thermalization_Tools/ (separate mini-library)"]
    end

    AtomicSource["Atomic_Source_Module"]
    Measurements["Measurements"]
    Global21cm["Tools/Global_21cm_modelling"]

    CosmoThermCpp --> SolvePDE
    CTPlugins --> SolvePDE
    SolvePDE --> SolvePDEPlugins
    SolvePDE --> definePDE
    definePDE --> definePDEPlugins
    definePDE --> ThermTools
    definePDE --> AtomicSource
    definePDE --> Measurements
    definePDE <--> Global21cm
```

| Piece | Owns | Notes |
|---|---|---|
| `Solve_PDE.cpp/h` | The module's single external entry point — everything else in the codebase that wants to run a simulation calls `Solve_Thermalization_Problem(...)` here. Also owns the result container exposed to the Python bindings, and the structs controlling how the solver steps (grid, redshift range, tolerances) | Hub file; pulls in all of `Solve_PDE_Plugins/` |
| `define_PDE.cpp/h` | Defines the actual physics: given the current state, computes how it changes at the next step (`PDE_CODE_def`, the "right-hand side" handed to the numerical integrator), plus derivatives the solver needs (Jacobian callbacks) and the large per-step state object everything else reads/writes | Hub file; pulls in all of `define_PDE_Plugins/` |
| `define_PDE_Atomic_Source_term.cpp/h` | Bridges to `Atomic_Source_Module`: evolves the atomic line spectrum and feeds its resulting source terms into the PDE | — |
| `Solution_handling.cpp/h` | Small shared data layer: the base "solution state" structure that `define_PDE.cpp`'s per-step state builds on, plus metadata about how to label/rescale output | — |
| `Solve_PDE_Plugins/` | Fragments of the solver's behavior, one concern per file: grid/state initialization, plotting output (Grace-format), energetics bookkeeping, step-size/order control, result writers, misc setup | 8 files; `Solve_PDE_Xi.cpp` disabled, `Solve_PDE_Ly-c.cpp` dead code |
| `Thermalization_Tools/` | A small library of physics calculations `define_PDE.cpp` calls on: computing the electron temperature from energy-balance integrals, closed-form/analytic approximations to the spectral distortion (used as a cross-check against the full numerical solve), low-level spectral shape functions, and Green's-function heating kernels | Genuinely separate mini-library — own headers, own `.o`s. `compute_Te.cpp` still `#include`s `define_PDE.h`, but every use of its types is commented out — a dead leftover, not a real reverse dependency |
| `define_PDE_Plugins/` | Individual physics source terms feeding into the PDE, one per physical mechanism: photon injection/decay from decaying particles, cosmic strings, photon↔dark-photon conversion, Lyman continuum, generic heating, particle collisions, Compton-scattering (CSpack) coupling, global energy bookkeeping | 12 files, feed into `PDE_CODE_def` |

Historical contributors (most active first): Jens Chluba, Sara Evangelista, Bryce Cyr,
Tom Kite, Sandeep Acharya, Jiten Dhandha, Boris Bolliet, Andrea Ravenni.

## Atomic_Source_Module — atomic recombination-line source terms

Computes how hydrogen and helium recombination physics (electrons/ions moving between
atomic energy levels, and the photons absorbed or emitted as they do) produces or
removes CMB photons at each frequency — this is the physical "source term" that
`Thermalization_Module` needs to know how the distortion evolves at each step. Building
that number first requires knowing how populated each atomic level is (a rate-equation
matrix, collisional rates, Lyman-photon escape probabilities), then solving that
matrix equation. Most atomic levels don't interact directly with each other — only
specific pairs do — so most entries in that matrix are zero; `LA_solver` is a solver
built to skip all those zero entries rather than process the full matrix, which is much
faster once the matrix gets large. Depends on `Tools/`'s
`Definitions`, `Simple_routines`, `Integration`, `Hydrogenic`, and `Cosmology`. It does
not depend on, or get depended on by, any other top-level physics module — its only
consumer is `Thermalization_Module`.

**Notable structural finding**: unlike every other module audited so far, this one has
its own separate `Makefile`, building a second, entirely independent executable called
`Source_term` (`main_Source_term.cpp` has its own `main()`, unrelated to
`CosmoTherm.cpp`'s). It runs toy distortion scenarios and dumps diagnostic files for
manual inspection, with optional live plotting via `Grace_functions*.cpp` (same
xmgrace-based plotting tool seen in `Thermalization_Module`'s `Solve_PDE_Grace.cpp`).
Nothing else in the repository reads its output — it's a standalone developer tool for
exploring this module's physics in isolation, not a pipeline stage. The main
`CosmoTherm` build only ever compiles the four physics files below directly into the
`CosmoTherm` binary; `Source_term` is a separate, parallel build target.

```mermaid
graph LR
    definePDE["Thermalization_Module/define_PDE.cpp"]
    ASM["Atomic_Source_Module physics (4 files)"]
    SourceTerm["Source_term — standalone dev tool, separate build, no consumers"]

    definePDE --> ASM
```

| Piece | Owns | Notes |
|---|---|---|
| `Atomic_Source_term.cpp/h` | The module's entry point: given the current plasma state, computes the net rate at which atomic processes (recombination-line transitions, continuum, free-free, double Compton) add or remove photons at each frequency | Called by `Thermalization_Module/ define_PDE_Atomic_Source_term.cpp` |
| `Transition_matrix_setup_Thermalization.cpp/h` | Builds the rate-equation matrix describing how electrons/ions move between atomic energy levels, including Lyman-photon escape-probability handling (how likely a photon is to escape the gas rather than be reabsorbed) | — |
| `Collisional_cross_sections.cpp/h` | Standard atomic-physics rate formulas for electron-impact collisional excitation/de-excitation and ionization between levels | Also used directly by two `Thermalization_Module` plugins: `define_PDE_collisions.cpp` and the disabled `Solve_PDE_Xi.cpp` |
| `LA_solver.cpp/h` | A sparse linear-algebra solver (built for matrices that are mostly zeros) that actually solves the rate-equation matrix above for the atomic level populations | — |
| `main_Source_term.cpp` + `Grace_functions*.cpp` | The standalone `Source_term` tool described above | Own `Makefile`/`Makefile.in`, separate from the main CosmoTherm build |

Historical contributors: Jens Chluba, Sara Evangelista, Tom Kite.

## Measurements — comparing simulated spectra to real observations

Two distinct jobs, both about relating a simulated distortion spectrum to real-world
CMB measurements, but used by different callers. `Measurement_Likelihoods` scores how
well a simulated spectrum matches actual experiments — for each experiment (FIRAS, the
proposed PIXIE mission, ARCADE 2, Dowell, EDGES) it computes a Gaussian likelihood
(essentially a chi-squared comparison, accounting for each measurement's uncertainty)
between the model and the real measured data. This is called directly by
`CosmoTherm.cpp` itself after a run completes, not through `Thermalization_Module`.
`Distortion_constraints` is narrower: given today's observational limits, how much
energy release is still allowed at a given redshift — a bound/constraint curve rather
than a full likelihood — and this one is called from
`Thermalization_Module/define_PDE.cpp`, as already noted in that section. The rest of
the folder is real data, not code: measured spectra and precomputed limit tables from
the actual FIRAS, ARCADE 2, PIXIE-proposal, and Dowell experiments.

```mermaid
graph LR
    CosmoThermCpp["CosmoTherm.cpp"]
    definePDE["Thermalization_Module/define_PDE.cpp"]
    Likelihoods["Measurement_Likelihoods (FIRAS/PIXIE/ARCADE/Dowell/EDGES)"]
    Constraints["Distortion_constraints"]

    CosmoThermCpp --> Likelihoods
    definePDE --> Constraints
```

| Piece | Owns | Notes |
|---|---|---|
| `Measurement_Likelihoods.cpp/hpp` | Base likelihood-scoring class plus one subclass per experiment (`FIRAS_Data`, `PIXIE_Data`, `ARCADE_Data`, `LLFSS_Data` = Dowell, `EDGES_Data`) | Called by `CosmoTherm.cpp` directly |
| `Distortion_constraints.cpp/hpp` | Visibility-based energy-release bound as a function of redshift | Called by `Thermalization_Module/define_PDE.cpp` |
| Data files (`FIRAS`/`ARCADE`/`PIXIE`/`Dowell` `.dat`, `Distortion_constraints/` subfolder) | Real measured spectra + uncertainties, and precomputed limit tables — not code | — |

Historical contributors: Jens Chluba (sole contributor).
