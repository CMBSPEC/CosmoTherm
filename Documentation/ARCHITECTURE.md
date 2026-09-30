# Architecture

This page explains what each C++ module computes, where its main components live,
and how it connects to the rest of CosmoTherm. Use it to find the code relevant to
a calculation or to understand which parts an extension would affect. The Python
bindings in `python/` provide a second entry point to the same native solvers;
the final section describes how the interface connects to the C++ code.

A command-line run starts in `CosmoTherm.cpp`: it reads the parameter file, sets up the cosmology,
and dispatches the selected run mode to the appropriate module. The sections below
describe those modules and the shared routines in `Tools/`.

Dependencies are based on source includes, with known unused includes noted in the
relevant sections. An include alone does not establish that its symbols are used;
the map is not an exhaustive dependency analysis. Shared parameter headers also
connect modules even where they do not call each other’s solvers.

## Reading the rest of the documentation

The [README](../README.md) covers installation and getting started.

For individual functions and data structures, use **Files** and **Classes** in the
website sidebar. These pages are generated from the source comments; undocumented
declarations also appear in the reference.

[Writing and maintaining documentation](Documentation_Guide.md) explains the
comment style, where to put explanations, and how to build and check the website locally.

## Build and entry points

CMake builds the physics modules and shared tools into `libCosmoTherm.a`.
Both the command-line executable (`CosmoTherm.cpp`) and the Python extension
(`python/CT_python_bindings.cpp`) call this library.

See the [README](../README.md) for build instructions and the
[contributor guide](Contributor_Guide.md) for adding source files.

## Tools/ — shared base library

`Tools/` is CosmoTherm's shared numerical and physics layer: 12 component directories (numerics,
physical constants, cosmology, atomic physics, line-shape/spectral-line physics,
Compton scattering) that every physics module (`Thermalization_Module`,
`Anisotropy_Module`, `CosmoTherm_Plugins`, `frequency_hierarchy_module`,
`Atomic_Source_Module`) builds on top of. One component also depends on a
top-level physics module:
`Tools/Global_21cm_modelling/solution_21cm_modelling.h` includes
`Thermalization_Module/define_PDE.h` — so that component reaches back up into a
physics module. No other upward includes are identified here.
`Definitions/`, `Simple_routines/`, and `Integration/`
form a base layer that
nearly every other component depends on for constants, math helpers, and numerical
integration; the table below focuses on dependencies beyond this base layer.
`Cosmology/` and `Global_21cm_modelling/` depend on each other. There are also
mutual dependencies between `Hydrogenic/` and `Line_profiles/`, and between
`Simple_routines/` and `Integration/`. These directories are organizational
groups, not independently separable libraries.

| Component | Owns | Depends on (beyond the base layer) |
|---|---|---|
| `Definitions/` | Shared numeric building blocks used everywhere else — mathematical constants (π, √2, ...) and physical constants (particle masses, decay rates, fundamental constants), as plain values, not classes | — |
| `Simple_routines/` | General-purpose helper code used throughout the rest of the codebase, not tied to any specific physics: numerical interpolation, reading input files, and a **parser** for simple `key = value` config files — a parser is code that reads a structured text file (here, CosmoTherm's `.ini` parameter files) and turns it into values the rest of the program can look up | `Integration/` |
| `Integration/` | Numerical integration (computing definite integrals that don't have closed-form solutions) — wraps **GSL** (the GNU Scientific Library, a standard external C numerics library), plus two alternative integration schemes (Patterson, Chebyshev) with different speed/accuracy tradeoffs | — |
| `ODE_PDE_Solver/` | The reusable numerical-solver toolkit: matrices, solution containers, stepper-control information, and numerical ODE/PDE stepping routines. The thermalization-specific equations and solver orchestration live in `Thermalization_Module/Solve_PDE.cpp` and `define_PDE.cpp` (see below) | — |
| `Compton_Kernel/` | The basic physics of Compton scattering — how photons and free electrons exchange energy and redirect photons in frequency when they collide. Foundational; `CSpack/` (below) builds more elaborate calculations on top of it | — |
| `CSpack/` | A more elaborate Compton-scattering package built on `Compton_Kernel/`: computes how scattering redistributes the CMB photon spectrum in frequency and angle, using "moments" (representing the scattering kernel by a few summary numbers rather than its full shape, a standard technique to make the calculation tractable) | `ODE_PDE_Solver/`, `Compton_Kernel/` |
| `Bremsstrahlung/` | Bremsstrahlung is radiation emitted when charged particles are deflected by other charged particles — a significant photon-production process in the hot early-universe plasma. Computes that emission, including the "Gaunt factor," a quantum-mechanical correction to the classical formula | — |
| `Hydrogenic/` | Models hydrogen's atomic physics as it recombines (electrons binding to nuclei) in the early universe: atomic energy levels, and the rates at which photons are absorbed/emitted during that process | `Line_profiles/` |
| `Line_profiles/` | A spectral line is the specific frequency at which an atom absorbs/emits a photon; a "line profile" is the actual shape of that absorption/emission vs. frequency (real lines aren't infinitely narrow). Computes those shapes, plus related two-photon and Raman-scattering processes and "oscillator strengths" (a quantum-mechanical measure of how strongly a transition absorbs/emits light) | `Hydrogenic/` (transition rates) |
| `Cosmology/` | The background cosmological model — the expanding universe's basic properties (expansion rate over time, density of matter/radiation/dark energy) that everything else in the code evolves against (main class: `Cosmos`). Also **vendors** a full Recfast++ recombination code tree, which computes how free electrons recombine with protons/helium nuclei as the universe cools — a key input the rest of the code needs. "Vendoring" means Recfast++'s source is copied wholesale into this repo rather than installed as a separate library, so upstream bug fixes don't arrive here automatically | `Hydrogenic/`, `Global_21cm_modelling/` (mutual) |
| `Global_21cm_modelling/` | "21cm" is the radio wavelength emitted/absorbed by neutral hydrogen; its sky-averaged ("global") strength over cosmic time is a way to probe the universe before the first stars formed. Models that signal, built on `Cosmology/`'s expansion/recombination history | `Cosmology/` (mutual); also `Thermalization_Module/define_PDE.h` — the one upward exception in `Tools/` |
| `Xe_PCA/` | "Xe" is the free-electron fraction — how ionized the universe's gas is at a given time, set by recombination. PCA (Principal Component Analysis) compactly represents possible *variations* in that quantity using a handful of standard "basis" shapes rather than tracking every possible detailed variation, backed by precomputed Planck 2018 tables | `Cosmology/`, `ODE_PDE_Solver/` |

For further documentation of the hydrogenic atom used in `Tools/Hydrogenic/`,
see the [Hydrogenic-demo repository](https://github.com/CMBSPEC/Hydrogenic-demo).

## Thermalization_Module — physics core

The physics core: this is what `CosmoTherm.cpp` (the actual program entry point — the
`main()` that runs when you execute the `CosmoTherm` binary) calls into via
`Solve_Thermalization_Problem(...)`. This is where the generic numerical toolkit from
`Tools/ODE_PDE_Solver/` gets used to solve CosmoTherm's equations. This module defines
the thermalization physics and controls the evolution, calling the shared numerical
stepping routines in `Tools/`.

Two files drive everything: `Solve_PDE.cpp` (the solver driver: stepping, output) and
`define_PDE.cpp` (the PDE right-hand side — the function describing how the solution
changes at each step, gathering every physical heating/source term). These are
**"hub" files**: other `.cpp` files (the "plugins," below) get
`#include`d directly into them — so compiling `Solve_PDE.cpp` also compiles every
plugin pasted into it, as one file, with no separate build step and no registry or
function table wiring them in. `Thermalization_Tools/` is the exception: it has its own
headers and compiles independently, unlike the two `_Plugins/` directories, whose
contents are only reachable because their text ends up pasted into a hub file.

It uses most of `Tools/` (notably not `Line_profiles` or `Xe_PCA`), including
`Tools/Global_21cm_modelling`, which — as noted above — depends back on this module in
turn. `define_PDE.cpp` `#include`s
`Compton_Kernel.h` but uses none of its symbols directly — Compton-kernel functionality
reaches this module transitively through `CSpack` instead, so that direct include
appears to be unused. Beyond `Tools/`, it consumes from `Atomic_Source_Module`
and `Measurements`, and is itself consumed by `CosmoTherm.cpp` and
`CosmoTherm_Plugins/`; it does not touch `Anisotropy_Module` or
`frequency_hierarchy_module` at all.

For instructions on adding a plugin or separately compiled source, see the
[contributor guide](Contributor_Guide.md).

`Solve_PDE_Plugins/` contains eight files, six of which are included by
`Solve_PDE.cpp` (Grace plotting is conditional). `Solve_PDE_Xi.cpp` has a
commented-out include, and `Solve_PDE_Ly-c.cpp` has no active include. The twelve
`define_PDE_Plugins/` files are included directly or through
`define_PDE_photon_sources.cpp`.

| Piece | Owns | Notes |
|---|---|---|
| `Solve_PDE.cpp/h` | The entry point for thermalization runs, `Solve_Thermalization_Problem(...)`. Also defines native `Results_Data`, the retained evolution history used by native analysis and Python, and the solver-input structures (grid, redshift range, tolerances) | Hub file; includes the active files from `Solve_PDE_Plugins/` |
| `define_PDE.cpp/h` | Defines the actual physics: given the current state, computes how it changes at the next step (`PDE_CODE_def`, the "right-hand side" handed to the numerical integrator), plus derivatives the solver needs (Jacobian callbacks) and the large per-step state object everything else reads/writes | Hub file; pulls in all of `define_PDE_Plugins/` |
| `define_PDE_Atomic_Source_term.cpp/h` | Bridges to `Atomic_Source_Module`: evolves the atomic line spectrum and feeds its resulting source terms into the PDE | — |
| `Solution_handling.cpp/h` | Small shared data layer: the base "solution state" structure that `define_PDE.cpp`'s per-step state builds on, plus metadata about how to label/rescale output | — |
| `Solve_PDE_Plugins/` | Fragments of the solver's behavior, one concern per file: grid/state initialization, plotting output (Grace-format), energetics bookkeeping, step-size/order control, result writers, misc setup | 8 files, 6 included; `Solve_PDE_Xi.cpp` disabled and `Solve_PDE_Ly-c.cpp` not included |
| `Thermalization_Tools/` | A small library of physics calculations `define_PDE.cpp` calls on: computing the electron temperature from energy-balance integrals, closed-form/analytic approximations to the spectral distortion (used as a cross-check against the full numerical solve), low-level spectral shape functions, and Green's-function heating kernels | Separately compiled sources in `cosmotherm_lib`, with their own headers. `compute_Te.cpp` still `#include`s `define_PDE.h`, but every use of its types is commented out — a dead leftover, not a real reverse dependency |
| `define_PDE_Plugins/` | Individual physics source terms feeding into the PDE, one per physical mechanism: photon injection/decay from decaying particles, cosmic strings, photon↔dark-photon conversion, Lyman continuum, generic heating, particle collisions, Compton-scattering (CSpack) coupling, global energy bookkeeping | 12 files, feed into `PDE_CODE_def` |

## Atomic_Source_Module — atomic recombination-line source terms

Computes how hydrogen and hydrogenic helium (He II) recombination physics (electrons/ions moving between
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
not depend on other top-level physics modules; its consumer among those modules
is `Thermalization_Module`.

The directory also retains a standalone driver, `main_Source_term.cpp`, and
legacy Makefiles for an executable called `Source_term` (with its own `main()`,
separate from `CosmoTherm.cpp`'s). It runs toy distortion scenarios and dumps
diagnostic files for
manual inspection, with optional live plotting via `Grace_functions*.cpp` (same
xmgrace-based plotting tool seen in `Thermalization_Module`'s `Solve_PDE_Grace.cpp`).
This is a standalone developer driver for exploring the module's physics,
separate from the main thermalization workflow. The current
CMake build compiles the four physics files below into
`cosmotherm_lib`. It does not define a `Source_term` target; the legacy standalone
build still refers to an old `Development/` layout and should not be treated as
a supported build command without updating those paths.

| Piece | Owns | Notes |
|---|---|---|
| `Atomic_Source_term.cpp/h` | The module's entry point: given the current plasma state, computes the net rate at which atomic processes (recombination-line transitions, continuum, free-free, double Compton) add or remove photons at each frequency | Called by `Thermalization_Module/ define_PDE_Atomic_Source_term.cpp` |
| `Transition_matrix_setup_Thermalization.cpp/h` | Builds the rate-equation matrix describing how electrons/ions move between atomic energy levels, including Lyman-photon escape-probability handling (how likely a photon is to escape the gas rather than be reabsorbed) | — |
| `Collisional_cross_sections.cpp/h` | Standard atomic-physics rate formulas for electron-impact collisional excitation/de-excitation and ionization between levels | Also used directly by two `Thermalization_Module` plugins: `define_PDE_collisions.cpp` and the disabled `Solve_PDE_Xi.cpp` |
| `LA_solver.cpp/h` | A sparse linear-algebra solver (built for matrices that are mostly zeros) that actually solves the rate-equation matrix above for the atomic level populations | — |
| `main_Source_term.cpp` + `Grace_functions*.cpp` | The standalone `Source_term` tool described above | Legacy `Makefile`/`Makefile.in`; not a current CMake target |

## Measurements — comparing simulated spectra to real observations

Two distinct jobs, both about relating a simulated distortion spectrum to real-world
CMB measurements, but used by different callers. `Measurement_Likelihoods` scores how
well a simulated spectrum matches actual experiments — for each experiment (FIRAS, the
proposed PIXIE mission, ARCADE 2, Dowell, EDGES) it computes a Gaussian likelihood
(essentially a chi-squared comparison, accounting for each measurement's uncertainty)
between the model and the real measured data. Selected analysis run modes in `CosmoTherm.cpp` call these likelihoods after
solving; they are not an automatic step in every thermalization run.
`PIXIE_Data` constructs a forecast with configurable noise, rather than reading
measurements from an operating experiment.
`Distortion_constraints` is narrower: given today's observational limits, how much
energy release is still allowed at a given redshift — a bound/constraint curve rather
than a full likelihood — and this one is called from
`Thermalization_Module/define_PDE.cpp`, as already noted in that section. The folder also contains measured spectra, forecast inputs and precomputed
constraint tables.

| Piece | Owns | Notes |
|---|---|---|
| `Measurement_Likelihoods.cpp/hpp` | `Distortion_Data` base class plus experiment-specific likelihood classes (`FIRAS_Data`, `PIXIE_Data`, `ARCADE_Data`, `LLFSS_Data` = Dowell, `EDGES_Data`) | Called by `CosmoTherm.cpp` directly |
| `Distortion_constraints.cpp/hpp` | Visibility-based energy-release bound as a function of redshift | Called by `Thermalization_Module/define_PDE.cpp` |
| Data files (`FIRAS`/`ARCADE`/`PIXIE`/`Dowell` `.dat`, `Distortion_constraints/` subfolder) | Measured spectra, forecast inputs, uncertainties and precomputed limits | — |

## CosmoTherm_Plugins — program startup and run-mode orchestration

The layer that turns a parameter file into a running simulation. `CosmoTherm.cpp` (the
program entry point) is a **hub file** using the same pattern as
`Thermalization_Module`: it `#include`s 7 `.cpp` files from `CosmoTherm_Plugins/`
directly into itself. These cover reading the `.ini` parameter file and initial setup,
run-mode config structs, shared utilities, and scenario-specific support for
anisotropy, cooling/absorption regimes, cosmic strings, and photon conversion (see
table).

`heating_mode` (0–10) selects the thermalization scenario, including no extra
heating, initial distortions and photon sources. Scenario setup here must agree
with the initialization and source terms in
`Thermalization_Module/define_PDE_Plugins/`, kept in sync by hand across the two
modules. Only cosmic strings (9) and photon conversion (10) get a dedicated file here —
the rest sit inline in `initial_setup.cpp`.

Depends on 7 of `Tools/`'s 12 components (`Definitions`, `Simple_routines`,
`Integration`, `Bremsstrahlung`, `Hydrogenic`, `Cosmology`, `Global_21cm_modelling`).
Beyond `Tools/`, it depends on `Thermalization_Module` via `Solve_PDE.h`, included both
directly in `CosmoTherm.cpp` and separately in `global_variables.h`. The shared
parameter header also includes FH’s `Heater_mixing_terms.hpp`; startup settings
therefore couple to the frequency-hierarchy code as well.

| Piece | Owns | Notes |
|---|---|---|
| `initial_setup.cpp/h` | Reads the `.ini` parameter file and sets up the cosmology object and initial PDE state before the solve starts; also inline setup for heating modes 0–8 | Largest file in the module |
| `global_variables.cpp/h` | Config structs for different run modes: `batch_info` (parameter scans), `Greens_info` (Green's-function-style runs) | — |
| `global_functions.cpp/h` | Small shared utility functions | — |
| `functions_Aniso_runmodes.cpp` | One function, `find_best_fit`: fits a solution vector to a cos/sin model via chi-squared minimization | Compiled via `CosmoTherm.cpp`; no call sites found |
| `Cooling_and_absorption_regimes.cpp` | Classifies cooling/absorption regimes | — |
| `Cosmic_String_functions.cpp` | Setup for the cosmic-string heating scenario (`heating_mode==9`) | Complements `define_PDE_cosmic_strings.cpp` (per-step physics) |
| `Photon_conversion_functions.cpp` | Setup for the photon↔dark-photon conversion scenario (`heating_mode==10`) | Complements `define_PDE_photon_conversion.cpp` (per-step physics) |
| `Dissipation_Sources/` | Precomputed source tables, varying by primordial power-spectrum parameters | Data, not code; no direct references to this directory found in current C++ sources |

## Anisotropy_Module — CMB perturbation-theory transfer functions

Computes linear cosmological perturbations and transfer functions for CMB
anisotropies, gravitational waves and distortion heating. `CosmoTherm.cpp`
dispatches the `Aniso_*`/`GW_*`/`T2_*` run modes to the full `Anisotropies` solver,
its `Anisotropies_approx` approximation, and the specialized submodules below.
The current FH source implementation does not call `Anisotropies_approx`;
`Source_functions.hpp` still includes `Anisotropies.hpp`, but its acoustic source
uses `Heater_mixing` instead.

The module uses `Tools/` for constants, numerical routines, integration, ODE
solving and cosmology. It also includes `CosmoTherm_Plugins/global_variables.h`
for shared run settings. That header includes the thermalization settings, so
these modules are not independent at the header level even though their evolution
solvers are separate.

| Piece | Owns | Notes |
|---|---|---|
| `Anisotropies.hpp/cpp` | Core perturbation engine: `Anisotropies_approx` (fast approximation used by the command-line driver), `Anisotropies` (full numerical ODE solver), plus controller/output classes | Largest file in the module |
| `Anisotropies_initial_conditions.cpp` | Adiabatic initial conditions for the perturbation ODE system | — |
| `evalode_perturbed_Rec.cpp/h` | Perturbed-recombination right-hand-side functions, feeding ionization-history perturbations into the Boltzmann solver | Feeds recombination perturbations into the anisotropy calculation |
| `GW_Module/` | Gravitational-wave transfer function evolution through radiation/matter transitions | Separate evolution code sharing cosmology, numerical routines and run settings |
| `T2_Module/` | Second-order temperature-perturbation heating-rate approximation, using precomputed/cached splines | Depends on `Anisotropies.hpp` directly |
| `k-windows/` | Converts scalar power spectra into y/µ/T "distortion window functions" | — |

## frequency_hierarchy_module — spectral-distortion anisotropies

[Detailed module guide](../frequency_hierarchy_module/Frequency_Hierarchy_Guide.md) (to do later).

Solves for spectral distortions as a function of *both* wavenumber `k` and photon
frequency — a frequency-dependent Boltzmann hierarchy. To make that numerically
tractable, the frequency dependence at each `k`/multipole/redshift is decomposed into a
finite analytical basis (θ, μ, y₀, y₁, ..., yₙ): θ is the temperature shift, μ the
μ-type distortion, and the yₙ a hierarchy of y-type distortion moments. The highest retained y-index is `n_max` (runfile key `FH: yn_max`), so the basis
contains `n_max + 1` y-components in addition to θ and μ. The bundled matrix
orders are `0`, `1`, `3`, `5`, `7`, `9`, `11`, `13`, and `15`; an order requires
matching tables in `matrices-v2.0/`. The basis coefficients are the quantities actually
evolved, and are converted back to a spectral intensity `DI(x)` for output
(`spectral_shapes.cpp`). The same basis is used
for two different purposes: the isotropic (monopole, `k`-independent) case, mainly as a
cross-check against `Thermalization_Module`'s direct solve, and the genuinely
anisotropic case.

Which physics system actually runs is picked by one parameter, `FH: ode_def`, read in
`CosmoTherm_Plugins/initial_setup.cpp` and dispatched in `freq_hierarchy.cpp`'s
`create_ode_def()` — six mutually-exclusive systems, selected per run, not combined:

| `ode_def` value | File | What it is |
|---|---|---|
| `aniso_system` | `ODE_defs_aniso.hpp` | Standard scalar Boltzmann hierarchy: photon temperature multipoles θ_ℓ (+ polarization θ^P), a neutrino hierarchy, DM and baryon density+velocity, and the metric potential φ — no spectral (y) basis. The frequency-hierarchy implementation of the scalar anisotropy equations. |
| `aniso_system_tensor` | `ODE_defs_aniso.hpp` | The same idea for pure *tensor* (gravitational-wave) modes: T/E/B polarization multipoles sourced by the tensor metric perturbation `h`. Separate class in the same file. |
| `aniso_system_deltae` | `ODE_defs_aniso_deltae.hpp` | `aniso_system` extended with free-electron-fraction (δXₑ) fluctuations, expanded in moments up to `pmax` (`moment_model` = "X" or "δX") |
| `yn_system` | `ODE_defs_yn.hpp` | The y₀...yₙ spectral basis, isotropic (monopole) only. Evolves the basis via a Kompaneets matrix plus a thermalization matrix (Compton + double-Compton/bremsstrahlung), driven by a pluggable `Heating_function` and `Source_function`. |
| `yn_aniso_system` | `ODE_defs_yn_aniso.hpp` | Spectral basis *and* full anisotropy combined — its parameter struct inherits from both `yn_system_pars` and `aniso_system_pars`. Earlier coupled spectral/anisotropy formulation, still selectable by the native driver. |
| `yn_T_aniso_system` | `ODE_defs_yn_T_aniso.hpp` | The improved coupled spectral/anisotropy formulation, extending `yn_aniso_system`. Adds kinematic/temperature corrections — a boost–Kompaneets commutator matrix (`MBK = MB·MK − MK·MB`) and kinematic-boost terms — and evolves the temperature correction on a separate track, to (per its own header) "more consistently capture the evolution towards equilibrium... in the presence of partial thermalization". Also carries two output-basis converters (observer vs. scattering basis). |

`ODE_defs.hpp` itself isn't a selectable system — it's shared Boltzmann-hierarchy
plumbing (Liouville free-streaming terms, Thomson-scattering terms, and their tensor-mode
and spectral-distortion variants, plus Jacobian versions of each) that the systems above
build on.

Depends on 5 of `Tools/`'s 12 components (`Definitions`, `Simple_routines`,
`Integration`, `ODE_PDE_Solver`, `Cosmology`). Beyond `Tools/`, it's called by
`CosmoTherm.cpp` directly, shares `CosmoTherm_Plugins/global_variables.h`, and retains an include of
`Anisotropy_Module/Anisotropies.hpp` in `Source_functions.hpp`. Acoustic sourcing
is implemented by `Anisotropic_dissipation` using `Heater_mixing`.

`FH_solver` advances the chosen `FH_ODE_def` and notifies attached `FH_Observer`
objects at the start, sampled steps and end of the run. Observers handle state
outputs, spectra and transfer data. The `FH_*_macro` drivers configure those
objects for single runs, batches, databases and angular power spectra.

| Piece | Owns | Notes |
|---|---|---|
| `freq_hierarchy.cpp/hpp` | Hub file: `FH_solver`, `create_ode_def()` (the mode dispatch above) | Textually pulls in `freq_hierarchy_PS_macros.cpp` via `#include` |
| `ODE_defs*` (6 header/source pairs) | The mode systems and shared helpers described above | See table above |
| `Source_functions.cpp/hpp` | Two Strategy-pattern class families: `Heating_function` (energy injected into electrons — `No_heating`, `Gaussian_heating`, `Decay_heating`) and `Source_function` (spectral source terms — `No_Source`, `Photon_Darkphoton_conversion`, `Inject_Temperature_shift`, `Anisotropic_dissipation`) | See `Source_functions.hpp` for the heating and source interfaces |
| `Heater_mixing_terms.cpp/hpp` | Multipole (ℓ)-dependent source terms from temperature mixing, using transfer data from `Transfer_Database/` | — |
| `Initial_conditions.cpp/h` | Adiabatic-type initial conditions for the perturbation system, following Chluba (2013) | — |
| `spectral_shapes.cpp/hpp` | The analytical spectral shapes of each basis component (`G` = temperature shift, `Yₙ` = y-type moments, `M` = μ-type) and the machinery that turns basis coefficients into a distortion spectrum `DI(x)` (`yspectrum_builder`); also the PCA "residual-distortion" projection (`rdistortion_converter`/`rspectrum_builder`) that re-expresses (θ, y₀…yₙ, μ) in the observer or scattering basis — the converters `yn_T_aniso` carries | The combinatorics numbers (`nCr`, Stirling, Eulerian) appear inside the blackbody-derivative moment functions (`xm_dxm_nbb`, `diff_N_boost_M_bb`) that build the `Yₙ` shapes |
| `xc_Imu_Jbb_treatment.cpp/hpp` | The critical frequency `xc` (below which double-Compton/bremsstrahlung efficiently produce photons), the distortion visibility function `Jbb`, and `Imu` (derived from the redshift-derivative of `Jbb`); spline-cached. Implements the improved effective-`xc` formulation of Evangelista et al. (2025) | — |
| `observers.cpp` | Observer implementations for state histories, basis conversions, spectra, transfer dumps and line-of-sight outputs | Declared in `freq_hierarchy.hpp` |
| `PS_models.cpp/hpp` | Primordial curvature power-spectrum models used by the FH calculations | — |
| `freq_hierarchy_PS_macros.cpp` | Angular power-spectrum drivers, including transfer interpolation, line-of-sight evolution and wavenumber integration | Pulled into `freq_hierarchy.cpp` via `#include` |
| `PS-old-setups.cpp` | Power-spectrum setup routine | Legacy source; not included or listed in the current CMake build |
| `FH_Tools/` | Bessel-function, matrix, and spline utilities specific to this module | Code, not data |
| `Jbb-data/`, `Ne-models/`, `PCA-database/`, `Photon-conversion-data/`, `matrices-v2.0/` | Precomputed tables: blackbody data, ionization-history models, PCA bases, dark-photon-conversion coefficients, and per-`y`-order matrices (`Y0`, `Y1`, then odd indices through `Y15`) | Data, not code |

## Python interface

The `cosmotherm` package exposes thermalization, frequency-hierarchy evolution
and scalar angular power spectra through the pybind11 `_core` extension.
The bindings call the native solvers directly, reusing C++ cosmology and startup
code.

| Layer | Responsibility |
|---|---|
| `CT_python_bindings.cpp` and `CT_python_bindings_input.h` | Register the `_core` module, expose parameter objects and dispatch supported runfile types. |
| `CT_python_bindings_eval.h` and `CT_python_bindings_output.h` | Validate and prepare thermalization runs using native startup, call the solver, and expose the smaller `CTSolution` result with getters. |
| `CT_python_bindings_fh.h` | Drive the native `FH_solver`/`create_ode_def()` path, collect outputs through an observer, and expose the scalar angular power-spectrum driver. |
| `python/cosmotherm/fh.py` | Wrap FH tables in `FHSolution`, with getters and interpolation. |
| `python/cosmotherm/results.py` | Save and load completed results as NPZ archives. These are result archives, not restart checkpoints. |
| `python/cosmotherm/output_files.py` | Read native text outputs through `read_run()` and `read_table()`. |
| `python/cosmotherm/__init__.py` | Collect the public Python API. |

`Solve_PDE.h` defines the native `Results_Data` and its `Solution_History`, stored
in `Results_Data.history`. The Python `CTSolution` is a smaller result type
populated from that history; it does not expose every native diagnostic.
Native file-output switches are independent of the returned Python results.

The runfile reader accepts `default`, `Freq_hierarchy_sing` and
`Freq_hierarchy_power_spectrum`. FH solving exposes `yn_system` and
`yn_T_aniso_system`, with a restricted selection of heating and source modes;
it does not expose all six native systems or every CLI driver. Python parameter
loops replace the native batch drivers for supported calculations.

The wrappers refresh shared caches between runs, but the native global state
still means concurrent calls are not guaranteed safe.
