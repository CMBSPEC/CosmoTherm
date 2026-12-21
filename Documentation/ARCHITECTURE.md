# Architecture

CosmoTherm connects a cosmological background and physical sources to two main
evolution modules. The **thermalization module** (`Thermalization_Module/`)
evolves the photon spectrum on a frequency grid, coupled to the plasma. The
**frequency-hierarchy module** (`frequency_hierarchy_module/`) evolves spectral
distortions in a finite basis and can include their angular and spatial
perturbations. Both use shared cosmology and numerical integration routines.

## Physics workflow

The flowchart follows a calculation from its inputs to its observables. Arrows
show physics inputs and products; dashed connections mark optional components.
The sections below follow the same order and identify the corresponding code.

![CosmoTherm physics workflow](flowchart/cosmotherm_flowchart.svg)

Download as [PDF](flowchart/cosmotherm_flowchart.pdf)
or [PNG](flowchart/cosmotherm_flowchart.png).

## Inputs and shared cosmological background

A command-line run starts in `main()` in `CosmoTherm.cpp` and proceeds through
three stages:

1. **Read the parameters.** `read_startup_data_parser()` in
   `CosmoTherm_Plugins/initial_setup.cpp` reads the file and calls
   `convert_entries()` to fill `Parameters_from_initfile`, including the run mode,
   cosmology, heating and source settings.
2. **Prepare the background and settings.** `set_startup_data()` in the same file
   calls `set_cosmology()` to initialize `Cosmos` and its history splines, then
   `update_settings()` to adjust settings that depend on the cosmology.
3. **Dispatch the calculation.** Back in `main()`, branches on `runmode` select
   the driver. For example, `default` calls `run_CosmoTherm_default()` in
   `CosmoTherm.cpp`, which calls `Solve_Thermalization_Problem()`;
   `Freq_hierarchy_sing` calls `FH_sing_macro()` in
   `frequency_hierarchy_module/freq_hierarchy.cpp`.

The run mode chooses the calculation; heating and source settings specify the
physical scenario within it. Repeated-run drivers also live in `CosmoTherm.cpp`:
`run_CosmoTherm_batch()` generates parameter files and launches separate
processes, while `run_CosmoTherm_default_loop()` runs a parameter scan in one
process. `compute_Greens_function_z()`, `compute_Greens_function_nu()` and
`compute_Greens_function_nu_z()` repeat thermalization solves over injection
redshifts, frequencies or both.

The background lives in `Tools/Cosmology/`. Its central class, `Cosmos`, supplies
expansion rates, densities, temperatures and ionization histories to the physics
modules. **Recfast++**, bundled in `Tools/Cosmology/Recfast++/`, computes the
hydrogen and helium recombination history and the matter/electron temperature,
with optional reionisation. `Cosmos::init_splines()` builds interpolated histories
through `Cosmos::recombination_history()`, making quantities such as the
free-electron fraction `Xe(z)`, electron density `Ne(z)` and electron temperature
`Te(z)` available throughout a run. The thermalization solver can update the
recombination and reionisation histories as it evolves the spectrum and plasma
temperature, allowing heating and photon injection to change them.

For a custom expansion history, `Cosmos::init_Hubble()` accepts a table of
`H(z)` values or a C++ function. `Cosmos::H()` then uses the supplied history
where available. `Cosmos::recombination_history()` also passes this expansion
rate to Recfast++ when computing the recombination history.

Python provides another entry point through the `cosmotherm` package. Its
pybind11 extension, `_core`, calls the same native solvers and reuses the C++
startup code. CMake builds the physics modules and shared tools into
`libCosmoTherm.a`, linked by both the executable and the Python extension.

## Atomic and radiative processes

The left branch of the chart supplies scattering, emission and absorption
physics to the thermalization solver. Most of these routines live in `Tools/`;
the chart's package names describe their physical roles.

| Process in the chart | Main code | Role in the calculation |
|---|---|---|
| **CSpack: Compton scattering** | `Tools/CSpack/CSpack/` (external checkout), built on `Tools/Compton_Kernel/` | Redistributes photons through scattering with electrons, using an exact kernel formulation with approximations available for extreme regimes. |
| **BRpack: bremsstrahlung** | `Tools/Bremsstrahlung/` | Supplies free-free emission and absorption, including interpolated thermal Gaunt factors. |
| **DCpack: double Compton** | `Thermalization_Module/define_PDE.cpp`, `Thermalization_Module/define_PDE_Plugins/define_PDE_DCpack.cpp`, `Tools/DCpack/` | Startup maps the legacy numeric preset to DC and BR rates and applies each explicit override. The PDE uses the resolved treatment names. The pair module handles `gould`, `full_Y` and `full`, including the thermal electron exchange and Jacobian. |
| **H and He atoms** | `Tools/Hydrogenic/`, `Tools/Line_profiles/` | Provides atomic levels, transition rates and line physics. |

## Energy release, photon sources and perturbations

The right branch of the chart describes what drives the spectrum away from a
blackbody. Thermalization scenarios include particle decay and annihilation,
heating, photon injection, cosmic strings and photon conversion. Their settings
are prepared in `CosmoTherm_Plugins/`; the contributions during evolution live in
`Thermalization_Module/define_PDE_Plugins/`.

The frequency hierarchy has its own source interfaces in
`frequency_hierarchy_module/Source_functions.hpp`: `Heating_function` describes
energy release into electrons, while `Source_function` supplies spectral-basis
contributions. Implementations specify background and perturbed contributions
separately. Selecting a physical scenario therefore requires a source supported
by the chosen solver.

`Anisotropy_Module/Anisotropies.cpp` evolves scalar cosmological perturbations
and derives acoustic-heating quantities. `CosmoTherm.cpp` selects these
calculations through the `Aniso_*` run modes. The directory also contains
`GW_Module/` for gravitational-wave transfer calculations and `k-windows/` for
scalar distortion window functions. `T2_Module/` contains second-order
temperature power-spectrum routines; the current `T2_approx` run-mode branch
calls `spline_validation()`.

The frequency hierarchy evolves perturbations using its own equation systems
in `frequency_hierarchy_module/ODE_defs_aniso*` and `ODE_defs_yn*`. For its
`Acoustic_heating` source, startup loads precomputed heating-rate tables through
`Heater_mixing::load_Heating_rate_Database()` in `Heater_mixing_terms.cpp`.
`create_source_function()` in `freq_hierarchy.cpp` then constructs an
`Anisotropic_dissipation` object, defined in `Source_functions.cpp`, to supply
these contributions during evolution.

## The two evolution solvers

### Thermalization: evolving the spectrum on a frequency grid

`Thermalization_Module/` evolves the photon spectrum together with the plasma,
combining scattering, photon production and absorption with the
selected energy-release scenario. Its main entry point is
`Solve_Thermalization_Problem(...)`.
Within this module, `solver selection = PDE` or `PDE-non-linear` uses the
Kompaneets equation; the latter includes nonlinear distortion terms.
`exact` uses the CSpack scattering kernel, while `exact-Msc` uses the same
kernel through interpolated scattering matrices. All four modes evolve the
spectrum on a frequency grid. The frequency-hierarchy module described below
uses a Kompaneets matrix acting on spectral-basis coefficients.

**Coupled spectrum and plasma evolution is a central capability.** The solver
can evolve the electron temperature and hydrogen/helium ionization fractions
alongside the distorted spectrum. With `evolve_Xe` enabled, it integrates three
additional equations for `XHI`, `XHeI` and `XHeII`, deriving the free-electron
fraction from them. `evaluate_all_Xi_parts()` in
`define_PDE_Plugins/define_PDE_Xi.cpp` calls the Recfast++ rate equations,
including the selected reionisation terms, and adds the configured
photoionization, collisional and injected-energy contributions.
Heating and photon injection can thus change the plasma state, which feeds back
on scattering, emission and absorption and hence on the evolving spectrum.
When ionization evolution is disabled, the ionization fractions are taken from
the `Cosmos` recombination history.

The work is divided between two central files:

- **`Solve_PDE.cpp` controls the evolution:** it initializes the grid and state,
  configures the selected scattering treatment and numerical tolerances, and
  advances from the starting to the final redshift. It also controls step sizes,
  writes the requested outputs and collects the results.
- **`define_PDE.cpp` defines the equations:** its `PDE_CODE_def()` routine
  combines scattering, emission, absorption and the selected heating and photon
  sources. From the current spectrum and plasma state, it evaluates their
  changes with redshift and the derivatives needed for the coupled numerical
  solve, including temperature and optional ionization evolution.

To advance the solution, `Solve_PDE.cpp` calls the numerical solver in
`Tools/ODE_PDE_Solver/`. During each step, that solver uses `fcn_jac_PDE()` to
ask `PDE_CODE_def()` in `define_PDE.cpp` how the spectrum and plasma should
change. It uses this information to calculate the solution at the next redshift.

`Thermalization_Tools/` supplies reusable electron-temperature calculations,
spectral shapes, analytic solutions and Green's-function approximations.
`Results_Data`, declared in `Solve_PDE.h`, holds the final spectrum and summary
quantities. Its `history` member is a `Solution_History` containing the recorded
spectra, temperatures, ionization fractions and diagnostics over redshift; the
Python interface builds its thermalization results from this history.

### Frequency hierarchy: evolving a spectral basis and perturbations

`frequency_hierarchy_module/` represents the frequency dependence with a finite
basis: a temperature shift, a mu-type distortion and a hierarchy of y-type
moments. It evolves their coefficients using a Kompaneets matrix and effective
double-Compton and bremsstrahlung rates. This representation supports both
isotropic distortions and a frequency-dependent Boltzmann hierarchy for
anisotropies.

`freq_hierarchy.cpp` connects `FH_solver` to the selected equation system through
`create_ode_def()`. The main distortion systems are `yn_system` for isotropic
evolution and `yn_T_aniso_system` for distortion anisotropies with temperature
and kinematic corrections. Additional native systems cover scalar and tensor
perturbations, electron-fraction perturbations and the earlier `yn_aniso_system`.
Each run selects one system through `FH: ode_def`.

The spectral-basis evolution provides an alternative calculation of the monopole
that can be compared with the direct thermalization solve. Neither solver calls
the other as a stage of its evolution. `spectral_shapes.cpp` reconstructs spectra
from basis coefficients and converts to observer or scattering bases.
Observers collect histories, spectra and transfer outputs; the power-spectrum
drivers combine transfer functions and line-of-sight evolution with the
primordial power spectrum to form angular power spectra.

## Global 21 cm signal

The optional global **21 cm** calculation in `Tools/Global_21cm_modelling/`
uses the evolving radiation and gas state during thermalization to compute spin
and differential brightness temperatures. These histories are retained in
`Results_Data.Sol21cm` and can be written with the other native outputs.

## Observables and comparison with measurements

The solver branches lead to different outputs: thermalization produces distorted
spectra and plasma histories; the frequency hierarchy produces spectral-basis
histories, reconstructed spectra and, for anisotropic calculations, transfer
functions and angular power spectra. Gravitational-wave run modes also produce
transfer functions directly.

`Measurements/` connects spectra to observational analyses.
`Measurement_Likelihoods` provides experiment-specific comparisons for FIRAS,
ARCADE 2, Dowell and EDGES, plus configurable PIXIE forecasts. Selected analysis
run modes call these likelihoods after solving.
`Distortion_constraints` supplies visibility-based energy-release limits as a
function of redshift and is also used by the thermalization equations.

In Python, thermalization histories are exposed through the smaller `CTSolution`
result, while FH results use `FHSolution` and `FHPowerSpectrumSolution`.
Returned results are collected independently of native text-file output.
`save_results()` and `load_results()` preserve completed results as NPZ archives;
`read_run()` and `read_table()` read native text outputs. Python currently exposes
thermalization, the `yn_system` and `yn_T_aniso_system` FH systems, and scalar
angular power spectra, with a subset of native source options.
The native code uses shared state and caches, so concurrent solver calls from
Python are not guaranteed safe.

## Connections to shared tools

Several parts of the code use the same utilities in `Tools/`:

| Shared code | Where it connects |
|---|---|
| `Definitions/physical_consts.h` | Supplies common physical constants to the cosmology, scattering and thermalization calculations. |
| `Simple_routines/parser.cpp` | Reads the parameter-file entries used by `CosmoTherm_Plugins/initial_setup.cpp`. |
| `Simple_routines/routines.cpp` | Provides the spline routines used by `Cosmos` to store and interpolate its background histories. |
| `Integration/` | Supplies GSL, Patterson and Chebyshev integration routines used in cosmological integrals, scattering calculations and electron-temperature calculations. |
| `Xe_PCA/Xe_PCA_module.cpp` | Receives the simulated and reference ionization histories from the `default-Analysis` driver in `CosmoTherm.cpp`, then projects their difference onto principal components and evaluates Planck 2018 constraints. |

Within `Tools/ODE_PDE_Solver/`, `ODE_solver.cpp` controls numerical stepping
and calls `ODE_solver_LA.cpp` to solve the matrix equations needed for each
implicit update. The thermalization and frequency-hierarchy modules supply
their equations to this shared solver.

These directories organise code within the common library; they are not separate
build targets.

### Frequency-hierarchy tools

`frequency_hierarchy_module/FH_Tools/` contains helpers specific to the hierarchy:

- **`FH_matrices.cpp`** reads the precomputed matrices used by the spectral-basis
  equations, including the Kompaneets matrix loaded by `ODE_defs_yn.cpp`.
- **`FH_splines.cpp`** samples `Cosmos` and caches background quantities such as
  conformal time and scattering optical depth for the hierarchy equations.
- **`FH_bessel.cpp`** supplies Bessel functions and their cached values to the
  line-of-sight calculations in `freq_hierarchy_PS_macros.cpp`.

For setup and examples, see the [README](../README.md) and
[runfile guide](../runfiles/Runfile_Guide.md). For adding parameters, physical
sources or compiled files, see the [developers guide](Developers_Guide.md).
Individual functions and structures are documented in the generated C++ reference;
the [Python documentation](sphinx/documentation.rst) covers the Python interface.
