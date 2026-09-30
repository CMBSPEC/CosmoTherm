# Contributor guide

This guide follows the current CMake build (also invoked through the root
`Makefile`). It shows where to connect a new feature to the input parser, the solver and the build. See the
[architecture](ARCHITECTURE.md) for module responsibilities and the
[documentation guide](Documentation_Guide.md) for comment style.

## Adding a parameter: from the runfile to the calculation

A parameter needs three connections: a C++ field to store it, a parser call to
read it, and code that uses the stored value. The steps below follow the existing
`f_h` parameter for Gaussian energy injection. Use the same sequence for a new key.

### 1. Declare the field and set its default

First choose where the value will be stored. Put it beside the other parameters
used by the same part of the code:

| Parameter used by | Structure | Declaration and defaults |
|---|---|---|
| Thermalization physics | `initial_def_PDE_vars`, or its source-specific parameter structures | `Thermalization_Module/define_PDE.h` and the relevant source headers. |
| Frequency hierarchy | `FH_info` | Declaration in `CosmoTherm_Plugins/global_variables.h`; constructor in `global_variables.cpp`. |

For example, `f_h` is a `double` member of `initial_def_PDE_vars`. Its constructor
sets it to zero. That is the value available before the runfile is read.

For a new parameter, add both the member and its default. The default belongs in
C++: adding a value to `parameters-ref.ini` does not set the default for other
runfiles.

### 2. Read the key into that field

Open `CosmoTherm_Plugins/initial_setup.cpp` and find `convert_entries()`.
This is where runfile names are connected to C++ fields. You normally do not need
to change the parser itself.

For `f_h`, the connection is:

```cpp
parser_read(pfc, "f_h", dval, found, show_params);
if(found) vars.f_h=dval;
```

Here, `pfc` contains the input-file lines, `"f_h"` is the runfile key, and `dval`
is the temporary value read from it. If the key is found, the second line stores
that value in the field. Otherwise, the field keeps its existing value.

The input structures are nested as follows (member name on the left, type on
the right):

```text
parameters                           Parameters_from_initfile (defined in global_variables.h)
├── SPDE_pars                        inputs_Solve_PDE (defined in Solve_PDE.h)
│   └── def_PDE_vars                 initial_def_PDE_vars (defined in define_PDE.h)
└── FH                               FH_info (defined in global_variables.h)
```

The outer object is called `parameters` in `main()`, `inp` in
`read_startup_data_parser()`, `convert_entries()` and `set_startup_data()`, and
`pars` in `run_CosmoTherm_default()`. In `convert_entries()`, `vars` refers to
`inp.SPDE_pars.def_PDE_vars`. Thus the assignment above fills
`parameters.SPDE_pars.def_PDE_vars.f_h` in the main program.

Add your read beside the related parameters. The `f_h` read is inside the
`default` run-mode branch and the `heating_mode == 3` branch, because it applies
to that heating mechanism. A key needed by several mechanisms must be read
outside their individual branches.

For an FH parameter, assign to `inp.FH` instead. For example, the existing
`Decay_heating` branch reads:

```cpp
parser_read(pfc, "FH: Gamma_X", dval, found, show_params);
if(found) inp.FH.Gamma_X=dval;
```

Use a temporary of the appropriate type: `dval` for a `double`, `ival` for an
integer, or `sval` for a single-word string. Check allowed values and combinations
before using the parameter; reading it does not establish that it is valid.

### 3. Use the stored value in the calculation

For a thermalization parameter such as `f_h`, follow these three levels:

**The full run settings:** `Parameters_from_initfile`, defined in
[global_variables.h](../CosmoTherm_Plugins/global_variables.h), contains both
`SPDE_pars` and `FH`. The names `parameters`, `inp` and `pars` refer to this
outer object along the direct startup and thermalization calls.

**The thermalization settings:** `inputs_Solve_PDE`, defined in
[Solve_PDE.h](../Thermalization_Module/Solve_PDE.h), contains the solver settings
and the physics inputs in `def_PDE_vars`. `run_CosmoTherm_default()` copies
`pars.SPDE_pars` into its local `SPDE_pars` and passes it to
`Solve_Thermalization_Problem()`, where the argument is named `inp_SPDE`.

**The physics inputs:** `initial_def_PDE_vars`, defined in
[define_PDE.h](../Thermalization_Module/define_PDE.h), contains `f_h` and the
other source parameters. Inside `Solve_Thermalization_Problem()`, these inputs
are copied into the PDE setup:

```cpp
initial_def_PDE_vars inp_dPDE = inp_SPDE.def_PDE_vars;
inputs_def_PDE startup;
startup.initial = inp_dPDE;
```

`inputs_def_PDE` (also in `define_PDE.h`) groups the initial inputs with derived
quantities. During `vars_PDE_def::init()`, that setup is stored in the solver's
`DEF.inputs`, after computing the derived quantities. The heating code then uses:

```cpp
const initial_def_PDE_vars &inpI = DEF.inputs.initial;
// The Gaussian heating calculation uses inpI.f_h.
```

For a new field in `initial_def_PDE_vars`, these whole-structure copies already
carry it from the parser to `inpI`. The work is to read the field in
`convert_entries()` and use it in the relevant calculation. Add a setup step
only if it needs a conversion or a derived quantity; derived values live in
`DEF.inputs.derived` (called `inpD` in the heating code).

For FH, the path is shorter. Using `FH: Gamma_X` as an example:

| Location | Name used there | Type / connection |
|---|---|---|
| `convert_entries()` | `inp.FH.Gamma_X` | Parsed member of `FH_info`. |
| `main()` | `parameters.FH.Gamma_X` | The same input settings after setup. |
| `FH_sing_macro()` and the source factories in `freq_hierarchy.cpp` | `params->FH.Gamma_X` | `params` points to the `Parameters_from_initfile` object. |
| `create_heating_function()` | `Decay_heating(params->FH.fdm, params->FH.Gamma_X)` | Passes the values explicitly to the source constructor. |
| `Decay_heating` in `Source_functions.hpp/.cpp` | `Gamma_X` | Member of the source object, used when evaluating heating. |

For a new FH source parameter, extend the constructor and the factory call as
needed; adding the field to `FH_info` alone does not pass it into the source.

If the calculation needs a converted or derived value, compute it during setup
and use that result. Check the existing setup before adding a conversion: for
example, `update_settings()` already computes the FH decaying fraction from the
requested energy release when `FH: normalize_Dlnrho` is enabled.

### 4. Add the runfile entry and explanation

Add the key to `runfiles/parameters-ref.ini`, with a short comment and any useful
option list or range recommendation. For `f_h`, the relevant entries are:

```ini
Heating mode = 3
f_h = 1.0e-5
```

Put longer explanations in the [runfile guide](../runfiles/Runfile_Guide.md) and
update the maintained examples that use the feature. Leave saved paper runfiles
unchanged. Explain units or storage conversions in code where needed, without
repeating the runfile documentation.

### 5. Check the connection

Run the relevant calculation with the key omitted, then with an explicit value.
Check the field where the calculation uses it, not just the parser's printed
input: setup can convert or override values. Confirm that invalid values are
rejected and that changing the parameter has the intended effect.

For keys intended for parameter scans, also check the scan path. The current
loop reuses settings and cosmology; changing cosmological parameters requires
particular care because `reset_startup_data()` does not rebuild the cosmology.

## Adding a source term

Choose the implementation according to the equations it changes. A new source
does not usually need a new top-level run mode: the existing calculation can
select it through `Heating mode`, `FH: heating_mode`, `FH: source_mode`, or a
separate switch for an independently enabled process.

### Thermalization: heating or direct photon injection

The two routes have different entry points:

| Source | Implementation to follow |
|---|---|
| Energy deposited as heat | `Thermalization_Module/define_PDE_Plugins/define_PDE_heating.cpp`. Gaussian heating (`heating_mode == 3`) is a compact example. |
| Photons added or removed as a function of frequency | `Thermalization_Module/define_PDE_Plugins/define_PDE_photon_sources.cpp`, which dispatches to the individual source implementations. |
| Atomic emission and absorption | `Thermalization_Module/define_PDE_Atomic_Source_term.cpp` and `Atomic_Source_Module/`. |

For a new thermalization mechanism:

1. Add the input fields, defaults and parser reads as described above. If adding a
   numbered heating mode, update the mode choices and any checks or dispatches
   that need to recognise it.
2. Set up its derived quantities in
   `define_PDE_Plugins/define_PDE_initialization.cpp` where needed.
   `compute_derived_vars_and_update_settings()` handles quantities such as the
   lifetime and width used by existing sources. Check `Solve_PDE.cpp` and
   `Solve_PDE_Plugins/Solve_PDE_initialization.cpp` if the mechanism needs a
   different initial spectrum or frequency grid.
3. Connect the source to the equations. For heating, follow both its contribution
   to `compute_heating_term()` and the integrated-energy calculation
   `dDrho_rho_dlnz_int()`. For direct photon sources, connect it through
   `add_photon_sources()` and account for its contributions to the `Csrc`/`Dsrc`
   arrays using the conventions of the existing source implementations.
4. Check the energy accounting as well as the spectrum. Photon sources have
   separate total-energy and outside-grid heating calculations in
   `define_PDE_photon_sources.cpp`; a source added only to the spectral equation
   can leave these inconsistent. Include ionization/excitation effects if the
   mechanism requires them.

Follow the existing conventions for units, signs and time variables. For example,
`q_dot_delta_z()` converts a profile in redshift into a rate in time using
`(1+z) H(z)`. A rate per unit time cannot be inserted unchanged where a derivative
with respect to redshift is expected.

### Frequency hierarchy: heating and photon-source classes

The interfaces are in `frequency_hierarchy_module/Source_functions.hpp`, with
implementations in `Source_functions.cpp`:

| Interface | What to implement |
|---|---|
| `Heating_function` | A scalar heating contribution to the Y component: `eval()`, `eval_pert()` and `suggested_Dzabs()`. |
| `Source_function` | A vector of spectral-basis contributions: `eval()`, `eval_pert()`, `eval_pert_ell()` and `suggested_Dzabs()`. |

Both provide `y_initial()` for an initial distortion; override it if the source
needs one. Photon-source vectors use the ordering
`[theta, y0, y1, ..., yn_max, mu]`. Follow an existing class for the vector size,
normalization and derivative conventions. Background and perturbed contributions
must be specified separately; adding a background source does not automatically
define its perturbations.

Add the source's parameters and a new selector branch in `convert_entries()`.
Then add the corresponding constructor call in `create_heating_function()` or
`create_source_function()` in `freq_hierarchy.cpp`. These functions connect the
runfile selection to the object used by the ODE system. Check the ODE system you
intend to use actually includes the required source contributions.

For either module, compare the disabled-source limit against the existing result,
check the intended energy/photon normalization, and check convergence around the
source's active interval. A successful compilation alone does not verify a new
physical source.

## Adding a file to the CMake build

The root `Makefile` forwards to CMake. `CMakeLists.txt` lists the compiled
sources; `Makefile.in` and `Makefile.old` are historical references. New `.cpp`
files are not discovered automatically. First determine whether the file will
compile on its own or be included by another `.cpp`.

### A separately compiled `.cpp`

1. Put declarations in a header and definitions in the new `.cpp`. Include the
   header from callers.
2. Add the `.cpp` path to the appropriate list in `CMakeLists.txt`:

   | List | Files |
   |---|---|
   | `TOOLS_SOURCES` | General tools. |
   | `CSPACK_SOURCES` | Compton-scattering package. |
   | `THERMALIZATION_SOURCES` | Thermalization solver. |
   | `ANISOTROPY_SOURCES` | Anisotropy modules. |
   | `ATOMIC_SOURCE_SOURCES` | Atomic sources. |
   | `FREQUENCY_HIERARCHY_SOURCES` | Frequency hierarchy. |
   | `MEASUREMENTS_SOURCES` | Measurements and likelihoods. |

   For example, add `frequency_hierarchy_module/My_source.cpp` to
   `FREQUENCY_HIERARCHY_SOURCES`. These lists feed `cosmotherm_lib`, linked by
   the executable and Python extension. Header dependencies are tracked by the
   build; they do not need separate object-list entries.
3. If adding a directory, add it to `COSMOTHERM_INCLUDE_DIRS` when needed for
   header lookup. If adding a source list for a new module, include that list in
   `add_library(cosmotherm_lib ...)` as well.

### A `.cpp` included by another `.cpp`

Several existing modules split one compilation unit across files. For example,
`define_PDE.cpp` includes `define_PDE_Plugins/define_PDE_heating.cpp`, and
`freq_hierarchy.cpp` includes `freq_hierarchy_PS_macros.cpp`.

Include the new fragment from its parent; the build tracks it as a dependency.
Inclusion order matters when a fragment uses definitions from an earlier one.
**Do not also add it to a CMake source list:** its definitions are already compiled
through the parent. For a new independent component, prefer a header and a
separately compiled `.cpp`.

Run `make` or `cmake --build build` after updating the build. Changes to headers
and included fragments trigger recompilation of their users. Use `make tidy`
when changing compilers or moving the source tree, as described in the
[installation instructions](../README.md). Check that the new source is compiled
and that a calculation reaches it.

Document the public declarations in the header and add implementation comments
where necessary. For a new module, also add its role and dependencies to the
[architecture page](ARCHITECTURE.md).
