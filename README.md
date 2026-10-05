# CosmoTherm

CosmoTherm is a C++ code for cosmological thermalization and cosmic microwave
background (CMB) spectral distortion calculations. It evolves the photon spectrum
and plasma through cosmic history, including energy release and photon injection.
It also includes modules for distortion anisotropies, a frequency-dependent
Boltzmann hierarchy, atomic source terms, and global 21cm modelling.

With the C++ executable, calculations are configured through `.ini`
parameter files. The run mode selects the module, and the file supplies its
physical and numerical settings. In Python, you can set the parameters directly
or read them from an `.ini` file, then call the solver for the module you want to use.

> [!WARNING]
> **Important disclaimer**
>
> This documentation was written with the help of Claude and Codex, under human supervision.
> It has been reviewed, but errors may remain. We ask contributors familiar with specific
> modules to check the technical comments and explanations against the implementation.
>
> In addition, CosmoTherm contains several run modes that have not been tested or used in recent years.
> Some older routines and combinations of settings may no longer work as intended.
>
> Only the most frequently used modules and core sections have been documented so far.
> We rely on the community to review and expand the documentation, and to report problems
> encountered while using the code so they can be investigated and addressed.

## Installation

If you are only interested in the Python interface, see the
[Python installation guide](Documentation/sphinx/installation.md).


### Requirements

The C++ executable needs:

- A C++17 compiler with OpenMP support. GNU C++ (`g++`) is recommended.
  OpenMP is required; CMake stops with an explanatory error if it is unavailable.
- CMake 3.15 or newer, Make and Git.
- [GSL](https://www.gnu.org/software/gsl/) and its development headers.
- [Boost](https://www.boost.org/) headers.

Grace provides optional live plot. CMake enables
support when it finds both the `grace_np` library and its headers. Displaying
these plots also requires a working xmgrace installation. Grace plots are off
by default in Python; use Matplotlib to plot the returned results, as shown in
the tutorials. You do not need to install Grace to use the Python interface.

On macOS with [Homebrew](https://brew.sh/), install the compiler and libraries with:

```sh
brew install cmake gcc gsl boost
```

Use Homebrew GCC on macOS: Apple's default compiler does not include OpenMP.
CMake looks for versioned GNU compiler names such as `g++-15` automatically.

On Debian or Ubuntu:

```sh
sudo apt update
sudo apt install git build-essential cmake libgsl-dev libboost-dev
```

### Get the source

For a new C++ installation, clone the repository:

```sh
git clone https://github.com/CMBSPEC/CosmoTherm.git
cd CosmoTherm
```

**For Python only:** include the pybind11 submodule by adding
`--recurse-submodules` to the clone command above. If you already cloned
CosmoTherm, obtain the submodule by running this from the main CosmoTherm folder:

```sh
git submodule update --init --recursive
```

This downloads any missing submodules and sets them to the versions required by
your current CosmoTherm version. It does not update CosmoTherm itself. Run it
again after updating CosmoTherm if the required submodule versions have changed.

### Configure and compile

CMake is the supported build system. The top-level `Makefile` forwards commands
to CMake. `Makefile.old` and `Makefile.in` are archived copies kept for reference
only; their settings do not control the current build.

The [former Makefile build guide](old_README.md) is preserved for
reference.

Compile from the repository root:

```sh
make
```

The first build selects a compiler, locates the libraries and saves the settings
inside `build/`. CMake prints the selected compiler, library locations and OpenMP
and Grace status. Subsequent builds reuse those settings and rebuild the affected
parts when source files or headers change.

This produces the `CosmoTherm` executable in the repository root, so the usual
`./CosmoTherm` command stays the same. You do not need to enter `build/`.

You can also run the two steps directly:

```sh
cmake -B build
cmake --build build -j4
```

The first command configures the build; the second compiles it. `-j4` allows up
to four compilation jobs at once. This does not set the number of CPU cores used
by a simulation.

### If CMake cannot find your compiler or libraries

Supply settings when configuring instead of editing a tracked Makefile or
`CMakeLists.txt`:

| Setting | What it means and what to enter |
|---|---|
| `CMAKE_CXX_COMPILER` | The compiler that turns the C++ source into the executable. For example, `cmake -B build -DCMAKE_CXX_COMPILER=/opt/homebrew/bin/g++-15` **if that file exists on your machine**. The version number and path may differ. On Linux, you can select GNU C++ with `cmake -B build -DCMAKE_CXX_COMPILER=g++`. |
| `CMAKE_PREFIX_PATH` | An installation directory in which CMake should look for dependencies. For example, `cmake -B build -DCMAKE_PREFIX_PATH=/path/to/installation`. Use the prefix containing the `include/` and `lib/` directories. For Homebrew, `brew --prefix` prints its installation directory. |

Then run `make` or `cmake --build build`. CMake remembers these choices in
`build/`, so you do not need to repeat them on every build.

If you change compilers, run `make tidy` before configuring again. Do the same
after moving or renaming the repository: data-file paths are fixed when the code
is compiled and must be updated by rebuilding in the new location.

### Cleaning

- `make clean` removes compiled files but keeps the saved CMake settings.
- `make tidy` removes the `build/` directory and the executable, including the
  saved settings. It is useful when changing compilers or moving the repository;
  it is not needed before every compilation.

## Working with the code

- Keep the source and bundled data directories together. Data paths are embedded
  when compiling; after moving or renaming the repository, run `make tidy` and
  rebuild in the new location.
- Work from the repository root so that relative paths in parameter files resolve
  consistently.
- Keep a copy of the parameter file used for each calculation and record the code
  revision. Check numerical convergence for the physical scenario you are studying.
- `make tidy` removes compiled objects, libraries and the executable. It is useful
  for a full rebuild and is not needed before every compilation.

## Runfiles and documentation

Use the runfiles as starting points for calculations with the C++ executable:

- [parameters-FH.ini](runfiles/parameters-FH.ini): frequency-hierarchy parameter scan
  (`Freq_hierarchy_sing-batch`).
- [parameters-FH-PS.ini](runfiles/parameters-FH-PS.ini): frequency-hierarchy angular
  power spectra (`Freq_hierarchy_power_spectrum`).
- [parameters-Greens.ini](runfiles/parameters-Greens.ini): currently configured for
  a thermalization parameter scan (`default-batch`).
- [Runfile guide](runfiles/Runfile_Guide.md): parameter explanations and guidance
  for preparing your own runfiles.

Check the `runmode` and physical and numerical settings before running an example.

For development, see the [developers guide](Documentation/Developers_Guide.md)
and [architecture guide](Documentation/ARCHITECTURE.md). The
[documentation guide](Documentation/Documentation_Guide.md) explains the Doxygen
comment style and how to build the C++ API reference from the repository root
with `doxygen Documentation/Doxyfile`. The Python guides and API reference use
Sphinx; see [building the Python documentation](Documentation/sphinx/documentation.rst).

## Authors

CosmoTherm was first developed by Jens Chluba at CITA in 2011, building on work
from his PhD at MPA. It was subsequently extended by the ERC-funded CMBSPEC team
and other contributors.

Contributors to CosmoTherm and its bundled numerical and physics routines
(in alphabetical order by surname):

- Sandeep Acharya
- Boris Bolliet
- Bryce Cyr
- Jiten Dhandha
- Sara Evangelista
- Luke Hart
- Tom Kite
- Andrina Nicola
- Andrea Ravenni
- Abir Sarkar
- Rajat M. Thomas
- Geoff Vasil

The source-file credits and Git history record contributions throughout the project,
including work that predates the available commit history.
