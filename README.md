# CosmoTherm

CosmoTherm is a C++ code for cosmological thermalization and cosmic microwave
background (CMB) spectral distortion calculations. It evolves the photon spectrum
and plasma through cosmic history, including energy release and photon injection.
It also includes modules for distortion anisotropies, a frequency-dependent
Boltzmann hierarchy, atomic source terms, and global 21cm modelling.

Calculations are configured through `.ini` parameter files. The selected run mode
determines which module runs; the parameter file supplies its physical and numerical
settings.

## Installation

### Requirements

The C++ executable needs:

- A C++17 compiler with OpenMP support. GNU C++ (`g++`) is recommended.
  OpenMP is required; CMake stops with an explanatory error if it is unavailable.
- CMake 3.15 or newer, Make and Git.
- [GSL](https://www.gnu.org/software/gsl/) and its development headers.
- [Boost](https://www.boost.org/) headers.

Grace is optional and provides live plots. CMake enables support when it finds
both the `grace_np` library and its headers; otherwise, the code builds without
live plotting. Displaying plots also requires a working xmgrace installation.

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

```sh
git clone https://github.com/CMBSPEC/CosmoTherm.git
cd CosmoTherm
```

The Python bindings use a pybind11 submodule. It is not needed to build the C++
executable. To obtain it when working on the bindings, run:

```sh
git submodule update --init --recursive
```

### Configure and compile

CMake is the supported build system. The top-level `Makefile` forwards commands
to CMake. `Makefile.old` and `Makefile.in` are archived copies kept for reference
only; their settings do not control the current build.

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

### Install the Python interface locally

Use Python 3.12 or newer in a virtual environment, with the same compiler, GSL,
Boost and OpenMP prerequisites as the C++ build. From the repository root:

```sh
git submodule update --init --recursive
uv pip install .
```

With pip instead of UV, use `python -m pip install .` in the activated environment.
Installation compiles the C++ library and Python extension automatically; there is
no separate `make` step. It does not replace the standalone `CosmoTherm` executable.
The pybind11 submodule is pinned in Git and must be initialized before installing.

Example notebooks live in `pyhton notebooks/`. Open them there and select the virtual
environment where CosmoTherm is installed as the notebook kernel. Avoid using
`python/` as the kernel working directory: its source package can hide the installed
package containing the compiled extension.

Matplotlib is installed with the package. Plotting helpers are available as
`cosmotherm.plotting_functions`.
The existing plotting helper uses LaTeX, and saving animations uses ffmpeg.

Check the installed API:

```sh
python -c "import cosmotherm as ct; print(ct.SolverParameters().solver)"
```

For a short installation check that initializes the solver and reads its data,
run `python python/tests/check_installed_package.py`. It performs a short evolution in
a temporary working directory; it is not a scientific accuracy test.

Compiler discovery follows the C++ build's GCC search unless you explicitly set
`CXX` or `CMAKE_CXX_COMPILER`. For a custom compiler, use
`CXX=/path/to/compiler uv pip install .` or
`uv pip install . -Ccmake.define.CMAKE_CXX_COMPILER=/path/to/compiler`.
The compiler must support OpenMP. An explicit incompatible choice is reported as
an error, rather than silently replaced.

This is a local source installation: keep the checkout and its data directories
at their build-time location. After moving the checkout or changing native code,
reinstall with `uv pip install --reinstall-package cosmotherm .` or
`python -m pip install --force-reinstall --no-deps .`. Input-file paths still resolve
relative to your working directory. Standalone public distribution is deferred.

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

## Documentation

- [Contributor guide](Documentation/Contributor_Guide.md): how parameters reach the
  solver, how to add a source term, and how to compile new files.
- [Architecture](Documentation/ARCHITECTURE.md): module responsibilities,
  dependencies and entry points.
- [Runfile guide](runfiles/Runfile_Guide.md): maintaining reference and example
  runfiles and organising research calculations.
- [Writing and maintaining documentation](Documentation/Documentation_Guide.md):
  comment style, where to put explanations, and how to build and check the website locally.

The website's **Files** and **Classes** sections contain the generated C++ API
reference. This README is also the website's home page.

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
- Andrea Ravenni
- Abir Sarkar
- Rajat M. Thomas
- Geoff Vasil

The source-file credits and Git history record contributions throughout the project,
including work that predates the available commit history.
