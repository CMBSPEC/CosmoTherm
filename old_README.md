# CosmoTherm

> Archived build guide: these instructions describe the former `Makefile.in`
> build. For the supported CMake build, use the current [README](README.md).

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

- A C++17 compiler. GNU C++ (`g++`) is recommended for the current build, which
  enables OpenMP by default.
- Make and Git.
- [GSL](https://www.gnu.org/software/gsl/) and its development headers.
- [Boost](https://www.boost.org/) headers.

Grace is optional and provides live plots. Using it requires the `grace_np` library
and headers at build time, as well as a working xmgrace installation for plotting.
The instructions below explain how to build without it.

On macOS with [Homebrew](https://brew.sh/), install the compiler and libraries with:

```sh
brew install gcc gsl boost
```

On Debian or Ubuntu:

```sh
sudo apt update
sudo apt install git build-essential libgsl-dev libboost-dev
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

The current build uses `Makefile.in`, with a top-level `Makefile` that forwards
build commands to it. Check the settings at the top of `Makefile.in` before
compiling; its supplied compiler and library paths are for a Homebrew installation
and may not match your machine. Edit the existing assignments in `Makefile.in`.

| Setting in `Makefile.in` | What it means and what to enter |
|---|---|
| `CC` | The compiler that turns the C++ source into the executable. Set, for example, `CC = g++` on Linux. On macOS, use the GNU compiler you installed, such as `CC = /opt/homebrew/bin/g++-15` **if that file exists on your machine**. The version number and path may differ; Apple's `g++` command may invoke Clang. |
| `DEF_INC_PATH` | A shared directory containing dependency headers (`.h` files), used when compiling. For example: `DEF_INC_PATH = /opt/homebrew/include/`. |
| `DEF_LIB_PATH` | A shared directory containing compiled dependency libraries, used when linking. For example: `DEF_LIB_PATH = /opt/homebrew/lib/`. |
| `GSL_INC_PATH`, `GSL_LIB_PATH` | Initially use the shared directories above through `$(DEF_INC_PATH)` and `$(DEF_LIB_PATH)`. Keep those assignments if GSL is installed there. Otherwise, replace them with GSL's own include and library directories; this changes the paths for GSL only. |
| `BOOST_INC_PATH` | Initially uses `$(DEF_INC_PATH)`. Keep that assignment if the shared include directory contains the `boost/` folder. Otherwise, set it to the directory containing `boost/`. |
| `USE_GRACE` | `USE_GRACE = -D GRACE_DEFINED` enables live-plot support and requires Grace's headers and library. To disable it, replace that line with `USE_GRACE =` (nothing after `=`). |
| `USE_OPENMP` | `USE_OPENMP = -D OPENMP_ACTIVATED` enables parallel computation and requires compiler support for OpenMP. To disable it, replace that line with `USE_OPENMP =`. |

For Homebrew, `brew --prefix` prints its installation directory. Append `include/`
and `lib/` to that path for `DEF_INC_PATH` and `DEF_LIB_PATH`, respectively—for
example, `/opt/homebrew/include/` and `/opt/homebrew/lib/`.

Then compile from the repository root:

```sh
make
```

This produces the `CosmoTherm` executable in the repository root. Run `make` again
after changing source files to rebuild the affected parts.

You can also supply settings on the command line without editing `Makefile.in`.
**A command-line assignment takes precedence over the assignment in the file for
that invocation of `make`.**
For a standard Debian/Ubuntu installation with GNU C++ and no Grace:

```sh
make CC=g++ USE_GRACE=
```

Here `CC=g++` selects `g++` even if `Makefile.in` names another compiler, and
`USE_GRACE=` disables Grace even if the file enables it. Neither assignment changes
the file, so repeat them on subsequent builds.

If you change the compiler or
build settings after compiling, run `make tidy` before rebuilding so that existing
object files are not reused with the previous settings.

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
- Andrina Nicola
- Andrea Ravenni
- Abir Sarkar
- Rajat M. Thomas
- Geoff Vasil

The source-file credits and Git history record contributions throughout the project,
including work that predates the available commit history.
