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

For the current official release, read the
<a href="https://cosmotherm.readthedocs.io/en/stable/" target="_blank" rel="noopener noreferrer">stable documentation</a>, or go
directly to the <a href="https://cosmotherm.readthedocs.io/en/stable/python/index.html" target="_blank" rel="noopener noreferrer">Python documentation</a>.
For code from the `main` branch, use the
<a href="https://cosmotherm.readthedocs.io/en/latest/" target="_blank" rel="noopener noreferrer">development documentation</a>.

If you use CosmoTherm in published work, please follow the [citation guidance](#citation).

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
<a href="Documentation/sphinx/installation.md">Python installation guide</a>.


### Requirements

The C++ executable needs:

- A C++17 compiler. GNU C++ (`g++`) is recommended.
- **OpenMP support for C++**, required for both the C++ executable and Python interface.
- CMake 3.15 or newer and Git.
- [GSL](https://www.gnu.org/software/gsl/) and its development headers.
- [Boost](https://www.boost.org/) headers.

OpenMP is used to parallelise parts of the calculation. Depending on your compiler
and system, you may need to install or configure OpenMP support before building.
The current CMake build checks for C++ OpenMP support and stops with an explanatory
error if it is unavailable.

Grace (xmgrace) can display live plots of the evolving photon spectrum during
thermalization calculations, which can be very useful for educational purposes or debugging. In a C++ runfile, set `show video = 1` to display
them, or `show video = 0` to disable them.

CMake enables optional Grace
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

For Python, also initialize pybind11 from the CosmoTherm folder.

```sh
git submodule update --init python/pybind11
```

To download **all** submodules, add
`--recurse-submodules` when cloning or run `git submodule update --init --recursive`
in an existing clone.

### Scattering packages

The [Tools directory](Tools/README.md) lists CSpack and DCpack as Git submodules.
On GitHub, click the commit next to either package to see the exact source
used by this revision of CosmoTherm. An ordinary clone leaves the two
directories empty. CMake fetches both recorded revisions automatically
on the first build. To prepare for an offline build, run
`make CSpack DCpack` while connected.

- **[CSpack](https://github.com/CMBSPEC/CSpack)** supplies the Compton
  scattering kernels for both C++ and Python.
- **[DCpack](https://github.com/CMBSPEC/DCpack)** supplies the thermal
  double Compton coefficients and pair redistribution for thermalization.
  CosmoTherm defaults to the legacy `G0_rel+H_rel` and `BR_rel` rates.
  For DCpack, we recommend `DC treatment = DCpack:emissivity_Y`. A compensating
  Y distortion conserves photon energy. Use `DCpack:DC-equivalent` for the
  closest match to built-in DC. The [runfile guide](runfiles/Runfile_Guide.md#double-compton-and-bremsstrahlung-treatments)
  lists the independent DC and BR options and their legacy defaults.

GitHub source ZIPs omit the submodule contents. The same Make commands
work in an extracted ZIP using the revisions in `cmake/CSpack.commit` and
`cmake/DCpack.commit`. The first download requires Git and internet access.

Run these commands from the CosmoTherm repository root.

| Action | CSpack | DCpack |
| --- | --- | --- |
| Use the recorded revision | `make CSpack` | `make DCpack` |
| Show the recorded and local versions | `make CSpack-version` | `make DCpack-version` |
| Update to the latest commit on `master` | `make update-CSpack` | `make update-DCpack` |

To select a specific release or reproduce a calculation, supply a tag or
full commit ID to the update command.

```sh
make update-CSpack CSPACK_VERSION=v1.2.1
make update-DCpack DCPACK_VERSION=v2.0
```

The update commands switch the checkout and record the selected commit in
the corresponding `cmake/*.commit` file. Save local edits in the package
first. After changing either package, run `make` to rebuild the executable or
`python -m pip install --force-reinstall --no-deps .` to rebuild the Python
interface. To share an update, commit the submodule pointer and its matching
`.commit` file together in CosmoTherm. For CSpack, stage both with
`git add Tools/CSpack cmake/CSpack.commit`.

After configuring CMake, you can also run these targets directly, for example
`cmake --build build --target CSpack-version` or
`DCPACK_VERSION=v2.0 cmake --build build --target update-DCpack`.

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

Shared runfiles live in `runfiles/`, with frequency-hierarchy examples grouped
under `runfiles/FH-examples/`. Project-specific folders live under `runfiles/Project-runfiles/`.
Python/C++ comparison files are grouped under `runfiles/pytest/`.

Python tutorials and interface checks live in
`example_notebooks/`. See the [Python tutorials](Documentation/sphinx/tutorials.rst)
for notebook descriptions and execution instructions.

The maintained runfiles provide a parameter reference and examples for different calculations:

- [parameters-ref.ini](runfiles/parameters-ref.ini): settings, available options
  and short notes. It is configured for a single thermalization run (`default`).
- [parameters-FH.ini](runfiles/FH-examples/parameters-FH.ini): Gaussian energy release with
  the frequency hierarchy at five wavenumbers (`Freq_hierarchy_sing-batch`).
- [parameters-FH-PS.ini](runfiles/FH-examples/parameters-FH-PS.ini): angular power spectra for
  the same Gaussian energy release with `yn_T_aniso_system`
  (`Freq_hierarchy_power_spectrum`).
- [parameters-FH-decay.ini](runfiles/FH-examples/parameters-FH-decay.ini): particle-decay
  heating at one wavenumber with `yn_T_aniso_system`.
- [parameters-FH-Dark_photons.ini](runfiles/FH-examples/parameters-FH-Dark_photons.ini):
  dark-photon conversion at one wavenumber with the frequency hierarchy.
- [parameters-FH-Dark_photons-PS.ini](runfiles/FH-examples/parameters-FH-Dark_photons-PS.ini):
  angular power spectra for the same conversion and hierarchy settings.
- [parameters-Greens.ini](runfiles/parameters-Greens.ini): energy-injection
  Green's functions from a scan of 250 heating redshifts (`default-batch`).
- [parameters-pytest.ini](runfiles/pytest/parameters-pytest.ini): focused
  Gaussian heating example used by the Python notebooks; it also works with the
  C++ executable.
- [parameters-Axions-example.ini](runfiles/parameters-Axions-example.ini):
  a single thermalization run with photon-to-axion conversion.
- [parameters-Dark_photons-example.ini](runfiles/parameters-Dark_photons-example.ini):
  a single thermalization run with photon-to-dark-photon conversion.
- [parameters-Cosmic-strings.ini](runfiles/parameters-Cosmic-strings.ini): a single
  cosmic-string thermalization run with ionization and Lyman-continuum absorption.
- [parameters-Soft-photons.ini](runfiles/parameters-Soft-photons.ini): a single
  soft-photon injection at redshift 500, including ionization evolution.
- [parameters-GW.ini](runfiles/parameters-GW.ini): gravitational-wave evolution
  at one wavenumber with `GW_transfer`.
- [Runfile guide](runfiles/Runfile_Guide.md): parameter explanations and guidance
  for preparing your own runfiles.

For FH dark-photon conversion, `FH: relative_width_heat` sets the Gaussian
smoothing width `sigma_z / zcon`. See the [conversion settings](runfiles/Runfile_Guide.md#photon-conversion-names)
for its meaning and how to check width convergence.

After compiling, run a chosen file from the main CosmoTherm folder. For example:

```sh
./CosmoTherm runfiles/parameters-ref.ini
```

This writes results to `outputs/`. Check the `runmode`, physical and numerical
settings, and output path before running a file. Copy a runfile to adapt it for
your calculation. The scan examples perform multiple calculations rather than
a single run.

To run the Gaussian heating example used by the Python notebooks with the C++
executable:

```sh
./CosmoTherm runfiles/pytest/parameters-pytest.ini
```

The saved results in `runfiles/pytest/reference-output/PDE-non-linear/` provide a
numerical reference for this example. After compiling CosmoTherm or changing
the code, run the same parameter file and compare the new results in
`runfiles/pytest/outputs-pytest/PDE-non-linear/` with the reference. Comparing the final spectrum
and evolution histories helps identify changes in the calculation that a
successful compilation alone would not reveal.

Small numerical differences can arise between compilers and platforms, so the
comparison should allow a tolerance rather than require identical numbers.
Agreement with this reference checks reproducibility; it does not establish
scientific accuracy or numerical convergence. Keep the input settings unchanged
when making the comparison.

Newly generated output is ignored by Git; the saved reference is kept separately
under `runfiles/pytest/reference-output/`.

For development, see the [developers guide](Documentation/Developers_Guide.md)
and [architecture guide](Documentation/ARCHITECTURE.md). The
[documentation guide](Documentation/Documentation_Guide.md) explains the Doxygen
comment style and how to build the C++ API reference from the repository root
with `doxygen Documentation/Doxyfile`. The Python guides and API reference use
Sphinx; see [building the Python documentation](Documentation/sphinx/documentation.rst).

To preview the complete website, use a Python environment with CosmoTherm and
the documentation requirements installed, plus Doxygen and Graphviz, then run:

```sh
python Documentation/build_website.py
```

Open `Documentation/html/index.html` and use the links between the C++ and Python
documentation to explore both parts of the site.

<a id="citation"></a>

## Citation

If you use CosmoTherm in published work, please cite the original CosmoTherm paper:

- J. Chluba and R. A. Sunyaev, *The evolution of CMB spectral distortions in the
  early Universe*, **MNRAS 419**, 1294–1314 (2012).
  [arXiv:1109.6552](https://arxiv.org/abs/1109.6552),
  [DOI: 10.1111/j.1365-2966.2011.19786.x](https://doi.org/10.1111/j.1365-2966.2011.19786.x).

Please also cite the CosmoTherm software paper:

- S. Evangelista et al., *CosmoTherm: a numerical framework for cosmological
  thermalization and CMB spectral distortions* (2026).
  [arXiv:2612.28539](https://arxiv.org/abs/2612.28539) [astro-ph.CO].

Please also cite the relevant scientific papers for the particular modules and
physical processes used in your calculation. Citation is requested separately
from the software licence.

## Licensing

CosmoTherm is licensed under the GNU General Public License, version 3 or later.
See [LICENSE](./LICENSE) for the terms and [COPYRIGHT](./COPYRIGHT) for the copyright
statement.

## Authors

CosmoTherm was first developed by Jens Chluba at CITA in 2011, building on work
from his PhD at MPA. It was subsequently extended by the ERC-funded CMBSPEC team
and other contributors.

List of main contributors to CosmoTherm through the years
(in alphabetical order by surname):

- Sandeep Acharya
- Boris Bolliet
- Bryce Cyr
- Jiten Dhandha
- Sara Evangelista
- Luke Hart
- Wayne Hu
- Tom Kite
- Andrina Nicola
- Andrea Ravenni
- Abir Sarkar
- Rajat M. Thomas
- Geoff Vasil
- David Zegeye

The source-file credits and Git history record contributions throughout the project,
including work that predates the available commit history.
