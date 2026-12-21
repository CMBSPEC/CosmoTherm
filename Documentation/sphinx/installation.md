# Install the Python interface

## Requirements

The Python interface needs Python 3.12 or newer and:

- A C++17 compiler with OpenMP support. GNU C++ (`g++`) is recommended.
  OpenMP is required; CMake stops with an explanatory error if it is unavailable.
- CMake 3.15 or newer, Make and Git.
- [GSL](https://www.gnu.org/software/gsl/) and its development headers.
- [Boost](https://www.boost.org/) headers.

Grace is not required for the Python interface; its live plots are off by default.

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

## Get the source

For a new installation, clone CosmoTherm with the pybind11 submodule
needed by the Python interface.

```sh
git clone --recurse-submodules=python/pybind11 https://github.com/CMBSPEC/CosmoTherm.git
cd CosmoTherm
```

If you already cloned CosmoTherm without the submodules, run this from the main
CosmoTherm folder instead:

```sh
git submodule update --init python/pybind11
```

To fetch all three submodules in advance, use
`git submodule update --init --recursive` instead.

## Scattering packages

GitHub shows the recorded CSpack and DCpack commits under `Tools/`.
CMake initializes both `Tools/CSpack/` and `Tools/DCpack/` automatically for
C++ and Python builds. To get the recorded versions before going offline,
run `make CSpack DCpack`.

The thermalization solver defaults to `heating.DC_treatment = "G0_rel+H_rel"`
and `heating.BR_treatment = "BR_rel"`. The numeric `heating.emission_mode`
preserves the legacy presets. An explicit treatment overrides its own process.
Set either treatment to `"off"` to disable that process.

For DCpack, we recommend `DCpack:emissivity_Y`. This example keeps the
default `BR_rel` treatment and conserves photon energy with a compensating
Y distortion, without direct DC heating or cooling of the electrons.

```python
import cosmotherm as ct

heating = ct.HeatingParameters(DC_treatment="DCpack:emissivity_Y")
```

`DCpack:DC-equivalent` is the closest match to built-in DC. DCpack supplies
the emission coefficient. Detailed balance uses the electron temperature.
DC emission takes energy from electrons and DC absorption returns it.

Choose `DCpack:emissivity_only` for the same soft photon source as
`DCpack:emissivity_Y` without the compensating Y distortion.
`DCpack:gould` uses cold pair redistribution.
`DCpack:full_Y` and `DCpack:full` include thermal electron exchange with
a compensating Y distortion and thermal pair redistribution, respectively.

Built-in DC also supports `G0`, `G0_rel` and `H_rel` for neither correction,
only the temperature correction or only the frequency correction.
Bremsstrahlung supports `BR` (Draine), `BR_rel` (Itoh with Draine fallback)
and `BRpack` (thermal tables).

Run `make CSpack-version DCpack-version` to compare the recorded revisions
with any local checkouts. To change a version, run `make update-CSpack` or
`make update-DCpack` from the CosmoTherm root. Each command records the latest
commit from the package's `master` branch in the corresponding `cmake/*.commit`
file and switches the submodule to that revision. Commit both changes
together to share an update. To select a tag or full commit ID, set `CSPACK_VERSION` or
`DCPACK_VERSION` on the command line, as in `make update-DCpack DCPACK_VERSION=v2.0`.

After changing either package, rebuild an existing Python installation with
`python -m pip install --force-reinstall --no-deps .`.

## Install the Python interface locally

Use Python 3.12 or newer in a virtual environment, with the compiler, GSL,
Boost and OpenMP prerequisites listed above. From the main CosmoTherm folder:

```sh
python -m pip install .
```

Installation compiles the C++ library and Python extension automatically; there is
no separate `make` step. It does not replace the `CosmoTherm` C++ executable.
The pybind11 submodule is pinned in Git and must be initialized before installing.

To check that Python can load the installed package, run:

```sh
python -c "import cosmotherm"
```

If successful, this finishes without an error. It does not run a calculation.

Keep the CosmoTherm folder where it is after installation, including its data
folders. If you move it or change the C++ code,
reinstall with `python -m pip install --force-reinstall --no-deps .`.
Input-file paths still resolve relative to your working directory.
