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

Set `heating.emission_mode = 5` to use DCpack in the thermalization solver.
The default `heating.DCpack_treatment = "DC-equivalent"`
is the closest match to built-in DC. DCpack supplies only the
DC emission coefficient. Detailed balance uses the electron temperature.
DC emission takes energy from the electrons and DC absorption returns it.

Choose `"emissivity_only"` for Compton-temperature balance without DC
electron heating. With `"emissivity_Y"`, a compensating Y distortion
supplies the soft photons' net energy from the radiation while preserving
the soft source's photon production rate. Choose `"gould"` for DCpack's
cold pair redistribution with the thermal emissivity. The photons supply
all the DC energy in this case.

Choose `"full_Y"` or `"full"` to include energy exchange with the electrons.
Both use the thermal pair kernel for photon production and the same
integrated electron heating or cooling. The hard photon response is a
compensating Y distortion in `"full_Y"` and the thermal pair matrix in `"full"`.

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
