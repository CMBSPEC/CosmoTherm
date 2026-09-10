
====================================================================================================
CosmoTherm (Development version, 2019) 
====================================================================================================

**Main author:** Jens Chluba (JBCA)

**With contributions from:** Boris Bolliet, Jiten Dhandha, Bryce Cyr, Thomas Kite, Andrea Ravenni
and Abir Sarkar.

CosmoTherm is a flexible c++ code for solving several cosmological thermalization scenarios. It was
first developed by JC at CITA in 2011 and is based on work carried out by JC during his Ph.D @ MPA.
CosmoTherm was then significantly augmented over the years in particular by the ERC-funded CMBSPEC
team during 2017-2023.

----------------------------------------------------------------------------------------------------

----------------------------------------------------------------------------------------------------
Cloning CosmoTherm
----------------------------------------------------------------------------------------------------

To ensure that the python interface is working, you need to clone also the submodules.
In order to do this, use the following compiling flag when cloning the repository:

   $ git clone --recurse-submodules

----------------------------------------------------------------------------------------------------
Compiling CosmoTherm and getting started
----------------------------------------------------------------------------------------------------

CMake is the supported build system. The top-level Makefile is a convenience
wrapper around CMake. Makefile.old and Makefile.in are archived copies kept for
reference only; they are not maintained or supported for building the code.

- Prerequisites:

   CMake 3.15 or newer.

   A C++17 compiler with OpenMP support is required (for example, GCC).
   On macOS, use Homebrew GCC; Apple's default compiler does not include OpenMP.

   GSL Library, https://www.gnu.org/software/gsl/

   Boost Library, http://www.boost.org

   XMGrace is optional, for continuous plotting of the solutions.
   (download at http://plasma-gate.weizmann.ac.il/Grace/ or use ports / homebrew)

- To compile:

   $ make

   Or use CMake directly:

   $ cmake -B build

   $ cmake --build build

   To select a compiler, configure a fresh build directory with
   -DCMAKE_CXX_COMPILER=/path/to/compiler. For libraries installed in an unusual
   location, pass -DCMAKE_PREFIX_PATH=/path/to/installation. Do not edit the
   archived Makefiles to configure a CMake build.

- Cleaning:

   $ make clean    (remove compiled files, keep CMake settings)

   $ make tidy     (remove the build directory and executable, including CMake settings)


Running CosmoTherm
----------------------------------------------------------------------------------------------------

Examples of input parameter files are in the runfiles subdirectory.

The file called parameters.ini is an explanatory input parameter file.

- To run CosmoTherm :

   $  ./CosmoTherm runfiles/parameters.ini
   
   (The default computation takes ~ thirty seconds.)


Output and Plotting
----------------------------------------------------------------------------------------------------

The name of the output directory has to be set in the runfile and created before running the code. 
 
====================================================================================================
====================================================================================================
