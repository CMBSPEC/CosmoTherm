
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

- Change in makefile:

   The makefile is called Makefile.in

   May need to be modified, as follows:

   CC=Chose your CC compiler (not clang if you use openmp) for instance, g++.

- Prerequisites:

   A C++17 compiler with OpenMP support is required (for example, GCC).
   On macOS, use Homebrew GCC; Apple's default compiler does not include OpenMP.

   GSL Library, https://www.gnu.org/software/gsl/

   Boost Library, http://www.boost.org

   XMGrace is optional, for continuous plotting of the solutions.
   (download at http://plasma-gate.weizmann.ac.il/Grace/ or use ports / homebrew)

- To compile:

   $ make tidy

   $ make

- Different levels of Cleaning:

   $ make tidy     (clean everything that was produced)

   $ make clean    (CosmoTherm file cleaning)

   $ make cleanPDE (PDE part cleaning)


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
