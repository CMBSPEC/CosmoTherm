#============================================================================//
# Author: Sara Evangelista (Feb 2026)
# Last modification: Aug 2026
# University of Manchester
# Copyright (C) 2026 Sara Evangelista
# SPDX-License-Identifier: GPL-3.0-or-later
# See COPYRIGHT and LICENSE for project-wide notices and terms.
#============================================================================//
#
# HOW TO BUILD
#
#     cmake -B build          <- look at this machine, work out where things are
#     cmake --build build     <- actually compile (add -j8 to use 8 cores)
#
# The compiled CosmoTherm program is stored in the main folder as it was in the past,
# and not into build/ as CMake would do by default. In this way, you can run it from
# there as always.
#
# This file allows people using different operating systems and package managers
# to build CosmoTherm without having to hard code the library paths in
# Makefile.in. This was particularly problematic because that file is tracked by
# git. Now CMake locates the libraries automatically, and if it cannot find one,
# it prints a message with instructions on how to install it.
#
# If something is installed somewhere unusual and is not found, do NOT edit this
# file. Tell cmake once, on the command line:
#
#     cmake -B build -DCMAKE_PREFIX_PATH=/where/it/lives
#
# That is remembered inside build/ (unless you make tidy)
#
#============================================================================//

cmake_minimum_required(VERSION 3.15...4.0)

#============================================================================//
# Choosing the compiler
#============================================================================//
# We search for a GNU compiler, by NAME:
#
#   - on Linux    "g++" is the system compiler 
#   - on macOS    Homebrew installs "g++-15", "g++-14" and so on,
#                 alongside Apple's compiler. We force to pick 
#                 the Homebrew one, because Apple's compiler does not have 
#                 OpenMP support for multi-core parallelisation.
#
# Newer versions are listed first so the most recent available one wins. When
# g++-16, -17 etc. appear, add them at the front.
#
# You can always override this. Either set CXX in your environment, or:
#
#     cmake -B build -DCMAKE_CXX_COMPILER=/path/to/your/compiler
#
# Your choice is remembered inside build/ locally (unless you make tidy)
#
# This must happen BEFORE project(), because that is when CMake locks in the
# compiler it will use.
#============================================================================//
# scikit-build-core supplies Python's compiler through CXX even when the user
# chose none. pyproject.toml captures the original value before that happens.
# Restore it so C++ and Python builds follow the same compiler-selection rule.
if(SKBUILD AND DEFINED COSMOTHERM_USER_CXX)
    if(COSMOTHERM_USER_CXX STREQUAL "")
        unset(ENV{CXX})
    else()
        set(ENV{CXX} "${COSMOTHERM_USER_CXX}")
    endif()
endif()

if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX}
   AND NOT DEFINED CMAKE_TOOLCHAIN_FILE AND NOT DEFINED ENV{CMAKE_TOOLCHAIN_FILE})
    find_program(COSMOTHERM_GNU_CXX
        NAMES g++-16 g++-15 g++-14 g++-13 g++-12 g++-11 g++)
    if(COSMOTHERM_GNU_CXX)
        set(CMAKE_CXX_COMPILER "${COSMOTHERM_GNU_CXX}")
    else()
        message(WARNING
            "No GNU C++ compiler (g++) found. Falling back to the default "
            "compiler. CosmoTherm requires C++ OpenMP support; configuration "
            "will stop if the selected compiler does not provide it.\n" )
    endif()
endif()

#============================================================================//
# Project name
#============================================================================//
# SKBUILD_* is set only when the Python packaging tool drives this build.
#============================================================================//
if(DEFINED SKBUILD_PROJECT_NAME)
  project(${SKBUILD_PROJECT_NAME} VERSION ${SKBUILD_PROJECT_VERSION} LANGUAGES CXX)
else()
  project(CosmoTherm VERSION 4.0 LANGUAGES CXX)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Optimised build unless told otherwise. Without this CMake compiles with no
# optimisation at all, which makes CosmoTherm many times slower to run.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

#============================================================================//
# External libraries 
#============================================================================//

# GSL: numerical routines
find_package(GSL REQUIRED)

# Boost: interpolation, bessel functions, random numbers
find_package(Boost QUIET)
if(NOT Boost_FOUND)
  # Older or unpackaged Boost installs have no CMake config file. Falling back
  # to looking for the header directly covers those.
  find_path(Boost_INCLUDE_DIRS NAMES boost/version.hpp)
endif()
if(NOT Boost_INCLUDE_DIRS)
  message(FATAL_ERROR
    "Boost headers not found.\n"
    "  Debian/Ubuntu: sudo apt install libboost-dev\n"
    "  macOS:         brew install boost\n"
    "  Elsewhere:     cmake -B build -DCMAKE_PREFIX_PATH=/path/to/boost")
endif()

# OpenMP is required for all builds, including the Python module.
# Check explicitly so a missing installation gets actionable guidance.
find_package(OpenMP QUIET COMPONENTS CXX)
if(NOT OpenMP_CXX_FOUND)
    message(FATAL_ERROR
        "CosmoTherm requires OpenMP support for C++.\n"
        "  Selected compiler: ${CMAKE_CXX_COMPILER}\n"
        "  macOS: install Homebrew GCC with 'brew install gcc'.\n"
        "  Debian/Ubuntu: install GCC with 'sudo apt install g++'.\n"
        "  On a computing cluster, load a compiler module with OpenMP support.\n"
        "  After changing compilers, configure a fresh build directory:\n"
        "    cmake -B build-openmp -DCMAKE_CXX_COMPILER=/path/to/g++")
endif()

# grace: draws live plots while a run is in progress. Optional, and off unless
# actually installed. If it is absent, everything builds and runs exactly the same,
# minus the live plots. It is an old library that many Linux systems do not
# package at all.
find_library(GRACE_NP_LIBRARY NAMES grace_np)
find_path(GRACE_NP_INCLUDE_DIR NAMES grace_np.h)

#============================================================================//
# Where the data files live
#============================================================================//
# CosmoTherm finds its data files through these paths. They are fixed when the
# program is compiled and cannot be changed afterwards.
#
# ----------------------------------------------------------------------------
# WARNING!!
#
# Because the path is fixed when you compile the code, MOVING OR RENAMING the 
# repository folder breaks an already-built CosmoTherm. Fix it with:
#
#     make tidy && make
#
# They must point at the SOURCE folder, never at build/. The latter
# gives no compiler warning and no linker error, the program builds perfectly
# and then fails at runtime, possibly a long way into a run.
#
# ----------------------------------------------------------------------------
set(COSMOTHERM_PATH        "${CMAKE_SOURCE_DIR}/")
set(BREMSSTRAHLUNG_PATH    "${CMAKE_SOURCE_DIR}/Tools/Bremsstrahlung/")
set(RECFASTPP_PATH         "${CMAKE_SOURCE_DIR}/Tools/Cosmology/Recfast++/")

#============================================================================//
# Scattering packages
#============================================================================//
# CSpack supplies sources for cosmotherm_lib, so fetch its pin before CMake
# inspects the source list. Changing the pin also updates an existing build.
function(prepare_cspack)
    set(PACKAGE_ACTION CSpack)
    include(cmake/ScatteringPackage.cmake)
endfunction()
prepare_cspack()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/CSpack.commit")
set(CSPACK_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Tools/CSpack/CSpack")

# Watch for a checkout created by make DCpack. Only the thermal coefficients
# and mixing matrix are needed, with no dependency on the DCcalc executable.
set(DCPACK_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Tools/DCpack")
file(GLOB DCPACK_SOURCE CONFIGURE_DEPENDS "${DCPACK_DIR}/Source/DC_mixing_matrix.cpp")

foreach(package IN ITEMS CSpack DCpack)
    foreach(action IN ITEMS ${package} ${package}-version update-${package})
        add_custom_target(${action}
            COMMAND "${CMAKE_COMMAND}" "-DPACKAGE_ACTION=${action}"
                    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/ScatteringPackage.cmake"
            VERBATIM
        )
    endforeach()
endforeach()

#============================================================================//
# Header folders
#============================================================================//
set(COSMOTHERM_INCLUDE_DIRS
    ${CMAKE_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/Tools/Definitions
    ${CMAKE_SOURCE_DIR}/Tools/Integration
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology/Recfast++
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology/Recfast++/include
    ${CMAKE_SOURCE_DIR}/Tools/Hydrogenic
    ${CMAKE_SOURCE_DIR}/Tools/Line_profiles
    ${CMAKE_SOURCE_DIR}/Tools/Simple_routines
    ${CMAKE_SOURCE_DIR}/Tools/ODE_PDE_Solver
    ${CMAKE_SOURCE_DIR}/Tools/Compton_Kernel
    ${CMAKE_SOURCE_DIR}/Tools/Bremsstrahlung
    ${CMAKE_SOURCE_DIR}/Tools/Global_21cm_modelling
    ${CMAKE_SOURCE_DIR}/Tools/Xe_PCA
    ${CSPACK_DIR}
    ${CMAKE_SOURCE_DIR}/Thermalization_Module
    ${CMAKE_SOURCE_DIR}/Thermalization_Module/Thermalization_Tools
    ${CMAKE_SOURCE_DIR}/Thermalization_Module/define_PDE_Plugins
    ${CMAKE_SOURCE_DIR}/Anisotropy_Module
    ${CMAKE_SOURCE_DIR}/Anisotropy_Module/GW_Module
    ${CMAKE_SOURCE_DIR}/Anisotropy_Module/T2_Module
    ${CMAKE_SOURCE_DIR}/Anisotropy_Module/k-windows
    ${CMAKE_SOURCE_DIR}/frequency_hierarchy_module
    ${CMAKE_SOURCE_DIR}/frequency_hierarchy_module/FH_Tools
    ${CMAKE_SOURCE_DIR}/Atomic_Source_Module
    ${CMAKE_SOURCE_DIR}/CosmoTherm_Plugins
    ${CMAKE_SOURCE_DIR}/Measurements
)

#============================================================================//
# Source files
#============================================================================//
#
# WHEN YOU ADD A NEW .cpp FILE, ADD IT HERE!!
#
#============================================================================//

# Recfast++ - recombination
set(RECFASTPP_SOURCES
    Tools/Cosmology/Recfast++/Recfast++.cpp
    Tools/Cosmology/Recfast++/src/Collisions.Recfast.cpp
    Tools/Cosmology/Recfast++/src/DM_annihilation_decay.Recfast.cpp
    Tools/Cosmology/Recfast++/src/Magnetic_fields.Recfast.cpp
    Tools/Cosmology/Recfast++/src/ODE_solver.Recfast.cpp
    Tools/Cosmology/Recfast++/src/Rec_corrs_CT.Recfast.cpp
    Tools/Cosmology/Recfast++/src/Reionization.Recfast.cpp
    Tools/Cosmology/Recfast++/src/Variation_constants.Recfast.cpp
    Tools/Cosmology/Recfast++/src/cosmology.Recfast.cpp
    Tools/Cosmology/Recfast++/src/evalode.Recfast.cpp
)

# General purpose tools: maths, integration, ODE/PDE solvers, atomic physics.
set(TOOLS_SOURCES
    Tools/Bremsstrahlung/Bremsstrahlung.cpp
    Tools/Bremsstrahlung/Gaunt_factor_th_interpolation.cpp
    Tools/Bremsstrahlung/Gaunt_factors.cpp
    Tools/Compton_Kernel/Compton_Kernel.cpp
    Tools/Cosmology/Cosmos.cpp
    Tools/Cosmology/saikawa_shirai_gstar.cpp
    Tools/Global_21cm_modelling/custom_21cm_reionization.cpp
    Tools/Global_21cm_modelling/parameters_21cm_modelling.cpp
    Tools/Global_21cm_modelling/solution_21cm_modelling.cpp
    Tools/Hydrogenic/Atom.cpp
    Tools/Hydrogenic/Oscillator_strength.cpp
    Tools/Hydrogenic/Photoionization_cross_section.cpp
    Tools/Hydrogenic/Quadrupole_lines_HI.cpp
    Tools/Hydrogenic/Rec_Phot_BB.cpp
    Tools/Hydrogenic/Recombination_Integrals.cpp
    Tools/Integration/Chebyshev_Int.cpp
    Tools/Integration/Integration_routines.GSL.cpp
    Tools/Integration/Patterson.cpp
    Tools/Line_profiles/HI_Transition_Data.cpp
    Tools/Line_profiles/HI_matrix_elements.cpp
    Tools/Line_profiles/Raman_profiles.cpp
    Tools/Line_profiles/Voigtprofiles.cpp
    Tools/Line_profiles/nsnd_2gamma_profiles.cpp
    Tools/ODE_PDE_Solver/ODE_solver.cpp
    Tools/ODE_PDE_Solver/ODE_solver_LA.cpp
    Tools/ODE_PDE_Solver/PDE_solver.cpp
    Tools/Simple_routines/File.cpp
    Tools/Simple_routines/parser.cpp
    Tools/Simple_routines/routines.cpp
    Tools/Xe_PCA/Xe_PCA_module.cpp
)

# CSpack - Compton scattering kernels. Was a separate libCSpack.a before.
set(CSPACK_SOURCES
    ${CSPACK_DIR}/CSpack_energy_losses.cpp
    ${CSPACK_DIR}/CSpack_equilibrium_solutions.cpp
    ${CSPACK_DIR}/CSpack_functions.cpp
    ${CSPACK_DIR}/CSpack_kernel_moments.cpp
    ${CSPACK_DIR}/CSpack_kernel_representation.cpp
    ${CSPACK_DIR}/CSpack_kernels.cpp
    ${CSPACK_DIR}/CSpack_scattering_matrix.cpp
    ${CSPACK_DIR}/CSpack_weights.cpp
)

# The thermalization PDE solver itself.
set(THERMALIZATION_SOURCES
    Thermalization_Module/Solution_handling.cpp
    Thermalization_Module/Solve_PDE.cpp
    Thermalization_Module/Solve_PDE_Plugins/Solve_PDE_smooth_grid.cpp
    Thermalization_Module/Thermalization_Tools/Greens_function_nu.cpp
    Thermalization_Module/Thermalization_Tools/Spectral_functions.cpp
    Thermalization_Module/Thermalization_Tools/analytic_solutions.cpp
    Thermalization_Module/Thermalization_Tools/compute_Te.cpp
    Thermalization_Module/define_PDE.cpp
    Thermalization_Module/define_PDE_Atomic_Source_term.cpp
)

set(ANISOTROPY_SOURCES
    Anisotropy_Module/Anisotropies.cpp
    Anisotropy_Module/Anisotropies_initial_conditions.cpp
    Anisotropy_Module/GW_Module/GW_evolution.cpp
    Anisotropy_Module/T2_Module/T2_approx.cpp
    Anisotropy_Module/evalode_perturbed_Rec.cpp
    Anisotropy_Module/k-windows/Distortion_branching_ratios.cpp
    Anisotropy_Module/k-windows/Scalar-window-functions.cpp
)

set(FREQUENCY_HIERARCHY_SOURCES
    frequency_hierarchy_module/FH_Tools/FH_bessel.cpp
    frequency_hierarchy_module/FH_Tools/FH_matrices.cpp
    frequency_hierarchy_module/FH_Tools/FH_splines.cpp
    frequency_hierarchy_module/Heater_mixing_terms.cpp
    frequency_hierarchy_module/Initial_conditions.cpp
    frequency_hierarchy_module/ODE_defs.cpp
    frequency_hierarchy_module/ODE_defs_aniso.cpp
    frequency_hierarchy_module/ODE_defs_aniso_deltae.cpp
    frequency_hierarchy_module/ODE_defs_yn.cpp
    frequency_hierarchy_module/ODE_defs_yn_T_aniso.cpp
    frequency_hierarchy_module/ODE_defs_yn_aniso.cpp
    frequency_hierarchy_module/PS_models.cpp
    frequency_hierarchy_module/Source_functions.cpp
    frequency_hierarchy_module/freq_hierarchy.cpp
    frequency_hierarchy_module/observers.cpp
    frequency_hierarchy_module/spectral_shapes.cpp
    frequency_hierarchy_module/xc_Imu_Jbb_treatment.cpp
)

set(ATOMIC_SOURCE_SOURCES
    Atomic_Source_Module/Atomic_Source_term.cpp
    Atomic_Source_Module/Collisional_cross_sections.cpp
    Atomic_Source_Module/LA_solver.cpp
    Atomic_Source_Module/Transition_matrix_setup_Thermalization.cpp
)

set(MEASUREMENTS_SOURCES
    Measurements/Distortion_constraints.cpp
    Measurements/Measurement_Likelihoods.cpp
)

#============================================================================//
# The CosmoTherm library
#============================================================================//
# Everything except the main() function goes in here, including Recfast++ and
# CSpack, which used to be built separately and merged in afterwards.
#
# Do NOT rename this target to "cosmotherm". Differing from the program target
# "CosmoTherm" by capital letters alone breaks the build on macOS, where
# filenames ignore case. The file produced is still libCosmoTherm.a
#============================================================================//
add_library(cosmotherm_lib STATIC
    ${RECFASTPP_SOURCES}
    ${TOOLS_SOURCES}
    ${CSPACK_SOURCES}
    ${THERMALIZATION_SOURCES}
    ${ANISOTROPY_SOURCES}
    ${FREQUENCY_HIERARCHY_SOURCES}
    ${ATOMIC_SOURCE_SOURCES}
    ${MEASUREMENTS_SOURCES}
)

# Recheck the checkout before incremental builds, including after a manual
# revision change or removal of the external directory.
add_dependencies(cosmotherm_lib CSpack)

if(DCPACK_SOURCE)
    add_dependencies(cosmotherm_lib DCpack)
    target_sources(cosmotherm_lib PRIVATE ${DCPACK_SOURCE})
    set_property(SOURCE Thermalization_Module/define_PDE.cpp ${DCPACK_SOURCE}
                 APPEND PROPERTY INCLUDE_DIRECTORIES "${DCPACK_DIR}/Include")
    set_property(SOURCE Thermalization_Module/define_PDE.cpp
                 APPEND PROPERTY COMPILE_DEFINITIONS COSMOTHERM_HAS_DCPACK)
endif()

# Python loads this library through the _core module. Compile it so its code
# can run at any memory address, as shared modules require on platforms like Linux.
set_target_properties(cosmotherm_lib PROPERTIES
    OUTPUT_NAME CosmoTherm
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(cosmotherm_lib PUBLIC
    ${COSMOTHERM_INCLUDE_DIRS}
    ${Boost_INCLUDE_DIRS}
)

target_compile_definitions(cosmotherm_lib PUBLIC
    THERMALIZEPATH="${COSMOTHERM_PATH}"
    BREMSSTRAHLUNGPATH="${BREMSSTRAHLUNG_PATH}"
    RECFASTPPPATH="${RECFASTPP_PATH}"
)

# Same warnings and same -O2 as the old Makefile. CMake would use -O3 by
# default; keeping -O2 means results cannot shift just because we build the system differently.
target_compile_options(cosmotherm_lib PRIVATE -Wall -pedantic $<$<CONFIG:Release>:-O2>)

target_link_libraries(cosmotherm_lib PUBLIC GSL::gsl GSL::gslcblas)

target_link_libraries(cosmotherm_lib PUBLIC OpenMP::OpenMP_CXX)
target_compile_definitions(cosmotherm_lib PUBLIC OPENMP_ACTIVATED)

if(GRACE_NP_LIBRARY AND GRACE_NP_INCLUDE_DIR)
    target_link_libraries(cosmotherm_lib PUBLIC ${GRACE_NP_LIBRARY})
    target_include_directories(cosmotherm_lib PUBLIC ${GRACE_NP_INCLUDE_DIR})
    target_compile_definitions(cosmotherm_lib PUBLIC GRACE_DEFINED)
endif()

#============================================================================//
# The CosmoTherm program
#============================================================================//
add_executable(CosmoTherm CosmoTherm.cpp)
target_link_libraries(CosmoTherm PRIVATE cosmotherm_lib)
target_compile_options(CosmoTherm PRIVATE -Wall -pedantic $<$<CONFIG:Release>:-O2>)

# Put the program in the source folder, where it was before,
# rather than inside build/. 
set_target_properties(CosmoTherm PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}"
)

#============================================================================//
# Python module - deliberately not built by default
#============================================================================//
# Only built when the Python packaging tool drives the build, so a C++ user is
# never blocked by the pybind11 submodule being absent.
#============================================================================//
if(SKBUILD)
    if(NOT EXISTS "${CMAKE_SOURCE_DIR}/python/pybind11/CMakeLists.txt")
        message(FATAL_ERROR
            "pybind11 submodule not found. Run:\n"
            "  git submodule update --init --recursive")
    endif()
    set(PYBIND11_FINDPYTHON ON)
    add_subdirectory(python/pybind11)

    python_add_library(_core MODULE python/CT_python_bindings.cpp WITH_SOABI)
    target_include_directories(_core PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/python")
    target_link_libraries(_core PRIVATE pybind11::headers cosmotherm_lib)
    target_compile_definitions(_core PRIVATE VERSION_INFO=${PROJECT_VERSION})
    install(TARGETS _core DESTINATION cosmotherm)
    install(FILES python/plotting_functions.py DESTINATION cosmotherm)
endif()

#============================================================================//
# What was found - printed so problems are obvious straight away
#============================================================================//
message(STATUS "")
message(STATUS "CosmoTherm configuration")
message(STATUS "  compiler     : ${CMAKE_CXX_COMPILER}")
message(STATUS "  build type   : ${CMAKE_BUILD_TYPE}")
message(STATUS "  GSL          : ${GSL_LIBRARY}")
message(STATUS "  Boost headers: ${Boost_INCLUDE_DIRS}")
message(STATUS "  OpenMP       : yes (required, multi-core enabled)")
if(GRACE_NP_LIBRARY AND GRACE_NP_INCLUDE_DIR)
    message(STATUS "  grace        : ${GRACE_NP_LIBRARY}")
else()
    message(STATUS "  grace        : not found - live xmgrace plots disabled")
endif()
message(STATUS "  data path    : ${COSMOTHERM_PATH}")
message(STATUS "")
