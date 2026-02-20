#============================================================================//
# Author: Sara Evangelista (Feb 2026)
# Last modification: Feb 2026
# University of Manchester
# All rights reserved.
#============================================================================//

# Require CMake 3.15+ (matching scikit-build-core) Use new versions of all
# policies up to CMake 4.0
cmake_minimum_required(VERSION 3.15...4.0)

# Use same compiler as Makefile (must be before project())
set(CMAKE_CXX_COMPILER /opt/homebrew/bin/g++-15)

# Scikit-build-core sets these values for you, or you can just hard-code the
# name and version.
project(
  ${SKBUILD_PROJECT_NAME}
  VERSION ${SKBUILD_PROJECT_VERSION}
  LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)

# Find pybind11
if(NOT EXISTS "${CMAKE_SOURCE_DIR}/python/pybind11/CMakeLists.txt")
    message(FATAL_ERROR "pybind11 submodule not found! Please run: git submodule update --init --recursive")
endif()
set(PYBIND11_FINDPYTHON ON)
add_subdirectory(python/pybind11)

# Find GSL
find_package(GSL REQUIRED)

# Find OpenMP (required by libCosmoTherm.a)
find_package(OpenMP REQUIRED)

# Grace library (for xmgrace plotting support)
find_library(GRACE_NP_LIBRARY grace_np HINTS /opt/homebrew/lib /usr/local/lib)
if(NOT GRACE_NP_LIBRARY)
    message(FATAL_ERROR "grace_np library not found!")
endif()

# Use your pre-built libraries
add_library(cosmotherm_core STATIC IMPORTED)
set_target_properties(cosmotherm_core PROPERTIES
    IMPORTED_LOCATION "${CMAKE_SOURCE_DIR}/libCosmoTherm.a"
)

add_library(cspack STATIC IMPORTED)
set_target_properties(cspack PROPERTIES
    IMPORTED_LOCATION "${CMAKE_SOURCE_DIR}/Tools/CSpack/libCSpack.a"
)

# Add a library using FindPython's tooling (pybind11 also provides a helper like this)
python_add_library(_core MODULE python/CT_python_bindings.cpp WITH_SOABI)

# Include paths (matching INC_PATH in Makefile.in)
target_include_directories(_core PRIVATE
    ${CMAKE_SOURCE_DIR}/Tools/Definitions
    ${CMAKE_SOURCE_DIR}/Tools/Integration
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology/Recfast++/include
    ${CMAKE_SOURCE_DIR}/Tools/Cosmology/Recfast++
    ${CMAKE_SOURCE_DIR}/Tools/Hydrogenic
    ${CMAKE_SOURCE_DIR}/Tools/Line_profiles
    ${CMAKE_SOURCE_DIR}/Tools/Simple_routines
    ${CMAKE_SOURCE_DIR}/Tools/ODE_PDE_Solver
    ${CMAKE_SOURCE_DIR}/Tools/Compton_Kernel
    ${CMAKE_SOURCE_DIR}/Tools/Bremsstrahlung
    ${CMAKE_SOURCE_DIR}/Tools/Global_21cm_modelling
    ${CMAKE_SOURCE_DIR}/Tools/Xe_PCA
    ${CMAKE_SOURCE_DIR}/Tools/CSpack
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
    ${CMAKE_SOURCE_DIR}/python
    ${CMAKE_SOURCE_DIR}
)

target_link_libraries(_core PRIVATE pybind11::headers cosmotherm_core cspack GSL::gsl GSL::gslcblas OpenMP::OpenMP_CXX ${GRACE_NP_LIBRARY})

target_compile_definitions(_core PRIVATE VERSION_INFO=${PROJECT_VERSION})

# The install directory is the output directory
install(TARGETS _core DESTINATION cosmotherm)