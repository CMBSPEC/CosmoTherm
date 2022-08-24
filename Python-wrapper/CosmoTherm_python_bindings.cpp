//========================================================================================
// Author: Jiten Dhandha
// Last edited: August 2022
//========================================================================================

//====================================================================================================================
// INCLUDES
//====================================================================================================================

//STL
#include<iostream>
#include<vector>
#include<string>
#include<sstream>
using namespace std;

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
namespace py = pybind11;

//Custom
#include<global_variables.h>
#include<Cosmos.h>
#include<define_PDE.h>
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<CosmoTherm_python_bindings.h>

//====================================================================================================================
// MAIN BINDING MODULE
//====================================================================================================================

PYBIND11_MODULE(cosmotherm, m) {

    m.doc() = "Python wrapper written in Pybind11 for the cosmological thermalization code CosmoTherm.";

    bind_input_classes(m);

    m.def("read_parameter_file",
          &py_read_parameter_file,
          py::arg("file_name"),
          "Function to read solver, cosmology and heating parameters from a file"
        );

    m.def("solve_thermalization_problem",
          &py_solve_thermalization_problem,
          py::arg("solver_parameters"),
          py::arg("cosmology_parameters"),
          py::arg("heating_parameters"),
          py::arg("verbosity") = false,
          "Function to evaluate thermalization history"
        );

    bind_output_classes(m);
}