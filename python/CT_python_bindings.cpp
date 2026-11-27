//========================================================================================
// Author: Jiten Dhandha, original pyhton interface
// Last edited: August 2022
//========================================================================================
// 2026: Sara Evangelista, further development and extensions
//====================================================================================================================
// INCLUDES
//====================================================================================================================

//STL
#include<iostream>
#include<vector>
#include<string>
#include<sstream>
using namespace std;

//====================================================================================================================
// Global variables normally defined in CosmoTherm.cpp (main program)
// These must be defined here since libCosmoTherm.a expects them but doesn't provide them
//====================================================================================================================
#include<physical_consts.h>
double const_HI_A2s_1s  = const_HI_A2s_1s_0;
double const_sigT       = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

//====================================================================================================================
// Plugin files (included directly like in CosmoTherm.cpp)
//====================================================================================================================
#include <global_variables.h>
#include "global_variables.cpp"
#include "global_functions.cpp"
#include "initial_setup.cpp"

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/iostream.h>
namespace py = pybind11;

//Custom
#include<CosmoTherm.h>
#include<Cosmos.h>
#include<define_PDE.h>
#include<Solve_PDE.h>
#include<CT_python_bindings_input.h>
#include<CT_python_bindings_eval.h>
#include<CT_python_bindings_output.h>
#include<CT_python_bindings_fh.h>

//====================================================================================================================
// MAIN BINDING MODULE
//====================================================================================================================

PYBIND11_MODULE(_core, m) {
  
    m.doc() = "Python wrapper written in Pybind11 for the cosmological thermalization code CosmoTherm.";

    bind_input_classes(m);
    // Classes must be registered before functions that return them, otherwise
    // help() shows the C++ type name (py_Solution) instead of CTSolution.
    bind_output_classes(m);
    bind_fh(m);
    py_add_copy_and_pickle<inputs_Solve_PDE>(m, "SolverParameters");
    py_add_copy_and_pickle<py_CosmologyParameters>(m, "CosmologyParameters");
    py_add_copy_and_pickle<initial_def_PDE_vars>(m, "HeatingParameters");
    py_add_copy_and_pickle<py_FHParameters>(m, "FHParameters");

    m.def("read_parameter_file",[](string filename) {
          py::scoped_ostream_redirect stream(cout,py::module_::import("sys").attr("stdout"));
          if(!py_does_file_exist(filename)) throw runtime_error("No such file or directory: "+filename);
          file_content file;
          parser_read_file(filename, file, 0);
          string mode="default";
          bool found;
          parser_read(file, "runmode", mode, found, 0);
          // Pass the same contents by reference; their strings are freed on return.
          if(mode=="Freq_hierarchy_sing" || mode=="Freq_hierarchy_power_spectrum") return py_read_fh_parameter_file(file);
          if(mode!="default")
          {
              string message="read_parameter_file supports runmode default, Freq_hierarchy_sing and "
                             "Freq_hierarchy_power_spectrum; this file has runmode "+mode+".";
              // A -batch runmode repeats one run over a list of values of one parameter.
              if(mode.size()>6 && mode.compare(mode.size()-6, 6, "-batch")==0)
                  message+=" A -batch run scans one parameter: set runmode = "+mode.substr(0, mode.size()-6)
                           +" in a copy of the file, read that, and loop over the values in Python.";
              throw invalid_argument(message);
          }
          return py_read_parameter_file(file);
          },
          py::arg("filename"),
          R"doc(
Read a runfile into Python parameter objects.

Parameters
----------
filename : str
    Path to an .ini file, relative to the current working directory or absolute.

Returns
-------
dict
    For ``runmode = default`` (also used when omitted), keys are
    ``solver_parameters``, ``cosmology_parameters`` and ``heating_parameters``.
    For ``Freq_hierarchy_sing`` or ``Freq_hierarchy_power_spectrum``, keys are
    ``fh_parameters`` and ``cosmology_parameters``. Pass this dictionary to the
    corresponding solver using ``**parameters``.

Notes
-----
Batch modes are not accepted. Read a file configured for one supported run and
loop over the parameter values in Python. Reading does not run a calculation.
)doc"
        );

    m.def("solve_thermalization_problem",[](inputs_Solve_PDE& SolverPars, 
                                         py_CosmologyParameters& CosmoPars,
                                         const initial_def_PDE_vars& HeatingPars,
                                         int verbosity,
                                         const py::object& save_to,
                                         const py::object& spectra,
                                         bool overwrite) {
          auto results=py::module_::import("cosmotherm.results");
          // Check the save settings first, so a long run is not lost to a bad file name.
          auto saved_spectra=results.attr("_check_save_request")(save_to, spectra, overwrite);
          py_Solution solution;
          {
              py::scoped_ostream_redirect stream(cout,py::module_::import("sys").attr("stdout"));
              solution=py_solve_thermalization_problem(SolverPars, CosmoPars, HeatingPars, verbosity);
          }
          // Save a copy, so the function can still return a CTSolution (shown in help()).
          if(!save_to.is_none()) results.attr("_save_after_solve")(py::cast(solution), save_to, saved_spectra);
          return solution;
          },
          py::arg("solver_parameters"),
          py::arg("cosmology_parameters"),
          py::arg("heating_parameters"),
          py::arg("verbosity") = 0,
          py::arg("save_to") = py::none(),
          py::arg("spectra") = "all",
          py::arg("overwrite") = false,
          R"doc(
Solve a thermalization problem and return a CTSolution.

Parameters
----------
solver_parameters : SolverParameters
    Numerical settings and C++ output-file controls.
cosmology_parameters : CosmologyParameters
    Cosmology and recombination settings.
heating_parameters : HeatingParameters
    Heating and photon-source settings.
verbosity : int, optional
    C++ progress-output level.
save_to : str or pathlib.Path, optional
    Save an NPZ archive when the run finishes. The parent folder must exist.
spectra : str or array-like, optional
    Spectra to save: ``"all"``, ``"final"``, or the stored steps nearest the
    supplied redshifts. Defaults to ``"all"``; other selections require
    ``save_to``. Histories are saved in full. See ``save_results``.
overwrite : bool, optional
    Allow replacing an existing archive. Defaults to False.
    True requires ``save_to``. The destination is checked before solving.

Returns
-------
CTSolution
    Histories, spectra, distortion energy and the settings used by the solver.
    The returned result is unaffected by the archive's spectrum selection.

Notes
-----
``solver_parameters.write_outputs`` controls C++ files independently of the
Python result: negative disables main output, 0 writes the parameter report,
1 saves initial/final spectra, and higher levels add histories.
)doc"
        );

    // Register the named functions defined in CT_python_bindings_output.h.
    // m.def supplies their Python names; it does not define their C++ bodies.
    // Leading '_' marks internal helpers by convention (not access control).
    // results.py calls them; users call save_results/load_results from __init__.py.
    m.def("_result_arrays", &py_result_arrays);
    m.def("_restore_result", &py_restore_result);
    // A string attribute for archive metadata, not a callable function.
    m.attr("_native_version") = CosmoThermVersion;

    // save_solution (plain text export from the original interface) is switched off:
    // the C++ output files (write_outputs, read with read_run) and NPZ archives
    // (save_results/load_results) cover what it did. Its code, py_save_solution in
    // CT_python_bindings_output.h, is kept. To switch it back on, uncomment these
    // lines and add save_solution to the imports and __all__ in cosmotherm/__init__.py.
    //
    // m.def("save_solution",
    //       &py_save_solution,
    //       py::arg("thermalization_solution"),
    //       py::arg("filename"),
    //       py::arg("ids") = -1,
    //       "Export a text table (8 significant digits). ids=-1 saves the final step; pass all indices to save every stored step. No matching CTSolution loader is provided."
    //     );

}
