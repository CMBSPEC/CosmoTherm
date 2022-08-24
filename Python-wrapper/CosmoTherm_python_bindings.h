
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
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<parser.h>

//====================================================================================================================
// INPUT RELATED FUNCTIONS
//====================================================================================================================

void bind_input_classes(py::module_ &m)
{
    //###############################################################
    // Solver parameters
    //###############################################################

    py::class_<inputs_Solve_PDE>(m, "SolverParameters", "Class to store solver parameters")
        .def_readwrite("solver", &inputs_Solve_PDE::solver, "Solver type: 'exact', 'exact-Msc', 'PDE', 'PDE-non-linear'")
        .def_readwrite("xmin", &inputs_Solve_PDE::xmin, "Lower frequency limit")    
        .def_readwrite("xmax", &inputs_Solve_PDE::xmax, "Upper frequency limit")
        .def_readwrite("npts", &inputs_Solve_PDE::npts, "Number of frequency points (recommended >2000)")
        .def_readwrite("zs", &inputs_Solve_PDE::zs, "Upper redshift limit") 
        .def_readwrite("ze", &inputs_Solve_PDE::ze, "Lower redshift limit") 
        .def_readwrite("zlate", &inputs_Solve_PDE::zlate, "Redshift below which only sources are integrated")
        .def_property("do_temperature_shift",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.do_temperature_shift;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.do_temperature_shift = value;
            },
             "Switch to turn on temperature shifting (improves precision of the distortion solution)")
        .def_property("eps_thresh",
            [](inputs_Solve_PDE& self) -> const double& 
            {
                return self.RP.eps_thresh;
            },
            [](inputs_Solve_PDE& self, const double& value)
            {
                self.RP.eps_thresh = value;
            },
             "Threshold for shifting (if activated; usually eps=0.2-0.75 is good)")
        .def_property("do_fine_start",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.do_fine_start;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.do_fine_start = value;
            },
             "Switch to start solver slowly to resolve initial evolution")
        .def_property("overshoot",
            [](inputs_Solve_PDE& self) -> const bool& 
            {
                return self.RP.overshoot;
            },
            [](inputs_Solve_PDE& self, const bool& value)
            {
                self.RP.overshoot = value;
            },
             "Switch to allow overshooting at each time-step (solves faster but can become less accurate)")
        .def(py::init())
        .def("__repr__",
            [](const inputs_Solve_PDE &t) {
                ostringstream str;
                str << "<cosmotherm.SolverParameters object at " << &t << ">";
                return str.str();
            })
        .def("__str__",
            [](const inputs_Solve_PDE &t) {
                ostringstream str;
                str << "<cosmotherm.SolverParameters object at " << &t << ">: ";
                str << "{'solver' = '" << t.solver << "', ";
                str << "'xmin' = " << t.xmin << ", ";
                str << "'xmax' = " << t.xmax << ", ";
                str << "'npts' = " << t.npts << ", ";
                str << "'zs' = " << t.zs << ", ";
                str << "'ze' = " << t.ze << ", ";
                str << "'zlate' = " << t.zlate << ", ";
                str << "'do_temperature_shift' = " << t.RP.do_temperature_shift << ", ";
                str << "'eps_thresh' = " << t.RP.eps_thresh << ", ";
                str << "'do_fine_start' = " << t.RP.do_fine_start << ", ";
                str << "'overshoot' = " << t.RP.overshoot << "}";
                return str.str();
            });

    //###############################################################
    // Cosmology parameters
    //###############################################################

    py::class_<Cosmos::parameters>(m, "CosmologyParameters", "Class to store cosmology parameters")
        .def_readwrite("T0", &Cosmos::parameters::T0, "Present day CMB temperature in K")
        .def_readwrite("Omega_m", &Cosmos::parameters::Omega_m, "Total matter density")
        .def_readwrite("Omega_b", &Cosmos::parameters::Omega_b, "Baryon density")
        .def_readwrite("Omega_k", &Cosmos::parameters::Omega_k, "Curvature density")
        .def_readwrite("Omega_L", &Cosmos::parameters::Omega_L, "Dark energy density")
        .def_readwrite("h100", &Cosmos::parameters::h100, "Hubble constant in units of 100 km/s/Mpc")
        .def_readwrite("Yp", &Cosmos::parameters::Yp, "Primordial helium mass fraction")
        .def_readwrite("Nnu", &Cosmos::parameters::Nnu, "Effective number of relativistic species ")
        .def_property("reion_model",
            [](Cosmos::parameters& self) -> const int& 
            {
                return self.Rec.reion_model;
            },
            [](Cosmos::parameters& self, const int& value)
            {
                self.Rec.reion_model = value;
            },
             "Reionization model (0 to 4)")
        .def(py::init())
        .def("__repr__",
            [](const Cosmos::parameters &t) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &t << ">";
                return str.str();
            })
        .def("__str__",
            [](const Cosmos::parameters &t) {
                ostringstream str;
                str << "<cosmotherm.CosmologyParameters object at " << &t << ">: ";
                str << "{'T0' = " << t.T0 << ", ";
                str << "'Omega_m' = " << t.Omega_m << ", ";
                str << "'Omega_b' = " << t.Omega_b << ", ";
                str << "'Omega_L' = " << t.Omega_L << ", ";
                str << "'Omega_k' = " << t.Omega_k << ", ";
                str << "'h100' = " << t.h100 << ", ";
                str << "'Yp' = " << t.Yp << ", ";
                str << "'Nnu' = " << t.Nnu << ", ";
                str << "'reion_model' = " << t.Rec.reion_model << "}";
                return str.str();
            });

    //###############################################################
    // Heating parameters
    //###############################################################

    py::class_<initial_def_PDE_vars>(m, "HeatingParameters", "Class to store heating parameters")
        //HEATING MODE
        .def_readwrite("heating_mode", &initial_def_PDE_vars::heating_mode, "Heating modes or mechanisms (0 to 8)")

        //COMMON PARAMETERS
        .def_readwrite("include_Hubble", &initial_def_PDE_vars::include_Hubble, "Switch to turn Hubble cooling term on / off")
        .def_readwrite("emission_mode", &initial_def_PDE_vars::emission_mode, "Emission/absorption mode (<0 to 4)")
        .def_readwrite("exclude_CMB", &initial_def_PDE_vars::exclude_CMB, "Switch to include CMB blackbody for evolution")
        .def_readwrite("include_Lyc_absorption", &initial_def_PDE_vars::include_Lyc_absorption, "Switch to include HI, HeI and HeII Lyc absorption")
        .def_readwrite("evolve_Xe", &initial_def_PDE_vars::evolve_Xe, "0: no; 1: evolve XHI; 2: evolve XHI & XHeII")
        .def_readwrite("include_collisions", &initial_def_PDE_vars::include_collisions, "Switch to include collisional processes from ground-state")
        .def_readwrite("solve_Idc_integral", &initial_def_PDE_vars::solve_Idc_integral, "Switch to explicitly solve int x^4 n(1+n) dx for DC")

        //ATOMIC SOURCES PARAMETERS
        .def_readwrite("include_Atomic_Source_term", &initial_def_PDE_vars::include_Atomic_Source_term, "Switch to include atomic emission terms")
        .def_readwrite("nptsx", &initial_def_PDE_vars::nptsx, "Atomic frequency points")
        .def_readwrite("nShells", &initial_def_PDE_vars::nShells, "Number of shells")
        .def_readwrite("bb_trans", &initial_def_PDE_vars::bb_trans, "Switch to include bound-bound transitions")
        .def_readwrite("fb_trans", &initial_def_PDE_vars::fb_trans, "Switch to include free-bound transitions")
        .def_readwrite("include_HeII", &initial_def_PDE_vars::include_HeII, "Switch to include helium II")

        //Heating mode 1
        .def_readwrite("f_ann", &initial_def_PDE_vars::f_ann, "Annihilation efficiency as in CS2012")

        //Heating mode 2
        .def_readwrite("f_X", &initial_def_PDE_vars::f_X, "Decay efficiency as in CS2012")
        .def_readwrite("z_X", &initial_def_PDE_vars::z_X, "Lifetime of particle by Gamma_X=1/t(z_X)")
        .def_readwrite("include_hubble_change", &initial_def_PDE_vars::include_hubble_change, "Switch to include effect on Hubble")
        .def_readwrite("Drho_rho", &initial_def_PDE_vars::Drho_rho, "Set f_X to match this Drho/rho [f_X ignored] OR free-free total Drho_rho")

        //Heating mode 3
        .def_readwrite("f_h", &initial_def_PDE_vars::f_h, "Total energy release efficiency")
        .def_readwrite("z_h", &initial_def_PDE_vars::z_h, "Heating redshift")     
        .def_readwrite("variable", &initial_def_PDE_vars::variable, "'time': delta in t; 'redshift': delta in z")

        //Heating mode 4
        .def_readwrite("A0", &initial_def_PDE_vars::A0, "Amplitude of scalar perturbation")
        .def_readwrite("k0", &initial_def_PDE_vars::k0, "Pivot scale")     
        .def_readwrite("nS", &initial_def_PDE_vars::nS, "Spectral index ")
        .def_readwrite("nrun", &initial_def_PDE_vars::nrun, "Running of spectral index")
        .def_readwrite("treatment", &initial_def_PDE_vars::treatment, "'CKS': CKS2012 approximation; 'Hu' : Hu et al. 1996")

        //Heating mode 5
        .def_readwrite("heating_file_name", &initial_def_PDE_vars::heating_file_name, "File for external heating rate")

        //Heating mode 6        
        .def_readwrite("mu_in", &initial_def_PDE_vars::mu_in, "Mu-parameter for constant initialization with mu")

        //Heating mode 7
        .def_readwrite("xinj", &initial_def_PDE_vars::xinj, "Injection frequency x = h nu_inj/k Tz OR free-free cutoff frequency at z=0")
        .def_readwrite("DN_N", &initial_def_PDE_vars::DN_N, "Total DN/N")

        //Heating mode 8
        //xinj already defined
        //Drho_rho already defined
        .def_readwrite("Gamma_dec", &initial_def_PDE_vars::Gamma_dec, "???")
        .def_readwrite("eps_soft", &initial_def_PDE_vars::eps_soft, "???")

        .def(py::init())

        .def("__repr__",
            [](const initial_def_PDE_vars &t) {
                ostringstream str;
                str << "<cosmotherm.HeatingParameters object at " << &t << ">";
                return str.str();
            })
        
        .def("__str__",
            [](const initial_def_PDE_vars &t) {
                ostringstream str;
                str << "<cosmotherm.HeatingParameters object at " << &t << ">: ";
                str << "{'heating_mode' = " << t.heating_mode << "; ";
                str << "Common parameters: ";
                str << "'include_Hubble' = " << t.include_Hubble << ", ";
                str << "'emission_mode' = " << t.emission_mode << ", ";
                str << "'exclude_CMB' = " << t.exclude_CMB << ", ";
                str << "'include_Lyc_absorption' = " << t.include_Lyc_absorption << ", ";
                str << "'evolve_Xe' = " << t.evolve_Xe << ", ";
                str << "'include_collisions' = " << t.include_collisions << ", ";
                str << "'solve_Idc_integral' = " << t.solve_Idc_integral << "; ";
                str << "Atomic source parameters: ";
                str << "'include_Atomic_Source_term' = " << t.include_Atomic_Source_term << ", ";
                str << "'nptsx' = " << t.nptsx << ", ";
                str << "'nShells' = " << t.nShells << ", ";
                str << "'bb_trans' = " << t.bb_trans << ", ";
                str << "'fb_trans' = " << t.fb_trans << ", ";
                str << "'include_HeII' = " << t.include_HeII << "; ";
                str << "Mode 1 parameters: ";
                str << "'f_ann' = " << t.f_ann << "; ";
                str << "Mode 2 parameters: ";
                str << "'f_X' = " << t.f_X << ", ";
                str << "'z_X' = " << t.z_X << ", ";
                str << "'include_hubble_change' = " << t.include_hubble_change << ", ";
                str << "'Drho_rho' = " << t.Drho_rho << "; ";
                str << "Mode 3 parameters: ";
                str << "'f_h' = " << t.f_h << ", ";
                str << "'z_h' = " << t.z_h << ", ";
                str << "'variable' = '" << t.variable << "'; ";
                str << "Mode 4 parameters: ";
                str << "'A0' = " << t.A0 << ", ";
                str << "'k0' = " << t.k0 << ", ";
                str << "'nS' = " << t.nS << ", ";
                str << "'nrun' = " << t.nrun << ", ";
                str << "'treatment' = '" << t.treatment << "'; ";
                str << "Mode 5 parameters: ";
                str << "'heating_file_name' = '" << t.heating_file_name << "'; ";
                str << "Mode 6 parameters: ";
                str << "'mu_in' = " << t.mu_in << "; ";
                str << "Mode 7 parameters: ";
                str << "'xinj' = " << t.xinj << ", ";
                str << "'DN_N' = " << t.DN_N << "; ";
                str << "Mode 8 parameters: ";
                str << "'xinj' = " << "(defined previously)" << ", ";
                str << "'Drho_rho' = " << "(defined previously)" << ", ";
                str << "'Gamma_dec' = " << t.Gamma_dec << ", ";
                str << "'eps_soft' = " << t.eps_soft << "}";
                return str.str();
            });

}

void py_throw_error(string funcname, string message, int k)
{
    cerr << " " << funcname << " : " << message << endl;
    exit(k);
}

py::dict py_read_parameter_file(string filename)
{

    //###############################################################
    // Main parameter classes
    //###############################################################

    initial_def_PDE_vars HeatingPars;
    inputs_Solve_PDE SolverPars;
    Cosmos::parameters CosmoPars;

    //###############################################################
    // Local variables
    //###############################################################

    bool found;
    int ival;
    double dval;
    string sval;

    // Read file
    file_content pfc;
    parser_read_file(filename, pfc, 0);

    //###############################################################
    // Run mode check!!
    //###############################################################

    parser_read(pfc, "runmode", sval, found, 0);
    if(found)
    {
        /*
        if(inp.runmode!="default")
            //put all of this in a function of its own.
            py_throw_error("read_parameter_file","Currently only supports \"default\" runmode. Please make sure this is entered correctly!");
        */
    }

    //###############################################################
    // COSMOLOGY PARAMETERS
    //###############################################################

    parser_read(pfc, "T0", dval, found, 0);
    if(found) CosmoPars.T0=dval;

    parser_read(pfc, "Omega_m", dval, found, 0);
    if(found) CosmoPars.Omega_m=dval;

    parser_read(pfc, "Omega_b", dval, found, 0);
    if(found) CosmoPars.Omega_b=dval;

    parser_read(pfc, "Omega_L", dval, found, 0);
    if(found) CosmoPars.Omega_L=dval;

    parser_read(pfc, "Omega_k", dval, found, 0);
    if(found) CosmoPars.Omega_k=dval;

    parser_read(pfc, "h100", dval, found, 0);
    if(found) CosmoPars.h100=dval;

    parser_read(pfc, "Yp", dval, found, 0);
    if(found) CosmoPars.Yp=dval;

    parser_read(pfc, "N_eff", dval, found, 0);
    if(found) CosmoPars.Nnu=dval;

    parser_read(pfc, "Reionization model", ival, found, 0);
    if(found) CosmoPars.Rec.reion_model=ival;

    //###############################################################
    // SOLVER PARAMETERS
    //###############################################################

    parser_read(pfc, "solver selection", sval, found, 0);
    if(found) SolverPars.solver=sval;

    parser_read(pfc, "xmin", dval, found, 0);
    if(found) SolverPars.xmin=dval;

    parser_read(pfc, "xmax", dval, found, 0);
    if(found) SolverPars.xmax=dval;

    parser_read(pfc, "npts", ival, found, 0);
    if(found) SolverPars.npts=ival;

    parser_read(pfc, "zstart", dval, found, 0);
    if(found) SolverPars.zs=dval;

    parser_read(pfc, "zend", dval, found, 0);
    if(found) SolverPars.ze=dval;

    parser_read(pfc, "zlate", dval, found, 0);
    if(found) SolverPars.zlate=dval;

    parser_read(pfc, "solver do T shift", ival, found, 0);
    if(found) SolverPars.RP.do_temperature_shift=ival;

    parser_read(pfc, "solver T shift eps", dval, found, 0);
    if(found) SolverPars.RP.eps_thresh=dval;

    parser_read(pfc, "solver careful initial part", ival, found, 0);
    if(found) SolverPars.RP.do_fine_start=ival;

    parser_read(pfc, "solver overshooting", ival, found, 0);
    if(found) SolverPars.RP.overshoot=ival;

    //###############################################################
    // HEATING PARAMETERS
    //###############################################################

    parser_read(pfc, "Heating mode", ival, found, 0);
    if(found) HeatingPars.heating_mode=ival;

    // COMMON PARAMETERS ############################################

    parser_read(pfc, "include Hubble cooling", ival, found, 0);
    if(found) HeatingPars.include_Hubble=ival;

    parser_read(pfc, "emission/absorption mode", ival, found, 0);
    if(found) HeatingPars.emission_mode=ival;

    parser_read(pfc, "switch off CMB background", ival, found, 0);
    if(found) HeatingPars.exclude_CMB=ival;

    parser_read(pfc, "include Lyc absorption", ival, found, 0);
    if(found) HeatingPars.include_Lyc_absorption=ival;

    parser_read(pfc, "evolve Xe", ival, found, 0);
    if(found) HeatingPars.evolve_Xe=ival;

    parser_read(pfc, "include collisions", ival, found, 0);
    if(found) HeatingPars.include_collisions=ival;

    parser_read(pfc, "solve DC emission integral", ival, found, 0);
    if(found) HeatingPars.solve_Idc_integral=ival;

    // ATOMIC TRANSITION PARAMETERS #################################

    parser_read(pfc, "include Atomic emission terms", ival, found, 0);
    if(found) HeatingPars.include_Atomic_Source_term=ival;

    if(HeatingPars.include_Atomic_Source_term)
    {
        parser_read(pfc, "Atomic frequency points", ival, found, 0);
        if(found) HeatingPars.nptsx=ival;

        parser_read(pfc, "number of Shells", ival, found, 0);
        if(found) HeatingPars.nShells=ival;

        parser_read(pfc, "include bound-bound transitions", ival, found, 0);
        if(found) HeatingPars.bb_trans=ival;

        parser_read(pfc, "include free-bound transitions", ival, found, 0);
        if(found) HeatingPars.fb_trans=ival;

        parser_read(pfc, "include helium II", ival, found, 0);
        if(found) HeatingPars.include_HeII=ival;
    }

    // HEATING MODE 1 PARAMETERS ####################################
    // annihilating particle cases

    if(HeatingPars.heating_mode==1)
    {
        parser_read(pfc, "f_ann", dval, found, 0);
        if(found) HeatingPars.f_ann=dval;
    }

    // HEATING MODE 2 PARAMETERS ####################################
    // decaying particle cases

    if(HeatingPars.heating_mode==2)
    {
        parser_read(pfc, "f_X", dval, found, 0);
        if(found) HeatingPars.f_X=dval;

        parser_read(pfc, "z_X", dval, found, 0);
        if(found) HeatingPars.z_X=dval;

        parser_read(pfc, "decay: include Hubble change", ival, found, 0);
        if(found) HeatingPars.include_hubble_change=ival;

        parser_read(pfc, "decay: Drho/rho_CMB", dval, found, 0);
        if(found)
        {
            HeatingPars.f_X=HeatingPars.z_X;
            HeatingPars.Drho_rho=dval;
        }
        else
        {
            parser_read(pfc, "decay: Drho/rho_initial", dval, found, 0);
            if(found)
            {
                HeatingPars.f_X=HeatingPars.z_X;
                HeatingPars.Drho_rho=dval/(1.0+dval);
            }
        }
    }

    // HEATING MODE 3 PARAMETERS ####################################
    // delta-function energy release around heating redshift z_h (in time)

    if(HeatingPars.heating_mode==3)
    {
        parser_read(pfc, "f_h", dval, found, 0);
        if(found) HeatingPars.f_h=dval;

        parser_read(pfc, "z_h", dval, found, 0);
        if(found) HeatingPars.z_h=dval;

        parser_read(pfc, "delta: variable", sval, found, 0);
        if(found) HeatingPars.variable=sval;
    }

    // HEATING MODE 4 PARAMETERS ####################################
    // acoustic heating cases using approximations

    if(HeatingPars.heating_mode==4)
    {
        parser_read(pfc, "amplitude of scalar perturbation A0", dval, found, 0);
        if(found) HeatingPars.A0=dval;

        parser_read(pfc, "pivot scale k0", dval, found, 0);
        if(found) HeatingPars.k0=dval;

        parser_read(pfc, "spectral index nS", dval, found, 0);
        if(found) HeatingPars.nS=dval;

        parser_read(pfc, "running of spectral index nrun", dval, found, 0);
        if(found) HeatingPars.nrun=dval;

        parser_read(pfc, "treatment", sval, found, 0);
        if(found) HeatingPars.treatment=sval;
    }

    // HEATING MODE 5 PARAMETERS ####################################
    // file for external heating rate

    if(HeatingPars.heating_mode==5)
    {
        parser_read(pfc, "file with heating rate", sval, found, 0);
        if(found) HeatingPars.heating_file_name=sval;
    }

    // HEATING MODE 6 PARAMETERS ####################################
    // constant initialization for mu

    if(HeatingPars.heating_mode==6)
    {
        parser_read(pfc, "initial mu-parameter", dval, found, 0);
        if(found) HeatingPars.mu_in=dval;
    }

    // HEATING MODE 7 PARAMETERS ####################################
    // photon injection problems

    if(HeatingPars.heating_mode==7)
    {
        parser_read(pfc, "injection frequency xinj", dval, found, 0);
        if(found) HeatingPars.xinj=dval;

        parser_read(pfc, "fractional DN/N around xinj", dval, found, 0);
        if(found) HeatingPars.DN_N=dval;
    }

    // HEATING MODE 8 PARAMETERS ####################################
    // free-free+heat problem setup

    if(HeatingPars.heating_mode==8)
    {
        parser_read(pfc, "free-free: cutoff frequency xinj0", dval, found, 0);
        if(found) HeatingPars.xinj=dval;

        parser_read(pfc, "free-free: Drho_rho", dval, found, 0);
        if(found) HeatingPars.Drho_rho=dval;
        
        parser_read(pfc, "free-free: Gamma_dec", dval, found, 0);
        if(found) HeatingPars.Gamma_dec=dval;

        parser_read(pfc, "free-free: eps_soft", dval, found, 0);
        if(found) HeatingPars.eps_soft=dval;
        
    }

    //###############################################################
    // Cleanup
    //###############################################################
    parser_free(pfc);

    //###############################################################
    // Returning read parameters
    //###############################################################
    py::dict dict;
    dict["solver_parameters"] = SolverPars;
    dict["cosmology_parameters"] = CosmoPars;
    dict["heating_parameters"] = HeatingPars;

    return dict;
}

//====================================================================================================================
// MAIN SOLVING FUNCTIONS
//====================================================================================================================

py_Results py_solve_thermalization_problem(inputs_Solve_PDE& SolverPars, 
                                         Cosmos::parameters& CosmoPars, 
                                         const initial_def_PDE_vars& HeatingPars,
                                         bool verbosity) {

    //TODO: Checking for errors

    //Setting some Cosmology stuff
    CosmoPars.Rec.include_CF=1;
    CosmoPars.Rec.f_ann=HeatingPars.f_ann;
    CosmoPars.Rec.eval_ion_Tr=1;
    if(CosmoPars.Rec.reion_model>0)
    {
        CosmoPars.Rec.eval_ion_Tr=1;
        //vars_C.Rec.do_separate_H_He=1;
        CosmoPars.Rec.collisions=2;
    }
    Cosmos cosm;
    set_cosmology(CosmoPars, cosm, 0);

    //More setup
    SolverPars.def_PDE_vars = HeatingPars;
    SolverPars.write_outputs = -1; //Suppress all file creation!

    //Where the magic happens
    Results_Data results;
    Solve_Thermalization_Problem(SolverPars, cosm, results);

    return results.pyRes;
}

//====================================================================================================================
// OUTPUT RELATED FUNCTIONS
//====================================================================================================================

//py_Results class holds all the results and has been defined in Solve_PDE.h

void bind_output_classes(py::module_ &m)
{
    py::class_<py_Results>(m, "Results", "Class to store all results")

        .def_readwrite("z", &py_Results::z, "Redshift grid")
        .def_readwrite("x", &py_Results::x, "Frequency grid")
        .def_readwrite("Dnx", &py_Results::Dnx, "Spectral distortion as function of frequency x and redshift z")

        .def_readwrite("Tz", &py_Results::Tz, "Blackbody T0*(1+z)")
        .def_readwrite("Tg", &py_Results::Tg, "Reference blackbody Tref0 * (1+z)")
        .def_readwrite("Te", &py_Results::Te, "Electron temperature")
        .def_readwrite("Drho", &py_Results::Drho, "Te/Tg - 1")

        .def_readwrite("Xe", &py_Results::Xe, "Total electron fractions (Ne/NH)")
        .def_readwrite("XHI", &py_Results::XHI, "Neutral hydrogen fractions (NHI/NH)")
        .def_readwrite("XHII", &py_Results::XHII, "Ionized hydrogen fractions (NHII/NH)")
        .def_readwrite("XHeI", &py_Results::XHeI, "Neutral helium fractions (NHeI/NH)")
        .def_readwrite("XHeII", &py_Results::XHeII, "Singly ionized helium fractions (NHeII/NH)")
        .def_readwrite("XHeIII", &py_Results::XHeIII, "Doubly ionized helium fraction (NHeIII/NH)")

        .def(py::init())

        .def("__repr__",
            [](const py_Results &t) {
                ostringstream str;
                str << "<cosmotherm.Results object at " << &t << ">";
                return str.str();
            })
        
        .def("__str__",
            [](const py_Results &t) {
                ostringstream str;
                str << "<cosmotherm.Results object at " << &t << ">";
                return str.str();
            });
}