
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
#include<stdexcept>
using namespace std;

//Pybind11
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
namespace py = pybind11;

//Custom
#include<global_variables.h>
#include<global_functions.h>
#include<Cosmos.h>
#include<initial_setup.h>
#include<Solve_PDE.h>
#include<parser.h>

//====================================================================================================================
// MAIN SOLVING FUNCTIONS
//====================================================================================================================

void py_check_parameters(const inputs_Solve_PDE& SolverPars, 
                         const Cosmos::parameters& CosmoPars, 
                         const initial_def_PDE_vars& HeatingPars)
{
     if(HeatingPars.heating_mode<0 || HeatingPars.heating_mode>8)
        throw invalid_argument("Invalid heating mode. Must be an integer from 0 to 8.");
    
     if(! (SolverPars.solver=="PDE" || SolverPars.solver=="PDE-non-linear" ||
         SolverPars.solver=="exact" || SolverPars.solver=="exact-Msc") )
        throw invalid_argument("Invalid solver setup.");
    
    if(HeatingPars.heating_mode==3)
        if(! (HeatingPars.variable=="time" || HeatingPars.variable=="redshift") )
            throw invalid_argument("Heating mode #3: Delta variable not allowed.");
}

void py_print_parameters(const inputs_Solve_PDE& SolverPars, 
                         Cosmos::parameters& CosmoPars, 
                         const initial_def_PDE_vars& HeatingPars,
                         int verbosity) {

    Cosmos cosm;
    set_cosmology(CosmoPars, cosm, 0);

    if(verbosity>=0)
    {
        print_message(" Cosmology parameters");
        cout << " Y_p: " << CosmoPars.Yp << "\t TCMB: " << CosmoPars.T0 << endl;
        cout << " Omega_m: " << CosmoPars.Omega_m << "\t Omega_b: " << CosmoPars.Omega_b
             << "\n Omega_sL: " << CosmoPars.Omega_L << "\t Omega_k: " << CosmoPars.Omega_k
             << "\t Omega_rel: " << cosm.calc_Orel(CosmoPars.T0, CosmoPars.Nnu, CosmoPars.h100)
             << " Nnu= " << CosmoPars.Nnu << endl;
        cout << " Hubble constant in units of 100 km s-1 Mpc-1: " << CosmoPars.h100 << endl;
        cout << " Fudge factor for H recombination: " << CosmoPars.Rec.F << endl;
    }

    if(verbosity>=0)
        print_message(" Heating-mode #" + int_to_string(HeatingPars.heating_mode));

    if(verbosity>=0)
    {
        if(CosmoPars.Rec.reion_model>0)
            cout << " Adding simple reionization treatment model " << CosmoPars.Rec.reion_model << endl;
    }

    if(verbosity>=0)
    {

        if(HeatingPars.heating_mode==0)
            cout << " No external heating is included into computation." << endl;

        else if(HeatingPars.heating_mode==1)
        {
            cout << " Heating by annihilating particles."
                 << "\n Injection efficiency f_ann = " << HeatingPars.f_ann << " eV s^-1"  << endl;

            if(HeatingPars.f_ann>1.0e-23)
                cout << " WARNING: You are exceeding the Planck limit from CMB." << endl;
        }
        else if(HeatingPars.heating_mode==2)
        {
            cout << " Heating by decaying particles."
                 << "\n Effective lifetime of particle 1/Gamma_X = " << cosm.t(HeatingPars.z_X)
                 << " sec (or z_X = " << HeatingPars.z_X << ")" << endl;

            if(HeatingPars.Drho_rho==0.0)
                cout << " Assumed efficiency parameter f_X = " << HeatingPars.f_X << " eV"
                     << " or f_X/z_X= " << HeatingPars.f_X/HeatingPars.z_X << endl;
            else cout << " Will determine f_X to yield Drho/rho = " << HeatingPars.Drho_rho << endl;

            if(HeatingPars.Drho_rho==0.0 && HeatingPars.f_X/HeatingPars.z_X>160.0)
                cout << " WARNING: You are exceeding the recommended values by a lot."
                     << " No garantee for results can be given...." << endl;
        }
        else if(HeatingPars.heating_mode==3)
        {
            cout << " Quasi-instantaneous heating";

            if(HeatingPars.variable=="time") cout << " in time." << endl;
            else if(HeatingPars.variable=="redshift") cout << " in redshift." << endl;

            cout << " Injection occurs at z_h = " << HeatingPars.z_h << endl;
            cout << " Assumed efficiency parameter f_h = " << HeatingPars.f_h << endl;
        }
        else if(HeatingPars.heating_mode==4)
        {
            cout << " Damping of accousting modes with power spectrum parameters "
                 << "\n A0 = " << HeatingPars.A0 << " k0 = " << HeatingPars.k0 << endl;
            cout << " nS = " << HeatingPars.nS << " nrun = " << HeatingPars.nrun << endl;
            cout << " treatment = " << HeatingPars.treatment << endl;
        }
        else if(HeatingPars.heating_mode==5)
        {
            cout << " Loading external heating function from file = "
                 << HeatingPars.heating_file_name << endl;
        }
        else if(HeatingPars.heating_mode==6)
        {
            cout << " Initializing with constant mu."
                 << "\n Injection occurs at z_in = " << SolverPars.zs << endl;
            cout << " Assumed initial mu = " << HeatingPars.mu_in << endl;
        }
        else if(HeatingPars.heating_mode==7)
        {
            cout << " Photon injection problem with"
                 << " xinj = " << HeatingPars.xinj << endl;
            cout << " and DN/N_inj = " << HeatingPars.DN_N << endl;
        }
        else if(HeatingPars.heating_mode==8)
        {
            cout << " free-free + heating setup with"
                 << " xinj = " << HeatingPars.xinj << endl;
            cout << " Drho/rho = " << HeatingPars.Drho_rho << endl;
            cout << " Gamma_dec= "  << HeatingPars.Gamma_dec << endl;
            cout << " and eps_soft= " << HeatingPars.eps_soft << endl;
        }

    }

}

/*
Verbosity levels as follow:
 -1 : Suppresses all output
  0 : Inputs, start/finish
  1 : Inputs, global energetics, start/finish
  2 : Inputs, global energetics, each z, start/finish
  3 : Inputs, global energetics, each z, each step, start/finish
  4 : Inputs, global energetics, each z, each step, more of each step, start/finish
*/

py_Results py_solve_thermalization_problem(inputs_Solve_PDE& SolverPars, 
                                         Cosmos::parameters& CosmoPars, 
                                         const initial_def_PDE_vars& HeatingPars,
                                         int verbosity) {

    //Checking for errors here
    py_check_parameters(SolverPars, CosmoPars, HeatingPars);

    //Printing the parameters
    py_print_parameters(SolverPars, CosmoPars, HeatingPars, verbosity);

    if(verbosity>=0) print_message(" Starting thermalization computation");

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
    SolverPars.RP.Set_verbosity_PDE_Solver(verbosity-1);

    //Where the magic happens
    Results_Data results;
    Solve_Thermalization_Problem(SolverPars, cosm, results);

    if(verbosity>=0) print_message(" Thermalization computation complete");

    return results.pyRes;
    
}