//==================================================================================================
//
// simple setup routines for thermalization code.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: June 2011
//
//==================================================================================================

#ifndef INITIAL_SETUP_H
#define INITIAL_SETUP_H

#include<Cosmos.h>
#include<global_variables.h>

//==================================================================================================
// setup cosmology object according to 'cosm_pars'
//==================================================================================================
void set_cosmology(const Cosmos_parameters &cosm_pars, Cosmos &cosmos, int mess=0);

//==============================================================================================
// reset some of the variables that depend on cosmology object
//==============================================================================================
void update_settings(Parameters_from_initfile &inp, Cosmos &cosm);

//==============================================================================================
// display information about settings
//==============================================================================================
void show_settings(const Parameters_from_initfile &inp,
                   const initial_def_PDE_vars &dPDE,
                   const Cosmos_parameters &vars_C,
                   Cosmos &cosm);

//==================================================================================================
// main startup for any run. Here cosmology object is set and all the PDE parameters are converted.
//==================================================================================================
void set_startup_data(Parameters_from_initfile &inp, Cosmos &cos, int wait=0);

// here the cosmology object is not reset
void reset_startup_data(Parameters_from_initfile &inp, Cosmos &cosm, int wait=0);

//==================================================================================================
// read information from parameter file
//==================================================================================================
void read_startup_data_parser(string filename, Parameters_from_initfile &inp);

#endif // INITIAL_SETUP_H

//==================================================================================================
//==================================================================================================
