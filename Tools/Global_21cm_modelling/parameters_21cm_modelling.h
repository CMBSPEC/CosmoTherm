//========================================================================================
// Author: Jiten Dhandha
// Last modification: August 2021
//========================================================================================

#ifndef PARAMETERS_21CM_MODELLING
#define PARAMETERS_21CM_MODELLING

//========================================================================================
// STRUCTURE TO STORE PARAMETERS FOR GLOBAL 21CM SIGNAL EVOLUTION
//========================================================================================
struct Pars21cm
{
    // Shared defaults match the current CosmoTherm runfiles.
    bool model_21cm = false;            //switch for 21cm signal modelling
    bool reion = false;                 //switch for reionization

    //Parameters for 21cm reionization model
    double f_star = 0.1;              //star formation efficiency
    double N_ion = 4000.0;               //fraction of ionizing photons per baryon
    double f_esc = 0.1;               //fraction of ionizing photons escaping host halo
    double f_X = 1.0;                 //scaling factor for strength of X-ray emissions
    double f_alpha = 1.0;             //scaling factor for strength of Lyman-alpha background
};

//========================================================================================
// Functions to set global variable and access it
//========================================================================================
void set_21cm_parameters(const Pars21cm &Input21cm);
const Pars21cm& get_21cm_parameters();

//========================================================================================
// Function for dFcoll/dz where Fcoll = fraction of matter collapsed in haloes
//========================================================================================
double dFcoll_dz(double z);

#endif

//========================================================================================
//========================================================================================
