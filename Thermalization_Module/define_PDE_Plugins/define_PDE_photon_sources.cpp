//==================================================================================================
//
// general interface to treat photon source terms
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: March 2023
//
//==================================================================================================

//==================================================================================================
//
// cosmic string injection
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_cosmic_strings.cpp"

//==================================================================================================
//
// add photon injection functionality for decaying particles (depends on lifetime and abundance)
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_photon_injection_decay.cpp"

//==================================================================================================
// photon source term for dn/dz setup
//==================================================================================================
void add_photon_sources(double z, const vars_PDE_def &V, vector<double> &Dsrc)
{
    const initial_def_PDE_vars &iV=V.inputs.initial;

    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<V.nx; k++) Dsrc[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // add soft photons from decay
    //----------------------------------------------------------------------------------------------
    if(iV.heating_mode==8) add_soft_photon_emission_decay(z, V, Dsrc);

    //----------------------------------------------------------------------------------------------
    // Activate cosmic string soft photon module
    //----------------------------------------------------------------------------------------------
    else if(iV.heating_mode==9) add_photon_injection_cosmic_string(z, V, Dsrc);

    //----------------------------------------------------------------------------------------------
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //----------------------------------------------------------------------------------------------
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, V, Dsrc);

    return;
}

//==================================================================================================
// source of matter heating from photon source. This is the partial heating that is caused by the
// photon source 'outside' of the computational frequency domain.
//==================================================================================================
double heating_term_Drho_rho_g_dt_tot_source(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=0.0;
    const initial_def_PDE_vars &inpI=V.inputs.initial;
    
    //==============================================================================================
    if(inpI.heating_mode==8)
        Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==9)
        Drho_rho_g_dt_tot=compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(z, V);
    
    //==============================================================================================
    if(inpI.include_photon_injection_decay)
        Drho_rho_g_dt_tot=compute_heating_term_photon_inj_dec_Drho_rho_g_dt(z, V);
    
    return Drho_rho_g_dt_tot;
}

//==================================================================================================
// source of matter heating from photon source. This is the partial heating that is caused by the
// photon source 'outside' of the computational frequency domain.
//==================================================================================================
double heating_term_Drho_rho_g_dt_source(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt=0.0;
    const initial_def_PDE_vars &inpI=V.inputs.initial;
    
    //==============================================================================================
    if(inpI.heating_mode==8)
        Drho_rho_g_dt=compute_soft_photon_heating_term_Drho_rho_g_dt(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==9)
        Drho_rho_g_dt=compute_heating_term_cosmic_string_Drho_rho_g_dt(z, V);
    
    //==============================================================================================
    if(inpI.include_photon_injection_decay)
        Drho_rho_g_dt=compute_heating_term_photon_inj_dec_Drho_rho_g_dt(z, V);
    
    return Drho_rho_g_dt;
}

//==================================================================================================
//==================================================================================================
