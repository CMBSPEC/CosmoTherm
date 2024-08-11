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
//
// add photon conversion functionality
//
//==================================================================================================
#include "./define_PDE_Plugins/define_PDE_photon_conversion.cpp"

//==================================================================================================
// photon source term for dn/dz setup
//==================================================================================================
void add_photon_sources(double z, const vars_PDE_def &V, vector<double> &Csrc, vector<double> &Dsrc)
{
    const initial_def_PDE_vars &iV=V.inputs.initial;

    //----------------------------------------------------------------------------------------------
    // reset everything, if requested
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<V.nx; k++) Csrc[k]=Dsrc[k]=0.0;

    //----------------------------------------------------------------------------------------------
    // add soft photons from decay
    //----------------------------------------------------------------------------------------------
    if(iV.heating_mode==8) add_soft_photon_emission(z, V, Dsrc);

    //----------------------------------------------------------------------------------------------
    // Activate cosmic string soft photon module
    //----------------------------------------------------------------------------------------------
    else if(iV.heating_mode==9) add_photon_injection_cosmic_string(z, V, Dsrc);

    //----------------------------------------------------------------------------------------------
    // Activate photon conversion modules
    //----------------------------------------------------------------------------------------------
    else if(iV.heating_mode==10) add_photon_conversion(z, V, Csrc, Dsrc);

    //----------------------------------------------------------------------------------------------
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //----------------------------------------------------------------------------------------------
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, V, Dsrc);

    return;
}

//==================================================================================================
// total matter heating from photon source.
//--------------------------------------------------------------------------------------------------
// This function is used by dDrho_rho_dlnz_int(...) to compute the total heating without solving the
// precise photon evolution. In this sense, here we assume full conversion of energy.
//==================================================================================================
double heating_term_Drho_rho_g_dt_tot_source(double z, const vars_PDE_def &V)
{
    if(!V.runflags.include_source_heating) return 0.0;

    double Drho_rho_g_dt_tot=0.0;
    const initial_def_PDE_vars &inpI=V.inputs.initial;
    
    //==============================================================================================
    if(inpI.heating_mode==8)
        Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==9)
        Drho_rho_g_dt_tot=compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(z, V);

    //==============================================================================================
    else if(inpI.heating_mode==10)
        Drho_rho_g_dt_tot=compute_photon_conversion_term_Drho_rho_g_dt_tot(z, V);

    //==============================================================================================
    if(inpI.include_photon_injection_decay)
        Drho_rho_g_dt_tot=compute_heating_term_photon_inj_dec_Drho_rho_g_dt_tot(z, V);
    
    return Drho_rho_g_dt_tot;
}

//==================================================================================================
// matter heating from photon source. This is the 'partial' heating that is caused by the
// photon source 'outside' of the computational frequency domain.
//--------------------------------------------------------------------------------------------------
// This function is used by compute_heating_term(...), which is used in the simplified energetics
// ODE problem and the electron evolution equation in the full computation.
//==================================================================================================
double heating_term_Drho_rho_g_dt_source(double z, const vars_PDE_def &V)
{
    if(!V.runflags.include_source_heating) return 0.0;

    double Drho_rho_g_dt=0.0;
    const initial_def_PDE_vars &inpI=V.inputs.initial;
    
    //==============================================================================================
    if(inpI.heating_mode==8)
        Drho_rho_g_dt=compute_soft_photon_heating_term_Drho_rho_g_dt(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==9)
        Drho_rho_g_dt=compute_heating_term_cosmic_string_Drho_rho_g_dt(z, V);

    //==============================================================================================
    else if(inpI.heating_mode==10)
        Drho_rho_g_dt=compute_photon_conversion_term_Drho_rho_g_dt(z, V);

    //==============================================================================================
    if(inpI.include_photon_injection_decay)
        Drho_rho_g_dt=compute_heating_term_photon_inj_dec_Drho_rho_g_dt(z, V);
    
    return Drho_rho_g_dt;
}

//==================================================================================================
// energy injection from hnu >= 10.2 eV. This is used below to add an approximate treatment of the
// high energy evolution based on energy branching ratios.
//==================================================================================================
double heating_term_Drho_rho_g_dz_high_source(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dz_high=0.0;
    const initial_def_PDE_vars &inpI=V.inputs.initial;
    
    //==============================================================================================
    if(inpI.heating_mode==8)
        Drho_rho_g_dz_high=compute_soft_photon_heating_term_Drho_rho_g_dz_high(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==9)
        Drho_rho_g_dz_high=compute_heating_term_cosmic_string_Drho_rho_g_dz_high(z, V);
    
    //==============================================================================================
    else if(inpI.heating_mode==10)
        Drho_rho_g_dz_high=compute_photon_conversion_term_Drho_rho_g_dz_high(z, V);
    
    //==============================================================================================
    if(inpI.include_photon_injection_decay)
    {}
    
    return Drho_rho_g_dz_high;
}

//==================================================================================================
// approximate treatment of ionizations, excitations and heating from hnu >= 10.2 eV
//==================================================================================================
void evaluate_ionization_heating_excitation_source(double z, vars_PDE_def &V,
                                                   double &drho_dz, double dfXi_dz[])
{
    double Drho_rho_g_dz_high=heating_term_Drho_rho_g_dz_high_source(z, V);

    // fast return if no heating
    if(Drho_rho_g_dz_high==0.0) return;
    
    //==============================================================================================
    // 0: XHI, 1: XHeI, 2: XHeII, 3: XHeIII, 4: Te, ...
    //==============================================================================================
    double fvectemp[]={0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double CHI=1.0, CHeI=1.0, CHeII=1.0;
    // total energy injection at hnu>10.2 eV per NH in eV
    double dE_dz=Drho_rho_g_dz_high*compute_rho_g(V.Tz)*const_me*1.0e+3/V.NH;

    evaluate_ionization_heating_excitation_terms(z, V.Hz, V.Xe, V.XHI, V.XHeI, V.XHeII,
                                                 CHI, CHeI, CHeII, dE_dz, fvectemp);
    
    if(V.runflags.include_source_heating)
    {
        drho_dz+=fvectemp[4]/V.Tz;
        V.drhodz_high_heat=fvectemp[4]/V.Tz;
    }
    dfXi_dz[0]+=fvectemp[0];
    dfXi_dz[1]+=fvectemp[1];
    dfXi_dz[2]+=fvectemp[2];

    return;
}

//==================================================================================================
//==================================================================================================
