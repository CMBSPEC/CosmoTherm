//==================================================================================================
//
// Purpose: simple PDE/ODE setup when ysc << 1
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Aug  2020
//
//==================================================================================================

//==================================================================================================
// data needed by solver
//==================================================================================================
vector<double> Ci_late, Di_late, Cem_late, Dem_late;

void init_ABCD_late(int nx)
{
    Ci_late.resize(nx); Di_late.resize(nx);
    Cem_late.resize(nx); Dem_late.resize(nx);
}

//==================================================================================================
//
// electron scattering term --> only y-source term because rescattering negligible
//
//==================================================================================================
void add_electron_scattering_late(double z, const vars_PDE_def &V,
                                  const vector<double> &xi, vector<double> &Di)
{
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)	
#endif	
    for(int k=0; k<(int)xi.size(); k++) 
    {
        double x=xi[k];
        double D_x=V.dtau_C_dz*V.Th_e*x*x;

        Di[k]+=-D_x * V.Dphi * V.Fx.chi_x[k] * (4.0/x-V.Fx.xi_x[k]);
    }       
    
    return;
}

//==================================================================================================
void def_thermalization_late(double z,
                             const vector<double> &xi,
                             vector<double> &Ci, vector<double> &Di,
                             vector<double> &Cem, vector<double> &Dem)
{
    vars_PDE_def &DEF=Get_def_PDE();
    const initial_def_PDE_vars &iV=Get_initial_def_PDE();
    
    //==============================================================================================
    // reset everything
    //==============================================================================================
    for(int k=0; k<(int)xi.size(); k++) Ci[k]=Di[k]=Cem[k]=Dem[k]=0.0;

    //==============================================================================================
    // electron scattering
    //==============================================================================================
    add_electron_scattering_late(z, DEF, xi, Di);

    //==============================================================================================
    // matter-photon emission processes [separate info used to compute heating integrals]
    //==============================================================================================
    def_thermalization_matter_emission(z, xi, Cem, Dem);

    //----------------------------------------------------------------------------------------------
    // add matter-photon emission processes back
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xi.size(); k++){ Ci[k]+=Cem[k]; Di[k]+=Dem[k]; }

    //==============================================================================================
    // add external photon injection for decaying particles (depends on lifetime and abundance)
    //==============================================================================================
    if(iV.include_photon_injection_decay) add_photon_injection_decaying_particle(z, DEF, xi, Di);
    
    return;
}

//==================================================================================================
void evolve_distortion_no_scattering(double z,
                                     const Distortion_solution &DS_in,
                                     Distortion_solution &DS_out,
                                     vector<double> &Cem, vector<double> &Dem)
{
    int nx=DS_in.nx;
    if((int)Ci_late.size()!=nx) init_ABCD_late(nx);

    //==================================================================================================
    // compute all emission and absorption terms
    //==================================================================================================
    def_thermalization_late(z, DS_in.x, Ci_late, Di_late, Cem, Dem);

    //==================================================================================================
    // evolve spectrum according to opacity terms
    //==================================================================================================
    for(int k=0; k<nx; k++)
    {
        double Dz=(DS_in.z-z);
        double tau=Ci_late[k]*Dz;

        //DS_out.Dn[k] = DS_in.Dn[k] * exp(-tau) - Di_late[k]*one_minus_exp_mx(tau);
        //DS_out.Dn[k] = DS_in.Dn[k] * exp(-tau) - Di_late[k] * Dz * exp(-tau);
        DS_out.Dn[k] = DS_in.Dn[k] * exp(-tau) - Di_late[k]/Ci_late[k]*one_minus_exp_mx(tau);

        //cout << tau << " " << DS_in.z-z << endl;
        //cout << DS_in.x[k] << " " << tau << " " << DS_in.Dn[k] << " " << DS_out.Dn[k] << endl;
    }

    DS_out.z=z;

    return;

}

//==================================================================================================
void PDE_CODE_def_late(int neq, double z,
                       const Distortion_solution &DS_in,
                       Distortion_solution &DS_out,
                       double Drho, double XHI, double XHeI, double XHeII,
                       PDE_Stepper_Data &PDE_D,
                       double *y, double *f, int col)
{
    vars_PDE_def &DEF=Get_def_PDE();
    const initial_def_PDE_vars &iV=Get_initial_def_PDE();

    //==============================================================================================
    // switch off DC emission at very late times
    //==============================================================================================
    if(z<2.0e+3 && (iV.emission_mode==0 || iV.emission_mode==2)) DEF.Gaunt=Gaunt_fac_BR;
    if(z<2.0e+3 &&  iV.emission_mode==4) DEF.Gaunt=Gaunt_fac_BR_brpack;

    //==============================================================================================
    // update time-dependent variables
    //==============================================================================================
    update_densities(z, DEF, XHI, XHeI, XHeII);
    update_temperatures(z, DEF, Drho);
    evolve_distortion_no_scattering(z, DS_in, DS_out, DEF.Cem, DEF.Dem);

    //==============================================================================================
    // reset everything all the time just to be safe
    //==============================================================================================
    for(int i=0; i<neq; i++) f[i]=0.0;

    //==============================================================================================
    //
    // f evaluation mode
    //
    //==============================================================================================
    if(col==-1)
    {
        //------------------------------------------------------------------------------------------
        // update Ly-c terms [needed heating and Xe evolution]
        //------------------------------------------------------------------------------------------
        if(iV.include_Lyc_absorption) update_all_Lyc_net_rates(DEF, DS_out.Dn);

        //==========================================================================================
        // ODE for Drho
        //==========================================================================================
        def_drho_dz(z, DS_out.x, DS_out.Dn, DEF, DEF.Cem, DEF.Dem, f[0]);

        //==========================================================================================
        // follow ground-state populations
        //==========================================================================================
        if(iV.evolve_Xe) evaluate_all_Xi_parts(z, XHI, XHeI, XHeII, DEF.Te, f);
    }

    return;
}

//==================================================================================================
//==================================================================================================
