//==================================================================================================
//
// Photon conversion
//
//==================================================================================================
//
//
//==================================================================================================
//
// photon conversion parameters (heating mode = 10)
//
//==================================================================================================
void Photon_Conversion_pars::set_params(double Ir)
{
    if(Drho_rho==0.0)
        throw_error("Photon_Conversion_pars::set_params", "first set main inputs", 1);
    
    bool model_par_set=1;
    if(model=="single" && zcon<=0.0) model_par_set=0;
    
    if(!model_par_set)
        throw_error("Photon_Conversion_pars::set_params", "first set model parameter", 2);
    
    // total integral over redshift function
    if(con_case=="dark-photon")
        fcon_E = Drho_rho * G31_Int_pl/G21_Int_pl / Ir;
    else if(con_case=="axion")
        fcon_E = Drho_rho * G31_Int_pl/G41_Int_pl / Ir;
    else throw_error("Photon_Conversion_pars::set_params", "case unknown", 3);
    
    // for heating integral
    fcon_h = Drho_rho / Ir;
}

//==================================================================================================
// defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
// These are all functions per dln (1+z)
//==================================================================================================
double Photon_Conversion_pars::fz_single(double z)
{ return Gaussian(1.0+z, 1.0+zcon, (1.0+zcon)*0.01); }

double Photon_Conversion_pars::fz_func(double z, double t)
{
    if(model=="single") return fz_single(z);
    return 0;
}

//==================================================================================================
void add_photon_conversion(double z, const vars_PDE_def &V, vector<double> &Di)
{
    // conversion of photon with spectrum dn/dt ~ - npl/x [JC]
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    //PCpars.show();
    double f = PCpars.fcon_E;
    double Acon = V.dt_dz * f * PCpars.fz_func(z, V.t_dec);
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        if(PCpars.con_case=="dark-photon")
            Di[k]+= - Acon * V.Fx.n_plx[k] / x;
        else if(PCpars.con_case=="axion")
            Di[k]+= - Acon * V.Fx.n_plx[k] * x;
    }

    return;
}

//==================================================================================================
// Heating terms for photon conversion
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    double fcon = PCpars.fcon_h;

    // analytic integral Drho/rho
    return -fcon * PCpars.fz_func(z, V.t_dec);
}

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    return 0.0;
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{
    return 0.0;
}

//==================================================================================================
//==================================================================================================
