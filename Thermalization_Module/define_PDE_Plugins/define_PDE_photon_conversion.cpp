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
void Photon_Conversion_pars::set_params(double dt_dz_con)
{
    this->dt_dz_con=dt_dz_con;
    
    if(Drho_rho==0.0)
        throw_error("Photon_Conversion_pars::set_params", "first set main inputs", 1);
    
    bool model_par_set=1;
    if(model=="delta" && zcon<=0.0) model_par_set=0;
    
    if(!model_par_set)
        throw_error("Photon_Conversion_pars::set_params", "first set model parameter", 2);
    
    // total integral over redshift function
    if(con_case=="dark-photon")
        P1 = Drho_rho * G31_Int_pl/G21_Int_pl;
    else if(con_case=="axion")
        P1 = Drho_rho * G31_Int_pl/G41_Int_pl;
    else throw_error("Photon_Conversion_pars::set_params", "case unknown", 3);
    
    // for heating integral
    fcon_h = Drho_rho;
}

//==================================================================================================
// defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
// These are all functions per dln (1+z)
//==================================================================================================
double Photon_Conversion_pars::fz_single(double z)
{ return Gaussian(1.0+z, 1.0+zcon, (1.0+zcon)*sig); }

double Photon_Conversion_pars::fz_func(double z, double t)
{
    if(model=="delta") return fz_single(z)/dt_dz_con;
    return 0;
}

double Photon_Conversion_pars::P_con(double x)
{
    if(con_case=="dark-photon")
    {
        //return P1/x;                   // leading order term
        return one_minus_exp_mx(P1/x); // full probability
    }
    if(con_case=="axion") return P1*x;
    
    return 0.0;
}

//==================================================================================================
void add_photon_conversion(double z, const vars_PDE_def &V, vector<double> &Ci, vector<double> &Di)
{
    // conversion of photon with spectrum dn/dt ~ - npl/x [JC]
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    //PCpars.show();
    
    // no source term when using simple initial conversion
    if(PCpars.model=="initial") return;

    double Acon = V.dt_dz * PCpars.fz_func(z, V.t_dec);
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];

        double AP=Acon * PCpars.P_con(x);
        Ci[k]+= - AP; // distortion term (important for large distortion case)
        Di[k]+= - AP * V.Fx.n_plx[k];
    }

    return;
}

//==================================================================================================
// Heating terms for photon conversion
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    if(PCpars.model=="initial") return 0.0;
    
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
