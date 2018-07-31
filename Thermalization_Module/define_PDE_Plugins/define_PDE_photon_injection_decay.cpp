//==================================================================================================
//
// Photon injection from decaying particles
//
// du/dt = A(x,t) d^2u/dx^2 + B(x,t) du/dx + C(x,t) u + D(x,t)
//
//==================================================================================================
//
// Author: Boris Bolliet and Jens Chluba
// first implementation: April 2018
//
//==================================================================================================
void add_photon_injection_decaying_particle(double z,
                                            const vars_PDE_def &V,
                                            const vector<double> &xi,
                                            vector<double> &Ai,
                                            vector<double> &Bi,
                                            vector<double> &Ci,
                                            vector<double> &Di)
{
    double xav = V.inputs.initial.x_dec/(1.+z);
    double sig_dec=V.inputs.initial.sig_dec;

    if(xav<=V.inputs.derived.x_crit*(1.0-5.0*sig_dec)) return;

    double delta_t = abs(V.t_cos-V.inputs.derived.t_cosmic_in);
    double Gamma_dec=V.inputs.initial.Gamma_dec;
    double dt_dz=-1.0/V.Hz/(1.0+z);
    double f_dec=V.inputs.derived.finj * tanh_switch(z, V.inputs.derived.z_crit, sig_dec);
    double Ainj=dt_dz * f_dec * Gamma_dec * exp(-Gamma_dec*delta_t) * G21_Int_pl;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        Ai[k] += 0.;
        Bi[k] += 0.;
        Ci[k] += 0.;
        
        if(V.inputs.initial.type_dec == 0)
            Di[k] += Ainj * Gaussian(x, xav, sig_dec*xav)/pow(x, 2);
        
        else if(V.inputs.initial.type_dec == 1)
            Di[k] += Ainj / pow(x, 3);
    }
    
    return;
}

//==================================================================================================
// this term should vanish when the injection is well inside the frequency domain that is followed.
// At x<x_crit, simple heating is added.
//==================================================================================================
double compute_heating_term_photon_inj_dec_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    if(V.inputs.initial.type_dec==1) return 0.0;
    
    double xav=V.inputs.initial.x_dec/(1.0+z);
    double sig_dec=V.inputs.initial.sig_dec;

    if(xav>=V.inputs.derived.x_crit*(1.0+5.0*sig_dec)) return 0.0;

    double delta_t = abs(V.t_cos-V.inputs.derived.t_cosmic_in);
    double Gamma_dec=V.inputs.initial.Gamma_dec;

    double f_dec=V.inputs.derived.finj * ( 1.0-tanh_switch(z, V.inputs.derived.z_crit, sig_dec) );
    
    // analytic integral Drho/rho for Gaussian case
    double Drho_rho_g_dt = f_dec * Gamma_dec * exp(-Gamma_dec*delta_t) * xav * G21_Int_pl/G31_Int_pl;
    
    return Drho_rho_g_dt;
}

//==================================================================================================
//==================================================================================================
