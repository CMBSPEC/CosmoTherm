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
                                            vector<double> &Di)
{
    double xav = V.inputs.initial.x_dec/(1.0+z);
    double z_crit=V.inputs.derived.z_crit; // switched from heating to real injection at z<zcrit
    double sig_dec=V.inputs.initial.sig_dec;

    // no photon injections while xav < x_crit (1-5 sigma) [should be tiny before that anyways]
    if(xav<=V.inputs.derived.x_crit*(1.0-5.0*sig_dec)) return;

    double delta_t = abs(V.t_cos-V.inputs.derived.t_cosmic_in);
    double Gamma_dec=V.inputs.initial.Gamma_dec;
    double dt_dz=-1.0/V.Hz/(1.0+z);
    double f_dec=V.inputs.derived.finj * tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit));
    double Ainj=dt_dz * f_dec * Gamma_dec * exp(-Gamma_dec*delta_t) * G21_Int_pl;
    double eps = V.inputs.initial.eps;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        Di[k] += Ainj * Gaussian(x, xav, sig_dec*xav)/pow(x, 2) * (1.0-eps);
        Di[k] += Ainj * eps * exp(-x/xav)/ pow(x, 3);
    }
    
    return;
}

//==================================================================================================
// some testing for DC emission from high frequency photons... [currently not used]
//==================================================================================================
void add_DC_photon_injection_decaying_particle(double z, vars_PDE_def &V,
                                               const vector<double> &xi,
                                               vector<double> &Di)
{
    double kappa_emission=V.dtau_C_dz;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
        double xin=1.0e+4;
        double DN_N=6.0e-5/xin/alpha_rho_pl;
        double xh=xin/(1.0+xin*V.yg), w=xh*V.Th_g;
        double gDC=1.0/(1.0+21.0/5.0*w+84.0/25.0*w*w-2041.0/875.0*w*w*w+9663.0/4375.0*w*w*w*w);
        
        Di[k]+=kappa_emission*const_kappa_dc*V.Th_g*V.Th_g*G21_Int_pl*pow(xh, 2)*gDC*DN_N/pow(x, 3);
    }
    
    return;
}

//==================================================================================================
//
// Author: Jens Chluba
// first implementation: August 2018
// comment: just playing around
//
//==================================================================================================
void add_photon_absorption(double z,
                           const vars_PDE_def &V,
                           const vector<double> &xi,
                           vector<double> &Ci, vector<double> &Di)
{
    //double xav = V.inputs.initial.x_dec/(1.0+z);
    //double sig_dec=V.inputs.initial.sig_dec;

    double dt_dz=-1.0/V.Hz/(1.0+z);
    double f_abs=1.0e-18 * pow(1.0+z, -3);
    double Ainj=dt_dz * f_abs * G21_Int_pl;
    
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<(int)xi.size(); k++)
    {
        double x=xi[k];
//        Ci[k] += -Ainj * Gaussian(x, xav, sig_dec*xav)/pow(x, 2);
//        Di[k] += -Ainj * Gaussian(x, xav, sig_dec*xav)/pow(x, 2) * V.Fx.n_plx[k];
        Ci[k] += -Ainj /pow(x, 3);
        Di[k] += -Ainj /pow(x, 3) * V.Fx.n_plx[k];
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
    double z_crit=V.inputs.derived.z_crit; // switched from heating to real injection at z<zcrit
    double sig_dec=V.inputs.initial.sig_dec;

    // no heating when xav > x_crit (1+5 sigma) [should be tiny by then anyways]
    if(xav>=V.inputs.derived.x_crit*(1.0+5.0*sig_dec)) return 0.0;

    double delta_t = abs(V.t_cos-V.inputs.derived.t_cosmic_in);
    double Gamma_dec=V.inputs.initial.Gamma_dec;

    double f_dec=V.inputs.derived.finj * ( 1.0-tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit)) );
    
    // analytic integral Drho/rho for Gaussian case
    double Drho_rho_g_dt = f_dec * Gamma_dec * exp(-Gamma_dec*delta_t) * xav * G21_Int_pl/G31_Int_pl;
    
    return Drho_rho_g_dt;
}

//==================================================================================================
//==================================================================================================
