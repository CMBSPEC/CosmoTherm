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
                                            vector<double> &Di)
{
    double xav = V.inputs.initial.x_dec/(1.0+z);
    double z_crit=V.inputs.derived.z_crit; // switched from heating to real injection at z<zcrit
    double sig_dec=V.inputs.initial.sig_dec;

    // no photon injections while xav < x_crit (1-5 sigma) [should be tiny before that anyways]
    if(xav<=V.inputs.derived.x_crit*(1.0-5.0*sig_dec)) return;

    double Gamma_dec=V.inputs.initial.Gamma_dec;
    double f_stim=(V.inputs.initial.pi_stim ? 1.0+2.0*exp(-xav)/one_minus_exp_mx(xav) : 1.0);
    double f_dec=f_stim * V.inputs.derived.finj * tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit));
    double Ainj= V.dt_dz * f_dec * Gamma_dec * exp(-Gamma_dec*V.t_dec) * G21_Int_pl;
    double eps = V.inputs.initial.eps;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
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

#ifdef OPENMP_ACTIVATED_DEFPDE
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

    double f_abs=1.0e-18 * pow(1.0+z, -3);
    double Ainj= V.dt_dz * f_abs * G21_Int_pl;

#ifdef OPENMP_ACTIVATED_DEFPDE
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

    double Gamma_dec=V.inputs.initial.Gamma_dec;
    double f_stim=(V.inputs.initial.pi_stim ? 1.0+2.0*exp(-xav)/one_minus_exp_mx(xav) : 1.0);

    double f_dec=f_stim * V.inputs.derived.finj * ( 1.0-tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit)) );

    // analytic integral Drho/rho for Gaussian case
    double Drho_rho_g_dt = f_dec * Gamma_dec * exp(-Gamma_dec*V.t_dec) * xav * G21_Int_pl/G31_Int_pl;

    return Drho_rho_g_dt;
}

//==================================================================================================
// enhanced time integral with stimulated terms
//==================================================================================================
struct t_dec_data
{
    Cosmos *c;
    double xinj0;
};

double dt_dec_stim_dlnz(double lnz, void *p)
{
    t_dec_data *d=(t_dec_data *)p;

    double z=exp(lnz)-1.0;
    double xav=d->xinj0/(1.0+z);
    double ninj=exp(-xav)/one_minus_exp_mx(xav);

    return -(1.0+z)*d->c->dt_dz(z)*(1.0+2.0*ninj);
}

double t_dec_stim(double z, double xinj0, Cosmos &cosm)
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16);
    t_dec_data p={&cosm, xinj0};
    return Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dt_dec_stim_dlnz, &p);
}

//==================================================================================================
//
// soft emission spectrum from decay (heating mode=8)
//
//==================================================================================================
void add_soft_photon_emission_decay(double z, const vars_PDE_def &V, vector<double> &Di)
{
    // injection for emission spectrum dn/dt ~ exp(-x/xav) / x^gamma [JC]

    double xav = V.inputs.initial.xinj/(1.0+z);
    double Gamma_dec = V.inputs.initial.Gamma_dec;
    double f_dec = V.inputs.derived.finj;
    double eps_soft = V.inputs.initial.eps_soft;
    double gamma = V.inputs.initial.gamma;
    // and <E> = int x^3 * exp(-x/xav)/pow(x, gamma)/norm dx == 1
    double norm = pow(xav, 4.0-gamma) * V.inputs.derived.Gamma_norm;
    double Ainj = V.dt_dz * f_dec * xav * Gamma_dec * exp(-Gamma_dec*V.t_dec) * G31_Int_pl;
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        // stop adding emission where the effective treatment is being done
        if(V.inputs.initial.ion_exc_heat &&
           V.x[k]>=10.2/V.cosm->Get_T_CMB_eV(z)) break;

        double x=V.x[k];
        Di[k]+= Ainj * eps_soft * exp(-x/xav)/pow(x, gamma)/norm;
    }

    return;
}

//==================================================================================================
// Heating terms for soft emission + high energy spectrum
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    double xav = V.inputs.initial.xinj/(1.0+z);
    double Gamma_dec = V.inputs.initial.Gamma_dec;
    double f_dec = V.inputs.derived.finj;

    // analytic integral Drho/rho
    return f_dec * xav * Gamma_dec * exp(-Gamma_dec*V.t_dec);
}

double compute_soft_photon_heating_term_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot(z, V);
    
    // this is call without any setup yet --> full heating requested
    if(V.x.size()==0) return Drho_rho_g_dt_tot;
    
    double xav = V.inputs.initial.xinj/(1.0+z);
    double eps_soft = V.inputs.initial.eps_soft;
    double gamma = V.inputs.initial.gamma;
    double TCMB_eV = V.cosm->Get_T_CMB_eV(z);
    double xLya=10.2/TCMB_eV, xmax=V.x.back();
    double frac_hard, frac_soft;

    // analytic integral Drho/rho hard line part
    if(V.inputs.initial.ion_exc_heat && xav>=xLya) frac_hard = 0.0;
    else frac_hard = 1.0-eps_soft;
    
    // add correction from low frequency tail at x < xmin << xLya
    frac_soft = 1.0-Gamma_JC(4.0-gamma, V.x[0]/xav)/V.inputs.derived.Gamma_norm;

    // treatment of part x > xmax [for ion_exc_heat=1 only up to 10.2 eV is integrated here]
    if(V.inputs.initial.ion_exc_heat && xmax<xLya)
        frac_soft+= ( Gamma_JC(4.0-gamma, xmax/xav)
                     -Gamma_JC(4.0-gamma, xLya/xav) )/V.inputs.derived.Gamma_norm;

    // just include all extra photons outside of domain (if any)
    else frac_soft+= Gamma_JC(4.0-gamma, xmax/xav)/V.inputs.derived.Gamma_norm;
    frac_soft*=eps_soft;
    
    //if(frac_soft>0.1) cout << " soft heating correction: " << frac_soft << endl;
    
    // total heating
    return Drho_rho_g_dt_tot * (frac_hard+frac_soft);
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_high(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot(z, V);

    double xav = V.inputs.initial.xinj/(1.0+z);
    double eps_soft = V.inputs.initial.eps_soft;
    double gamma = V.inputs.initial.gamma;
    double TCMB_eV = V.cosm->Get_T_CMB_eV(z);
    double xLya=10.2/TCMB_eV;
    double frac_hard, frac_soft;

    // analytic integral Drho/rho hard line part
    if(V.inputs.initial.ion_exc_heat && xav>=xLya) frac_hard = 1.0-eps_soft;
    else frac_hard = 0.0;

    // treatment of part x > xmax [for ion_exc_heat=1 only up to 10.2 eV is integrated here]
    if(V.inputs.initial.ion_exc_heat)
        frac_soft+= Gamma_JC(4.0-gamma, xLya/xav)/V.inputs.derived.Gamma_norm;

    // just include all extra photons outside of domain (if any)
    else frac_soft = 0.0;
    frac_soft*=eps_soft;

    // total heating
    return Drho_rho_g_dt_tot * (frac_hard+frac_soft);
}

//==================================================================================================
//==================================================================================================
