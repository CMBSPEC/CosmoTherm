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
void Photon_Injection_pars::set_params(double xmin)
{
    // The initialization routine accepts any of these three normalizations.
    // Do not reject f_dec or DN_N before that routine converts them.
    if(f_dec==0.0 && DN_N==0.0 && Drho_rho==0.0)
        throw_error("Photon_Injection_pars::set_params", "first set inputs", 1);

    // for very low frequency injection use effective heating until recombination
    x_crit=xmin*3.0;
    //z_crit=max(1.0e+3, x_dec/x_crit-1.0);
    z_crit=x_dec/x_crit-1.0;
}

//==================================================================================================
// enhanced time integral with stimulated terms
//==================================================================================================
struct t_dec_data
{
    Cosmos *c;
    double x_dec;
};

double dt_dec_stim_dlnz(double lnz, void *p)
{
    t_dec_data *d=(t_dec_data *)p;

    double z=exp(lnz)-1.0;
    double xav=d->x_dec/(1.0+z);
    double ninj=exp(-xav)/one_minus_exp_mx(xav);

    return -(1.0+z)*d->c->dt_dz(z)*(1.0+2.0*ninj);
}

double Photon_Injection_pars::t_dec_stim(double z, Cosmos &cosm)
{
    double epsInt=1.0e-7, epsabs=0.0, a=log(z+1.0), b=log(1.0e+16);
    t_dec_data p={&cosm, x_dec};
    return Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dt_dec_stim_dlnz, &p);
}

//==================================================================================================
void add_photon_injection_decaying_particle(double z, const vars_PDE_def &V, vector<double> &Di)
{
    Photon_Injection_pars PIpars=V.inputs.initial.PIpars;
    //PIpars.show();
    double xav = PIpars.x_dec/(1.0+z);
    double z_crit=PIpars.z_crit; // switched from heating to real injection at z<zcrit
    double sig_dec=PIpars.sig_dec;

    // no photon injections while xav < x_crit (1-5 sigma) [should be tiny before that anyways]
    if(xav<=PIpars.x_crit*(1.0-5.0*sig_dec)) return;

    double Gamma_dec=PIpars.Gamma_dec;
    double f_stim=(PIpars.stim ? 1.0+2.0*exp(-xav)/one_minus_exp_mx(xav) : 1.0);
    double f_dec=f_stim * PIpars.f_dec * tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit));
    double Ainj= V.dt_dz * f_dec * Gamma_dec * exp(-Gamma_dec*V.t_dec) * G21_Int_pl;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];
        Di[k] += Ainj * Gaussian(x, xav, sig_dec*xav)/pow(x, 2);
    }

    return;
}

//==================================================================================================
// total heating rate simply integrated for overall energetic computation without detailed evolution
//==================================================================================================
double compute_heating_term_photon_inj_dec_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    Photon_Injection_pars PIpars=V.inputs.initial.PIpars;
    double xav=PIpars.x_dec/(1.0+z);

    double Gamma_dec=PIpars.Gamma_dec;
    double f_stim=(PIpars.stim ? 1.0+2.0*exp(-xav)/one_minus_exp_mx(xav) : 1.0);
    double f_dec=f_stim * PIpars.f_dec;

    // analytic integral Drho/rho for Gaussian case
    double Drho_rho_g_dt_tot = f_dec*Gamma_dec*exp(-Gamma_dec*V.t_dec)*xav* G21_Int_pl/G31_Int_pl;

    return Drho_rho_g_dt_tot;
}

//==================================================================================================
// heating rate from photon injection at x<x_crit. This term should vanish when the injection is
// well 'inside' the frequency domain that is followed. At x<x_crit, simple heating is added.
//==================================================================================================
double compute_heating_term_photon_inj_dec_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    if(!V.runflags.include_H_DCBR) return 0.0;
    
    Photon_Injection_pars PIpars=V.inputs.initial.PIpars;
    double xav=PIpars.x_dec/(1.0+z);
    double z_crit=PIpars.z_crit; // switched from heating to real injection at z<zcrit
    double sig_dec=PIpars.sig_dec;

    // no heating when xav > x_crit (1+5 sigma) [should be tiny by then anyways]
    if(xav>=PIpars.x_crit*(1.0+5.0*sig_dec)) return 0.0;

    // analytic integral Drho/rho for Gaussian case
    double Drho_rho_g_dt_tot=compute_heating_term_photon_inj_dec_Drho_rho_g_dt_tot(z, V);
    // approximate partial heating rate with transition
    double Drho_rho_g_dt = Drho_rho_g_dt_tot*(1.0-tanh_switch(z, z_crit, 0.5*sig_dec*(1.0+z_crit)));

    return Drho_rho_g_dt;
}

//==================================================================================================
//
// soft emission spectrum from decay (heating mode=8)
//
//==================================================================================================
void Soft_Photon_Injection_pars::set_params(double Ir, double O_DM_Og)
{
    if((Drho_rho==0.0 && fdm==0.0) || xinj==0.0)
        throw_error("Soft_Photon_Injection_pars::set_params", "first set main inputs", 1);
    
    bool model_par_set=1;
    if(model=="decay" && Gamma_inj<=0.0) model_par_set=0;
    if(model=="single" && zinj<=0.0) model_par_set=0;
    
    if(!model_par_set)
        throw_error("Soft_Photon_Injection_pars::set_params", "first set model parameter", 2);
    
    if(gamma>=4.0)
        throw_error("Soft_Photon_Injection_pars::set_params", "soft emission gamma > 4", 1);

    if(emission_model=="M1") Gamma_norm = Gamma_JC(4.0-gamma);
    else Gamma_norm = 1.0;

    if(fdm>0.0) Drho_rho = fdm * Ir * O_DM_Og;
    else fdm=Drho_rho/(Ir * O_DM_Og);

    // total integral over redshift function Ir == int Gamma exp(-Gamma t) dt
    finj_E = Drho_rho/(xinj*Ir);
    finj_N = finj_E * G31_Int_pl/G21_Int_pl;
    
    zion=(ion_exc_heat ? 3000.0 : zion);
    zlow=(ion_exc_heat ? 200.0  : zlow);   // this is where Lya roughly crosses xmax
}

//==================================================================================================
// defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
// These are all functions per dln (1+z)
//==================================================================================================
double Soft_Photon_Injection_pars::fz_decay(double z, double t)
{ return Gamma_inj * exp(-Gamma_inj*t); }

double Soft_Photon_Injection_pars::fz_power(double z, double t)
{ return pow(1.0+z, power); }

double Soft_Photon_Injection_pars::fz_single(double z, double t)
{ return Gaussian(1.0+z, 1.0+zinj, (1.0+zinj)*0.01); }

double Soft_Photon_Injection_pars::fz_func(double z, double t)
{
    if(model=="decay") return fz_decay(z, t);
    else if(model=="power") return fz_power(z, t);
    else if(model=="single") return fz_single(z, t);
    return 0;
}

//==================================================================================================
//
// injection for emission spectrum dn/dt ~ exp(-x/xav) / x^gamma [JC]
//
//==================================================================================================
void add_soft_photon_emission_M1(double z, const vars_PDE_def &V, vector<double> &Di)
{
    // injection for emission spectrum dn/dt ~ exp(-x/xav) / x^gamma [JC]
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    //SEpars.show();
    double xav = SEpars.xinj/(1.0+z);
    double f = SEpars.finj_E * G31_Int_pl;
    double eps_soft = SEpars.eps_soft;
    double gamma = SEpars.gamma;
    // and <E> = int x^3 * exp(-x/xav)/pow(x, gamma)/norm dx == 1
    double norm = pow(xav, 4.0-gamma) * SEpars.Gamma_norm;
    double Ainj = V.dt_dz * f * xav * SEpars.fz_func(z, V.t_dec);
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        // stop adding emission where the effective treatment is being done
        if(z<=SEpars.zion && V.x[k]>=10.2/V.cosm->Get_T_CMB_eV(z)) break;

        double x=V.x[k];
        Di[k]+= Ainj * eps_soft * exp(-x/xav)/pow(x, gamma)/norm;
    }

    return;
}

//==================================================================================================
// Heating terms for soft emission + high energy spectrum
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M1(double z, const vars_PDE_def &V)
{
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double xav = SEpars.xinj/(1.0+z);
    double finj = SEpars.finj_E;

    // analytic integral Drho/rho
    return finj * xav * SEpars.fz_func(z, V.t_dec);
}

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_M1(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M1(z, V);
    
    // this is call without any setup yet --> full heating requested
    if(V.x.size()==0) return Drho_rho_g_dt_tot;
    
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double xav = SEpars.xinj/(1.0+z);
    double eps_soft = SEpars.eps_soft;
    double gamma = SEpars.gamma;
    double TCMB_eV = V.cosm->Get_T_CMB_eV(z);
    double xLya=10.2/TCMB_eV, xmax=V.x.back();
    double frac_hard=0.0, frac_soft=0.0;

    //---------------------------------------------------------------------------------------
    // analytic integral Drho/rho hard line part
    //---------------------------------------------------------------------------------------
    if(z<=SEpars.zion && xav>=xLya) frac_hard = 0.0;
    else frac_hard = 1.0-eps_soft;
    
    //---------------------------------------------------------------------------------------
    // always add correction from low frequency tail at x < xmin << xLya
    //---------------------------------------------------------------------------------------
    if(V.runflags.include_H_DCBR)
        frac_soft+= 1.0-Gamma_JC(4.0-gamma, V.x[0]/xav)/SEpars.Gamma_norm;

    //---------------------------------------------------------------------------------------
    // treatment of part xmax < x < xLya
    //---------------------------------------------------------------------------------------
    if(SEpars.zlow < z && xmax<xLya)
        frac_soft+= ( Gamma_JC(4.0-gamma, xmax/xav)
                     -Gamma_JC(4.0-gamma, xLya/xav) )/SEpars.Gamma_norm;
    
    //---------------------------------------------------------------------------------------
    // treatment of part x > xLya [for ion_exc_heat=1, hnu > 10.2 eV is neglected here]
    //---------------------------------------------------------------------------------------
    if(z>SEpars.zion)
    // BUG FIXED [JC, 14.03.2024] --> some double-counting of energy
    //    frac_soft+= Gamma_JC(4.0-gamma, xLya/xav)/SEpars.Gamma_norm;
        frac_soft+= Gamma_JC(4.0-gamma, max(xmax, xLya)/xav)/SEpars.Gamma_norm;

    frac_soft*=eps_soft;
    //---------------------------------------------------------------------------------------

    //if(frac_soft>0.1) cout << " soft heating correction: " << frac_soft << endl;
    
    // total heating
    return Drho_rho_g_dt_tot * (frac_hard+frac_soft);
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dz_high_M1(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M1(z, V);

    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double xav = SEpars.xinj/(1.0+z);
    double eps_soft = SEpars.eps_soft;
    double gamma = SEpars.gamma;
    double TCMB_eV = V.cosm->Get_T_CMB_eV(z);
    double xLya=10.2/TCMB_eV;
    double frac_hard, frac_soft;

    //---------------------------------------------------------------------------------------
    // analytic integral Drho/rho hard line part
    //---------------------------------------------------------------------------------------
    if(z<=SEpars.zion && xav>=xLya) frac_hard = 1.0-eps_soft;
    else frac_hard = 0.0;
    
    //---------------------------------------------------------------------------------------
    // treatment of part x >= xLya [for ion_exc_heat=1 only up to 10.2 eV is integrated here]
    //---------------------------------------------------------------------------------------
    if(z<=SEpars.zion) frac_soft = Gamma_JC(4.0-gamma, xLya/xav)/SEpars.Gamma_norm;
    else frac_soft = 0.0;
    
    frac_soft*=eps_soft;
    //---------------------------------------------------------------------------------------

    // total heating
    return Drho_rho_g_dt_tot * (frac_hard+frac_soft) * V.cosm->dt_dz(z);
}

//==================================================================================================
//
// injection for emission spectrum dn/dt ~ 1 / x^gamma with no emission above xmax
//
//==================================================================================================
void add_soft_photon_emission_M2(double z, const vars_PDE_def &V, vector<double> &Di)
{
    // injection for emission spectrum dn/dt ~ 1 / x^gamma at x<xmax
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    //SEpars.show();
    double f = SEpars.finj_E * G31_Int_pl;
    double gamma = SEpars.gamma;
    // <E> = int_0^xmax x^3 /pow(x, gamma)/norm dx == 1
    double norm = pow(V.x.back(), 4.0-gamma)/(4.0-gamma);
    // Comment: need factor 1/(1+z) to obtain correct normalization [JC]
    double Ainj = V.dt_dz * f * SEpars.fz_func(z, V.t_dec)/(1.0+z);
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        // stop adding emission where the effective treatment is being done
        if(z<=SEpars.zion && V.x[k]>=10.2/V.cosm->Get_T_CMB_eV(z)) break;

        double x=V.x[k];
        Di[k]+= Ainj / pow(x, gamma)/norm;
    }

    return;
}

//==================================================================================================
// Heating terms for soft emission + high energy spectrum
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M2(double z, const vars_PDE_def &V)
{
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double finj = SEpars.finj_E;

    // analytic integral Drho/rho
    // Comment: need factor 1/(1+z) to obtain correct normalization [JC]
    return finj * SEpars.fz_func(z, V.t_dec)/(1.0+z);
}

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_M2(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M2(z, V);
    
    // this is call without any setup yet --> full heating requested
    if(V.x.size()==0) return Drho_rho_g_dt_tot;
    
    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double gamma = SEpars.gamma;
    double frac_soft=0.0;

    //---------------------------------------------------------------------------------------
    // always add correction from low frequency tail at x < xmin
    //---------------------------------------------------------------------------------------
    if(V.runflags.include_H_DCBR)
        frac_soft+= pow(V.x[0]/V.x.back(), 4.0-gamma);

    // total heating
    return Drho_rho_g_dt_tot * frac_soft;
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dz_high_M2(double z, const vars_PDE_def &V)
{
    double Drho_rho_g_dt_tot=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M2(z, V);

    Soft_Photon_Injection_pars SEpars=V.inputs.initial.SEpars;
    double gamma = SEpars.gamma;
    double TCMB_eV = V.cosm->Get_T_CMB_eV(z);
    double xLya=10.2/TCMB_eV;
    double frac_high;

    //---------------------------------------------------------------------------------------
    // treatment of part x >= xLya [for ion_exc_heat=1 only up to 10.2 eV is integrated here]
    //---------------------------------------------------------------------------------------
    if(z<=SEpars.zion && V.x.back()>xLya) frac_high = 1.0-pow(xLya/V.x.back(), 4.0-gamma);
    else frac_high = 0.0;
    
    // total heating
    return Drho_rho_g_dt_tot * frac_high * V.cosm->dt_dz(z);
}

//==================================================================================================
//
// overall model selection
//
//==================================================================================================
void add_soft_photon_emission(double z, const vars_PDE_def &V, vector<double> &Di)
{
    if(V.inputs.initial.SEpars.emission_model=="M1") add_soft_photon_emission_M1(z, V, Di);
    else if(V.inputs.initial.SEpars.emission_model=="M2") add_soft_photon_emission_M2(z, V, Di);

    return;
}

//==================================================================================================
// Heating terms for soft emission + high energy spectrum
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    double r=0.0;
    if(V.inputs.initial.SEpars.emission_model=="M1")
        r=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M1(z, V);
    else if(V.inputs.initial.SEpars.emission_model=="M2")
        r=compute_soft_photon_heating_term_Drho_rho_g_dt_tot_M2(z, V);

    return r;
}

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    double r=0.0;
    if(V.inputs.initial.SEpars.emission_model=="M1")
        r=compute_soft_photon_heating_term_Drho_rho_g_dt_M1(z, V);
    else if(V.inputs.initial.SEpars.emission_model=="M2")
        r=compute_soft_photon_heating_term_Drho_rho_g_dt_M2(z, V);

    return r;
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_soft_photon_heating_term_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{
    double r=0.0;
    if(V.inputs.initial.SEpars.emission_model=="M1")
        r=compute_soft_photon_heating_term_Drho_rho_g_dz_high_M1(z, V);
    else if(V.inputs.initial.SEpars.emission_model=="M2")
        r=compute_soft_photon_heating_term_Drho_rho_g_dz_high_M2(z, V);

    return r;
}

//==================================================================================================
//
// some testing for DC emission from high frequency photons... [currently not used]
//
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
//==================================================================================================
