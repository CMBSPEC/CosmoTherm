//====================================================================================================================
//
// source functions for dissipation case
//
//====================================================================================================================
double (* source_Sac_ptr)(double z);
double source_Sac_heat(double z);                // defined below in define_PDE.CKS.cpp
double source_Sac_zero(double z){ return 0.0; }

//====================================================================================================================
//
// energy density of photons
//
//====================================================================================================================
const double define_PDE_kappa_N_g  =2.0*FOURPI              *pow(const_kb_mec2/const_lambdac, 3);
const double define_PDE_kappa_rho_g=2.0*FOURPI*const_kb_mec2*pow(const_kb_mec2/const_lambdac, 3);

double compute_N_g(double Tg, double G21)
{ return define_PDE_kappa_N_g  *pow(Tg, 3)*G21; }

double compute_rho_g(double Tg, double G31)
{ return define_PDE_kappa_rho_g*pow(Tg, 4)*G31; }

//====================================================================================================================
//
// functions for energy injection rates [usually dE/dt / (me c^2) ]
//
//====================================================================================================================
double g_heat(double Xp, double ZHe, double fHe) // ZHe==ZHeII + ZHeIII
{ return (1.0+2.0*(Xp+fHe*ZHe)/(1.0+fHe) )/3.0; }

//====================================================================================================================
double q_dot_annihilation(double z, double NH, double f_ann)
{ return f_ann*NH*pow(1.0+z, 3)/(const_me*1.0e+3); }

//====================================================================================================================
double q_dot_decay(double t_cos, double NH, double f_X, double Gamma_X)
{
    return f_X*Gamma_X*NH*exp(-Gamma_X*t_cos)/(const_me*1.0e+3);
}

//====================================================================================================================
double q_dot_delta_t(double t_cos, double f_h, double t_h, double sig_h, double rho_g)
{
    return f_h * Gaussian(t_cos, t_h, sig_h) * rho_g;
}

//====================================================================================================================
double q_dot_delta_z(double z, double f_h, double z_h, double sig_h, double Hz, double rho_g)
{
    return f_h * Gaussian(z, z_h, sig_h) * rho_g * (1.0+z)*Hz;
}

//====================================================================================================================
double q_dot_acoustic_Hu(double z, double Tg, double Hz, double nS)
{
    double Fn=5.2e-9*pow(nS, -2.1)*pow(0.045, nS-1.0);
    double rho_g_t=compute_rho_g(Tg);

    return Fn*rho_g_t*Hz*pow(1.0+z, 1.5*(nS-1.0));
}

//====================================================================================================================
//
// CKS 2012 approximations for the heating rate for Planck 2015 amplitude
//
//====================================================================================================================
double P_zeta(double A0, double k, double k0, double nS, double nrun)
{ return A0*pow(k/k0, nS-1.0+0.5*nrun*log(k/k0)); }

double dQdz_dlnk_func_int(double logk, void *p)
{
    double *d=(double *)p;
    double kD=d[0], k=exp(logk);
    double dkDm2_dz=d[1];
    double D2=d[2];

    double P_back=P_zeta(d[3], k, d[4], d[5], d[6]);
    return 2.0*D2*P_back*2.0*k*k*dkDm2_dz*exp(-2.0*pow(k/kD, 2));
}

double q_dot_acoustic_CKS(Cosmos &cosm, double z, double A0, double k0, double nS, double nrun, double Hz, double Tg)
{
    double kD=cosm.k_D(z);
    double epsrel=1.0e-4, epsabs=1.0e-20;
    double R_Nu=cosm.R_Nu(1.0e+16);

    double data[7]={kD*const_Mpc, cosm.dkm2_D_dz(z)/const_Mpc/const_Mpc,
                    pow(1.0+4.0/15.0*R_Nu, -2), A0, k0, nS, nrun};
    void *p=(void *)data;

    double xmin=log(0.12), xmax=log(5.0*kD*const_Mpc);
    double r=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dQdz_dlnk_func_int, p);

    return Hz*(1.0+z)*compute_rho_g(Tg)*r;  // == dE/dt
}

//====================================================================================================================
double q_dot_loaded(double z, double Tg, double Hz, int mem_i)
{
    double rho_g_t=compute_rho_g(Tg);
    double dQ_dz_rho_g=calc_spline_JC(z, mem_i);

    //cout << z << " q_dot_loaded: " << rho_g_t*Hz*(1.0+z)*dQ_dz_rho_g
    //          << " " << q_dot_acoustic_Hu(z, Tg, Hz, 0.97) << endl;

    return rho_g_t*Hz*(1.0+z)*dQ_dz_rho_g;
}

//====================================================================================================================
//
// to compute the total Drho/rho
//
//====================================================================================================================
double dDrho_rho_dz_int(double logzp1, void *p)
{
    //if(z<=1.0e+3) return 0;

    vars_PDE_def &DEF=*(vars_PDE_def *)p;

    const initial_def_PDE_vars &inpI=DEF.inputs.initial;
    const derived_def_PDE_vars &inpD=DEF.inputs.derived;

    double z=exp(logzp1)-1.0;
    double Hz=DEF.cosm->H(z), Tz=DEF.cosm->TCMB(z);
    double NH=DEF.cosm->NH(z);
    double Xp=DEF.cosm->Xp(z);
    double ZHe=1.0-DEF.cosm->NHeI(z)/DEF.cosm->NHe(z);
    double Q_dot=0.0, rg=compute_rho_g(Tz);
    double fHe=DEF.cosm->fHe();
    double gh=g_heat(Xp, ZHe, fHe);

    if(inpI.include_Hubble) Q_dot+=-1.5*const_kb_mec2*Tz*NH*(1.0+fHe+DEF.cosm->Ne(z)/NH)*Hz;

    //===========================================================================================================
    if(inpI.heating_mode==1) Q_dot+=gh*q_dot_annihilation(z, NH, inpI.f_ann);

    //===========================================================================================================
    else if(inpI.heating_mode==2) Q_dot+=gh*q_dot_decay(DEF.cosm->t(z), NH, inpI.f_X, inpD.Gamma_X);

    //===========================================================================================================
    else if(inpI.heating_mode==3 && inpI.variable=="time")
        Q_dot+=gh*q_dot_delta_t(DEF.cosm->t(z), inpI.f_h, inpD.t_h, inpD.sig_h, rg);

    else if(inpI.heating_mode==3 && inpI.variable=="redshift")
        Q_dot+=gh*q_dot_delta_z(z, inpI.f_h, inpI.z_h, inpD.sig_h, Hz, rg);

    //===========================================================================================================
    else if(inpI.heating_mode==4 && inpI.treatment=="CKS")
        Q_dot+=q_dot_acoustic_CKS(*DEF.cosm, z, inpI.A0, inpI.k0, inpI.nS, inpI.nrun, Hz, Tz);

    else if(inpI.heating_mode==4 && inpI.treatment=="Hu")
        Q_dot+=q_dot_acoustic_Hu(z, Tz, Hz, inpI.nS);

    //===========================================================================================================
    else if(inpI.heating_mode==5 && inpI.mem_index_heating!=-109)
        Q_dot+=gh*q_dot_loaded(z, Tz, Hz, inpI.mem_index_heating);

    //===========================================================================================================
    else if(inpI.heating_mode==6) Q_dot+=0.0;

    //===========================================================================================================
    else if(inpI.heating_mode==7) Q_dot+=0.0;

    //===========================================================================================================
    else if(inpI.heating_mode==8)
    {
        double Drho_rho_g_dt=compute_heating_term_ff_heat_dec_Drho_rho_g_dt_tot(z, DEF);
        Q_dot+=Drho_rho_g_dt*rg;
    }

    //===========================================================================================================
    else if(inpI.heating_mode==9)
    {
        double Drho_rho_g_dt=compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(z, DEF);
        Q_dot+=Drho_rho_g_dt*rg;
    }

    //===========================================================================================================
    if(inpI.include_photon_injection_decay)
    {
        double Drho_rho_g_dt=compute_heating_term_photon_inj_dec_Drho_rho_g_dt(z, DEF);
        Q_dot+=Drho_rho_g_dt*rg;
    }

    return Q_dot/Hz/rg;
}

//====================================================================================================================
double compute_Drho_rho(vars_PDE_def &DEF, double ze, double z)
{
    if(!DEF.inputs_set) throw_error("compute_Drho_rho", "inputs not set!", -1);

    const initial_def_PDE_vars &inpI=DEF.inputs.initial;
    const derived_def_PDE_vars &inpD=DEF.inputs.derived;

    double xmin=log(1.0+ze), xmax=log(1.0+z);
    double z_h=inpI.z_h, dz_h=inpD.dz_h;
    double epsrel=1.0e-7, epsabs=1.0e-60, r=0.0;

    if(inpI.heating_mode==3)
    {
        xmax=log( 1.0+max(ze, min(z , z_h-10.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , z_h-5.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , z_h-2.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , z_h+2.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , z_h+5.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , z_h+10.0*dz_h)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

        xmin=xmax;
        xmax=log(1.0+z);
    }

    r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int, &DEF);

    return r;
}

//====================================================================================================================
// estimated change in Hubble. A more precise treatment is obtained using the energetics solver
//====================================================================================================================
struct DH_data
{
    double z;
    vars_PDE_def *DEF;
};

double dDHz_dz_int(double logzp1, void *p)
{
    DH_data *d=(DH_data *)p;
    double dr=dDrho_rho_dz_int(logzp1, d->DEF);
    double z=exp(logzp1)-1.0;

    return ((1.0+z)/(1.0+d->z)-1.0)*dr;
}

//====================================================================================================================
double compute_DHz_Hz(vars_PDE_def &DEF, double ze, double z)
{
    if(!DEF.inputs_set) throw_error("compute_DHz_Hz", "inputs not set!", -1);

    DH_data d;
    d.z=z;
    d.DEF=&DEF;

    double Tz=DEF.cosm->TCMB(z);
    double fac=0.5*const_me_gr*compute_rho_g(Tz)/DEF.cosm->rho_tot(z);

    double xmin=log(1.0+ze), xmax=log(1.0+z);
    double epsrel=1.0e-6, epsabs=1.0e-20;

    return fac*Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDHz_dz_int, &d);
}

//====================================================================================================================
//
// heating because of energy injection [Hubble is not (!) included here]
//
//====================================================================================================================
double compute_heating_term(double z, const vars_PDE_def &DEF, double CV, double Th_g)
{
    if(!DEF.inputs_set) throw_error("compute_heating_term", "inputs not set!", -1);

    const initial_def_PDE_vars &inpI=DEF.inputs.initial;
    const derived_def_PDE_vars &inpD=DEF.inputs.derived;

    //===========================================================================================================
    // here Q_dot the equivalent of q_dot/CV/Th_g in 1/sec, with q_dot = dE / dt / (me c^2)
    //===========================================================================================================
    double Q_dot=0.0;
    double fHe=DEF.cosm->fHe();
    double gh=g_heat(DEF.Xp, 1.0-DEF.NHeI/DEF.NHe, fHe);

    //===========================================================================================================
    if(inpI.heating_mode==1)
        Q_dot=gh*q_dot_annihilation(z, DEF.NH, inpI.f_ann);

    //===========================================================================================================
    else if(inpI.heating_mode==2)
        Q_dot=gh*q_dot_decay(DEF.t_cos, DEF.NH, inpI.f_X, inpD.Gamma_X);

    //===========================================================================================================
    else if(inpI.heating_mode==3 && inpI.variable=="time")
        Q_dot=gh*q_dot_delta_t(DEF.t_cos, inpI.f_h, inpD.t_h, inpD.sig_h, compute_rho_g(DEF.Tz));

    else if(inpI.heating_mode==3 && inpI.variable=="redshift")
        Q_dot=gh*q_dot_delta_z(z, inpI.f_h, inpI.z_h, inpD.sig_h, DEF.Hz, compute_rho_g(DEF.Tz));

    //===========================================================================================================
    else if(inpI.heating_mode==4 && inpI.treatment=="CKS")
        Q_dot=q_dot_acoustic_CKS(*DEF.cosm, z, inpI.A0, inpI.k0, inpI.nS, inpI.nrun, DEF.Hz, DEF.Tg);

    else if(inpI.heating_mode==4 && inpI.treatment=="Hu")
        Q_dot=q_dot_acoustic_Hu(z, DEF.Tg, DEF.Hz, inpI.nS);

    //===========================================================================================================
    else if(inpI.heating_mode==5 && inpI.mem_index_heating!=-109)
        Q_dot=gh*q_dot_loaded(z, DEF.Tg, DEF.Hz, inpI.mem_index_heating);

    //===========================================================================================================
    else if(inpI.heating_mode==6) Q_dot=0.0;

    //===========================================================================================================
    else if(inpI.heating_mode==7) Q_dot=0.0;

    //===========================================================================================================
    else if(inpI.heating_mode==8)
    {
        double Drho_rho_g_dt=compute_heating_term_ff_heat_dec_Drho_rho_g_dt(z, DEF);
        Q_dot+=Drho_rho_g_dt*compute_rho_g(DEF.Tz);
    }

    //===========================================================================================================
    else if(inpI.heating_mode==9)
    {
        double Drho_rho_g_dt=compute_heating_term_cosmic_string_Drho_rho_g_dt(z, DEF);
        Q_dot+=Drho_rho_g_dt*compute_rho_g(DEF.Tz);
    }

    //===========================================================================================================
    if(inpI.include_photon_injection_decay)
    {
        double Drho_rho_g_dt=compute_heating_term_photon_inj_dec_Drho_rho_g_dt(z, DEF);
        Q_dot+=Drho_rho_g_dt*compute_rho_g(DEF.Tz);
    }

    return Q_dot/CV/Th_g;
}

//====================================================================================================================
//====================================================================================================================
