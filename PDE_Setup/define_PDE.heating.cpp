//==================================================================================================
//
// source functions for dissipation case
//
//==================================================================================================
double (* source_Sac_ptr)(double z);
double source_Sac_heat(double z); // defined below in define_PDE.CKR.cpp
double source_Sac_zero(double z){ return 0.0; }

//==================================================================================================
//
// energy density of photons
//
//==================================================================================================
const double define_PDE_kappa_rho_g=2.0*FOURPI*const_kb_mec2*pow(const_kb_mec2/const_lambdac, 3);

double compute_rho_g(double Tg, double G31=6.493939402266829)
{ return define_PDE_kappa_rho_g*pow(Tg, 4)*G31; }

//==================================================================================================
//
// functions for energy injection rates
//
//==================================================================================================
double g_heat(double Xp, double ZHe) // ZHe==ZHeII + ZHeIII
{ 
    double fHe=def_PDE_thermalization_Vars.C->fHe();
    return (1.0+2.0*(Xp+fHe*ZHe)/(1.0+fHe) )/3.0; 
}

//==================================================================================================
double q_dot_annihilation(double z, double NH, double Xp, double ZHe, double f_ann)
{ return f_ann*NH*pow(1.0+z, 3)*g_heat(Xp, ZHe)/(const_me*1.0e+3); }

//==================================================================================================
double q_dot_decay(double t_cos, double NH, double Xp, double ZHe, double f_X, double Gamma_X)
{ 
    return f_X*Gamma_X*NH*exp(-Gamma_X*t_cos)*g_heat(Xp, ZHe)/(const_me*1.0e+3); 
}

//==================================================================================================
double q_dot_delta(double t_cos, double Xp, double ZHe, double f_delta, double t_h, double sig_h)
{
    // f_delta includes a factor of (1+zh)^4
    return f_delta*exp(-pow( (t_cos-t_h)/sig_h, 2)/2.0 )/sqrt(TWOPI)/sig_h
                  *g_heat(Xp, ZHe)/(const_me*1.0e+3); 
}

//==================================================================================================
double q_dot_delta_full_z(double z, double f_delta, double z_h, double sig_h, double Hz, double rho)
{
    // f_delta includes a factor of (1+zh)^4
    return f_delta*( 1.0e-20+exp(-pow( (z-z_h)/sig_h, 2)/2.0 ) )/sqrt(TWOPI)/sig_h*rho*(1.0+z)*Hz;
}

//==================================================================================================
double q_dot_acoustic(double z, double Xp, double ZHe, double Tg, double Hz, double nS)
{ 
    double Fn=5.2e-9*pow(nS, -2.1)*pow(0.045, nS-1.0);
    double rho_g_t=compute_rho_g(Tg);
    
    return Fn*rho_g_t*Hz*pow(1.0+z, 1.5*(nS-1.0)); 
}

//==================================================================================================
//
// CKS 2012 approximations for the heating rate for Planck 2015 amplitude
//
//==================================================================================================
double P_zeta(double k, double k0, double nS, double nrun)
{ return 2.207e-9*pow(k/k0, nS-1.0+0.5*nrun*log(k/k0)); }

double dQdz_dlnk_func_int(double logk, void *p)
{
    double *d=(double *)p;
    double kD=d[0], k=exp(logk);
    double dkDm2_dz=d[1];
    double D2=d[2];
    
    double P_back=P_zeta(k, d[3], d[4], d[5]);
    return 2.0*D2*P_back*2.0*k*k*dkDm2_dz*exp(-2.0*pow(k/kD, 2));
}

double q_dot_acoustic_CKS(double zh, double k0, double nS, double nrun, double Hz, double Tg)
{
    const vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    double kD=DEF->C->k_D(zh);
    double epsrel=1.0e-4, epsabs=1.0e-20;
    double R_Nu=DEF->C->R_Nu(1.0e+16);
    
    double data[6]={kD*const_Mpc, DEF->C->dkm2_D_dz(zh)/const_Mpc/const_Mpc,
                    pow(1.0+4.0/15.0*R_Nu, -2), k0, nS, nrun};
    void *p=(void *)data;
    
    double xmin=log(0.12), xmax=log(4.0*kD*const_Mpc);
    double r=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dQdz_dlnk_func_int, p);
    
    return Hz*(1.0+zh)*compute_rho_g(Tg)*r;  // == dE/dt
}

//==================================================================================================
double q_dot_loaded(double z, double Xp, double ZHe, double Tg, double Hz, int mem_i)
{ 
    double rho_g_t=compute_rho_g(Tg);
    double dQ_dz_rho_g=calc_spline_JC(z, mem_i);
    
    cout << z << " q_dot_loaded: " << rho_g_t*Hz*(1.0+z)*dQ_dz_rho_g
              << " " << q_dot_acoustic(z, Xp, ZHe, Tg, Hz, 0.97) << endl;
//    wait_f_r();
    
    return rho_g_t*Hz*(1.0+z)*dQ_dz_rho_g; 
}

//==================================================================================================
//
// to compute the total Drho/rho
//
//==================================================================================================
double dDrho_rho_dz_int(double logzp1)
{
    const vars_PDE_def *DEF=&def_PDE_thermalization_Vars;

    double z=exp(logzp1)-1.0;
    double Hz=DEF->C->H(z), Tz=DEF->C->TCMB(z);
    double NH=DEF->C->NH(z);
    double Xp=DEF->C->Xp(z);
    double ZHe=1.0-DEF->C->NHeI(z)/DEF->C->NHe(z);
    double Qdot=0.0, rg=compute_rho_g(Tz);
        
    //if(z<=1.0e+3) return 0;
    
    //############################################################################################
    // BUG fixed 01.03.2016: the convention in cosmology object is Xe(z)=Ne/Nb for some reason...
    //if(DEF->include_Hubble) Qdot+=-1.5*const_kb_mec2*Tz*NH*(1.0+DEF->C->fHe()+DEF->C->Xe(z))*Hz;
    //############################################################################################
    if(DEF->include_Hubble) Qdot+=-1.5*const_kb_mec2*Tz*NH*(1.0+DEF->C->fHe()+DEF->C->Ne(z)/NH)*Hz;

    if(DEF->Te_mode==1) Qdot+=q_dot_annihilation(z, NH, Xp, ZHe, DEF->f_ann);
    
    else if(DEF->Te_mode==2) Qdot+=q_dot_decay(DEF->C->t(z), NH, Xp, ZHe, DEF->f_X, DEF->Gamma_X);
    
    else if(DEF->Te_mode==3) Qdot+=q_dot_delta(DEF->C->t(z),Xp,ZHe,DEF->f_delta,DEF->t_h,DEF->sig_h);

    //else if(DEF->Te_mode==4) Qdot+=q_dot_acoustic(z, Xp, ZHe, Tz, Hz, DEF->nS);
    else if(DEF->Te_mode==4) Qdot+=q_dot_acoustic_CKS(z, 0.05, DEF->nS, DEF->nrun, Hz, Tz);
    
    else if(DEF->Te_mode==5) Qdot+=q_dot_loaded(z, Xp, ZHe, Tz, Hz, DEF->mem_index);

    else if(DEF->Te_mode==6) Qdot=0.0;

    else if(DEF->Te_mode==7) Qdot=q_dot_delta_full_z(z, DEF->f_delta, DEF->z_h, DEF->sig_h, Hz, rg);
    
    return Qdot/Hz/rg;
}

//==================================================================================================
double compute_Drho_rho(double ze, double z)
{
    double xmin=log(1.0+ze), xmax=log(1.0+z);
    double epsrel=1.0e-7, epsabs=1.0e-60, r=0.0;
    
    if(def_PDE_thermalization_Vars.Te_mode==3 || def_PDE_thermalization_Vars.Te_mode==7)
    {
        double dzh=def_PDE_thermalization_Vars.dzh;
        
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h-10.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h-5.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h-2.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h+2.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h+5.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

        xmin=xmax;
        xmax=log( 1.0+max(ze, min(z , def_PDE_thermalization_Vars.z_h+10.0*dzh)) );
        r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);
        
        xmin=xmax;
        xmax=log(1.0+z);
    }
    
    r+=Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDrho_rho_dz_int);

    return r;
}

//==================================================================================================
double dDHz_dz_int(double logzp1)
{
    double dr=dDrho_rho_dz_int(logzp1);
    double z=exp(logzp1)-1.0;
    
    return ((1.0+z)/(1.0+def_PDE_thermalization_Vars.zdum)-1.0)*dr;
}

//==================================================================================================
double compute_DHz_Hz(double ze, double z)
{
    def_PDE_thermalization_Vars.zdum=z;
    
    double Tz=def_PDE_thermalization_Vars.C->TCMB(z);
    double fac=0.5*const_me_gr*compute_rho_g(Tz)/def_PDE_thermalization_Vars.C->rho_tot(z);

    double xmin=log(1.0+ze), xmax=log(1.0+z);
    double epsrel=1.0e-6, epsabs=1.0e-20;
    
    return fac*Integrate_using_Patterson_adaptive(xmin, xmax, epsrel, epsabs, dDHz_dz_int);
}

//==================================================================================================
//
// heating because of energy injection 
//
//==================================================================================================
double compute_heating_term(double z, vars_PDE_def &DEF, double alpha_h_star, double Th_g)
{
    //==========================================================================================
    // here Q_dot the equivalent of q_dot/alpha_h_star/Th_g in 1/sec
    //==========================================================================================
    
    double Q_dot=0.0;
    
    //if(z<=1.0e+3){ DEF.include_Hubble=0; return 0; }
    
    //==========================================================================================
    if(DEF.Te_mode==1) 
        Q_dot=q_dot_annihilation(z, DEF.NH, DEF.Np/DEF.NH, 1.0-DEF.NHeI/DEF.NHe, DEF.f_ann);
    
    //==========================================================================================
    else if(DEF.Te_mode==2) 
        Q_dot=q_dot_decay(DEF.t_cos, DEF.NH, DEF.Np/DEF.NH, 1.0-DEF.NHeI/DEF.NHe, 
                          DEF.f_X, DEF.Gamma_X);
    
    //==========================================================================================
    else if(DEF.Te_mode==3) 
        Q_dot=q_dot_delta(DEF.t_cos, DEF.Np/DEF.NH, 1.0-DEF.NHeI/DEF.NHe, 
                          DEF.f_delta, DEF.t_h, DEF.sig_h);

    //==========================================================================================
    else if(DEF.Te_mode==4) 
        //Q_dot=q_dot_acoustic(z, DEF.Np/DEF.NH, 1.0-DEF.NHeI/DEF.NHe, DEF.Tg, DEF.Hz, DEF.nS);
        Q_dot=q_dot_acoustic_CKS(z, 0.05, DEF.nS, DEF.nrun, DEF.Hz, DEF.Tg);
    
    //==========================================================================================
    else if(DEF.Te_mode==5) 
        Q_dot=q_dot_loaded(z, DEF.Np/DEF.NH, 1.0-DEF.NHeI/DEF.NHe, DEF.Tg, DEF.Hz, DEF.mem_index);
    
    //==========================================================================================
    else if(DEF.Te_mode==6) Q_dot=0.0;

    //==========================================================================================
    else if(DEF.Te_mode==7)
        Q_dot=q_dot_delta_full_z(z, DEF.f_delta, DEF.z_h, DEF.sig_h, DEF.Hz, compute_rho_g(DEF.C->TCMB(z)));

    return Q_dot/alpha_h_star/Th_g;
}

//==================================================================================================
//==================================================================================================



