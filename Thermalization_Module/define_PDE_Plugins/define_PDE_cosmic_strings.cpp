// Author: Jens Chluba
// Contributors: Bryce Cyr

//==================================================================================================
//
// cosmic string injection (heating mode = 9)
//
//==================================================================================================
void Cosmic_String_pars::set_params()
{
    if(Gmu==0.0) throw_error("Cosmic_String_pars::set_params", "first set inputs", 1);
    
    double lc = 1.31418;      // == ((7/6)*Finf)^{-7/6}, for defining omega_c coefeccieint
    crit_cur = (gamma_grav/gamma_gamma) * pow(Gmu, 1.5) * pow(const_G_GeV, -0.5);
    gamma_tot =  gamma_grav * (1.0+(cur/crit_cur));
    zeta_rho_CS = cur * pow(gamma_tot, -3.0/2.0) / Gmu ;
    zeta_N_CS = cur * pow(gamma_tot, 1.0/3.0) * pow(Gmu, -1.0/6.0);
    omega_c_coef = pow(Gmu, 0.5) / (pow(const_G_GeV, 1.5) * pow(cur, 3.0) * lc * gamma_tot);
    
    Ehigh=10.2;                            // energy [eV] of high energy treatment at z< zion
    zion=(ion_exc_heat ? 3000.0 : zion);
    zlow=(ion_exc_heat ? 200.0  : zlow);   // this is where Lya roughly crosses xmax~150
}

void Cosmic_String_pars::set_params(double Gmu, double cur, double alpha,
                                    double gamma_grav, double gamma_gamma,
                                    bool add_matter_CS, bool ion_exc_heat)
{
    this->Gmu=Gmu;
    this->cur=cur;
    this->alpha=alpha;
    this->gamma_grav=gamma_grav;
    this->gamma_gamma=gamma_gamma;
    this->add_matter_CS=add_matter_CS;
    this->ion_exc_heat=ion_exc_heat;
 
    set_params();
}

//==================================================================================================
// spectral functions Fr and Fm for cosmic string modeling
//==================================================================================================
class CS_spectral_functions
{
private:
    
    double F0;              // high l limit of F_r
    vector<double> lv;
    vector<double> Fv;
    
    int j, npol;
    double y, dy;
    
public:
    
    CS_spectral_functions();
    ~CS_spectral_functions(){ lv.clear(); Fv.clear(); };
    void init(int np=500);

    double Ffunc_m(double l);
    double Ffunc_m_low(double l);
    double Ffunc_m(double la, double lb);

    double Ffunc_high(double l);
    double Ffunc_low(double l);
    double Ffunc_Hyp(double l); // only l<1
    double Ffunc_Int(double l);
    double Ffunc_r(double l);
    
    // approximations
    double Ffunc_asym(double l);
    double Ffunc_fit(double l);
};

CS_spectral_functions::CS_spectral_functions()
{
    F0=0.6231920468113130; // high l limit of F_r
    j=0;
    npol=4;
}

void CS_spectral_functions::init(int np)
{
    init_xarr(1.0e-2, 1.0e+2, lv, np, 1, 0);
    
    Fv=lv;
    for(int il=0; il<(int)lv.size(); il++)
    {
        Fv[il]=log(Ffunc_Int(lv[il]));
        lv[il]=log(lv[il]);
    }
}

double CS_spectral_functions::Ffunc_m_low(double l)
{
    double x=pow(l, 1.0/3.0);
    return 0.75 * pow(x, 4) * (1.0
                               -1.162341315715127619*pow(x, 3)
                               +1.2                 *pow(x, 6)
                               );
}

double CS_spectral_functions::Ffunc_m(double l)
{
    if(l<1.0e-5) return Ffunc_m_low(l);
    
    double x=pow(l, 1.0/3.0);
    return log((1.0+x)/sqrt(1.0-x+x*x))/3.0-x/(1.0+l)+( PI/2.0+atan((x-2.0)/sqrt(3.0)/x) ) / sqrt(3.0);
}

double CS_spectral_functions::Ffunc_m(double la, double lb)
{
    if(la<0.0) throw_error("CS_spectral_functions::Ffunc_m","strange a", 1);
    if(lb<=0.0) throw_error("CS_spectral_functions::Ffunc_m","strange b", 1);
    if(lb<=la) return 0.0;

    if(1.0-la/lb < 1.0e-5)
    {
        double Delta=1.0-la/lb;
        return pow(lb, 4.0/3.0)*Delta/pow(1.0+lb, 2)*( 1.0 + (5.0/6.0-1.0/(1.0+lb))*Delta );
    }
    
    return Ffunc_m(lb)-Ffunc_m(la);
}

double CS_spectral_functions::Ffunc_high(double l)
{
    // accurate at l>100 to better than 10^-7
    return F0*(1.0 + 2.527310815436113/pow(l, 25.0/6.0) - 2.216939311786064/pow(l, 19.0/6.0)
                   + 1.851509754898252/pow(l, 13.0/6.0) - 1.375407246495844/pow(l,  7.0/6.0) );
}

double CS_spectral_functions::Ffunc_low(double l)
{
    // accurate at l<0.01 to better than 10^-7
    return 0.75*pow(l, 4.0/3.0)*(1.0 - 10.0/7.0*l + 7.0/4.0*l*l - 105.0/52.0*l*l*l + 1155.0/512.0*l*l*l*l);
}

double CS_spectral_functions::Ffunc_Hyp(double l)
{
    if(l>=1.0) throw_error("CS_spectral_functions::Ffunc_Hyp","l>=1", 1);
    return 0.75*pow(l, 4.0/3.0)*hyper_geom_2F1(4.0/3.0, 2.5, 7.0/3.0, -l);
}

double dF_r_func(double logl, void *p)
{
    double l=exp(logl);
    return pow(l, 4.0/3.0)/pow(1.0+l, 2.5);
    //return pow(l, 4.0/3.0)/pow(1.0+l, 2);
}

double CS_spectral_functions::Ffunc_Int(double l)
{
    double epsrel=1.0e-6, epsabs=1.0e-100;
    double a=log(1.0e-16), b=log(l);
    double D;
    
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dF_r_func, &D);
}

double CS_spectral_functions::Ffunc_r(double l)
{
    if(l<=0.0) throw_error("CS_spectral_functions::Ffunc_r","strange", 1);
    else if(l<=1.0e-2) return Ffunc_low (l);
    else if(l>=1.0e+2) return Ffunc_high(l);

    // setup tables if not set yet
    if(Fv.size()==0) init(500);
    
    polint_JC(&lv[0], &Fv[0], Fv.size(), log(l), j, npol, &y, &dy);
    
    return exp(y);
}

double CS_spectral_functions::Ffunc_asym(double l)
{
    // Numerical factors
    double lc = 1.3142;
    double y  = lc/l;

    return F0/( 1.0+pow(y, 7.0/6.0) );
}

double CS_spectral_functions::Ffunc_fit(double l)
{
    // Numerical factors
    double af = 0.9044;                // Fitting parameters for hypergeo approximation
    double bf = 0.9871;
    double gf = 0.0164;
    double lc = 1.3142;
    double y  = lc/l;

    return F0/( 1.0+pow( af*y, (7.0/6.0)*bf + gf*log(y) ) );
}

//==================================================================================================
// class for emission spectrum
//==================================================================================================
class CS_emission_spectra
{
private:
    
    bool is_set;
    double beta;
    double lambda, teq, tend;
    double norm_r, norm_m;
    double l_lim_coef;
    vector<int> spline_index;

    CS_spectral_functions CS_func;
    
    double l_lim(double omega, double t){ return l_lim_coef/omega/t; };
    
public:

    CS_emission_spectra();
    ~CS_emission_spectra(){};
    
    void set_params(Cosmic_String_pars &CS, double teqv);
    void show();
    
    double dn_dt_r(double omega, double t);
    double dn_dt_m(double omega, double t);
    
    void output_spectra(string fname);
    double xabs(double z);
};

//==================================================================================================
CS_emission_spectra::CS_emission_spectra()
{
    is_set=0;
    string fname=(string)THERMALIZEPATH+"./Thermalization_Module/define_PDE_Plugins/Data/Xmin.dat";

    load_data_from_file(fname, 2, spline_index, 0, 0, 0);
}

//==================================================================================================
void CS_emission_spectra::set_params(Cosmic_String_pars &CS, double teqv)
{
    double beta = CS.beta;
    double Gmu  = CS.Gmu;
    double Ic   = CS.cur;
    double alp  = CS.alpha;
    double G_g  = CS.gamma_gamma;
    double G_t  = CS.gamma_tot;
    
    lambda=G_t*Gmu/beta;
    teq=teqv;
    tend=teq*(1.0+lambda)/lambda;
    
    norm_r=PI2*alp*G_g/3.0            * Ic*Ic * pow(1.0+lambda, 1.5)/pow(G_t*Gmu, 7.0/6.0);
    norm_m=PI2*alp*G_g/3.0/sqrt(beta) * Ic*Ic *    (1.0+lambda)     /pow(G_t*Gmu, 2.0/3.0);
    
    l_lim_coef=pow(Gmu/const_G_GeV, 1.5)/pow(Ic, 3)/(G_t*Gmu);
    
    is_set=1;

    //show();
    
    return;
}

void CS_emission_spectra::show()
{
    cout << " CS_emission_spectra::show:" << endl;
    cout << " lambda = " << lambda << " beta   = " << beta << endl;
    cout << " teq    = " << teq    << " tend   = " << tend << endl;
    cout << " norm_r = " << norm_r << " norm_m = " << norm_m << endl;
    cout << " l_lim_coef = " << l_lim_coef << " is_set = " << is_set << endl;

    return;
}

//==================================================================================================
double CS_emission_spectra::dn_dt_r(double omega, double t)
{
    if(!is_set) throw_error("CS_emission_spectra::dn_dt_r", "set parameters!", 1);
    
    // comment: omega and t in GeV
    double Fr=0.0;
    if(t<=teq)       Fr=CS_func.Ffunc_r( min(tend/teq-1.0, l_lim(omega, t)) );
    else if(t<=tend) Fr=CS_func.Ffunc_r( min(tend/t  -1.0, l_lim(omega, t)) ) * sqrt(teq/t);
        
    // these reproduce the previous spectra
    //double Fr=CS_func.Ffunc_fit ( min(tend/teq-1.0, l_lim(omega, t)) ) * sqrt( teq/max(t, teq) );
    //double Fr=CS_func.Ffunc_asym( min(tend/teq-1.0, l_lim(omega, t)) ) * sqrt( teq/max(t, teq) );

    return norm_r/pow(t, 8.0/3.0)*Fr/pow(omega, 11.0/3.0);
}

//==================================================================================================
double CS_emission_spectra::dn_dt_m(double omega, double t)
{
    if(!is_set) throw_error("CS_emission_spectra::dn_dt_r", "set parameters!", 1);

    // comment: omega and t in GeV
    double Fm=0.0;
    if(tend < t)     Fm=CS_func.Ffunc_m( 0.0       , min(tend/teq-1.0, l_lim(omega, t)) );
    else if(teq < t) Fm=CS_func.Ffunc_m( tend/t-1.0, min(tend/teq-1.0, l_lim(omega, t)) );
        
    return norm_m/pow(t, 8.0/3.0)*Fm/pow(omega, 11.0/3.0);
}

//==================================================================================================
void CS_emission_spectra::output_spectra(string fname)
{
    //init_xarr(1.0e-2, 1.0e+2, lv, np, 1, 0);
    return;
}

//==================================================================================================
double CS_emission_spectra::xabs(double z)
{
    if(z>=1.0e+6)
        return 8.6e-3 * sqrt( (1.0+z)/(2.0e+6) ) * sqrt( 1.0 + pow((1.0+z)/(3.8e+5), -2.344) );

    return exp(calc_spline_JC(log(max(0.02, z)), spline_index[0], "CS_emission_spectra::xabs"));
}

//==================================================================================================
// global info for emission spectra
//==================================================================================================
CS_emission_spectra CS_dndt;

//==================================================================================================
// integrals over spectrum
//==================================================================================================
struct CS_integration_data
{
    double t_cos_GeV;
    double omega_abs;
    double conversion;
    bool add_matter_CS;
};

//==================================================================================================
double Cosmic_Strings_xabs(double z){ return CS_dndt.xabs(z); }

//==================================================================================================
double dN_cosmic_string(double lomega, void *p)
{
    CS_integration_data *D =(CS_integration_data *) p;
    double omega=exp(lomega), dndt;
    
    dndt =CS_dndt.dn_dt_r(omega, D->t_cos_GeV);
    if(D->add_matter_CS) dndt+=CS_dndt.dn_dt_m(omega, D->t_cos_GeV);

    // int w^2 f(w) dw == int wc * w^2 f(y*wc) dy == int w^3 * f(w) d ln y
    // factor of 2 * 4 pi / (2 pi)^3 == 1/pi^2 from angle integral
    return D->conversion/PI2 * pow(omega, 3.0) * dndt * exp(-D->omega_abs/omega);
    //return D->conversion/PI2 * pow(omega, 3.0) * dndt;
}

double compute_DN_N_cosmic_string(const vars_PDE_def &V, double z, double xmax)
{
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    CS_dndt.set_params(CSpars, V.cosm->get_t_eq()/const_hbar_GeV);

    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double dt_dz_GeV = V.cosm->dt_dz(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    // CMB number density in GeV to normalize conversion
    double N_CMB_GeV = G21_Int_pl * pow(TCMB_GeV, 3.0) / PI2;
    double xabs = CS_dndt.xabs(z);

    CS_integration_data D{t_cos_GeV, xabs*TCMB_GeV, dt_dz_GeV/N_CMB_GeV, CSpars.add_matter_CS};

    // for high currents, omega_c << xabs. In this regime, one has to integrate much beyond
    double a = log(xabs*TCMB_GeV/100.0), b = log(max(150.0, xmax)*TCMB_GeV);
    //double a = log(xabs*TCMB_GeV), b = log(max(150.0, xmax)*TCMB_GeV);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    // returns 1/N_CMB * dN/dz
    r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dN_cosmic_string, &D);

    return r;
}

//==================================================================================================
double drho_cosmic_string(double lomega, void *p)
{
    CS_integration_data *D =(CS_integration_data *) p;
    double omega=exp(lomega), dndt;
    
    dndt =CS_dndt.dn_dt_r(omega, D->t_cos_GeV);
    if(D->add_matter_CS) dndt+=CS_dndt.dn_dt_m(omega, D->t_cos_GeV);

    // int w^3 f(w) dw == int wc * w^3 f(y*wc) dy == int w^4 * f(w) d ln y
    // factor of 2 * 4 pi / (2 pi)^3 == 1/pi^2 from angle integral
    return D->conversion/PI2 * pow(omega, 4.0) * dndt;
}

double compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double xmin, double xmax)
{
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    CS_dndt.set_params(CSpars, V.cosm->get_t_eq()/const_hbar_GeV);

    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double dt_dz_GeV = V.cosm->dt_dz(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    // CMB energy density in GeV to normalize conversion
    double rho_CMB_GeV = PI2 * pow(TCMB_GeV, 4.0) / 15.0;

    CS_integration_data D{t_cos_GeV, 0.0, dt_dz_GeV/rho_CMB_GeV, CSpars.add_matter_CS};

    double a = log(xmin*TCMB_GeV), b = log(xmax*TCMB_GeV); // gives ln omega
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    // returns 1/rho_CMB * dQ/dz
    r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, drho_cosmic_string, &D);

    return r;
}

//==================================================================================================
// occupation number injection code
//==================================================================================================
void add_photon_injection_cosmic_string(double z, const vars_PDE_def &V, vector<double> &Di)
{
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    //CSpars.show();
    CS_dndt.set_params(CSpars, V.cosm->get_t_eq()/const_hbar_GeV);
    
    double t_cos_GeV = V.t_cos /const_hbar_GeV;
    double dt_dz_GeV = V.dt_dz/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double xLya=CSpars.Ehigh*1.0e-9/TCMB_GeV;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        // stop adding emission where the effective treatment is being done
        if(z<=CSpars.zion && V.x[k]>=xLya) break;
            
        double omega=V.x[k]*TCMB_GeV;

        Di[k] += dt_dz_GeV * CS_dndt.dn_dt_r(omega, t_cos_GeV);
        if(CSpars.add_matter_CS) Di[k] += dt_dz_GeV * CS_dndt.dn_dt_m(omega, t_cos_GeV);
    }

    return;
}

//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    // computes the total energy injection over the full spectrum
    double t_cos_GeV = V.cosm->t(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c   = V.inputs.initial.CSpars.omega_c(t_cos_GeV), x2y=TCMB_GeV/omega_c;

    double ylow=V.cosm->omega_Plasma_eV(z)*1.0e-9/omega_c; // 1.0e-10;
    double Drho_rho_g_dz = compute_Drho_rho_cosmic_string(V, z, ylow/x2y, 1.0e+5/x2y);

    return Drho_rho_g_dz / V.cosm->dt_dz(z);
}

double compute_heating_term_cosmic_string_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    // computes the partial energy injection from parts of the spectrum outside of domain
    if(V.x.size()==0) return compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(z, V);

    // analytic integral Drho/rho
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    double t_cos_GeV = V.cosm->t(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c   = CSpars.omega_c(t_cos_GeV), x2y=TCMB_GeV/omega_c;
    double xmin=V.x[0], xmax=V.x.back(), ymax=xmax*x2y;
    double ylow=V.cosm->omega_Plasma_eV(z)*1.0e-9/omega_c; // 1.0e-10;
    double yLya=CSpars.Ehigh*1.0e-9/omega_c, Drho_rho_g_dz=0.0;

    //---------------------------------------------------------------------------------------
    // heating from part x < xmin << xLya
    //---------------------------------------------------------------------------------------
    if(V.runflags.include_H_DCBR)
        Drho_rho_g_dz += compute_Drho_rho_cosmic_string(V, z, min(ylow/x2y, xmin), xmin);
    
    //---------------------------------------------------------------------------------------
    // treatment of part xmax < x < xLya [only active for a short time when xmax < xLya]
    // at z<=CSpars.zlow we assume there is no deposition anymore
    //---------------------------------------------------------------------------------------
    if(CSpars.zlow < z && ymax<yLya)
        Drho_rho_g_dz += compute_Drho_rho_cosmic_string(V, z, ymax/x2y, yLya/x2y);

    //---------------------------------------------------------------------------------------
    // treatment of part x > xLya [for ion_exc_heat=1, hnu > 10.2 eV is neglected here]
    // At z<=CSpars.zion, the energy will be used in ionization/excitation/heating module
    // and no photons are being added to the spectrum directly.
    //---------------------------------------------------------------------------------------
    // BUG FIXED [JC, 14.03.2024] --> some double-counting of energy
    //if(z>CSpars.zion)
    //    Drho_rho_g_dz += compute_Drho_rho_cosmic_string(V, z, yLya/x2y, 1.0e+5/x2y);
    if(z>CSpars.zion && max(ymax, yLya)<1.0e+5)
        Drho_rho_g_dz += compute_Drho_rho_cosmic_string(V, z, max(ymax, yLya)/x2y, 1.0e+5/x2y);

    return Drho_rho_g_dz / V.cosm->dt_dz(z);
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{
    Cosmic_String_pars CSpars=V.inputs.initial.CSpars;
    double t_cos_GeV = V.cosm->t(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c   = CSpars.omega_c(t_cos_GeV), x2y=TCMB_GeV/omega_c;
    double yLya=CSpars.Ehigh*1.0e-9/omega_c, Drho_rho_g_dz;

    //---------------------------------------------------------------------------------------
    // treatment of part x >= xLya. At z<=CSpars.zion, no photons explicitly added to Dn and
    // all the energy is taken into the ionization/excitation/heating module
    //---------------------------------------------------------------------------------------
    // BUG FIXED [JC, 14.03.2024] --> some omission of energy
    //if(z<=CSpars.zion) Drho_rho_g_dz = compute_Drho_rho_cosmic_string(V, z, yLya, 1.0e+5/x2y);
    if(z<=CSpars.zion && yLya<1.0e+5)
        Drho_rho_g_dz = compute_Drho_rho_cosmic_string(V, z, yLya/x2y, 1.0e+5/x2y);
    else Drho_rho_g_dz= 0.0;
    
    return Drho_rho_g_dz;
}

//==================================================================================================
//==================================================================================================
