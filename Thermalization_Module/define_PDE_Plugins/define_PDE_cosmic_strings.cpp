//==================================================================================================
//
// cosmic string injection (heating mode = 9)
//
//==================================================================================================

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
    double Ffunc_m(double la, double lb);

    double Ffunc_high(double l);
    double Ffunc_low(double l);
    double Ffunc_Hyp(double l); // only l<1
    double Ffunc_Int(double l);
    double Ffunc_r(double l);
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

double CS_spectral_functions::Ffunc_m(double l)
{
    double x=pow(l, 1.0/3.0);
    return log((1.0+x)/sqrt(1.0-x+x*x))/3.0-x/(1.0+l)+( PI/2.0+atan((x-2.0)/sqrt(3.0)/x) ) / sqrt(3.0);
}

double CS_spectral_functions::Ffunc_m(double la, double lb)
{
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
    if(l<0.0) throw_error("CS_spectral_functions::Ffunc_r","strange", 1);
    else if(l<=1.0e-2) return Ffunc_low (l);
    else if(l>=1.0e+2) return Ffunc_high(l);

    // setup tables if not set yet
    if(Fv.size()==0) init(500);
    
    polint_JC(&lv[0], &Fv[0], Fv.size(), log(l), j, npol, &y, &dy);
    
    return exp(y);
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

    CS_spectral_functions CS_func;
    
    double l_lim(double omega, double t){ return l_lim_coef/omega/t; };
    
public:

    CS_emission_spectra(){ is_set=0; };
    ~CS_emission_spectra(){};
    
    void set_params(double Ic, double Gmu, double alpha,
                    double Gamma_gamma, double Gamma_tot,
                    double teqv);
    
    double dn_dt_r(double omega, double t);
    double dn_dt_m(double omega, double t);
    
    void output_spectra(string fname);
};

//==================================================================================================
void CS_emission_spectra::set_params(double Ic, double Gmu, double alpha,
                                     double Gamma_gamma, double Gamma_tot,
                                     double teqv)
{
    beta = 0.1;
    lambda=Gamma_tot*Gmu/beta;
    teq=teqv;
    tend=teq*(1.0+lambda)/lambda;
    
    norm_r=PI2*alpha*Gamma_gamma/3.0            * Ic*Ic/pow(Gamma_tot*Gmu, 7.0/6.0) * pow(1.0+lambda, 1.5);
    norm_m=PI2*alpha*Gamma_gamma/3.0/sqrt(beta) * Ic*Ic/pow(Gamma_tot*Gmu, 2.0    ) *    (1.0+lambda);
    
    l_lim_coef=pow(Gmu/const_G_GeV, 1.5)/pow(Ic, 3)/(Gamma_tot*Gmu);
    
    is_set=1;
    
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
        
    return norm_r/pow(t, 8.0/3.0)*Fr/pow(omega, 11.0/3.0);
}

//==================================================================================================
double CS_emission_spectra::dn_dt_m(double omega, double t)
{
    if(!is_set) throw_error("CS_emission_spectra::dn_dt_r", "set parameters!", 1);

    // comment: omega and t in GeV
    double Fm=0.0;
    if(tend < t)     Fm=CS_func.Ffunc_m( tend/t-1.0, min(tend/teq-1.0, l_lim(omega, t)) );
    else if(teq < t) Fm=CS_func.Ffunc_m( 0.0       , min(tend/teq-1.0, l_lim(omega, t)) );
        
    return norm_m/pow(t, 8.0/3.0)*Fm/pow(omega, 11.0/3.0);
}

//==================================================================================================
void CS_emission_spectra::output_spectra(string fname)
{
    //init_xarr(1.0e-2, 1.0e+2, lv, np, 1, 0);
    return;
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
};

//==================================================================================================
double dN_emission_spectrum_cosmic_string(double lomega, void *p)
{
    CS_integration_data *D =(CS_integration_data *) p;
    double omega=exp(lomega), dndt;
    
    dndt =CS_dndt.dn_dt_r(omega, D->t_cos_GeV);
    //dndt+=CS_dndt.dn_dt_m(omega, D->t_cos_GeV);

    // int w^2 f(w) dw == int wc * w^2 f(y*wc) dy == int w^3 * f(w) d ln y
    return pow(omega, 3.0) * dndt * exp(-D->omega_abs/omega);
}

double compute_DN_N_cosmic_string(const vars_PDE_def &V, double z, double xmax)
{
    CS_dndt.set_params(V.inputs.initial.cur, V.inputs.initial.Gmu, V.inputs.initial.cs_alpha,
                       V.inputs.initial.gamma_gamma, V.inputs.derived.gamma_tot,
                       V.cosm->get_t_eq()/const_hbar_GeV);

    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double dt_dz_GeV = V.cosm->dt_dz(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double xcrit =  8.6e-3 * sqrt( (1.0+z)/(2.0e+6) ) * sqrt( 1.0 + pow((1.0+z)/(3.8e+5), -2.344) );

    CS_integration_data D{t_cos_GeV, xcrit*TCMB_GeV};

    double a = log(xcrit*TCMB_GeV/100.0), b = log(xmax*TCMB_GeV);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, dN_emission_spectrum_cosmic_string, &D);
    r/=PI2; // factor of 2 * 4 pi / (2 pi)^3 == 1/pi^2 from angle integral

    double N_CMB_GeV = G21_Int_pl * pow(TCMB_GeV, 3.0) / PI2; // CMB number density in GeV to normalize conversion

    // returns 1/N_CMB * dN/dz
    return dt_dz_GeV * r / N_CMB_GeV;
}

//==================================================================================================
double drho_emission_spectrum_cosmic_string(double lomega, void *p)
{
    CS_integration_data *D =(CS_integration_data *) p;
    double omega=exp(lomega), dndt;
    
    dndt =CS_dndt.dn_dt_r(omega, D->t_cos_GeV);
    //dndt+=CS_dndt.dn_dt_m(omega, D->t_cos_GeV);

    // int w^3 f(w) dw == int wc * w^3 f(y*wc) dy == int w^4 * f(w) d ln y
    return pow(omega, 4.0) * dndt;
}

double compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double xmin, double xmax)
{
    CS_dndt.set_params(V.inputs.initial.cur, V.inputs.initial.Gmu, V.inputs.initial.cs_alpha,
                       V.inputs.initial.gamma_gamma, V.inputs.derived.gamma_tot,
                       V.cosm->get_t_eq()/const_hbar_GeV);

    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double dt_dz_GeV = V.cosm->dt_dz(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    
    CS_integration_data D{t_cos_GeV, 0.0};

    double a = log(xmin*TCMB_GeV), b = log(xmax*TCMB_GeV);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, drho_emission_spectrum_cosmic_string, &D);
    r/=PI2; // factor of 2 * 4 pi / (2 pi)^3 == 1/pi^2 from angle integral

    double rho_CMB_GeV = PI2 * pow(TCMB_GeV, 4.0) / 15.0; // CMB energy density in GeV to normalize conversion

    // returns 1/rho_CMB * dQ/dz
    return dt_dz_GeV * r / rho_CMB_GeV;
}

//==================================================================================================
// Number injection code
//==================================================================================================
void add_photon_injection_cosmic_string_new(double z, const vars_PDE_def &V, vector<double> &Di)
{
    CS_dndt.set_params(V.inputs.initial.cur, V.inputs.initial.Gmu, V.inputs.initial.cs_alpha,
                       V.inputs.initial.gamma_gamma, V.inputs.derived.gamma_tot,
                       V.cosm->get_t_eq()/const_hbar_GeV);
    
    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double dt_dz_GeV = V.cosm->dt_dz(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double omega=V.x[k]*TCMB_GeV;

        Di[k] += dt_dz_GeV * CS_dndt.dn_dt_r(omega, t_cos_GeV);
    }

    return;
}

//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dt_tot_new(double z, const vars_PDE_def &V)
{
    // computes the total energy injection over the full spectrum
    double t_cos_GeV = V.cosm->t(z)    /const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c = V.inputs.derived.omega_c_coef / t_cos_GeV;

    double Drho_rho_g_dz = compute_Drho_rho_cosmic_string(V, z, 1.0e-12, 1.0e+5*omega_c/TCMB_GeV);

    return Drho_rho_g_dz / V.cosm->dt_dz(z);
}

double compute_heating_term_cosmic_string_Drho_rho_g_dt_new(double z, const vars_PDE_def &V)
{
    // computes the partial energy injection from parts of the spectrum outside of domain
    if(V.x.size()==0) return compute_heating_term_cosmic_string_Drho_rho_g_dt_tot_new(z, V);

    // analytic integral Drho/rho
    double t_cos_GeV = V.cosm->t(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c = V.inputs.derived.omega_c_coef/t_cos_GeV, x2y=TCMB_GeV/omega_c;
    double xmin=V.x[0], xmax=V.x.back(), ymax=xmax*x2y;

    // heating from part x<xmin
    double Drho_rho_g_dz = compute_Drho_rho_cosmic_string(V, z, 1.0e-12, xmin);
    
    // treatment of part x>xmax [for include_high=1 only up to 10.2 eV is integrated here]
    double ylim=max(ymax, (V.inputs.initial.ion_exc_heat ? 10.2*1.0e-9/omega_c : 1.0e+5));
    Drho_rho_g_dz += compute_Drho_rho_cosmic_string(V, z, xmax, ylim/x2y);

    return Drho_rho_g_dz / V.cosm->dt_dz(z);
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dz_high_new(double z, const vars_PDE_def &V)
{
    double t_cos_GeV = V.cosm->t(z)/const_hbar_GeV;
    double TCMB_GeV  = V.cosm->Get_T_CMB_eV(z)/1.0e+9;
    double omega_c = V.inputs.derived.omega_c_coef/t_cos_GeV, x2y=TCMB_GeV/omega_c;
    double xmax=V.x.back(), ymax=xmax*x2y;

    // treatment of part x>xmax [for include_high=1 only up to 10.2 eV is integrated here]
    double ylim=max(ymax, (V.inputs.initial.ion_exc_heat ? 10.2*1.0e-9/omega_c : 1.0e+5));
    double Drho_rho_g_dz=compute_Drho_rho_cosmic_string(V, z, ylim/x2y, 1.0e+5/x2y);

    return Drho_rho_g_dz;
}

//==================================================================================================
// old data structures
//==================================================================================================
struct Data_cosmic_string
{
    // Conversion is the coefficient of occupation number injection, dn/dt in terms of
    // y = omega/omega_c_coef. Note that when computing energy or number injection, we
    // integrate this over d\omega, and so we need an additional conversion factors of
    // omega_c and PI2
    double conversion, TCMB_GeV, omega_c;
};

Data_cosmic_string Normalization_of_dn_x_dz_CS(double z, const vars_PDE_def &V)
{
    // Redshift dependent quantities in natural units
    double tcos     = V.cosm->t(z)/const_hbar_GeV;    // Gets cosmic time in units of GeV^{-1}
    double TCMB_GeV = V.cosm->Get_T_CMB_eV(z)/1.0e+9; // Gets temperature in GeV

    double z_eq = V.cosm->get_z_eq();

    double dt_dz_GeV=V.cosm->dt_dz(z)/const_hbar_GeV;

    double Finf = 0.623192;

    // This gives me the input from my parameters file
    double cs_alpha = V.inputs.initial.cs_alpha;
    double gamma_gamma = V.inputs.initial.gamma_gamma;

    double omega_c = V.inputs.derived.omega_c_coef / tcos;

    // TODO: remove
    //double NCoef = cs_alpha*gamma_gamma*PI2/3.0*pow(tcos, -8.0/3.0);     // Numerical coefficient to spectrum with time component
    //double ParamCoef = V.inputs.derived.zeta_rho_CS * V.inputs.derived.zeta_N_CS;  // Parameter dependence on the emission spectrum (also a coefficient)

    // Coefficient to be used when doing dimensionless integral over y
    double NCoef = cs_alpha*gamma_gamma*PI2/3.0 * pow(tcos, -8.0/3.0) * Finf * pow(omega_c, -11.0/3.0);
    // Same here, but no changes to these parameter values between the two procedures
    double ParamCoef = V.inputs.derived.zeta_rho_CS * V.inputs.derived.zeta_N_CS;

    if(z<=z_eq)
    {
        double t_eq=V.cosm->t(z_eq)/const_hbar_GeV;
        NCoef *= sqrt(t_eq/tcos);
    }

    Data_cosmic_string r={NCoef * ParamCoef * dt_dz_GeV, TCMB_GeV, omega_c};

    return r;
}

//====================================================================================================================
// DImensionless version of the integration
//====================================================================================================================
double dimLess_photon_emission_spectrum_cosmic_string(double y, double TCMB_GeV, double omega_c)
{

    double cs_spectrum = pow(y, -11.0/3.0)/( 1.0+pow(y, (7.0/6.0)) );

    //return domega_dx*cs_spectrum ;
    return cs_spectrum;
}

//====================================================================================================================
double dimLess_photon_emission_spectrum_cosmic_string_II(double y, double TCMB_GeV, double omega_c)
{
    // Numerical factors
    double af = 0.9044;                // Fitting parameters for hypergeo approximation
    double bf = 0.9871;
    double gf = 0.0164;

    double cs_spectrum = pow(y, -11.0/3.0)/( 1.0+pow( af*y, (7.0/6.0)*bf + gf*log(y) ) );

    //return domega_dx*cs_spectrum ;
    return cs_spectrum;
}

//====================================================================================================================
double dimLess_dN_emission_spectrum_cosmic_string(double ly, void *p)
{
    double y=exp(ly);
    Data_cosmic_string *D =(Data_cosmic_string *) p;

    // Integral to be done. Integral is over d omega, so to convert to y we do omega = y*omega_c
    return pow(y*D->omega_c, 3.0)/PI2 * dimLess_photon_emission_spectrum_cosmic_string_II(y, D->TCMB_GeV, D->omega_c);
}

//====================================================================================================================
double dimLess_compute_DN_N_cosmic_string(const vars_PDE_def &V, double z)
{
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);

    double ymax = 1.0e+3; // y = omega / omega_c, should integrate 3 OoM above omega_c
    double lymax = log(ymax);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    // Note - We can't freely choose ymin as it causes the number of produced photons to blow up
    // Therefore, we take a hard cutoff at the DC frequency given by x_crit, and use it to set ymin internally
    // Improvements could be made if we modulate the integral with an exponential factor in the future
    double x_crit =  8.6e-3 * pow((1+z)/(2.0e+6), 1.0/2.0) * pow(1 + pow((1+z)/(3.8e+5), -2.344), 1.0/2.0);

    double ymin = x_crit*D.TCMB_GeV/D.omega_c;
    double lymin = log(ymin);

    r=Integrate_using_Patterson_adaptive(lymin, lymax, epsrel, epsabs, dimLess_dN_emission_spectrum_cosmic_string, &D);

    double N_CMB_GeV = G21_Int_pl * pow(D.TCMB_GeV, 3.0) / PI2; // CMB number density in GeV to normalize conversion

    // returns 1/N_CMB * dN/dz
    return D.conversion * r / N_CMB_GeV;
}

//====================================================================================================================
double dimLess_drho_emission_spectrum_cosmic_string(double ly, void *p)
{
    double y=exp(ly);
    Data_cosmic_string *D =(Data_cosmic_string *) p;

    // Integral to be done. Integral is over d omega, so to convert to y we do omega = y*omega_c
    return pow(y*D->omega_c, 4.0)/PI2 * dimLess_photon_emission_spectrum_cosmic_string_II(y, D->TCMB_GeV, D->omega_c);
}

//====================================================================================================================
double dimLess_compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double ymin=1.0e-10, double ymax=1.0e+5)
{
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);

    double lymin = log(ymin), lymax = log(ymax);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    r=Integrate_using_Patterson_adaptive(lymin, lymax, epsrel, epsabs, dimLess_drho_emission_spectrum_cosmic_string, &D);

    double rho_CMB_GeV = PI2 * pow(D.TCMB_GeV, 4.0) / 15.0; // CMB energy density in GeV to normalize conversion

    // returns 1/rho_CMB * dQ/dz
    return D.conversion * r / rho_CMB_GeV;
}

//==================================================================================================
// Number injection code
//==================================================================================================
void add_photon_injection_cosmic_string(double z, const vars_PDE_def &V, vector<double> &Di)
{
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);
    //double domega_dx = D.TCMB_GeV;

#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];

        // Conversion from x to y
        double y=x*D.TCMB_GeV/D.omega_c;

        Di[k] += D.conversion * dimLess_photon_emission_spectrum_cosmic_string_II(y, D.TCMB_GeV, D.omega_c); // * domega_dx;?

        // Spectrum (NEED TO CHANGE WITH NEW DIMLESS INTEGRATION)
        //Di[k]+= D.conversion*photon_emission_spectrum_cosmic_string(x, D.TCMB_GeV, D.omega_c);
    }

    return;
}

//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    // analytic integral Drho/rho, I think this works and matches what we need to do for the dimLess integral
    // What is difference between tot vs non-tot?
    double Drho_rho_g_dt = dimLess_compute_Drho_rho_cosmic_string(V, z) / V.cosm->dt_dz(z);
    //double Drho_rho_g_dt = compute_Drho_rho_cosmic_string(V, z, 1.0e+1) / V.cosm->dt_dz(z);

    return Drho_rho_g_dt;
}

double compute_heating_term_cosmic_string_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    if(V.x.size()==0) return compute_heating_term_cosmic_string_Drho_rho_g_dt_tot(z, V);

    // analytic integral Drho/rho
    //double Drho_rho_g_dt = compute_Drho_rho_cosmic_string(V, z, 150.0) / V.cosm->dt_dz(z);
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);
    double xmin=V.x[0], xmax=V.x.back();
    double ymin=xmin*D.TCMB_GeV/D.omega_c, ymax=xmax*D.TCMB_GeV/D.omega_c;

    // heating from part x<xmin
    double Drho_rho_g_dt = dimLess_compute_Drho_rho_cosmic_string(V, z, 1.0e-10, ymin);
    
    // treatment of part x>xmax [for include_high=1 only up to 10.2 eV is integrated here]
    double ylim=max(ymax, (V.inputs.initial.ion_exc_heat ? 10.2*1.0e-9/D.omega_c : 1.0e+5));
    Drho_rho_g_dt += dimLess_compute_Drho_rho_cosmic_string(V, z, ymax, ylim);
    Drho_rho_g_dt /= V.cosm->dt_dz(z);

    return Drho_rho_g_dt;
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_heating_term_cosmic_string_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{
    // analytic integral Drho/rho at omega > 10.2 eV
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);
    // maximum between Ly-a and xmax energy
    double ymax=V.x.back()*D.TCMB_GeV/D.omega_c;
    
    // treatment of part x>xmax [for include_high=1 only up to 10.2 eV is integrated here]
    double ylim=max(ymax, (V.inputs.initial.ion_exc_heat ? 10.2*1.0e-9/D.omega_c : 1.0e+5));
    double Drho_rho_g_dz = dimLess_compute_Drho_rho_cosmic_string(V, z, ylim, 1.0e+5);

    //cout << z << " " << Drho_rho_g_dz << endl;
    
    return Drho_rho_g_dz;
}

//==================================================================================================
//==================================================================================================
