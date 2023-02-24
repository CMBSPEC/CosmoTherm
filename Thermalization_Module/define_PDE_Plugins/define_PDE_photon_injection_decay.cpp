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

    // analytic integral Drho/rho hard line part
    double frac_hard = 1.0-eps_soft;
    
    // add correction from low frequency tail at x < xmin
    double frac_soft = 1.0-Gamma_JC(4.0-gamma, V.x[0]/xav)/V.inputs.derived.Gamma_norm;
    // add correction from high frequency tail at x > xmax
    frac_soft+= Gamma_JC(4.0-gamma, V.x.back()/xav)/V.inputs.derived.Gamma_norm;
    frac_soft*=eps_soft;
    
    //if(frac_soft>0.1) cout << " soft heating correction: " << frac_soft << endl;
    
    // total heating
    return Drho_rho_g_dt_tot * (frac_hard+frac_soft);
}

//==================================================================================================
//
// cosmic string injection (heating mode = 9)
//
//==================================================================================================

struct Data_cosmic_string
{
    // Conversion is the coefficient of occupation number injection, dn/dt in terms of y = omega/omega_c_coef
    // Note that when computing energy or number injection, we integrate this over d\omega, and so we need
    // an additional conversion factors of omega_c and PI2
    double conversion, TCMB_GeV, omega_c;
};

Data_cosmic_string Normalization_of_dn_x_dz_CS(double z, const vars_PDE_def &V)
{
  // Redshift dependent quantities in natural units
  double tcos = V.cosm->t(z)/const_hbar_GeV;        // Gets cosmic time in units of GeV^{-1}
  double TCMB_GeV = V.cosm->Get_T_CMB_eV(z)/1.0e+9; // Gets temperature in GeV

  double z_eq = V.cosm->get_z_eq();

  double dt_dz_GeV=V.cosm->dt_dz(z)/const_hbar_GeV;

  double Finf = 0.623192;

  // This gives me the input from my parameters file
  double cs_alpha = V.inputs.initial.cs_alpha;
  double gamma_gamma = V.inputs.initial.gamma_gamma;


  double omega_c = V.inputs.derived.omega_c_coef / tcos;


  //double NCoef = cs_alpha*gamma_gamma*PI2/3.0*pow(tcos, -8.0/3.0);     // Numerical coefficient to spectrum with time component
  //double ParamCoef = V.inputs.derived.zeta_rho_CS * V.inputs.derived.zeta_N_CS;  // Parameter dependence on the emission spectrum (also a coefficient)


  double NCoef = cs_alpha*gamma_gamma*PI2/3.0 * pow(tcos, -8.0/3.0) * Finf * pow(omega_c, -11.0/3.0); // Coefficient to be used when doing dimensionless integral over y
  double ParamCoef = V.inputs.derived.zeta_rho_CS * V.inputs.derived.zeta_N_CS;                 // Same here, but no changes to these parameter values between the two procedures

  if(z<=z_eq)
  {
      double t_eq=V.cosm->t(z_eq);
      NCoef *= sqrt(t_eq/tcos);
  }

  Data_cosmic_string r={NCoef * ParamCoef * dt_dz_GeV, TCMB_GeV, omega_c};

  return r;
}

//==================================================================================================
// Get rid of this soon
//double photon_emission_spectrum_cosmic_string(double x, double TCMB_GeV, double omega_c)
//{
//    double omega     = x*TCMB_GeV;     // Defining omega from dim-less x
//    double domega_dx = TCMB_GeV;
//    double r         = omega/omega_c;  // Ratio to make code look cleaner
//
//    double Finf = 0.623192;            // F_{inf} == \Gamma(7/6)*\Gamma(7/3)/\sqrt(pi)
//    double cs_spectrum = Finf*pow(omega, -11.0/3.0)/( 1.0+pow(r, 7.0/6.0) );
//
//    return domega_dx*cs_spectrum ;
//}
//
//==================================================================================================
// Get rid of this soon
//double drho_emission_spectrum_cosmic_string(double lx, void *p)
//{
//  double x=exp(lx);
//  Data_cosmic_string *D =(Data_cosmic_string *) p;
//
//  return pow(x, 4)*photon_emission_spectrum_cosmic_string(x, D->TCMB_GeV, D->omega_c);
//}
//
//====================================================================================================================
//double photon_emission_spectrum_cosmic_string_II(double x, double TCMB_GeV, double omega_c)
//{
//    double omega     = x*TCMB_GeV;     // Defining omega from dim-less x
//    double domega_dx = TCMB_GeV;
//    double r         = omega/omega_c;  // Ratio to make code look cleaner

    // Numerical factors
//    double Finf = 0.623192;            // F_{inf} == \Gamma(7/6)*\Gamma(7/3)/\sqrt(pi)
//    double af = 0.9044;                // Fitting parameters for hypergeo approximation
//    double bf = 0.9871;
//    double gf = 0.0164;
//
//    double cs_spectrum = Finf*pow(omega, -11.0/3.0)/( 1.0+pow( af*r, (7.0/6.0)*bf + gf*log(r) ) );
//
//    return domega_dx*cs_spectrum ;
//}

//====================================================================================================================
// Get rid of this soon
//double compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double xmin)
//{
//    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);
//
//    double xmax=1.0e+3*D.omega_c/D.TCMB_GeV;
//    double lxmin=log(xmin), lxmax=log(xmax);
//    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;
//
//    r=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsrel, epsabs, drho_emission_spectrum_cosmic_string, &D);
//
    //cout << xmin << " " << xmax << " " << r << endl;
//
//    return r*D.conversion/G31_Int_pl;
//}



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
  return pow(PI2, -1.0) * pow(y*D->omega_c, 3.0) * dimLess_photon_emission_spectrum_cosmic_string_II(y, D->TCMB_GeV, D->omega_c);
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
  return pow(PI2, -1.0) * pow(y*D->omega_c, 4.0) * dimLess_photon_emission_spectrum_cosmic_string_II(y, D->TCMB_GeV, D->omega_c);
}

//====================================================================================================================

double dimLess_compute_Drho_rho_cosmic_string(const vars_PDE_def &V, double z, double ymin=1.0e-10, double ymax=1.0e+3)
{
    Data_cosmic_string D=Normalization_of_dn_x_dz_CS(z, V);

    //double ymax = 1.0e+3; // y = omega / omega_c, should integrate 3 OoM above omega_c
    double lymin = log(ymin), lymax = log(ymax);
    double epsrel=1.0e-8, epsabs=1.0e-60, r=0.0;

    r=Integrate_using_Patterson_adaptive(lymin, lymax, epsrel, epsabs, dimLess_drho_emission_spectrum_cosmic_string, &D);


    double rho_CMB_GeV = PI2 * pow(D.TCMB_GeV, 4.0) / 15.0; // CMB energy density in GeV to normalize conversion

    // returns 1/rho_CMB * dQ/dz
    return D.conversion * r / rho_CMB_GeV;
}

//==================================================================================================
// Number injection code (TODO)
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
    double xminy=xmin*D.TCMB_GeV/D.omega_c, xmaxy=xmax*D.TCMB_GeV/D.omega_c;

    double Drho_rho_g_dt = dimLess_compute_Drho_rho_cosmic_string(V, z, 1.0e-10, xminy);
    Drho_rho_g_dt += dimLess_compute_Drho_rho_cosmic_string(V, z, xmaxy, 1.0e+3);
    Drho_rho_g_dt /= V.cosm->dt_dz(z);

    return Drho_rho_g_dt;
}
//==================================================================================================
//==================================================================================================
