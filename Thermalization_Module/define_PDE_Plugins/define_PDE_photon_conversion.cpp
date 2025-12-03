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
#include <gsl/gsl_sf_bessel.h>

//==================================================================================================
double P1_dark_photon(double zcon, double m_X, double eps_X, Cosmos &cosm) //single conversion, no frequency dependence
{
    double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(zcon);
    double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon)/(m_X*m_X), -1) ); // | d ln omega^2 / dz |^-1 at resonance
                                                                                // using that at resonance omega = m_gamma (z_con) = m_X

    return PI*pow(m_X * eps_X, 2)/T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );
}

double P1_dark_photon(double zcon, double m_X, double eps_X, double x_val, Cosmos &cosm) // multiple conversion, frequency dependent
{
    double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(zcon); //CMB temperature at conversion redshift in eV
    double omega_eV = x_val*T_z_con_eV;
    double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon, omega_eV)/(m_X*m_X), -1) );

    return PI*pow(m_X * eps_X, 2)/T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );
}

//==================================================================================================
double P1_axion(double zcon, double m_X, double eps_X, Cosmos &cosm)
{
    double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(zcon);
    double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon)/(m_X*m_X), -1) );
    double unit_fac=1.95e-30; // eV for ga B == 10^-10 GeV^-1 nG

    return PI*pow(eps_X*unit_fac*pow(1.0+zcon, 2)/m_X, 2)*T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );
}

double P1_axion(double zcon, double m_X, double eps_X, double x_val, Cosmos &cosm)
{
    double H_z_con_eV = cosm.H(zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(zcon);
    double omega_eV = x_val*T_z_con_eV;
    double adiab_val  = fabs( pow( cosm.dm2_gamma_eV_dz(zcon, omega_eV)/(m_X*m_X), -1) );
    double unit_fac=1.95e-30; // eV for ga B == 10^-10 GeV^-1 nG

    return PI*pow(eps_X*unit_fac*pow(1.0+zcon, 2)/m_X, 2)*T_z_con_eV * adiab_val/( H_z_con_eV*(1.0+zcon) );
}

//--------------------------------------------------------------------------------------------------
double eps_crit_oscillations(double m_X, double x_val, Cosmos &cosm)
{
    double zcon=cosm.m_X_to_zcon(m_X);
    double T_z_con_eV = cosm.Get_T_CMB_eV(zcon);
    double unit_fac=1.95e-30; // eV for ga B == 10^-10 GeV^-1 nG

    return pow(m_X/( unit_fac*pow(1.0+zcon, 2) ), 2)/(2.0*x_val*T_z_con_eV);
}

//==================================================================================================
double convert_gamma_to_eps(double gamma, double zcon, double m_X, Cosmos &cosm, string con_case)
{
    if(con_case=="dark-photon") return sqrt(gamma/P1_dark_photon(zcon, m_X, 1.0, cosm));
    if(con_case=="axion") return sqrt(gamma/P1_axion(zcon, m_X, 1.0, cosm));
    else throw_error("convert_gamma_to_eps", "case unknown", 3);

    return 0.0;
}

//==================================================================================================
void Photon_Conversion_pars::set_params(double zcon, Cosmos &cosm)
{
    if(eps_X==0.0 && m_X==0.0)
        throw_error("Photon_Conversion_pars::set_params", "first set main inputs", 1);
    
    // uses the m_X + eps setup (always valid)
    if(con_case=="dark-photon")
    {
        P1 = P1_dark_photon(zcon, m_X, eps_X, cosm);
    }
    else if(con_case=="axion")
    {
        P1 = P1_axion(zcon, m_X, eps_X, cosm);
    }
    else throw_error("Photon_Conversion_pars::set_params", "case unknown", 3);
    
    DT_TCMB=DTin_TCMB();
    DTN_Tin=DT_N_Tin ();

    Drho_rho=Drho_rho_int(1.0+DT_TCMB);
    DN_N    =DN_N_int    (1.0+DT_TCMB);

    // checking some of the derived properties and functions
    //double Dr=Drho_rho_int(1.0+DT_TCMB);
    //cout << Drho_rho << " " << Dr << " " << Drho_rho_int(1.0-Dr/4.0) << endl;
    //cout << DT_TCMB << " " << -Dr/4.0 << endl;
    //exit(0);
    
    // correct P1_in using proper initial temperature
    // P1/x == P1 / (Tin_TCMB xin) --> P1_in = P1 / Tin_TCMB == P1 / (1+DT_TCMB)
    if(con_case=="dark-photon") P1_in=P1/(1.0+DT_TCMB);
    // P1*x --> P1_in == P1 * (1+DT_TCMB)
    else if(con_case=="axion") P1_in=P1*(1.0+DT_TCMB);
}

//==================================================================================================
//
// compute proper energy density change with respect to initial blackbody spectrum at Tin > TCMB
//
//==================================================================================================
struct Photon_Conversion_data{ double gamma_xin; int pow; };

//--------------------------------------------------------------------------------------------------
// integral for small values of gamma
//--------------------------------------------------------------------------------------------------
double xpDn_int_small(int power, double gamma_xin)
{
    if(power==2) return -G11_Int_pl/G21_Int_pl*gamma_xin;
    if(power==3) return -G21_Int_pl/G31_Int_pl*gamma_xin*(1.0-0.5*gamma_xin*G11_Int_pl/G21_Int_pl);

    return 0.0;
}

//--------------------------------------------------------------------------------------------------
// integral for very large values of gamma [>400]
//--------------------------------------------------------------------------------------------------
double xpn_int_large(int power, double gamma_xin)
{
    double z=2.0*sqrt(gamma_xin);
    double f=gsl_sf_bessel_Kn_scaled(1+power, z)*exp(-z);
    
    if(power==2) return 2.0*pow(gamma_xin, 1.5)*f/G21_Int_pl;
    if(power==3) return 2.0*pow(gamma_xin, 2  )*f/G31_Int_pl;

    return 0.0;
}

//--------------------------------------------------------------------------------------------------
// this is for general value of gamma_in
//--------------------------------------------------------------------------------------------------
double func_npl(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl;
}

//==================================================================================================
double func_Dn_int(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double DP=one_minus_exp_mx(d.gamma_xin/xin); // 1-P = 1-exp(-gamma_x/x)
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl * DP;
}

double xpDn_int(int power, double gamma_xin)
{
    Photon_Conversion_data D={0.0, power};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(1.0e-8), lxmax=log(5.0e+2);

    // get blackbody integral part for chosen xmin and xmax
    double rhopl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get converted spectrum part
    D.gamma_xin=gamma_xin;
    double Drho=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_Dn_int, &D);

    return -Drho/rhopl_in;
}

double xpDn_int_all(int power, double gammas)
{
    if(gammas<1.0e-8) return xpDn_int_small(power, gammas);
    if(gammas>4.0e+2) return xpn_int_large (power, gammas)-1.0;
    
    return xpDn_int(power, gammas);
}

//==================================================================================================
double func_n_int(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double P=exp(-d.gamma_xin/xin);
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl * P;
}

double xpn_int(int power, double gamma_xin)
{
    Photon_Conversion_data D={0.0, power};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(1.0e-8), lxmax=log(5.0e+2);

    // get blackbody integral part for chosen xmin and xmax
    double rhopl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get total spectrum part
    D.gamma_xin=gamma_xin;
    double rho=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_n_int, &D);

    return rho/rhopl_in;
}

double xpn_int_all(int power, double gammas)
{
    if(gammas<1.0e-8) return xpDn_int_small(power, gammas) + 1.0;
    if(gammas>4.0e+2) return xpn_int_large (power, gammas);
    
    return xpn_int(power, gammas);
}

//--------------------------------------------------------------------------------------------------
//
// axion case
//
//--------------------------------------------------------------------------------------------------

//--------------------------------------------------------------------------------------------------
// integral for small values of gamma
//--------------------------------------------------------------------------------------------------
double xpDn_int_small_axion(int power, double gamma_xin)
{
    if(power==2) return -G31_Int_pl/G21_Int_pl*gamma_xin*(1.0-0.5*gamma_xin*G41_Int_pl/G31_Int_pl);
    if(power==3) return -G41_Int_pl/G31_Int_pl*gamma_xin*(1.0-0.5*gamma_xin*G51_Int_pl/G41_Int_pl);

    return 0.0;
}

//--------------------------------------------------------------------------------------------------
// integral for very large values of gamma [>400]
//--------------------------------------------------------------------------------------------------
double xpn_int_large_axion(int power, double gamma_xin)
{
    double xi=1.0/gamma_xin;
    if(power==2) return (1.0-xi+xi*xi/2.0-xi*xi*xi*xi/6.0)    /pow(gamma_xin, 2)/G21_Int_pl;
    if(power==3) return (1.0-1.5*xi+xi*xi-xi*xi*xi*xi/2.0)*2.0/pow(gamma_xin, 3)/G31_Int_pl;

    return 0.0;
}

//==================================================================================================
double func_Dn_int_axion(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double DP=one_minus_exp_mx(d.gamma_xin*xin); // 1-P = 1-exp(-gamma_x*x)
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl * DP;
}

double xpDn_int_axion(int power, double gamma_xin)
{
    Photon_Conversion_data D={0.0, power};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(1.0e-8), lxmax=log(5.0e+2);

    // get blackbody integral part for chosen xmin and xmax
    double rhopl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get converted spectrum part
    D.gamma_xin=gamma_xin;
    double Drho=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_Dn_int_axion, &D);

    return -Drho/rhopl_in;
}

double xpDn_int_all_axion(int power, double gammas)
{
    if(gammas<1.0e-8) return xpDn_int_small_axion(power, gammas);
    if(gammas>4.0e+2) return xpn_int_large_axion (power, gammas)-1.0;
    
    return xpDn_int_axion(power, gammas);
}

//==================================================================================================
double func_n_int_axion(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double P=exp(-d.gamma_xin*xin);
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl * P;
}

double xpn_int_axion(int power, double gamma_xin)
{
    Photon_Conversion_data D={0.0, power};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(1.0e-8), lxmax=log(5.0e+2);

    // get blackbody integral part for chosen xmin and xmax
    double rhopl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get total spectrum part
    D.gamma_xin=gamma_xin;
    double rho=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_n_int_axion, &D);

    return rho/rhopl_in;
}

double xpn_int_all_axion(int power, double gammas)
{
    if(gammas<1.0e-8) return xpDn_int_small_axion(power, gammas) + 1.0;
    if(gammas>4.0e+2) return xpn_int_large_axion (power, gammas);
    
    return xpn_int_axion(power, gammas);
}

//==================================================================================================
//
// find proper Tin > TCMB for given gamma parameter
//
//==================================================================================================
struct Data_Tin{ double gamma; string con_case; };

//==================================================================================================
double convert_gamma(double gamma, double Tin_TCMB, string con_case)
{
    if(con_case=="dark-photon") return gamma/Tin_TCMB;
    else if(con_case=="axion") return gamma*Tin_TCMB;
    return gamma;
}

//==================================================================================================
double xpDn_int_small(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpDn_int_small(power, gammas);
    else if(con_case=="axion") return xpDn_int_small_axion(power, gammas);
    return 0.0;
}

double xpn_int_large(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpn_int_large(power, gammas);
    else if(con_case=="axion") return xpn_int_large_axion(power, gammas);
    return 0.0;
}

//==================================================================================================
double xpDn_int(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpDn_int(power, gammas);
    else if(con_case=="axion") return xpDn_int_axion(power, gammas);
    return 0.0;
}

double xpDn_int_all(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpDn_int_all(power, gammas);
    else if(con_case=="axion") return xpDn_int_all_axion(power, gammas);
    return 0.0;
}

//==================================================================================================
double xpn_int(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpn_int(power, gammas);
    else if(con_case=="axion") return xpn_int_axion(power, gammas);
    return 0.0;
}

double xpn_int_all(int power, double gammas, string con_case)
{
    if(con_case=="dark-photon") return xpn_int_all(power, gammas);
    else if(con_case=="axion") return xpn_int_all_axion(power, gammas);
    return 0.0;
}

//==================================================================================================
double func_find_Tin_gamma(double *lnTin_TCMB, void *p)
{
    Data_Tin d=*((Data_Tin *)p);
    
    //double DT_T=exp(*lnDTin_TCMB);
    //double Tin_TCMB=1.0+DT_T;
    
    double Tin_TCMB=exp(*lnTin_TCMB);
    double DT_T=Tin_TCMB-1.0;
    double gammas=convert_gamma(d.gamma, Tin_TCMB, d.con_case);
    
    // more robust treatment
    double f, Df;
    
    if(gammas<10.0)
    {
        double Drho_rho_in=xpDn_int_all(3, gammas, d.con_case);
        
        f =pow(1.0+Drho_rho_in, 0.25);
        
        Df=(fabs(Drho_rho_in)<1.0e-6 ?
            Drho_rho_in/4.0*(1.0-3.0/8.0*Drho_rho_in*(1.0-7.0/12.0*Drho_rho_in) ) :
            f-1.0);
    }
    else 
    {
        double int_x3_nx=xpn_int_all(3, gammas, d.con_case);
        
        f=pow(int_x3_nx, 0.25);
        Df=f-1.0;
    }
    
    // 1+DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) --> DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) - 1 == (1-f)/f
    return DT_T + Df/f;
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
double DTin_TCMB_gamma_low(double gamma, string con_case)
{
    if(con_case=="dark-photon")
        return G21_Int_pl/G31_Int_pl/4.0*gamma*(1.0+3.0/8.0*(G21_Int_pl/G31_Int_pl-4.0/3.0*G11_Int_pl/G21_Int_pl)*gamma);
    
    else if(con_case=="axion")
        return G41_Int_pl/G31_Int_pl/4.0*gamma*(1.0+7.0/8.0*(G41_Int_pl/G31_Int_pl-4.0/7.0*G51_Int_pl/G41_Int_pl)*gamma);
    
    return 0.0;
}

double DTin_TCMB_gamma_approx(double gamma, string con_case)
{
    if(con_case=="dark-photon") return G21_Int_pl/G31_Int_pl/4.0*gamma/(1.0+0.3151*pow(gamma, 0.4426));
    else if(con_case=="axion") return G41_Int_pl/G31_Int_pl/4.0*gamma*(1.0+3.3891*pow(gamma, 2));
    
    return 0.0;
}

double DTin_TCMB_gamma(double gamma, string con_case="dark-photon")
{
    if(gamma<1.0e-8) return DTin_TCMB_gamma_low(gamma, con_case);
        
    Data_Tin d={gamma, con_case};
    double a=log(1.0e-15), b=log(1.0e+15), acc=1.0e-8;
    std::ostringstream str;

    return exp(find_root_brent(func_find_Tin_gamma, &d, a, b, acc, str.str()))-1.0;
}

//==================================================================================================
// find approximate gamma given DT/TCMB
//==================================================================================================
double func_gamma_DTin_TCMB(double *lngamma, void *p)
{
    Data_Tin d=*((Data_Tin *)p);
    
    // comment: here d.gamma is set to DTin_TCMB...
    return d.gamma-DTin_TCMB_gamma_approx(exp(*lngamma), d.con_case);
}

double gamma_DTin_TCMB(double DTin_TCMB, string con_case="dark-photon")
{
    Data_Tin d={DTin_TCMB, con_case};
    double a=log(1.0e-10), b=log(1.0e+12), acc=1.0e-8;

    std::ostringstream str;
    str << "gamma_DTin_TCMB : DTin_TCMB = " << DTin_TCMB << " " << con_case;
    
    return exp(find_root_brent(func_gamma_DTin_TCMB, &d, a, b, acc, str.str()));
}

//==================================================================================================
// outputs of Drho_rho and DN_N as a function of gamma
//==================================================================================================
void output_PC_gamma_functions(string path, double gamma_min, double gamma_max, int np, string con_case)
{
    ofstream ofile(path+"./PC_gamma_function_outputs_"+con_case+".dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(gamma_min, gamma_max, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
        ofile << xarr[i] << " "
              // full numerical integral
              << -xpDn_int(2, xarr[i], con_case) << " "
              << -xpDn_int(3, xarr[i], con_case) << " "
              // small gamma approximation
              << -xpDn_int_small(2, xarr[i], con_case) << " "
              << -xpDn_int_small(3, xarr[i], con_case) << " "
              // large gamma approximation
              << 1.0-xpn_int_large(2, xarr[i], con_case) << " "
              << 1.0-xpn_int_large(3, xarr[i], con_case) << " "
              // DT/T
              << DTin_TCMB_gamma(xarr[i], con_case) << " "
              << DTin_TCMB_gamma_low(xarr[i], con_case) << " "
              << DTin_TCMB_gamma_approx(xarr[i], con_case) << " "
              // distortion energy density
              << xpDn_int_small(3, xarr[i], con_case)-4.0/3.0*xpDn_int_small(2, xarr[i], con_case) << " "
              // net distortion energy density large
              << xpDn_int_all(3, xarr[i], con_case)-4.0/3.0*xpDn_int_all(2, xarr[i], con_case) << " "
              << xpn_int_all(3, xarr[i], con_case)-pow(xpn_int_all(2, xarr[i], con_case), 4.0/3.0) << " "
              << endl;

    ofile.close();
    exit(1);

    return;
}

//==================================================================================================
// conversion of P1 = gamma to gamma^*=gamma/(Tin_TCMB) or gamma^*=gamma*(Tin_TCMB)
//==================================================================================================
double Photon_Conversion_pars::xkDn_xkn_int(double Tin_TCMB, int pow)
{
    double r=0.0;
    
    if(con_case=="dark-photon")
    {
        double gamma_star=P1/Tin_TCMB;

        if(gamma_star<1.0e-8) r=xpDn_int_small(pow, gamma_star);
        else if(gamma_star<3.0) r=xpDn_int(pow, gamma_star);
        else r=xpn_int(pow, gamma_star)-1.0;
    }
    else if(con_case=="axion")
    {
        double gamma_star=P1*Tin_TCMB;

        if(gamma_star<1.0e-8) r=xpDn_int_small_axion(pow, gamma_star);
        else if(gamma_star<3.0) r=xpDn_int_axion(pow, gamma_star);
        else r=xpn_int_axion(pow, gamma_star)-1.0;
    }

    return r;
}

double Photon_Conversion_pars::Drho_rho_int(double Tin_TCMB)
{ return xkDn_xkn_int(Tin_TCMB, 3); }

double Photon_Conversion_pars::DN_N_int(double Tin_TCMB)
{ return xkDn_xkn_int(Tin_TCMB, 2); }

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::DTin_TCMB()
{ return DTin_TCMB_gamma(P1, con_case); }

//--------------------------------------------------------------------------------------------------
// temperature based on Number density
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::DT_N_Tin()
{
    double DTin_TCMB_v=DTin_TCMB();
    double DN_N_in=DN_N_int(1.0+DTin_TCMB_v);

    // f=TN/Tin
    double f =pow(1.0+DN_N_in, 1.0/3.0);
    double Df=(fabs(DN_N_in)<1.0e-6 ?
               DN_N_in/3.0*(1.0-DN_N_in/3.0*(1.0-5.0/9.0*DN_N_in) ) :
               f-1.0);
    
    // DTN_Tin == (1+DN_N_in)^(1/3) - 1 == Df
    return Df;
}

//--------------------------------------------------------------------------------------------------
// double compton and free-free critical frequency
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::xc_func(double zcon)
{
    double xc_DC=8.60e-3*sqrt( (1.0+zcon)/1.98e+6 );
    double xc_BR=1.23e-3*pow ( (1.0+zcon)/1.98e+6, -0.672);

    return sqrt( pow(xc_DC, 2) + pow(xc_BR, 2) );
}

//==================================================================================================
// defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
// These are all functions per dln (1+z)
//==================================================================================================
double Photon_Conversion_pars::P_con(double xin)
{
    // P = 1-exp(-gamma_in/x_in)
    if(con_case=="dark-photon") return one_minus_exp_mx(P1_in/xin); // full probability
    // P = 1-exp(-gamma_in*x_in)
    if(con_case=="axion") return one_minus_exp_mx(P1_in*xin);
    
    return 0.0;
}

double Photon_Conversion_pars::P_sur(double xin)
{ return 1.0-P_con(xin); }

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars::output_Px(string path, double xmin, double xmax, int np)
{
    ofstream ofile(path+"./Px_output_"+con_case+".dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(xmin, xmax, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
     ofile << xarr[i] << " " << P_con(xarr[i]) << " " << P_sur(xarr[i]) << endl;

    ofile.close();
    
    return;
}

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars::output_Drho_DN_int(string path, double DTin_TCMB_min, double DTin_TCMB_max, int np)
{
    ofstream ofile(path+"./Drho_DN_int_output_"+con_case+".dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(DTin_TCMB_min, DTin_TCMB_max, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
        ofile << xarr[i] << " "
              << -Drho_rho_int(1.0+xarr[i]) << " "
              << -DN_N_int(1.0+xarr[i]) << " "
              << endl;

    ofile.close();

    return;
}

//--------------------------------------------------------------------------------------------------
// output initial condition
//--------------------------------------------------------------------------------------------------
void Photon_Conversion_pars::output_Initial_condition(string path, double numin, double numax, int np)
{
    ofstream ofile((path+"PC_initial_conditions_"+con_case+".dat").c_str());
    ofile.precision(8);

    int nnu=500;
    vector<double> nuarr;
    init_xarr(numin, numax, nuarr, nnu, 1, 0);
    
    ofile << "# Initial condition for model with: " << endl;
    ofile << "# conversion case = " << con_case << endl;
    ofile << "# m_X = " << m_X << endl;
    ofile << "# epsilon = " << eps_X << endl;
    ofile << "# zcon = " << zcon << endl;
    ofile << "# gammacon = " << P1 << endl;
    ofile << "# gammacon^* = " << P1_in << endl;
    ofile << "# Drho/rho = " << Drho_rho << endl;
    ofile << "# DN/N = " << DN_N << endl;
    ofile << "# DT_TCMB = " << DT_TCMB << endl;
    ofile << "# DTN_Tin = " << DTN_Tin << endl;

    double T0=2.7255;
    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+23; // ~ 2.701e+8
    double Tin_T0=1.0+DT_TCMB;
    double TN_T0=(1.0+DTN_Tin)*Tin_T0;

    for(int i=0; i<nnu; i++)
    {
        double x=nuarr[i]*1.0e+9*const_h_kb/T0; // all relative to the CMB today
        double x_N=x/TN_T0;
        double xin=x/Tin_T0;
        double Io_x3=fac*pow(x, 3);
        
        ofile << nuarr[i] << " "
              << Io_x3 * nbb_func(x) << " "
              << Io_x3 * nbb_func(xin) << " "
              << Io_x3 * nbb_func(x_N) << " "
              << Io_x3 * nbb_func(xin) * P_sur(xin) << " "
              // difference spectra in Jy / sr
              << Io_x3 * (nbb_func(xin) * P_sur(xin)-nbb_func(x)) << " "
              << Io_x3 * (nbb_func(xin) * P_sur(xin)-nbb_func(x_N)) << " "
              << Io_x3 * (nbb_func(xin) * P_sur(xin)-nbb_func(xin)) << " "
              // y and mu distortion
              << Io_x3 * nY_func(x) * 0.25 * (Drho_rho-4.0/3.0*DN_N) << " "
              << Io_x3 * nM_func(x) * 1.40 * (Drho_rho-4.0/3.0*DN_N) << " "
              // normalized spectra
              << Io_x3 * 0.25 * nY_func(x) << " "
              << Io_x3 * 1.401* nM_func(x) << " "
              << Io_x3 * 1.0/0.5421 * nD_func(x) << " "
              << Io_x3 * 1.0/(-0.23066) * nA_func(x) << " "
              //
              << Io_x3 * 1.0/0.5421 * (nbb_func(xin) * P_sur(xin)-nbb_func(x_N))/P1_in << " "
              << Io_x3 * 1.0/(-0.23066) * (nbb_func(xin) * P_sur(xin)-nbb_func(x_N))/P1_in << " "
              << endl;
    }
    
    ofile.close();
    
    return;
}

//==================================================================================================
//
// function to search for solutions of fixed Drho_rho_in
//
//==================================================================================================
Photon_Conversion_pars Set_PC_values(double m_X, double eps_X, Cosmos &cosm, string con_case)
{
    Photon_Conversion_pars PCpars;
    
    PCpars.con_case=con_case;
    PCpars.zcon=cosm.m_X_to_zcon(m_X);
    PCpars.m_X=m_X;
    PCpars.eps_X=eps_X;
    PCpars.set_params(PCpars.zcon, cosm);
    //PCpars.show(); wait_f_r();
    
    return PCpars;
}

double PC_compute_Drho_rho(double m_X, double eps, Cosmos &cosm, string con_case)
{ return Set_PC_values(m_X, eps, cosm, con_case).Drho_rho; }

// effective energy release
double PC_compute_Drho_rho_dis(double m_X, double eps, Cosmos &cosm, string con_case)
{
    Photon_Conversion_pars PC=Set_PC_values(m_X, eps, cosm, con_case);
    
    return PC.Drho_rho-4.0/3.0*PC.DN_N;
}

//==================================================================================================
// functions to explicitly compute net energy injection Drho/rho - 4/3 * DN_N including xc
//==================================================================================================
struct Photon_Conversion_data_xc{ double gamma_xin; double xc; };

double func_Drho_DN_int(double lxin, void *p)
{
    Photon_Conversion_data_xc d=*((Photon_Conversion_data_xc *)p);
    Photon_Conversion_data drho={d.gamma_xin, 3};
    Photon_Conversion_data dN  ={d.gamma_xin, 2};
    double Pabs=exp(-d.xc/exp(lxin));
    
    return -(func_Dn_int(lxin, &drho)/G31_Int_pl-(4.0/3.0)*func_Dn_int(lxin, &dN)*Pabs/G21_Int_pl);
}

double Drho_rho_dis_int(double gamma_xin, double xc=0.0)
{
    Photon_Conversion_data_xc D={gamma_xin, xc};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(1.0e-8), lxmax=log(5.0e+2);

    // get net energy release
    double Drho_rho_dis=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_Drho_DN_int, &D);

    return Drho_rho_dis;
}

// effective energy release with absorption probability included
double PC_compute_Drho_rho_dis_xc(double m_X, double eps, Cosmos &cosm, string con_case)
{
    Photon_Conversion_pars PC=Set_PC_values(m_X, eps, cosm, con_case);
    
    double xc=PC.xc_func(PC.zcon);
    double gamma_star=PC.P1_in;

    return Drho_rho_dis_int(gamma_star, xc);
}

//==================================================================================================
// find epsilon given Drho_rho
//==================================================================================================
struct Photon_Conversion_data_eps{ double m_X; double val; Cosmos &cosm; string con_case; };

double func_find_eps(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    return d.val - PC_compute_Drho_rho(d.m_X, exp(*lneps), d.cosm, d.con_case);
    //return d.val - PC_compute_Drho_rho_dis(d.m_X, exp(*lneps), d.cosm, d.con_case);
}

double find_eps_given_PC(double m_X, double Drh0_rho_v, Cosmos &cosm, string con_case)
{
    Photon_Conversion_data_eps d={m_X, Drh0_rho_v, cosm, con_case};
    
    if(Drh0_rho_v>0.0)
        cout << " find_eps_given_PC::This should not really happen as Drho/rho_in < 0 for conversion" << endl;
    
    double DTin_TCMB=(-Drh0_rho_v<1.0e-6 ? -0.25*Drh0_rho_v : 1.0/pow(1.0+Drh0_rho_v, 4)-1.0 );
    double gamma_CMB=gamma_DTin_TCMB(DTin_TCMB, con_case);
    double eps_estimate=convert_gamma_to_eps(gamma_CMB, cosm.m_X_to_zcon(m_X), m_X, cosm, con_case);
    
    double a=log(1.0e-12*eps_estimate), b=log(eps_estimate*6.0), acc=1.0e-8;
    return exp(find_root_brent(func_find_eps, &d, a, b, acc, "find_eps_given_PC"));
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_Drho_rho(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"eps_const_Drho_rho_BBN_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=500;
    vector<double> m_X_arr;
    init_xarr(1.0e-12, 1.0e-1, m_X_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-8, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-7, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-6, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-5, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-4, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -1.0e-3, cosm, con_case) << " "
              << find_eps_given_PC(m_X_arr[i], -1.0e-2, cosm, con_case) << " "
              << find_eps_given_PC(m_X_arr[i], -1.0e-1, cosm, con_case) << " "
              << find_eps_given_PC(m_X_arr[i], -0.056, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -2.0e-1, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], 3.3e-1, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -4.0e-1, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -5.0e-1, cosm, con_case) << " "
              //<< find_eps_given_PC(m_X_arr[i], -6.0e-1, cosm, con_case) << " "
              << endl;
    }
    
    ofile.close();
    
    return;
}

//==================================================================================================
// find epsilon given gamma value
//==================================================================================================
double find_eps_given_gammaCMB_PC(double m_X, double gamma, Cosmos &cosm, string con_case)
{
    double zcon=cosm.m_X_to_zcon(m_X);
    return convert_gamma_to_eps(gamma, zcon, m_X, cosm, con_case);
}

double func_find_eps_gamma(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    return d.val - Set_PC_values(d.m_X, exp(*lneps), d.cosm, d.con_case).P1_in;
}

double find_eps_given_gamma_PC(double m_X, double gamma, Cosmos &cosm, string con_case)
{
    std::ostringstream str;
    str << "find_eps_given_gamma_PC : gamma = " << gamma;

    Photon_Conversion_data_eps d={m_X, gamma, cosm, con_case};
    double eps_CMB=find_eps_given_gammaCMB_PC(m_X, gamma, cosm, con_case);
    double a=log(1.0e-16), b=log(eps_CMB*10.0), acc=1.0e-8;

    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << func_find_eps_gamma(&a, &d) << " " << func_find_eps_gamma(&b, &d);

    return exp(find_root_brent(func_find_eps_gamma, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output gamma values (i.e., Pin)
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_gamma(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"eps_const_gamma_star_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_X_arr;
    init_xarr(1.0e-12, 1.0e-3, m_X_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e-8, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e-8, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e-6, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e-6, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e-4, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e-4, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e-2, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e-2, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e-0, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e-0, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e+1, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e+1, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 1.0e+2, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 1.0e+2, cosm, con_case) << " "
              << find_eps_given_gammaCMB_PC(m_X_arr[i], 5.0e+2, cosm, con_case) << " "
              << find_eps_given_gamma_PC(m_X_arr[i], 5.0e+2, cosm, con_case) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// epsilon for given mass and DT_T
//--------------------------------------------------------------------------------------------------
double func_find_eps_DT_T(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    return d.val - Set_PC_values(d.m_X, exp(*lneps), d.cosm, d.con_case).DT_TCMB;
}

double find_eps_given_DT_TCMB_PC(double m_X, double DT_TCMB, Cosmos &cosm, string con_case)
{
    std::ostringstream str;
    str << "find_eps_given_DT_TCMB_PC : DT_TCMB = " << DT_TCMB;

    Photon_Conversion_data_eps d={m_X, DT_TCMB, cosm, con_case};
    double a=log(1.0e-16), b=log(1.0e-2), acc=1.0e-8;

    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << func_find_eps_DT_T(&a, &d) << " " << func_find_eps_DT_T(&b, &d);

    return exp(find_root_brent(func_find_eps_DT_T, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output epsilon values for given DT_T
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_DT_TCMB(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"eps_const_DT_TCMB_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_X_arr;
    init_xarr(1.0e-12, 1.0e-3, m_X_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-8, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-6, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-4, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-2, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-1, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 5.0e-1, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 1.0e-0, cosm, con_case) << " "
              << find_eps_given_DT_TCMB_PC(m_X_arr[i], 5.0e+0, cosm, con_case) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// simple distortion constraints
//--------------------------------------------------------------------------------------------------
double func_find_eps_limit(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    //return d.val - fabs(PC_compute_Drho_rho_dis_xc(d.m_X, exp(*lneps), d.cosm));
    return d.val - fabs(PC_compute_Drho_rho_dis(d.m_X, exp(*lneps), d.cosm, d.con_case));
}

double find_eps_limit(double m_X, Cosmos &cosm, string con_case,
                      Distortion_Constraints_Data &DC, string sel)
{
    double zcon=cosm.m_X_to_zcon(m_X);
    if(sel=="precomputed" && zcon > DC.Get_zmax()) return 1.0e-16;
    
    double Drho_rho_lim=1.0e-5;
    if(sel=="precomputed") Drho_rho_lim=DC.Drho_rho_lim(zcon);
    else if(sel=="Jbb") Drho_rho_lim=DC.Drho_rho_lim_vis(zcon, sel);
    else if(sel=="Jbb_refined") Drho_rho_lim=DC.Drho_rho_lim_vis(zcon, sel);
    
    Photon_Conversion_data_eps d={m_X, Drho_rho_lim, cosm, con_case};
    
    double DTin_TCMB=(Drho_rho_lim<1.0e-6 ? 0.25*Drho_rho_lim : pow(1.0+Drho_rho_lim, 4)-1.0);
    double gamma_CMB=gamma_DTin_TCMB(DTin_TCMB, con_case);
    double eps_estimate=convert_gamma_to_eps(gamma_CMB, cosm.m_X_to_zcon(m_X), m_X, cosm, con_case);
    
    if(con_case=="dark-photon")
    {
        double a=log(1.0e-12*eps_estimate), b=log(eps_estimate*1.0e+2), acc=1.0e-8;
        double eps=exp(find_root_brent(func_find_eps_limit, &d, a, b, acc, "find_eps_limit"));
        
        return eps;
    }
    else if(con_case=="axion")
    {
        double a=log(1.0e-12*eps_estimate), b=log(eps_estimate*1.0e+2), acc=1.0e-8;
        double epsom=exp(find_root_brent(func_find_eps_limit, &d, a, b, acc, "find_eps_limit"));
        
        return epsom;
    }
    
    //cout << m_X << " " << eps << " "
    //      << Drho_rho_lim << " "
    //      << PC_compute_Drho_rho_dis(m_X, eps, cosm, con_case) << " "
    //      << PC_compute_Drho_rho_dis_xc(m_X, eps, cosm)
    //      << endl;
    
    return 0.0;
}

//--------------------------------------------------------------------------------------------------
// distortion constraints simple
//--------------------------------------------------------------------------------------------------
double find_eps_Fixed_TCMB_PC(double m_X, double TCMB_keV, Cosmos &cosm, string con_case);

void output_limits_m_X(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"analytic_eps_limits-new_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=1000;
    vector<double> m_X_arr;
    //init_xarr(1.0e-4, 3.0e-4, m_X_arr, np_m, 1, 0);
    init_xarr(1.0e-12, 1.0e-2, m_X_arr, np_m, 1, 0);

    Distortion_Constraints_Data FIRAS_small("FIRAS_small.dat", 6.0e-5);
    //Distortion_Constraints_Data FIRAS_small("FIRAS_small.dat", 5.3e-5);
    Distortion_Constraints_Data FIRAS_exact("FIRAS_exact.dat", 6.0e-5);
    Distortion_Constraints_Data PIXIE_small("PIXIE_small.dat", 2.0e-8);
    Distortion_Constraints_Data PIXIE_exact("PIXIE_exact.dat", 1.0e-8);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, FIRAS_small, "precomputed") << " "
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, FIRAS_exact, "precomputed") << " "
              << find_eps_limit(m_X_arr[i], cosm, con_case, FIRAS_small, "Jbb") << " "
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, FIRAS_small, "Jbb_refined") << " "
              //
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, PIXIE_small, "precomputed") << " "
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, PIXIE_exact, "precomputed") << " "
              << find_eps_limit(m_X_arr[i], cosm, con_case, PIXIE_small, "Jbb") << " "
              //<< find_eps_limit(m_X_arr[i], cosm, con_case, PIXIE_small, "Jbb_refined") << " "
              // test from Mondino for resonant conversion
              << eps_crit_oscillations(m_X_arr[i], 1.0, cosm) << " "
              // critical temperature
              << find_eps_Fixed_TCMB_PC(m_X_arr[i], 10.0, cosm, con_case) << " "
              // Neff bound
              << find_eps_given_PC(m_X_arr[i], -0.056, cosm, con_case) << " "
              << find_eps_given_PC(m_X_arr[i], -0.1, cosm, con_case) << " "
              << find_eps_given_PC(m_X_arr[i], -0.2, cosm, con_case) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// output DT_T for const epsilon
//--------------------------------------------------------------------------------------------------
void output_DT_TCMB_const_epsilon(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"DT_TCMB_const_eps_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_X_arr;
    init_xarr(1.0e-12, 1.0e-3, m_X_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              << Set_PC_values(m_X_arr[i], 1.0e-10, cosm, con_case).DT_TCMB << " "
              << Set_PC_values(m_X_arr[i], 1.0e-8, cosm, con_case).DT_TCMB << " "
              << Set_PC_values(m_X_arr[i], 1.0e-6, cosm, con_case).DT_TCMB << " "
              << Set_PC_values(m_X_arr[i], 1.0e-4, cosm, con_case).DT_TCMB << " "
              << Set_PC_values(m_X_arr[i], 1.0e-2, cosm, con_case).DT_TCMB << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// epsilon for given mass at which
//--------------------------------------------------------------------------------------------------
double find_eps_Fixed_TCMB_PC(double m_X, double TCMB_keV, Cosmos &cosm, string con_case)
{
    std::ostringstream str;
    str << "find_eps_Fixed_TCMB_PC : TCMB_keV = " << TCMB_keV << endl;

    double zcon=cosm.m_X_to_zcon(m_X);
    double DT_TCMB=TCMB_keV*1.0e+3/cosm.Get_T_CMB_eV(zcon)-1.0;
    
    if(DT_TCMB<=0.0) return 0.0;
    
    Photon_Conversion_data_eps d={m_X, DT_TCMB, cosm, con_case};
    
    double gamma_CMB=gamma_DTin_TCMB(DT_TCMB, con_case);
    double eps_estimate=convert_gamma_to_eps(gamma_CMB, zcon, m_X, cosm, con_case);
    double a=log(1.0e-12*eps_estimate), b=log(eps_estimate*6.0), acc=1.0e-8;
    double fl=func_find_eps_DT_T(&a, &d), fu=func_find_eps_DT_T(&b, &d);
    
    if(fu*fl>0.0) return 0.0;
    
    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << fl << " " << fu;

    return exp(find_root_brent(func_find_eps_DT_T, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output epsilon values for given DT_T
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_TCMB(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile((path+"eps_const_Tin_"+con_case+".dat").c_str());
    ofile.precision(8);

    int np_m=1000;
    vector<double> m_X_arr;
    init_xarr(5.0e-14, 1.0e-2, m_X_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_X_arr[i] << " "
              << find_eps_Fixed_TCMB_PC(m_X_arr[i], 5.0, cosm, con_case) << " "
              << find_eps_Fixed_TCMB_PC(m_X_arr[i], 10.0, cosm, con_case) << " "
              << find_eps_Fixed_TCMB_PC(m_X_arr[i], 20.0, cosm, con_case) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// output critical photon energy where no conversion happens
//--------------------------------------------------------------------------------------------------
void output_x_gamma_crit(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nz=1000;
    vector<double> zarr;
    init_xarr(1.0e+0, 1.0e+5, zarr, nz, 1, 0);
    double EL=13.6;
    
    for(int i=0; i<nz; i++)
    {
        double T_eV=cosm.Get_T_CMB_eV(zarr[i]);
        
        ofile << zarr[i] << " "
              << cosm.x_gamma_crit_H(zarr[i]) << " " 
              << cosm.x_gamma_crit(zarr[i]) << " "
              << cosm.x_gamma_crit_res(zarr[i]) << " "
              << EL/T_eV*(1.0-1.0/4.0) << " "
              //<< EL/T_eV*(1.0-1.0/9.0) << " "
              //<< EL/T_eV*(1.0-1.0/16.0) << " "
              //<< EL/T_eV*(1.0-1.0/25.0) << " "
              << 4.0*EL/T_eV*(1.0-1.0/4.0) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// output critical photon energy where no conversion happens
//--------------------------------------------------------------------------------------------------
void output_m_X(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nz=1000;
    vector<double> zarr;
    //init_xarr(8.0e+2, 2.0e+3, zarr, nz, 1, 0);
    init_xarr(1.0e-2, 1.0e+4, zarr, nz, 1, 0);

    for(int i=0; i<nz; i++)
    {
        double T_eV=cosm.Get_T_CMB_eV(zarr[i]);
        
        ofile << zarr[i] << " "
              << cosm.m_gamma_eV(zarr[i]) << " "
//              << cosm.m_gamma_eV(zarr[i], 0.5*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 1.0*T_eV) << " "
              << cosm.m_gamma_eV(zarr[i], 3.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 5.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 10.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 20.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 30.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 40.0*T_eV) << " "
//              << cosm.m_gamma_eV(zarr[i], 50.0*T_eV) << " "
//
//              << cosm.m_gamma_eV(1.0e-1, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(1.0e+0, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(1.0e+1, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(1.0e+2, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(5.0e+2, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(1.0e+3, zarr[i]*T_eV) << " "
//              << cosm.m_gamma_eV(2.0e+3, zarr[i]*T_eV) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

void output_m2_dp(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nz=50000;
    vector<double> zarr;
    init_xarr(1.0e+1, 2.0e+3, zarr, nz, 1, 0);

    for(int i=0; i<nz; i++)
    {
        double T_eV=cosm.Get_T_CMB_eV(zarr[i]);
        
        double m2_low=cosm.m2_gamma_eV(zarr[i], 0.01*T_eV);
        
        ofile << zarr[i] << " "
              << cosm.m2_gamma_eV(zarr[i], 0.5 *T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 1.0 *T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 3.0 *T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 5.0 *T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 10.0*T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 20.0*T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 30.0*T_eV)/m2_low << " "
              << cosm.m2_gamma_eV(zarr[i], 40.0*T_eV)/m2_low << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//==================================================================================================
void output_zcon_x(string filename, Cosmos &cosm, double m_X)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nx=100;
    vector<double> xarr;
    init_xarr(1.0e-3, 1.0e+5, xarr, nx, 1, 0);

    for(int i=0; i<nx; i++)
    {
        vector<double> zcons=cosm.m_X_to_zcon_x(m_X, xarr[i]);
        
        for(int iz=0; iz<(int)zcons.size(); iz++)
            ofile << xarr[i] << " " << zcons[iz] << endl;
    }
    
    ofile.close();
    
    return;
}

//==================================================================================================
void output_Pcon_x(string filename, Cosmos &cosm, double m_X)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nx=500;
    vector<double> xarr;
    init_xarr(1.0e-3, 1.0e+5, xarr, nx, 1, 0);

    for(int i=0; i<nx; i++)
    {
        vector<double> zcons=cosm.m_X_to_zcon_x(m_X, xarr[i]);
        
        double gamma1=0.0;
        for(int iz=0; iz<(int)zcons.size(); iz++)
        {
            double gamma_c=P1_dark_photon(zcons[iz], m_X, 1.0, xarr[i], cosm);
            //cout << iz << " " << m_X << " " << zcons[iz] << " " << gamma_c << " " << xarr[i] << endl;
            gamma1+=gamma_c;
        }

        ofile << xarr[i] << " " << gamma1 << endl;
    }
    
    ofile.close();
    
    return;
}

//==================================================================================================
void output_zcon_x(string lpath, Cosmos &cosm)
{
    output_zcon_x(lpath+"zcon_x_1e-7.dat", cosm, 1.0e-7);
    output_zcon_x(lpath+"zcon_x_1e-8.dat", cosm, 1.0e-8);
    output_zcon_x(lpath+"zcon_x_1e-9.dat", cosm, 1.0e-9);
    output_zcon_x(lpath+"zcon_x_1e-10.dat", cosm, 1.0e-10);
    output_zcon_x(lpath+"zcon_x_1e-11.dat", cosm, 1.0e-11);
    output_zcon_x(lpath+"zcon_x_5e-12.dat", cosm, 5.0e-12);
    output_zcon_x(lpath+"zcon_x_1e-12.dat", cosm, 1.0e-12);
    output_zcon_x(lpath+"zcon_x_5e-13.dat", cosm, 5.0e-13);
    output_zcon_x(lpath+"zcon_x_1e-13.dat", cosm, 1.0e-13);
    output_zcon_x(lpath+"zcon_x_8e-14.dat", cosm, 8.0e-14);
    output_zcon_x(lpath+"zcon_x_5e-14.dat", cosm, 5.0e-14);
    output_zcon_x(lpath+"zcon_x_3e-14.dat", cosm, 3.0e-14);
    output_zcon_x(lpath+"zcon_x_2e-14.dat", cosm, 2.0e-14);
    output_zcon_x(lpath+"zcon_x_1e-14.dat", cosm, 1.0e-14);
    output_zcon_x(lpath+"zcon_x_1e-15.dat", cosm, 1.0e-15);
    exit(1);
}
    
//==================================================================================================
//
// allows treatment of multiple conversions valid at late times when Drho/rho is always << 1
// This treatment assumes that the change DT/T of the CMB blackbody spectrum is negligible.
// This limits the treatment to cases z < 10^6
//
//==================================================================================================
void Photon_Conversion_pars_multiple::set_gammas(double eps_X, Cosmos &cosm)
{
    if(m_X==0.0 || zcon.size()==0)
        throw_error("Photon_Conversion_pars_multiple::set_gammas", "first set main inputs", 1);
    
    this->eps_X=eps_X;
    gamma.clear();
    
    //----------------------------------------------------------------------------------------------
    // setup case
    //----------------------------------------------------------------------------------------------
    if(con_case=="dark-photon")
    {
        for(int ix=0; ix<nx; ix++)
        {
            vector<double> gammas(zcon[ix].size());
            
            for(int iz=0; iz<(int)zcon[ix].size(); iz++)
                gammas[iz]=P1_dark_photon(zcon[ix][iz], m_X, eps_X, xa[ix], cosm);
            
            gamma.push_back(gammas);
        }
    }
    else if(con_case=="axion")
    {
        for(int ix=0; ix<nx; ix++)
        {
            vector<double> gammas(zcon[ix].size());
            
            for(int iz=0; iz<(int)zcon[ix].size(); iz++)
                gammas[iz]=P1_axion(zcon[ix][iz], m_X, eps_X, xa[ix], cosm);
            
            gamma.push_back(gammas);
        }
    }
    else throw_error("Photon_Conversion_pars_multiple::set_gammas", "case unknown", 3);
}

void Photon_Conversion_pars_multiple::set_params(vector<double> xa, Cosmos &cosm)
{
    if(eps_X==0.0 && m_X==0.0)
        throw_error("Photon_Conversion_pars_multiple::set_params", "first set main inputs", 1);
    
    //----------------------------------------------------------------------------------------------
    // save info on x grid
    //----------------------------------------------------------------------------------------------
    this->xa=xa;
    this->nx=xa.size();

    //----------------------------------------------------------------------------------------------
    // neglect conversions at given x that are below gamma_max*eps_con
    //----------------------------------------------------------------------------------------------
    double eps_con=1.0e-3;
    
    //----------------------------------------------------------------------------------------------
    // determine conversion redshifts
    //----------------------------------------------------------------------------------------------
    for(int ix=0; ix<nx; ix++)
    {
        vector<double> zcons=cosm.m_X_to_zcon_x(m_X, xa[ix]);
        zcon.push_back(zcons);
    }
    
    //----------------------------------------------------------------------------------------------
    // setup gammas
    //----------------------------------------------------------------------------------------------
    set_gammas(eps_X, cosm);

    //----------------------------------------------------------------------------------------------
    // find maximum value at each x and keep those that are comparable in order
    //----------------------------------------------------------------------------------------------
    for(int ix=0; ix<nx; ix++)
    {
        int imax=get_index_of_max(gamma[ix]);
        double gmax=gamma[ix][imax];
        vector<int> ikeep;
        
        for(int iz=0; iz<(int)gamma[ix].size(); iz++)
            if(gamma[ix][iz]>=gmax*eps_con) ikeep.push_back(iz);
        
        vector<double> gammas=gamma[ix];
        vector<double> zcons =zcon [ix];
        
        gamma[ix].clear(); zcon[ix].clear();
        for(int ik=0; ik<(int)ikeep.size(); ik++)
        {
            int iz=ikeep[ik];
            gamma[ix].push_back(gammas[iz]);
            zcon [ix].push_back(zcons [iz]);
        }

        //----------------------------------------------------------------------------------------------
        // save maximal and minimal conversion redshift
        //----------------------------------------------------------------------------------------------
        if(zcon[ix].size()>0)
        {
            if(zcon_min>zcon[ix][0]) zcon_min=zcon[ix][0];
            if(zcon_max<=zcon[ix].back()) zcon_max=zcon[ix].back();
        }
    }
}

//==================================================================================================
double Photon_Conversion_pars_multiple::fz_single(double z, double zcon)
{ return Gaussian(1.0+z, 1.0+zcon, (1.0+zcon)*sig); }

double Photon_Conversion_pars_multiple::dtau_con_dz(int ix, double z)
{
    int ixg=(ix<0 ? 0 : fabs(ix)); // if ix<0 then use gamma_0/xa[ix]; otherwise use gamma[ix]/xa[ix]
    ix=fabs(ix);
    if(ix>=nx) throw_error("Photon_Conversion_pars_multiple::dtau_con_dz", "this should not happen!", 2);
        
    double mlnP=0.0;

//    cout << gamma[0].back()*xa[0] << " " << xa[0] << " " << zcon[0].size() << endl;
//    for(int iz=0; iz<(int)gamma[0].size(); iz++) cout << iz << " " << zcon[0][iz] << endl;
//    cout << gamma[0][0] << " " << gamma[0][0]/xa[ix] << endl;
//    return gamma[0][0]/xa[ix]*fz_single(z, zcon[0].back());
    
    if(con_case=="dark-photon")
    {
        for(int iz=0; iz<(int)gamma[ixg].size(); iz++)
            mlnP+=gamma[ixg][iz]/xa[ix]*fz_single(z, zcon[ixg][iz]);
    }
    else if(con_case=="axion")
    {
        for(int iz=0; iz<(int)gamma[ixg].size(); iz++)
            mlnP+=gamma[ixg][iz]*xa[ix]*fz_single(z, zcon[ixg][iz]);
    }
    
    return (mlnP > 1.0e-16 ? mlnP : 0.0); // differential death probability
}

//==================================================================================================
// conversion probability
//==================================================================================================
double Photon_Conversion_pars_multiple::P_con(int ix)
{
    int ixg=(ix<0 ? 0 : fabs(ix)); // if ix<0 then use gamma_0/xa[ix]; otherwise use gamma[ix]/xa[ix]
    ix=fabs(ix);
    if(ix>=nx) throw_error("Photon_Conversion_pars_multiple::P_con", "this should not happen!", 2);

    double mlnP=0.0;

    if(con_case=="dark-photon")
        for(int iz=0; iz<(int)gamma[ixg].size(); iz++) mlnP+=gamma[ixg][iz]/xa[ix];

    else if(con_case=="axion")
        for(int iz=0; iz<(int)gamma[ixg].size(); iz++) mlnP+=gamma[ixg][iz]*xa[ix];

    return one_minus_exp_mx(mlnP); // full cummulative conversion (==death) probability
}

double Photon_Conversion_pars_multiple::P_sur(int ix){ return 1.0-P_con(ix); }

//==================================================================================================
// compute analytic approximation
//==================================================================================================
void Photon_Conversion_pars_multiple::approx_solutions(double T0,
                                                       vector<double> &nu_GHz,
                                                       vector<double> &DI_l,
                                                       vector<double> &DI_m)
{
    nu_GHz=xa; DI_l=xa; DI_m=xa; // copy x vector

    double DG2_l=0.0, DG2_m=0.0;

    for(int ix=0; ix<nx; ix++)
    {
        double nbb=nbb_func(xa[ix]);
        DI_l[ix]=-P_con(-ix)*nbb;
        DI_m[ix]=-P_con( ix)*nbb;
        
        // compute integral in terms of N_gamma
        if(ix>0)
        {
            DG2_l+=(pow(xa[ix], 2)*DI_l[ix]+pow(xa[ix-1], 2)*DI_l[ix-1])*(xa[ix]-xa[ix-1])/2.0;
            DG2_m+=(pow(xa[ix], 2)*DI_m[ix]+pow(xa[ix-1], 2)*DI_m[ix-1])*(xa[ix]-xa[ix-1])/2.0;
        }
    }
    
    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+23; // Jy/sr
    for(int ix=0; ix<nx; ix++)
    {
        double x=xa[ix], x3=pow(x, 3);
        double Gx=x*exp(-x)/pow(one_minus_exp_mx(x), 2);
        double DT_T_l=DG2_l/G21_Int_pl/3.0;
        double DT_T_m=DG2_m/G21_Int_pl/3.0;

        nu_GHz[ix]=xa[ix]/const_h_kb*T0/1.0e+9;
        DI_l[ix]=fac*x3*(DI_l[ix]-DT_T_l*Gx);
        DI_m[ix]=fac*x3*(DI_m[ix]-DT_T_m*Gx);
    }
    
    return;
}

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars_multiple::output_dtau_con_dz(string path, double zmin, double zmax)
{
    ofstream ofile(path+"./dtau_con_dz_output_multiple_"+con_case+".dat");
    ofile.precision(8);

    vector<double> zarr;
    int nz=max(100, log(zmax/zmin)/log(1.0+sig/4.0));
    
    init_xarr(zmin, zmax, zarr, nz, 1, 0);

    for(int iz=0; iz<nz; iz++)
    {
        ofile << zarr[iz] << " ";
        
        for(int ix=0; ix<nx; ix++) ofile << dtau_con_dz(ix, zarr[iz]) << " ";
        
        ofile << endl;
    }

    ofile.close();
    
    return;
}

void Photon_Conversion_pars_multiple::output_Px(string path)
{
    ofstream ofile(path+"./Px_output_multiple_"+con_case+".dat");
    ofile.precision(8);

    for(int ix=0; ix<nx; ix++)
        ofile << xa[ix] << " " << P_con(ix) << " " << P_con(-ix) << endl;

    ofile.close();
    
    return;
}

void Photon_Conversion_pars_multiple::output_approx_solution(string path, double T0)
{
    ofstream ofile(path+"./approx_solution_multiple_"+con_case+".dat");
    ofile.precision(8);

    vector<double> nu_GHz, DI_l, DI_m;
    approx_solutions(T0, nu_GHz, DI_l, DI_m);

    for(int ix=0; ix<nx; ix++)
        ofile << xa[ix] << " " << nu_GHz[ix] << " " << DI_l[ix] << " " << DI_m[ix] << endl;

    ofile.close();
    
    return;
}

//==================================================================================================
void output_Px_var_m(string path, Cosmos &cosm, string con_case)
{
    ofstream ofile(path+"./Px_output_multiple_"+con_case+"_m_X.dat");
    ofile.precision(8);
    
    vector<double> mXa={1.0e-8, 1.0e-9, 1.0e-10, 1.0e-11, 1.0e-12, 6.0e-13, 4.0e-13, 2.0e-13, 5.0e-14};
    double eps_X=1.0e-3;
    vector<double> xa;
    init_xarr(1.0e-3, 1.0e+5, xa, 5000, 1, 0);
    
    // setup cases
    vector<Photon_Conversion_pars_multiple> PC(mXa.size());
    for(int im=0; im<(int)mXa.size(); im++)
    {
        PC[im].m_X=mXa[im];
        PC[im].eps_X=eps_X;
        PC[im].con_case=con_case;
        PC[im].zcon_crit=0.0;
        PC[im].set_params(xa, cosm);
    }

    for(int ix=0; ix<(int)xa.size(); ix++)
    {
        ofile << xa[ix] << " ";
        
        for(int im=0; im<(int)mXa.size(); im++)
            ofile << PC[im].P_con(ix) << " " << PC[im].P_con(-ix) << " ";
        
        ofile << endl;
    }

    ofile.close();
    
    return;
}

//==================================================================================================
void add_photon_conversion(double z, const vars_PDE_def &V, vector<double> &Ci, vector<double> &Di)
{
    Photon_Conversion_pars_multiple PCpars_m=V.inputs.initial.PCpars_m;
    //PCpars_m.show();
    
    if(PCpars_m.zcon.size()==0) return;
    
    for(int k=0; k<V.nx; k++)
    {
        double AP=-PCpars_m.dtau_con_dz(k, z);
        
        Ci[k]+= - AP; // distortion term (important for large distortion case)
        Di[k]+= - AP * V.Fx.n_plx[k];
    }

    return;
}

//==================================================================================================
// There are no *matter* heating terms for photon conversion!
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{ return 0.0; }

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{ return 0.0; }

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{ return 0.0; }

//==================================================================================================
//==================================================================================================
