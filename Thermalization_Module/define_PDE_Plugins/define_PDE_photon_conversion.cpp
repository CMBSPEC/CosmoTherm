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
void Photon_Conversion_pars::set_params(double dt_dz_con, double H_z_con_eV, double TCMB_con_eV, double adiab_val)
{
    this->dt_dz_con=dt_dz_con;
    
    if(Drho_rho==0.0 && eps_dp==0.0 && m_dp==0.0)
        throw_error("Photon_Conversion_pars::set_params", "first set main inputs", 1);
    
    bool model_par_set=1;
    if(model=="delta" && zcon<=0.0) model_par_set=0;
    
    if(!model_par_set)
        throw_error("Photon_Conversion_pars::set_params", "first set model parameter", 2);
    
    // if statement for when m_dp == 0 use the drho setup, otherwise use mine
    // total integral over redshift function
    if(con_case=="dark-photon")
    {
        if(m_dp==0.0)
            P1 = -Drho_rho * G31_Int_pl/G21_Int_pl; // uses the drho setup (only valid for small P)
        else
        {
            // uses the m_dp + eps setup (always valid)
            P1 = PI*pow(m_dp * eps_dp, 2)*adiab_val/( H_z_con_eV*(1.0+zcon) * TCMB_con_eV);
            
            DT_TCMB=DTin_TCMB();
            DTN_Tin=DT_N_Tin();
            
            Drho_rho=Drho_rho_int(1.0+DT_TCMB);
            DN_N    =DN_N_int(1.0+DT_TCMB);
        }
    }
    else if(con_case=="axion")
        P1 = Drho_rho * G31_Int_pl/G41_Int_pl;
    else throw_error("Photon_Conversion_pars::set_params", "case unknown", 3);
    
    // checking some of the derived properties and functions
    //double Dr=Drho_rho_int(1.0+DT_TCMB);
    //cout << Drho_rho << " " << Dr << " " << Drho_rho_int(1.0-Dr/4.0) << endl;
    //cout << DT_TCMB << " " << -Dr/4.0 << endl;
    //exit(0);
    
    // for heating integral
    fcon_h = Drho_rho;
    
    // correct P1_in using proper initial temperature
    // P1/x == P1 / (Tin_TCMB xin) --> P1_in = P1 / Tin_TCMB == P1 / (1+DT_TCMB)
    P1_in=P1/(1.0+DT_TCMB);
}

//==================================================================================================
//
// compute proper energy density change with respect to initial blackbody spectrum at Tin > TCMB
//
//==================================================================================================
struct Photon_Conversion_data{ double gamma_xin; int pow; };

// integral for small values of gamma
double xpDn_int_small(int power, double gamma_xin)
{
    if(power==2) return -G11_Int_pl/G21_Int_pl*gamma_xin;
    if(power==3) return -G21_Int_pl/G31_Int_pl*gamma_xin*(1.0-0.5*gamma_xin*G11_Int_pl/G21_Int_pl);

    return 0.0;
}

// integral for very large values of gamma [>400]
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

//==================================================================================================
// find proper Tin > TCMB for given gamma parameter
//==================================================================================================
struct Data_Tin{ double gamma; };

double func_find_Tin_gamma(double *lnDTin_TCMB, void *p)
{
    Data_Tin d=*((Data_Tin *)p);
    
    double DT_T=exp(*lnDTin_TCMB);
    double Tin_TCMB=1.0+DT_T;
    double gammas=d.gamma/Tin_TCMB;
    
    // more robust treatment
    double f, Df;
    
    if(gammas<10.0)
    {
        double Drho_rho_in=xpDn_int_all(3, gammas);
        
        f =pow(1.0+Drho_rho_in, 0.25);
        
        Df=(fabs(Drho_rho_in)<1.0e-6 ?
            Drho_rho_in/4.0*(1.0-3.0/8.0*Drho_rho_in*(1.0-7.0/12.0*Drho_rho_in) ) :
            f-1.0);
    }
    else 
    {
        double int_x3_nx=xpn_int_all(3, gammas);
        
        f=pow(int_x3_nx, 0.25);
        Df=f-1.0;
    }
    
    // 1+DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) --> DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) - 1 == (1-f)/f
    return DT_T + Df/f;
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
double DTin_TCMB_gamma_low(double gamma)
{ return G21_Int_pl/G31_Int_pl/4.0*gamma*(1.0+3.0/8.0*(G21_Int_pl/G31_Int_pl-4.0/3.0*G11_Int_pl/G21_Int_pl)*gamma); }

double DTin_TCMB_gamma(double gamma)
{
    if(gamma<1.0e-8) return DTin_TCMB_gamma_low(gamma);
        
    Data_Tin d={gamma};
    double a=log(1.0e-20), b=log(1.0e+10), acc=1.0e-8;
    std::ostringstream str;
    str << "DTin_TCMB_gamma : gamma = " << gamma;
    return exp(find_root_brent(func_find_Tin_gamma, &d, a, b, acc, str.str()));
}

//==================================================================================================
// outputs of Drho_rho and DN_N as a function of gamma
//==================================================================================================
void output_PC_gamma_functions(double gamma_min, double gamma_max, int np)
{
    ofstream ofile("./PC_gamma_function_outputs.dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(gamma_min, gamma_max, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
        ofile << xarr[i] << " "
              << -xpDn_int(2, xarr[i]) << " "
              << -xpDn_int(3, xarr[i]) << " "
              << -xpDn_int_small(2, xarr[i]) << " "
              << -xpDn_int_small(3, xarr[i]) << " "
              << DTin_TCMB_gamma(xarr[i]) << " "
              << G21_Int_pl/G31_Int_pl/4.0*xarr[i]/(1.0+0.3151*pow(xarr[i], 0.4426)) << " "
              << endl;

    ofile.close();
    exit(1);

    return;
}

//==================================================================================================
// conversion of P1 = gamma to gamma^*=gamma/(Tin_TCMB)
//==================================================================================================
double Photon_Conversion_pars::Drho_rho_int(double Tin_TCMB)
{
    double gamma_star=P1/Tin_TCMB;
    
    if(gamma_star<1.0e-8) return xpDn_int_small(3, gamma_star);
    else if(gamma_star<3.0) return xpDn_int(3, gamma_star);
    
    return xpn_int(3, gamma_star)-1.0;
}

double Photon_Conversion_pars::xc_func(double zcon)
{
    double xc_DC=8.60e-3*sqrt( (1.0+zcon)/1.98e+6 );
    double xc_BR=1.23e-3*pow ( (1.0+zcon)/1.98e+6, -0.672);

    return sqrt( pow(xc_DC, 2) + pow(xc_BR, 2) );
}

double Photon_Conversion_pars::DN_N_int(double Tin_TCMB)
{
    double gamma_star=P1/Tin_TCMB;
    
    if(gamma_star<1.0e-8) return xpDn_int_small(2, gamma_star);
    else if(gamma_star<3.0) return xpDn_int(2, gamma_star);
    
    return xpn_int(2, gamma_star)-1.0;
}

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars::output_Drho_DN_int(double DTin_TCMB_min, double DTin_TCMB_max, int np)
{
    ofstream ofile("./Drho_DN_int_output.dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(DTin_TCMB_min, DTin_TCMB_max, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
        ofile << xarr[i] << " " 
              << -Drho_rho_int(1.0+xarr[i]) << " "
              << -DN_N_int(1.0+xarr[i]) << " "
              << endl;

    ofile.close();
    exit(1);

    return;
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::DTin_TCMB()
{ return DTin_TCMB_gamma(P1); }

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

//==================================================================================================
// defintion of Ncdm / rho_CMB * f(z) ~ f(z)/(1+z) --> f(z) per dln (1+z)
// These are all functions per dln (1+z)
//==================================================================================================
double Photon_Conversion_pars::fz_single(double z)
{ return Gaussian(1.0+z, 1.0+zcon, (1.0+zcon)*sig); }

double Photon_Conversion_pars::fz_func(double z, double t)
{
    if(model=="delta") return fz_single(z)/dt_dz_con;
    return 0;
}

double Photon_Conversion_pars::P_con(double x)
{
    // TODO: check temperature conversion factor again...
    throw_error("Photon_Conversion_pars::P_con", "check temperature conversion", 1);

    if(con_case=="dark-photon")
    {
        //return P1/x;                   // leading order term
        return one_minus_exp_mx(P1/x); // full probability
    }
    if(con_case=="axion") return P1*x;
    
    return 0.0;
}

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars::output_Px(double xmin, double xmax, int np)
{
    ofstream ofile("./Px_output.dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(xmin, xmax, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
     ofile << xarr[i] << " " << P_con(xarr[i]) << endl;

    ofile.close();
    exit(1);
    
    return;
}

//==================================================================================================
void add_photon_conversion(double z, const vars_PDE_def &V, vector<double> &Ci, vector<double> &Di)
{
    // conversion of photon with spectrum dn/dt ~ - npl/x [JC]
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    //PCpars.show();
    
    // no source term when using simple initial conversion
    if(PCpars.model=="initial") return;

    double Acon = V.dt_dz * PCpars.fz_func(z, V.t_dec);
    
#ifdef OPENMP_ACTIVATED_DEFPDE
#pragma omp parallel for default(shared)
#endif
    for(int k=0; k<V.nx; k++)
    {
        double x=V.x[k];

        double AP=Acon * PCpars.P_con(x);
        Ci[k]+= - AP; // distortion term (important for large distortion case)
        Di[k]+= - AP * V.Fx.n_plx[k];
    }

    return;
}

//==================================================================================================
// Heating terms for photon conversion
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt_tot(double z, const vars_PDE_def &V)
{
    //throw_error("compute_photon_conversion_term_Drho_rho_g_dt_tot", "this should not happen", 2);
    
    Photon_Conversion_pars PCpars=V.inputs.initial.PCpars;
    if(PCpars.model=="initial") return 0.0;
    
    double fcon = PCpars.fcon_h;

    // analytic integral Drho/rho
    return fcon * PCpars.fz_func(z, V.t_dec);
}

//==================================================================================================
// heating from outside of the domain [but excluding the heating at >10.2eV at z<zion]
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dt(double z, const vars_PDE_def &V)
{
    return 0.0;
}

//==================================================================================================
// photons above 10.2 eV
//==================================================================================================
double compute_photon_conversion_term_Drho_rho_g_dz_high(double z, const vars_PDE_def &V)
{
    return 0.0;
}

//==================================================================================================
//
// function to search for solutions of fixed Drho_rho_in
//
//==================================================================================================
Photon_Conversion_pars Set_PC_values(double m_dp, double eps, Cosmos &cosm)
{
    Photon_Conversion_pars PCpars;
    
    PCpars.con_case="dark-photon";
    PCpars.Drho_rho=0.0;
    PCpars.zcon=cosm.m_dp_to_zcon(m_dp);
    PCpars.m_dp=m_dp;
    PCpars.eps_dp=eps;
    
    double dt_dz_con  =-cosm.dt_dz(PCpars.zcon);
    double H_z_con_eV = cosm.H(PCpars.zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(PCpars.zcon);
    double adiab_val  = abs( pow( cosm.dln_m_gamma_eV_2_dz(PCpars.zcon),-1) );
    
    PCpars.set_params(dt_dz_con, H_z_con_eV, T_z_con_eV, adiab_val);
 
    return PCpars;
}

double PC_compute_Drho_rho(double m_dp, double eps, Cosmos &cosm)
{ return Set_PC_values(m_dp, eps, cosm).Drho_rho; }

// effective energy release
double PC_compute_Drho_rho_dis(double m_dp, double eps, Cosmos &cosm)
{
    Photon_Conversion_pars PC=Set_PC_values(m_dp, eps, cosm);
    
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
double PC_compute_Drho_rho_dis_xc(double m_dp, double eps, Cosmos &cosm)
{
    Photon_Conversion_pars PC=Set_PC_values(m_dp, eps, cosm);
    
    double xc=PC.xc_func(PC.zcon);
    double gamma_star=PC.P1/(1.0+PC.DT_TCMB);

    return Drho_rho_dis_int(gamma_star, xc);
}

//==================================================================================================
// find epsilon given Drho_rho
//==================================================================================================
struct Photon_Conversion_data_eps{ double m_dp; double val; Cosmos &cosm; };

double func_find_eps(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    return d.val - PC_compute_Drho_rho(d.m_dp, exp(*lneps), d.cosm);
    //return d.val - PC_compute_Drho_rho_dis(d.m_dp, exp(*lneps), d.cosm);
}

double find_eps_given_PC(double m_dp, double Drh0_rho_v, Cosmos &cosm)
{
    Photon_Conversion_data_eps d={m_dp, Drh0_rho_v, cosm};
    double a=log(1.0e-12), b=log(1.0e-3), acc=1.0e-8;
    return exp(find_root_brent(func_find_eps, &d, a, b, acc, "find_eps_given_PC"));
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_Drho_rho(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=500;
    vector<double> m_dp_arr;
    init_xarr(1.0e-12, 1.0e-3, m_dp_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-8, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-7, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-6, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-5, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-4, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -1.0e-3, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], 1.0e-2, cosm) << " "
              << find_eps_given_PC(m_dp_arr[i], -1.0e-1, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -2.0e-1, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], 3.3e-1, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -4.0e-1, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -5.0e-1, cosm) << " "
              //<< find_eps_given_PC(m_dp_arr[i], -6.0e-1, cosm) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//==================================================================================================
// find epsilon given gamma value
//==================================================================================================
double find_eps_given_gammaCMB_PC(double m_dp, double gamma, Cosmos &cosm)
{
    Photon_Conversion_pars PCpars;
    
    PCpars.con_case="dark-photon";
    PCpars.zcon=cosm.m_dp_to_zcon(m_dp);
    PCpars.m_dp=m_dp;
    
    double H_z_con_eV = cosm.H(PCpars.zcon)*const_hbar_GeV*1.0e+9; // converts into eV
    double T_z_con_eV = cosm.Get_T_CMB_eV(PCpars.zcon);
    double adiab_val  = abs( pow( cosm.dln_m_gamma_eV_2_dz(PCpars.zcon),-1) );
    // gamma = epsilon^2 * gamma_eps2;
    double gamma_eps2=PI/gamma*pow(m_dp, 2)*adiab_val /( H_z_con_eV*(1.0+PCpars.zcon) * T_z_con_eV);
    
    // epsilon value at fixed gamma and xCMB=1
    return 1.0/sqrt(gamma_eps2);
}

double func_find_eps_gamma(double *lneps, void *p)
{
    Photon_Conversion_data_eps d=*((Photon_Conversion_data_eps *)p);
    return d.val - Set_PC_values(d.m_dp, exp(*lneps), d.cosm).P1_in;
}

double find_eps_given_gamma_PC(double m_dp, double gamma, Cosmos &cosm)
{
    std::ostringstream str;
    str << "find_eps_given_gamma_PC : gamma = " << gamma;

    Photon_Conversion_data_eps d={m_dp, gamma, cosm};
    double eps_CMB=find_eps_given_gammaCMB_PC(m_dp, gamma, cosm);
    double a=log(1.0e-16), b=log(eps_CMB*10.0), acc=1.0e-8;

    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << func_find_eps_gamma(&a, &d) << " " << func_find_eps_gamma(&b, &d);

    return exp(find_root_brent(func_find_eps_gamma, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output gamma values (i.e., Pin)
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_gamma(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_dp_arr;
    init_xarr(1.0e-12, 1.0e-3, m_dp_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e-8, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e-8, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e-6, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e-6, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e-4, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e-4, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e-2, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e-2, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e-0, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e-0, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e+1, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e+1, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 1.0e+2, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 1.0e+2, cosm) << " "
              << find_eps_given_gammaCMB_PC(m_dp_arr[i], 5.0e+2, cosm) << " "
              << find_eps_given_gamma_PC(m_dp_arr[i], 5.0e+2, cosm) << " "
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
    return d.val - Set_PC_values(d.m_dp, exp(*lneps), d.cosm).DT_TCMB;
}

double find_eps_given_DT_TCMB_PC(double m_dp, double DT_TCMB, Cosmos &cosm)
{
    std::ostringstream str;
    str << "find_eps_given_DT_TCMB_PC : DT_TCMB = " << DT_TCMB;

    Photon_Conversion_data_eps d={m_dp, DT_TCMB, cosm};
    double a=log(1.0e-16), b=log(1.0e-2), acc=1.0e-8;

    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << func_find_eps_DT_T(&a, &d) << " " << func_find_eps_DT_T(&b, &d);

    return exp(find_root_brent(func_find_eps_DT_T, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output epsilon values for given DT_T
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_DT_TCMB(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_dp_arr;
    init_xarr(1.0e-12, 1.0e-3, m_dp_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-8, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-6, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-4, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-2, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-1, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 5.0e-1, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 1.0e-0, cosm) << " "
              << find_eps_given_DT_TCMB_PC(m_dp_arr[i], 5.0e+0, cosm) << " "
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
    //return d.val - PC_compute_Drho_rho_dis_xc(d.m_dp, exp(*lneps), d.cosm);
    return d.val - PC_compute_Drho_rho_dis(d.m_dp, exp(*lneps), d.cosm);
}

double find_eps_limit(double m_dp, Cosmos &cosm,
                      Distortion_Constraints_Data &DC, string sel)
{
    double zcon=cosm.m_dp_to_zcon(m_dp);
    if(sel=="precomputed" && zcon > DC.Get_zmax()) return 1.0e-16;
    
    double Drho_rho_lim=1.0e-5;
    if(sel=="precomputed") Drho_rho_lim=DC.Drho_rho_lim(zcon);
    else if(sel=="Jbb") Drho_rho_lim=DC.Drho_rho_lim_vis(zcon, sel);
    else if(sel=="Jbb_refined") Drho_rho_lim=DC.Drho_rho_lim_vis(zcon, sel);
    
    Photon_Conversion_data_eps d={m_dp, Drho_rho_lim, cosm};
    double a=log(1.0e-12), b=log(2.0e-4), acc=1.0e-8;
    double eps=exp(find_root_brent(func_find_eps_limit, &d, a, b, acc, "find_eps_limit"));
    
    //cout << m_dp << " " << eps << " "
    //      << Drho_rho_lim << " "
    //      << PC_compute_Drho_rho_dis(m_dp, eps, cosm) << " "
    //      << PC_compute_Drho_rho_dis_xc(m_dp, eps, cosm)
    //      << endl;
    
    return eps;
}

//--------------------------------------------------------------------------------------------------
// distortion constraints simple
//--------------------------------------------------------------------------------------------------
void output_limits_m_dp(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=1000;
    vector<double> m_dp_arr;
    init_xarr(1.0e-12, 3.0e-4, m_dp_arr, np_m, 1, 0);

    Distortion_Constraints_Data FIRAS_small("FIRAS_small.dat", 5.3e-5);
    Distortion_Constraints_Data FIRAS_exact("FIRAS_exact.dat", 6.0e-5);
    Distortion_Constraints_Data PIXIE_small("PIXIE_small.dat", 2.0e-8);
    Distortion_Constraints_Data PIXIE_exact("PIXIE_exact.dat", 1.0e-8);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              //<< find_eps_limit(m_dp_arr[i], cosm, FIRAS_small, "precomputed") << " "
              //<< find_eps_limit(m_dp_arr[i], cosm, FIRAS_exact, "precomputed") << " "
              << find_eps_limit(m_dp_arr[i], cosm, FIRAS_small, "Jbb") << " "
              << find_eps_limit(m_dp_arr[i], cosm, FIRAS_small, "Jbb_refined") << " "
              //
              //<< find_eps_limit(m_dp_arr[i], cosm, PIXIE_small, "precomputed") << " "
              //<< find_eps_limit(m_dp_arr[i], cosm, PIXIE_exact, "precomputed") << " "
              << find_eps_limit(m_dp_arr[i], cosm, PIXIE_small, "Jbb") << " "
              //<< find_eps_limit(m_dp_arr[i], cosm, PIXIE_small, "Jbb_refined") << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// output DT_T for const epsilon
//--------------------------------------------------------------------------------------------------
void output_DT_TCMB_const_epsilon(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=100;
    vector<double> m_dp_arr;
    init_xarr(1.0e-12, 1.0e-3, m_dp_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              << Set_PC_values(m_dp_arr[i], 1.0e-10, cosm).DT_TCMB << " "
              << Set_PC_values(m_dp_arr[i], 1.0e-8, cosm).DT_TCMB << " "
              << Set_PC_values(m_dp_arr[i], 1.0e-6, cosm).DT_TCMB << " "
              << Set_PC_values(m_dp_arr[i], 1.0e-4, cosm).DT_TCMB << " "
              << Set_PC_values(m_dp_arr[i], 1.0e-2, cosm).DT_TCMB << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// output initial condition
//--------------------------------------------------------------------------------------------------
double nD_func(double x)
{   return G11_Int_pl/3.0/G21_Int_pl*nG_func(x)-nbb_func(x)/x; }

void Photon_Conversion_pars::output_Initial_condition(string filename, double numin, double numax, int np)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int nnu=500;
    vector<double> nuarr;
    init_xarr(numin, numax, nuarr, nnu, 1, 0);
    
    ofile << "# Initial condition for model with: " << endl;
    ofile << "# m_dp = " << m_dp << endl;
    ofile << "# epsilon = " << eps_dp << endl;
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
        double Io_x3=fac*pow(x, 3);
        
        ofile << nuarr[i] << " " 
              << Io_x3 * nbb_func(x) << " "
              << Io_x3 * nbb_func(x/Tin_T0) << " "
              << Io_x3 * nbb_func(x/TN_T0) << " "
              << Io_x3 * nbb_func(x/Tin_T0) * exp(-P1/x) << " "
              // difference spectra in Jy / sr
              << Io_x3 * (nbb_func(x/Tin_T0) * exp(-P1/x)-nbb_func(x)) << " "
              << Io_x3 * (nbb_func(x/Tin_T0) * exp(-P1/x)-nbb_func(x/TN_T0)) << " "
              << Io_x3 * (nbb_func(x/Tin_T0) * exp(-P1/x)-nbb_func(x/Tin_T0)) << " "
              // y and mu distortion
              << Io_x3 * nY_func(x) * 0.25 * (Drho_rho-4.0/3.0*DN_N) << " "
              << Io_x3 * nM_func(x) * 1.40 * (Drho_rho-4.0/3.0*DN_N) << " "
              // normalized spectra
              << Io_x3 * 1.0/0.5421 * nD_func(x) << " " 
              << Io_x3 * 0.25 * nY_func(x) << " " << Io_x3 * 1.401 * nM_func(x) << " "
              << Io_x3 * 1.0/0.5421 * (nbb_func(x/Tin_T0) * exp(-P1/x)-nbb_func(x/TN_T0))/P1 << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}

//--------------------------------------------------------------------------------------------------
// epsilon for given mass at which
//--------------------------------------------------------------------------------------------------
double find_eps_Fixed_TCMB_PC(double m_dp, double TCMB_keV, Cosmos &cosm)
{
    std::ostringstream str;
    str << "find_eps_Fixed_TCMB_PC : TCMB_keV = " << TCMB_keV << endl;

    double zcon=cosm.m_dp_to_zcon(m_dp);
    double DT_TCMB=TCMB_keV*1.0e+3/cosm.Get_T_CMB_eV(zcon)-1.0;
    
    if(DT_TCMB<=0.0) return 0.0;
    
    Photon_Conversion_data_eps d={m_dp, DT_TCMB, cosm};
    double a=log(1.0e-16), b=log(1.0e-2), acc=1.0e-8;

    str << " search range = " << exp(a) << " " << exp(b);
    str << " boundary values = " << func_find_eps_DT_T(&a, &d) << " " << func_find_eps_DT_T(&b, &d);

    return exp(find_root_brent(func_find_eps_DT_T, &d, a, b, acc, str.str()));
}

//--------------------------------------------------------------------------------------------------
// output epsilon values for given DT_T
//--------------------------------------------------------------------------------------------------
void output_epsilon_for_const_TCMB(string filename, Cosmos &cosm)
{
    ofstream ofile(filename.c_str());
    ofile.precision(8);

    int np_m=1000;
    vector<double> m_dp_arr;
    init_xarr(1.0e-8, 1.0e-2, m_dp_arr, np_m, 1, 0);

    for(int i=0; i<np_m; i++)
    {
        ofile << m_dp_arr[i] << " "
              << find_eps_Fixed_TCMB_PC(m_dp_arr[i], 5.0, cosm) << " "
              << find_eps_Fixed_TCMB_PC(m_dp_arr[i], 10.0, cosm) << " "
              << find_eps_Fixed_TCMB_PC(m_dp_arr[i], 20.0, cosm) << " "
              << endl;
    }
    
    ofile.close();
    exit(1);
    
    return;
}
//==================================================================================================
//==================================================================================================
