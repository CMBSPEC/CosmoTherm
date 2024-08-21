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
            
            DT_TCMB=DTin_TCMB(1.0e-6, 100.0);
            DTN_Tin=DT_N_Tin(1.0e-6, 100.0);
            
            Drho_rho=Drho_rho_int(1.0e-6, 100.0, 1.0+DT_TCMB);
            DN_N    =DN_N_int(1.0e-6, 100.0, 1.0+DT_TCMB);
        }
    }
    else if(con_case=="axion")
        P1 = Drho_rho * G31_Int_pl/G41_Int_pl;
    else throw_error("Photon_Conversion_pars::set_params", "case unknown", 3);
    
    // checking some of the derived properties and functions
    //double Dr=Drho_rho_int(1.0e-6, 100.0, 1.0+DT_TCMB);
    //cout << Drho_rho << " " << Dr << " " << Drho_rho_int(1.0e-6, 100.0, 1.0-Dr/4.0) << endl;
    //cout << DT_TCMB << " " << -Dr/4.0 << endl;
    //exit(0);
    
    // for heating integral
    fcon_h = Drho_rho;
    
    // correct P1_in using proper initial temperature
    // P1/x == P1 / (Tin_TCMB xin) --> P1_in = P1 / Tin_TCMB == P1 / (1+DT_TCMB)
    P1_in=P1/(1.0+DT_TCMB);
}

//==================================================================================================
// compute proper energy density change with respect to initial blackbody spectrum at Tin > TCMB
//==================================================================================================
struct Photon_Conversion_data{ double gamma_xin; int pow; };

//--------------------------------------------------------------------------------------------------
// this is with respect to the initial blackbody at T=Tin>TCMB
//--------------------------------------------------------------------------------------------------
double func_npl(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl;
}

double func_Dn_int(double lxin, void *p)
{
    Photon_Conversion_data d=*((Photon_Conversion_data *)p);
    double xin=exp(lxin);
    double DP=one_minus_exp_mx(d.gamma_xin/xin); // 1-P = 1-exp(-gamma_x/x)
    double npl=nbb_func(xin);
    
    return pow(xin, d.pow+1) * npl * DP;
}

double Photon_Conversion_pars::Drho_rho_int(double xmin, double xmax, double Tin_TCMB)
{
    Photon_Conversion_data D={P1, 3};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(xmin), lxmax=log(xmax);

    // get blackbody integral part for chosen xmin and xmax
    double rhopl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get converted spectrum part
    D.gamma_xin=P1/Tin_TCMB; // P1 used TCMB(z_con) to normalize x==1 --> factor of TCMB/Tin
    double Drho=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_Dn_int, &D);

    return -Drho/rhopl_in;
}

double Photon_Conversion_pars::DN_N_int(double xmin, double xmax, double Tin_TCMB)
{
    Photon_Conversion_data D={P1, 2};
    double epsInt=1.0e-8, epsabs=1.0e-40, lxmin=log(xmin), lxmax=log(xmax);

    // get blackbody integral part for chosen xmin and xmax
    double Npl_in=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_npl, &D);
    
    // get converted spectrum part
    D.gamma_xin=P1/Tin_TCMB; // P1 used TCMB(z_con) to normalize x==1 --> factor of TCMB/Tin
    double DN=Integrate_using_Patterson_adaptive(lxmin, lxmax, epsInt, epsabs, func_Dn_int, &D);

    return -DN/Npl_in;
}

//==================================================================================================
// output P(x)
//==================================================================================================
void Photon_Conversion_pars::output_Drho_rho_int(double DTin_TCMB_min, double DTin_TCMB_max, int np)
{
    ofstream ofile("./Drho_rho_int_output.dat");
    ofile.precision(8);

    vector<double> xarr;
    init_xarr(DTin_TCMB_min, DTin_TCMB_max, xarr, np, 1, 0);

    for(int i=0; i<np; i++)
     ofile << xarr[i] << " " << Drho_rho_int(1.0e-6, 100.0, 1.0+xarr[i]) << endl;

    ofile.close();
    exit(1);
    
    return;
}

//==================================================================================================
// find proper Tin > TCMB for given parameters
//==================================================================================================
struct Photon_Conversion_data_Tin{ double xmin; double xmax; Photon_Conversion_pars *PC; };

double func_find_Tin(double *DTin_TCMB, void *p)
{
    Photon_Conversion_data_Tin d=*((Photon_Conversion_data_Tin *)p);
    
    double Tin_TCMB=1.0+(*DTin_TCMB);
    double Drho_rho_in=(d.PC)->Drho_rho_int(d.xmin, d.xmax, Tin_TCMB);
    
    double f =pow(1.0+Drho_rho_in, 0.25);
    double Df=(fabs(Drho_rho_in)<1.0e-6 ?
               Drho_rho_in/4.0*(1.0-3.0/8.0*Drho_rho_in*(1.0-7.0/12.0*Drho_rho_in) ) :
               f-1.0);
    
    // 1+DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) --> DTin_TCMB == 1/(1+Drho_rho_in)^(1/4) - 1 == (1-f)/f
    return (*DTin_TCMB) + Df/f;
}

//--------------------------------------------------------------------------------------------------
// temperature based on energy density constraint
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::DTin_TCMB(double xmin, double xmax)
{
    Photon_Conversion_data_Tin d={xmin, xmax, this};
    double a=0.0, b=10.0, acc=1.0e-8;
    return find_root_brent(func_find_Tin, &d, a, b, acc, "Photon_Conversion_pars::DTin_TCMB");
}

//--------------------------------------------------------------------------------------------------
// temperature based on Number density
//--------------------------------------------------------------------------------------------------
double Photon_Conversion_pars::DT_N_Tin(double xmin, double xmax)
{
    double DTin_TCMB_v=DTin_TCMB(xmin, xmax);
    double DN_N_in=DN_N_int(xmin, xmax, 1.0+DTin_TCMB_v);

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
//==================================================================================================
