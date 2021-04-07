//==================================================================================================
//
// terms related to simple Ly-c absorption [added JC, Aug 2018]
//
//==================================================================================================
#include "Photoionization_cross_section.h"

//==================================================================================================
// photo-ionization cross-sections
//==================================================================================================
namespace add_Lyc_absorption_functions
{
    //==============================================================================================
    // settings
    //==============================================================================================
    bool include_level_departure =0;  // departure of populations
    bool include_departure_BB    =0;  // departure from blackbody part
    bool include_HI_Lyc  =1;
    bool include_HeI_Lyc =1;
    bool include_HeII_Lyc=1;

    //==============================================================================================
    // variables and functions
    //==============================================================================================
    Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
    Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);

    double nu_ion_Lyc_HI(){ return LycHI.Get_nu_ionization(); }
    double sigma_Lyc_HI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double sigma_Lyc_HI(double nu){ return LycHI.sig_phot_ion(nu); }
    
    double nu_ion_Lyc_HeI(){ return 1.808123983152288*LycHI.Get_nu_ionization(); }
    double sigma_Lyc_HeI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double sigma_Lyc_HeI(double nu){ return LycHI.sig_phot_ion(nu/1.808123983152288); }

    double nu_ion_Lyc_HeII(){ return LycHeII.Get_nu_ionization(); }
    double sigma_Lyc_HeII_nuc(){ return LycHeII.sig_phot_ion_nuc(); }
    double sigma_Lyc_HeII(double nu){ return LycHeII.sig_phot_ion(nu); }
    
    //==============================================================================================
    // g(T) == f(T) exp(-xc)
    //==============================================================================================
    double gHI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }
    
    double gHeI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double qe=4.0*pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }
    
    double gHeII1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }

    static int Lyc_index_HI=0;
}

using namespace add_Lyc_absorption_functions;

void include_level_departure_on() { include_level_departure=1; }
void include_level_departure_off() { include_level_departure=0; }
void include_departure_BB_on() { include_departure_BB=1; }
void include_departure_BB_off() { include_departure_BB=0; }

//==================================================================================================
//
// Lyman-c absorption of hydrogen, HeI and HeII
//
//==================================================================================================
void add_Lyc_absorption_species_I(int k, double x, double xc, double Tg, double Drho,
                                  double N1s, double NeNc_gT, double csigma,
                                  double &Ci, double &Di, double &Ci_Lyc, double &Di_Lyc)
{
    // to cleanly include smooth transition at x<xc which avoids nans
    //double xsmooth=0.0;
    //if(x<xc) xsmooth=pow((x/xc-1.0)/0.01, 2)/2.0;
    if(x<xc) return;

    //----------------------------------------------------------------------------------------------
    // each terms is dnx/dt = - tauc * (1.0-exp(-muc-xe)) * Dn with tauc = c sig * N1s
    // Te energy contribution d2DI/dxdt = x^2 (x-xc) dnx/dt
    // Te energy rho derivative d3DI/dxdtdrho = x^2 (x-xc) dnx/dtdrho
    //----------------------------------------------------------------------------------------------
    // in addition due to departure from equilibrium we have
    // dnx/dt|_eq = tauc * [1.0-exp(-muc-xe)] [neq-nbb(x)]
    //            = tauc * exp(-muc-xe) * [1.0-exp(-(x-muc-xe))]/[1.0-exp(-x)]
    //            = tauc * [-nbb(x)]    * [1.0-exp(-(muc+xe-x))]
    //            = tauc * [exp(-muc-xe)-exp(-x)]/[1.0-exp(-x)]
    //----------------------------------------------------------------------------------------------
    double rho=1.0+Drho;
    double xe=x/rho, xec=xc/rho;
    //double Dx=-x*Drho/rho; // xe-x==x*(1/rho-1)==x*(1-rho)/rho==-x*Drho/rho

    // chemical potential
    double muc=(include_level_departure ? log(N1s/NeNc_gT)-xec : 0.0    );
    double one_m_expmxi=one_minus_exp_mx(muc+xe);
    //double one_m_expmxi=exp(-xsmooth)-exp(-xsmooth-muc-xe);

    // departure from equilibrium with respect to bb part
    //double Del=(include_departure_BB ? exp(-muc-xe)*one_minus_exp_mx(x-muc-xe)/one_minus_exp_mx(x) : 0.0);
    //double Del=(include_departure_BB ? -nbb_func(x)*one_minus_exp_mx(muc+Dx) : 0.0);
    double Del=(include_departure_BB ? (exp(-muc-xe)-exp(-x))/one_minus_exp_mx(x) : 0.0);
    //double Del=(include_departure_BB ? (exp(-xsmooth-muc-xe)-exp(-xsmooth-x))/one_minus_exp_mx(x) : 0.0);
    double tauc= N1s * csigma;

    if(muc+xe<-200.0){ cout << muc+xe << endl; wait_f_r(); }

    // absorption terms
    Ci_Lyc=-tauc * one_m_expmxi;  // ==-tauc * [1-exp(-xe-mu)]
    Di_Lyc= tauc * Del;           // == tauc * [1-exp(-xe-mu)] * [neq-nbb(x)]
    
    // total absorption terms
    Ci+=Ci_Lyc;
    Di+=Di_Lyc;

    return;
}

//==================================================================================================
//
// Lyman-c absorption of hydrogen, HeI and HeII [more stable version without mu_i]
//
//==================================================================================================
void add_Lyc_absorption_species(int k, double x, double xc, double Tg, double Drho,
                                double N1s, double NeNc_gT, double csigma,
                                double &Ci, double &Di,
                                double &Ci_Lyc, double &Di_Lyc,
                                double &dCi_Drho, double &dDi_Drho)
{
    if(x<xc) return;

    //----------------------------------------------------------------------------------------------
    // with tauc=(N1s-NeNc_gT*exp(xec-xe))*csigma
    // == - tauc * Dn - tauc * ng + NeNc_gT*exp(xec-xe)*csigma
    //----------------------------------------------------------------------------------------------
    double rho=1.0+Drho, xe=x/rho, xec=xc/rho;
    double tauc=(N1s-NeNc_gT*exp(xec-xe))*csigma;
    double fe=1.0/one_minus_exp_mx(xe), fg=1.0/one_minus_exp_mx(x); // == 1+n
    double ne=exp(-xe)*fe;

    // absorption terms
    Ci_Lyc=-tauc;

    Di_Lyc=0.0;
    if(include_departure_BB)    // <--> -tauc [ng-ne]
        Di_Lyc+=-tauc*(exp(-x)-exp(-xe))*fe*fg;

    if(include_level_departure) // <--> csigma Neq exp(-xe) - tauc ne == (Neq-N1s) csigma ne
        Di_Lyc+= (NeNc_gT*exp(xec-xe)-N1s*exp(-xe))*csigma*fe;

    // total absorption terms
    Ci+=Ci_Lyc;
    Di+=Di_Lyc;

    // derivative with respect to Drho
    double dtauc_Drho= NeNc_gT*exp(xec-xe)*csigma * (1.5+xec-xe)/rho;
    dCi_Drho=-dtauc_Drho;

    // when both ng-ne and Neq-Ni included dDi_Drho==-dtauc_Drho*(1+ng)
    dDi_Drho=0.0;
    if(include_departure_BB)
    {
        dDi_Drho+=-dtauc_Drho*(exp(-x)-exp(-xe))*fe*fg;
        dDi_Drho+= tauc * ne*fe * xe/rho;
    }
    if(include_level_departure)
    {
        dDi_Drho+=-(dtauc_Drho+N1s*exp(-xe)*xe/rho*csigma)*fe;
        dDi_Drho+=(NeNc_gT*exp(xec-xe)-N1s*exp(-xe))*csigma * ne*fe * xe/rho;
    }

    return;
}

//==================================================================================================
void add_Lyc_absorption(double z,
                        vars_PDE_def &V,
                        const vector<double> &xi,
                        vector<double> &Ci,
                        vector<double> &Di)
{
    double kappa_Lyc=const_cl*V.dt_dz;
    double Ne=V.Ne, Np=V.Np;
    double Tg=V.Tg, Te=V.Te, Drho=V.Drho;

    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();
    
    double NHI1s_gT=Ne*Np*gHI1s_eq(Te);
    double NHeI1s_gT=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_gT=Ne*V.NHeIII*gHeII1s_eq(Te);
    
    bool index_is_set=0;
    double fac_smooth=1.0; // to allow for modelling of sigma with smooth transition at x<xc

    for(int k=Lyc_index_HI; k<(int)xi.size(); k++)
    {
        V.Cx_HI1s[k]=V.Cx_HeI1s[k]=V.Cx_HeII1s[k]=0.0;
        V.Dx_HI1s[k]=V.Dx_HeI1s[k]=V.Dx_HeII1s[k]=0.0;
        V.dCx_HI1s_Drho[k]=V.dCx_HeI1s_Drho[k]=V.dCx_HeII1s_Drho[k]=0.0;
        V.dDx_HI1s_Drho[k]=V.dDx_HeI1s_Drho[k]=V.dDx_HeII1s_Drho[k]=0.0;

        double xc=const_h_kb*nu_ion_Lyc_HI()/Tg, sigma, csigma;
        
        // safe HI Ly-c index for faster integral evaluation [safty buffer of -10 added]
        if(xi[k]>=xc/fac_smooth && !index_is_set) { Lyc_index_HI=max(0, k-10); index_is_set=1; }

        if(xi[k]>=xc/fac_smooth && include_HI_Lyc)
        {
            // to model smooth transition to x<xc
            sigma=(xi[k]<xc ? sigma_Lyc_HI_nuc() : sigma_Lyc_HI(xi[k]*Tg/const_h_kb));
            csigma=kappa_Lyc*sigma;
            add_Lyc_absorption_species(k, xi[k], xc, Tg, Drho,
                                       NHI1s, NHI1s_gT, csigma,
                                       Ci[k], Di[k],
                                       V.Cx_HI1s[k], V.Dx_HI1s[k],
                                       V.dCx_HI1s_Drho[k], V.dDx_HI1s_Drho[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeI()/Tg;
        if(xi[k]>=xc/fac_smooth && include_HeI_Lyc)
        {
            // to model smooth transition to x<xc
            sigma=(xi[k]<xc ? sigma_Lyc_HeI_nuc() : sigma_Lyc_HeI(xi[k]*Tg/const_h_kb));
            csigma=kappa_Lyc*sigma;
            add_Lyc_absorption_species(k, xi[k], xc, Tg, Drho,
                                       NHeI1s, NHeI1s_gT, csigma,
                                       Ci[k], Di[k],
                                       V.Cx_HeI1s[k], V.Dx_HeI1s[k],
                                       V.dCx_HeI1s_Drho[k], V.dDx_HeI1s_Drho[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeII()/Tg;
        if(xi[k]>=xc/fac_smooth && include_HeII_Lyc)
        {
            // to model smooth transition to x<xc
            sigma=(xi[k]<xc ? sigma_Lyc_HeII_nuc() : sigma_Lyc_HeII(xi[k]*Tg/const_h_kb));
            csigma=kappa_Lyc*sigma;
            add_Lyc_absorption_species(k, xi[k], xc, Tg, Drho,
                                       NHeII1s, NHeII1s_gT, csigma,
                                       Ci[k], Di[k],
                                       V.Cx_HeII1s[k], V.Dx_HeII1s[k],
                                       V.dCx_HeII1s_Drho[k], V.dDx_HeII1s_Drho[k]);
        }
    }

    return;
}

//==================================================================================================
double compute_DX1s_Lyc_absorption(const vars_PDE_def &V,
                                   const vector<double> &Cx,
                                   const vector<double> &Dx,
                                   const vector<double> &yi)
{
    double dDN_dz=0.0;

    for(int k=max(1, Lyc_index_HI); k<(int)yi.size()-1; k++)
        dDN_dz+=(Cx[k] * yi[k] + Dx[k]) * V.Int_wx2[k];
    
    return dDN_dz * compute_N_g(V.Tg, 1.0)/V.NH;
}

//==================================================================================================
double compute_DXHI1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HI_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HI1s, V.Dx_HI1s, yi) : 0.0; }

double compute_DXHeI1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeI_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HeI1s, V.Dx_HeI1s, yi) : 0.0; }

double compute_DXHeII1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeII_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HeII1s, V.Dx_HeII1s, yi) : 0.0; }

//==================================================================================================
double compute_DXHI1s_Lyc_absorption_Drho(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HI_Lyc ? compute_DX1s_Lyc_absorption(V, V.dCx_HI1s_Drho, V.dDx_HI1s_Drho, yi) : 0.0; }

double compute_DXHeI1s_Lyc_absorption_Drho(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeI_Lyc ? compute_DX1s_Lyc_absorption(V, V.dCx_HeI1s_Drho, V.dDx_HeI1s_Drho, yi) : 0.0; }

double compute_DXHeII1s_Lyc_absorption_Drho(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeII_Lyc ? compute_DX1s_Lyc_absorption(V, V.dCx_HeII1s_Drho, V.dDx_HeII1s_Drho, yi) : 0.0; }

void update_all_Lyc_net_rates(vars_PDE_def &V, const vector<double> &yi)
{
    V.dXHI1s_dz_phot  =compute_DXHI1s_Lyc_absorption  (V, yi);
    V.dXHeI1s_dz_phot =compute_DXHeI1s_Lyc_absorption (V, yi);
    V.dXHeII1s_dz_phot=compute_DXHeII1s_Lyc_absorption(V, yi) - V.dXHeI1s_dz_phot;

    V.dXHI1s_dz_phot_Drho  =compute_DXHI1s_Lyc_absorption_Drho  (V, yi);
    V.dXHeI1s_dz_phot_Drho =compute_DXHeI1s_Lyc_absorption_Drho (V, yi);
    V.dXHeII1s_dz_phot_Drho=compute_DXHeII1s_Lyc_absorption_Drho(V, yi) - V.dXHeI1s_dz_phot_Drho;

    return;
}

double compute_dI_dz_Lyc(const vars_PDE_def &V)
{
    // == - xc * int x^2 dn_dz dx
    double dDI_dz=nu_ion_Lyc_HI() * V.dXHI1s_dz_phot;
    dDI_dz+=nu_ion_Lyc_HeI() * V.dXHeI1s_dz_phot;
    dDI_dz+=nu_ion_Lyc_HeII() * (V.dXHeII1s_dz_phot+V.dXHeI1s_dz_phot);

    return -V.NH/compute_N_g(V.Tg, 1.0) * const_h_kb/V.Tg * dDI_dz;
}

double compute_dI_dz_Lyc_Drho(const vars_PDE_def &V)
{
    // == - xc * int x^2 dn_dz dx
    double dDI_dzdDrho=nu_ion_Lyc_HI() * V.dXHI1s_dz_phot_Drho;
    dDI_dzdDrho+=nu_ion_Lyc_HeI() * V.dXHeI1s_dz_phot_Drho;
    dDI_dzdDrho+=nu_ion_Lyc_HeII() * (V.dXHeII1s_dz_phot_Drho+V.dXHeI1s_dz_phot_Drho);

    return -V.NH/compute_N_g(V.Tg, 1.0) * const_h_kb/V.Tg * dDI_dzdDrho;
}

double compute_dI_dzdyi_Lyc(const vars_PDE_def &V, int k)
{
    // == - xc * int x^2 dn_dz dx
    double dDI_dzdyi=nu_ion_Lyc_HI() * V.Cx_HI1s[k];
    dDI_dzdyi+=nu_ion_Lyc_HeI() * V.Cx_HeI1s[k];
    dDI_dzdyi+=nu_ion_Lyc_HeII() * V.Cx_HeII1s[k];

    return -const_h_kb/V.Tg * dDI_dzdyi; // returns -xc * dn_dzdyi == -xc * Cem-Lyc_x
}

//==================================================================================================
void output_Lyc_info(ofstream &file, double z,
                     const vars_PDE_def &V,
                     const ODE_solver::ODE_solver_Solution &Sz)
{
    double Ne=V.Ne, Np=V.Np, Te=V.Te;

    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();

    double NHI1s_eq=Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);

    double xec=const_h_kb*nu_ion_Lyc_HI()/Te;
    double muc=log(NHI1s/NHI1s_eq)-xec;
    file << z << " " << muc << " " << muc+xec << " ";

    xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
    muc=log(NHeI1s/NHeI1s_eq)-xec;
    file << muc << " " << muc+xec << " ";

    xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
    muc=log(NHeII1s/NHeII1s_eq)-xec;
    file << muc << " " << muc+xec << " ";

    file << V.XHI+V.Xp << " " << V.XHeI+V.XHeII+V.XHeIII << " "
         << V.XHeI << " " << V.XHeII << " " << V.XHeIII << " ";

    file << endl;
}

//==================================================================================================
//==================================================================================================
