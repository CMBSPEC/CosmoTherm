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
    bool include_level_departure   =1;  // departure of poluations
    bool include_departure_BB      =1;  // departure from blackbody part
    bool include_HI_Lyc  =1;
    bool include_HeI_Lyc =1;
    bool include_HeII_Lyc=0;

    //==============================================================================================
    // variables and functions
    //==============================================================================================
    Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
    Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);

    double smoothing_function(double nu_nuc){ return exp(-pow((nu_nuc-1.0)/0.01, 2)/2.0); }

    double nu_ion_Lyc_HI(){ return LycHI.Get_nu_ionization(); }
    double sigma_Lyc_HI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double sigma_Lyc_HI(double nu)
    {
        if(nu<=nu_ion_Lyc_HI())
            return sigma_Lyc_HI_nuc()*smoothing_function(nu/nu_ion_Lyc_HI());
        else return LycHI.sig_phot_ion(nu);
    }
    
    //double nu_ion_Lyc_HeI(){ return 26.6/13.6*LycHI.Get_nu_ionization(); }
    double nu_ion_Lyc_HeI(){ return 1.8081268264898094*LycHI.Get_nu_ionization(); } // Recfast++ ratio
    double sigma_Lyc_HeI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double sigma_Lyc_HeI(double nu)
    {
        if(nu<=nu_ion_Lyc_HeI())
            return sigma_Lyc_HeI_nuc()*smoothing_function(nu/nu_ion_Lyc_HeI());
        //else return LycHI.sig_phot_ion(nu*13.6/26.6);
        else return LycHI.sig_phot_ion(nu/1.8081268264898094);
    }

    double nu_ion_Lyc_HeII(){ return LycHeII.Get_nu_ionization(); }
    double sigma_Lyc_HeII_nuc(){ return LycHeII.sig_phot_ion_nuc(); }
    double sigma_Lyc_HeII(double nu)
    {
        if(nu<=nu_ion_Lyc_HeII())
            return sigma_Lyc_HeII_nuc()*smoothing_function(nu/nu_ion_Lyc_HeII());
        else return LycHeII.sig_phot_ion(nu);
    }
    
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
        //double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double mu_red=1.0/(1.0+const_me_mp); // to agree with current Recfast++ terms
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
void add_Lyc_absorption_species(int k, double x, double xc, double Tg, double rho,
                                double N1s, double NeNc_gT, double csigma,
                                double &Ci, double &Di, double &Ci_Lyc, double &Di_Lyc)
{
    //-----------------------------------------------------------------
    // each terms is dnx/dt = - c sig * N1s * (1.0-exp(-muc-xe)) * Dn
    // Te energy contribution d2DI/dxdt = x^2 (x-xc) dnx/dt
    // Te energy rho derivative d3DI/dxdtdrho = x^2 (x-xc) dnx/dtdrho
    //-----------------------------------------------------------------
    // in addition due to departure from equilibrium we have
    // dnx/dt|_eq = c sig * N1s * (1.0-exp(-muc-xe)) (neq-nbb(xi))
    //-----------------------------------------------------------------
    double xe=x/rho, xec=xc/rho;

    // chemical potential
    double muc=(include_level_departure ? log(N1s/NeNc_gT)-xec : 0.0    );

    // departure from equilibrium with respect to bb part
    double Dneq=(include_departure_BB ? nbb_func(muc+xe)-nbb_func(x) : 0.0);
    double exp_mmuxe=exp(-muc-xe);

    double tauc= N1s * csigma * (1.0-exp_mmuxe);

    // absorption terms
    Ci_Lyc=-tauc;
    Di_Lyc= tauc * Dneq;
    
    // total absorption terms
    Ci+=Ci_Lyc;
    Di+=Di_Lyc;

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
    double Tg=V.Tg, Te=V.Te, rho=Te/Tg;

    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();
    
    double NHI1s_eq=Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);
    
    bool index_is_set=0;

    for(int k=Lyc_index_HI; k<(int)xi.size(); k++)
    {
        V.Cx_HI1s [k]=V.Cx_HeI1s [k]=V.Cx_HeII1s [k]=0.0;
        V.CxS_HI1s[k]=V.CxS_HeI1s[k]=V.CxS_HeII1s[k]=0.0;

        double xc=const_h_kb*nu_ion_Lyc_HI()/Tg, csigma;
        
        // safe HI Ly-c index for faster integral evaluation [safty buffer of -10 added]
        if(xi[k]>=xc/2.0 && !index_is_set) { Lyc_index_HI=max(0, k-10); index_is_set=1; }

        if(xi[k]>=xc/2.0 && include_HI_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HI(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHI1s, NHI1s_eq, csigma,
                                       Ci[k], Di[k], V.Cx_HI1s[k], V.CxS_HI1s[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeI()/Tg;
        if(xi[k]>=xc/2.0 && include_HeI_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HeI(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHeI1s, NHeI1s_eq, csigma,
                                       Ci[k], Di[k], V.Cx_HeI1s[k], V.CxS_HeI1s[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeII()/Tg;
        if(xi[k]>=xc/2.0 && include_HeII_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HeII(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHeII1s, NHeII1s_eq, csigma,
                                       Ci[k], Di[k], V.Cx_HeII1s[k], V.CxS_HeII1s[k]);
        }
    }

    return;
}

//==================================================================================================
double compute_DX1s_Lyc_absorption(const vars_PDE_def &V,
                                   const vector<double> &Cx,
                                   const vector<double> &CxS,
                                   const vector<double> &yi)
{
    double dDN_dz=0.0;

    for(int k=max(1, Lyc_index_HI); k<(int)yi.size()-1; k++)
        dDN_dz+=(Cx[k] * yi[k] + CxS[k]) * V.Int_wx2[k];
    
    return dDN_dz * compute_N_g(V.Tg, 1.0)/V.NH;
}

//==================================================================================================
double compute_DXHI1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HI_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HI1s, V.CxS_HI1s, yi) : 0.0; }

double compute_DXHeI1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeI_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HeI1s, V.CxS_HeI1s, yi) : 0.0; }

double compute_DXHeII1s_Lyc_absorption(const vars_PDE_def &V, const vector<double> &yi)
{ return include_HeII_Lyc ? compute_DX1s_Lyc_absorption(V, V.Cx_HeII1s, V.CxS_HeII1s, yi) : 0.0; }

void update_all_Lyc_net_rates(vars_PDE_def &V, const vector<double> &yi)
{
    V.dXHI1s_dz_phot  =compute_DXHI1s_Lyc_absorption  (V, yi);
    V.dXHeI1s_dz_phot =compute_DXHeI1s_Lyc_absorption (V, yi);
    V.dXHeII1s_dz_phot=compute_DXHeII1s_Lyc_absorption(V, yi) - V.dXHeI1s_dz_phot;
    
    return;
}

double compute_dI_dz_Lyc(const vars_PDE_def &V)
{
    // == - xc * int x^2 dn_dz dx
    double dDI_dz=nu_ion_Lyc_HI() * define_PDE::Get_dXHI1s_dz_phot();
    dDI_dz+=nu_ion_Lyc_HeI() * define_PDE::Get_dXHeI1s_dz_phot();
    dDI_dz+=nu_ion_Lyc_HeII() * define_PDE::Get_dXHeII1s_dz_phot();

    return -V.NH/compute_N_g(V.Tg, 1.0) * const_h_kb/V.Tg * dDI_dz;
}

double compute_dI_dzdyi_Lyc(const vars_PDE_def &V, int k, double xk)
{
    // == - xc * int x^2 dn_dz dx
    double dDI_dzdyi=nu_ion_Lyc_HI() * V.Cx_HI1s[k];
    dDI_dzdyi+=nu_ion_Lyc_HeI() * V.Cx_HeI1s[k];
    dDI_dzdyi+=nu_ion_Lyc_HeII() * V.Cx_HeII1s[k];

    return - const_h_kb/(V.Tg*xk) * dDI_dzdyi; // returns -xc/x * dn_dzdyi == -xc/x * Cem-Lyc_x
}

//==================================================================================================
//==================================================================================================
