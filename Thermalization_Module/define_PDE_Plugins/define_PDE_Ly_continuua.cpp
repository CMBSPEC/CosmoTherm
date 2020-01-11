//==================================================================================================
//
// terms related to simple Ly-c absorption [added JC, Aug 2018]
//
//==================================================================================================
#include "Photoionization_cross_section.h"
#include "Collisional_cross_sections.h"

//==================================================================================================
// photo-ionization cross-sections
//==================================================================================================
namespace add_Lyc_absorption_functions
{
    //==============================================================================================
    // settings
    //==============================================================================================
    bool include_level_departure   =0;  // departure of poluations
    bool include_departure_BB      =1;  // departure from blackbody part
    bool include_HI_Lyc  =1;
    bool include_HeI_Lyc =0;
    bool include_HeII_Lyc=0;
    bool include_Ly_c_heating=1;

    //==============================================================================================
    // variables and functions
    //==============================================================================================
    Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
    Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);
    
    double sigma_Lyc_HI(double nu){ return LycHI.sig_phot_ion(nu); }
    double sigma_Lyc_HI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double nu_ion_Lyc_HI(){ return LycHI.Get_nu_ionization(); }
    
    double sigma_Lyc_HeI(double nu){ return LycHI.sig_phot_ion(nu*13.6/26.6); }
    double sigma_Lyc_HeI_nuc(){ return LycHI.sig_phot_ion_nuc(); }
    double nu_ion_Lyc_HeI(){ return 26.6/13.6*LycHI.Get_nu_ionization(); }
    
    double sigma_Lyc_HeII(double nu){ return LycHeII.sig_phot_ion(nu); }
    double sigma_Lyc_HeII_nuc(){ return LycHeII.sig_phot_ion_nuc(); }
    double nu_ion_Lyc_HeII(){ return LycHeII.Get_nu_ionization(); }
    
    // g(T) == f(T) exp(-xc)
    double gHI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }
    
    double gHeI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 0.5/qe;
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

//==================================================================================================
//
// Lyman-c absorption of hydrogen, HeI and HeII
//
//==================================================================================================
void add_Lyc_absorption_species(int k, double x, double xc, double Tg, double rho,
                                double N1s, double NeNc_gT, double csigma,
                                double &Ci, double &Di, vars_PDE_def &V,
                                double &dX1sdz, double dX1sdzS)
{
    double xe=x/rho, xec=xc/rho;

    // chemical potential and derivative d(muc+xe)/drho
    double muc        =(include_level_departure ? log(N1s/NeNc_gT)-xec : 0.0    );
    double dmucxe_drho=(include_level_departure ? (1.5+xec-xe)/rho     : -xe/rho);

    // departure from equilibrium with respect to bb part
    double Dneq=(include_departure_BB ? nbb_func(muc+xe)-nbb_func(x) : 0.0);
    double exp_mmuxe=exp(-muc-xe);

    double tauc= N1s * csigma * (1.0-exp_mmuxe);
    double Dxc=x-xc;

    // absorption terms
    Ci+=-tauc;
    Di+= tauc * Dneq;

    // photo-ionization rates
    dX1sdz =-tauc        * compute_N_g(V.Tg, 1.0)/V.NH;
    dX1sdzS= tauc * Dneq * compute_N_g(V.Tg, 1.0)/V.NH;
    
    // related heating integrals
    if(include_Ly_c_heating)
    {
        V.K_Lyc_x      [k] +=-tauc * Dxc;
        V.dK_drho_Lyc_x[k] +=-N1s * csigma * exp_mmuxe * dmucxe_drho * Dxc;

        V.KS_Lyc_x      [k]+= tauc * Dxc * Dneq;
        V.dKS_drho_Lyc_x[k]+=-N1s * csigma * exp_mmuxe * dmucxe_drho * Dxc * (1.0+nbb_func(x));
    }
    
    return;
}

//==================================================================================================
void add_Lyc_absorption(double z,
                        vars_PDE_def &V,
                        const vector<double> &xi,
                        const vector<double> &Int_li,
                        vector<double> &Ci,
                        vector<double> &Di)
{
    double kappa_Lyc=-const_cl/V.Hz/(1.0+z);
    double Ne=V.Ne, Np=V.Np;
    double Tg=V.Tg, Te=V.Te, rho=Te/Tg;
    // when not including corrections to the populations this setting may be better
    //double Tg=V.Tg, Te=V.cosm->Te(z), rho=Te/Tg;
    
    double NHI1s=define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();
    
    double NHI1s_eq=Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);
    
    //-----------------------------------------------------------------
    // each terms is dnx/dt = - c sig * N1s * (1.0-exp(-muc-xe)) * Dn
    // Te energy contribution d2DI/dxdt = x^2 (x-xc) dnx/dt
    // Te energy rho derivative d3DI/dxdtdrho = x^2 (x-xc) dnx/dtdrho
    //-----------------------------------------------------------------
    // in addition due to departure from equilibrium we have
    // dnx/dt|_eq = c sig * N1s * (1.0-exp(-muc-xe)) (neq-nbb(xi))
    //-----------------------------------------------------------------
    bool index_is_set=0;

    for(int k=Lyc_index_HI; k<(int)xi.size(); k++)
    {
        V.K_Lyc_x[k]=V.dK_drho_Lyc_x[k]=0.0;
        V.KS_Lyc_x[k]=V.dKS_drho_Lyc_x[k]=0.0;
        V.DXHI1s_Lyc_x[k]=V.DXHeI1s_Lyc_x[k]=V.DXHeII1s_Lyc_x[k]=0.0;
        V.DXHI1sS_Lyc_x[k]=V.DXHeI1sS_Lyc_x[k]=V.DXHeII1sS_Lyc_x[k]=0.0;

        double xc=const_h_kb*nu_ion_Lyc_HI()/Tg, csigma;
        
        // safe HI Ly-c index for faster integral evaluation [safty buffer of -10 added]
        if(xi[k]>=xc && !index_is_set) { Lyc_index_HI=max(0, k-10); index_is_set=1; }

        if(xi[k]>=xc && include_HI_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HI(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHI1s, NHI1s_eq, csigma,
                                       Ci[k], Di[k], V,
                                       V.DXHI1s_Lyc_x[k], V.DXHI1sS_Lyc_x[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeI()/Tg;
        if(xi[k]>=xc && include_HeI_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HeI(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHeI1s, NHeI1s_eq, csigma,
                                       Ci[k], Di[k], V,
                                       V.DXHeI1s_Lyc_x[k], V.DXHeI1sS_Lyc_x[k]);
        }

        xc=const_h_kb*nu_ion_Lyc_HeII()/Tg;
        if(xi[k]>=xc && include_HeII_Lyc)
        {
            csigma=kappa_Lyc*sigma_Lyc_HeII(xi[k]*Tg/const_h_kb);
            add_Lyc_absorption_species(k, xi[k], xc, Tg, rho,
                                       NHeII1s, NHeII1s_eq, csigma,
                                       Ci[k], Di[k], V,
                                       V.DXHeII1s_Lyc_x[k], V.DXHeII1sS_Lyc_x[k]);
        }

        //------------------------------------------------------------------------------------------
        // convert to integral bin
        //------------------------------------------------------------------------------------------
        double Int_fac=pow(xi[k], 2) * Int_li[k];
            
        V.K_Lyc_x       [k]*=Int_fac;
        V.dK_drho_Lyc_x [k]*=Int_fac;

        V.KS_Lyc_x      [k]*=Int_fac;
        V.dKS_drho_Lyc_x[k]*=Int_fac;
        
        V.DXHI1s_Lyc_x  [k]*=Int_fac;
        V.DXHeI1s_Lyc_x [k]*=Int_fac;
        V.DXHeII1s_Lyc_x[k]*=Int_fac;
        
        V.DXHI1sS_Lyc_x  [k]*=Int_fac;
        V.DXHeI1sS_Lyc_x [k]*=Int_fac;
        V.DXHeII1sS_Lyc_x[k]*=Int_fac;
    }

    return;
}

//==================================================================================================
// energy taken/added to the photons minus the threshold energy [--> minus sign for Te equation]
//==================================================================================================
double compute_virtual_dDI_dz_Lyc_absorption(const vars_PDE_def &V,
                                             const vector<double> &yi)
{
    double dDI_dz=0.0;

    for(int k=Lyc_index_HI; k<(int)yi.size(); k++)
        dDI_dz+=V.K_Lyc_x[k]*yi[k]+V.KS_Lyc_x[k];
    
    return dDI_dz;
}

//==================================================================================================
// derivative with respect to rho
//==================================================================================================
double compute_virtual_d2DI_dzdrho_Lyc_absorption(const vars_PDE_def &V,
                                                  const vector<double> &yi)
{
    double d2DI_dzdrho=0.0;
    
    for(int k=max(1, Lyc_index_HI); k<(int)yi.size()-1; k++)
        d2DI_dzdrho+=V.dK_drho_Lyc_x[k]*yi[k]+V.dKS_drho_Lyc_x[k];

    return d2DI_dzdrho;
}

//==================================================================================================
double compute_DX1s_Lyc_absorption(const vector<double> &DX1s_Lyc_x,
                                   const vector<double> &DX1sS_Lyc_x,
                                   const vector<double> &yi)
{
    double dDN_dz=0.0;
    
    for(int k=max(1, Lyc_index_HI); k<(int)yi.size()-1; k++)
        dDN_dz += DX1s_Lyc_x[k] * yi[k] + DX1sS_Lyc_x[k];
    
    return dDN_dz;
}

double compute_DXHI1s_Lyc_absorption(const vars_PDE_def &V,
                                     const vector<double> &yi)
{ return include_HI_Lyc ? compute_DX1s_Lyc_absorption(V.DXHI1s_Lyc_x, V.DXHI1sS_Lyc_x, yi) : 0.0; }

double compute_DXHeI1s_Lyc_absorption(const vars_PDE_def &V,
                                      const vector<double> &yi)
{ return include_HeI_Lyc ? compute_DX1s_Lyc_absorption(V.DXHeI1s_Lyc_x, V.DXHeI1sS_Lyc_x, yi) : 0.0; }

double compute_DXHeII1s_Lyc_absorption(const vars_PDE_def &V,
                                       const vector<double> &yi)
{ return include_HeII_Lyc ? compute_DX1s_Lyc_absorption(V.DXHeII1s_Lyc_x, V.DXHeII1sS_Lyc_x, yi) : 0.0; }

//==================================================================================================
void add_Lyc_collisions(double z, vars_PDE_def &V, double df_coll[])
{
    double dt_dz=-1.0/V.Hz/(1.0+z);
    double Ne=V.Ne, Np=V.Np;
    double Te=V.Te;

    double NHI1s=define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();

    double NHI1s_eq=Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);

    // collisional ionization
    double CicHI  =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HI(), Te, sigma_Lyc_HI_nuc());
    double CicHeI =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HeI(), Te, sigma_Lyc_HeI_nuc());
    double CicHeII=Cic_exp_Mihalas_HeII  (Ne, nu_ion_Lyc_HeII(), Te, sigma_Lyc_HeII_nuc());

    double xec=const_h_kb*nu_ion_Lyc_HI()/Te;
    df_coll[0]+=CicHI  * (NHI1s_eq  -NHI1s  *exp(-xec)) *dt_dz;

    xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
    df_coll[1]+=CicHeI * (NHeI1s_eq -NHeI1s *exp(-xec)) *dt_dz;

    xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
    df_coll[2]+=CicHeII* (NHeII1s_eq-NHeII1s*exp(-xec)) *dt_dz;

    return;
}

//==================================================================================================
//==================================================================================================
