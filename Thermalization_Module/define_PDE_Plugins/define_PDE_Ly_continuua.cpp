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
    Photoionization_cross_section_SH LycHI(1, 0, 1, 1.0);
    Photoionization_cross_section_SH LycHeII(1, 0, 2, const_malpha_mp);
    
    double sigma_Lyc_HI(double nu){ return LycHI.sig_phot_ion(nu); }
    double nu_ion_Lyc_HI(){ return LycHI.Get_nu_ionization(); }
    
    double sigma_Lyc_HeI(double nu){ return LycHI.sig_phot_ion(nu*13.6/26.6); }
    double nu_ion_Lyc_HeI(){ return 26.6/13.6*LycHI.Get_nu_ionization(); }
    
    double sigma_Lyc_HeII(double nu){ return LycHeII.sig_phot_ion(nu); }
    double nu_ion_Lyc_HeII(){ return LycHeII.Get_nu_ionization(); }
    
    double fHI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }
    
    double fHeI1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 0.5/qe;
    }
    
    double fHeII1s_eq(double T)
    {
        double mu_red=1.0/(1.0+const_me_mp/const_malpha_mp);
        double qe=pow(TWOPI*const_me_gr*mu_red*const_kB*T/const_h/const_h, 1.5);
        return 1.0/qe;
    }
}

using namespace add_Lyc_absorption_functions;

//==================================================================================================
//
// Lyman-c absorption of hydrogen, HeI and HeII
//
//==================================================================================================
void add_Lyc_absorption(double z,
                        vars_PDE_def &V,
                        const vector<double> &xi,
                        vector<double> &Ci)
{
    double kappa_Lyc=-const_cl/V.Hz/(1.0+z);
    double Tg=V.Tg, Te=V.Te;
    double Ne=V.Ne, Np=V.Np, NHI1s=V.cosm->N1s(z);
    double NHeI1s=V.cosm->NHeI1s(z), NHeII1s=V.cosm->NHeII1s(z);
    
    double NHI1s_eq=Ne*Np*fHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*fHeI1s_eq(Te);
    double NHeII1s_eq=Ne*V.NHeIII*fHeII1s_eq(Te);

    //-----------------------------------------------------------------
    // each terms is dnx/dt = - sig * (N1s-N1s_eq exp(-xe)) * Dn
    // energy contribution d2DI/dxdt = x^2 (xc-x) dnx/dt < 0
    // energy drho derivative d3DI/dxdtdrho = x^2 (xc-x) dnx/dtdrho < 0
    //-----------------------------------------------------------------
    for(int k=0; k<(int)xi.size(); k++)
    {
        V.K_Lyc_x[k]=V.dK_drho_Lyc_x[k]=V.dnx_dz_drho_Lyc_x[k]=0.0;

        double nu=xi[k]*Tg/const_h_kb, rho=Te/Tg, xe=xi[k]/rho;
        double sigma=0.0, tau_tot=0.0;
        
        double xc=const_h_kb*nu_ion_Lyc_HI()/V.Tg, exp_mxe;
        if(xi[k]>=xc) {
            exp_mxe=exp(xc-xe); sigma=sigma_Lyc_HI(nu);
            tau_tot=-sigma * (NHI1s-NHI1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k] += tau_tot * (xi[k]-xc);
            V.dnx_dz_drho_Lyc_x[k]+=-sigma * NHI1s_eq*exp_mxe * (xe/rho-1.5)/rho;
            V.dK_drho_Lyc_x[k]+= V.dnx_dz_drho_Lyc_x[k] * (xc-xi[k]);
        }
        
        xc=const_h_kb*nu_ion_Lyc_HeI()/V.Tg;
        if(xi[k]>=xc) {
            exp_mxe=exp(xc-xe); sigma=sigma_Lyc_HeI(nu);
            tau_tot     +=-sigma * (NHeI1s-NHeI1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k] += tau_tot * (xi[k]-xc);
            V.dnx_dz_drho_Lyc_x[k]+=-sigma * NHeI1s_eq*exp_mxe * (xe/rho-1.5)/rho;
            V.dK_drho_Lyc_x[k]+= V.dnx_dz_drho_Lyc_x[k] * (xc-xi[k]);
        }
        
        xc=const_h_kb*nu_ion_Lyc_HeII()/V.Tg;
        if(xi[k]>=xc) {
            exp_mxe=exp(xc-xe); sigma=sigma_Lyc_HeII(nu);
            tau_tot     +=-sigma * (NHeII1s-NHeII1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k] += tau_tot * (xi[k]-xc);
            V.dnx_dz_drho_Lyc_x[k]+=-sigma * NHeII1s_eq*exp_mxe * (xe/rho-1.5)/rho;
            V.dK_drho_Lyc_x[k]+= V.dnx_dz_drho_Lyc_x[k] * (xc-xi[k]);
        }
        
        // dt_dz * tau_nu_dt
        tau_tot               *=kappa_Lyc;
        V.K_Lyc_x[k]          *=kappa_Lyc;
        V.dnx_dz_drho_Lyc_x[k]*=kappa_Lyc;
        V.dK_drho_Lyc_x[k]    *=kappa_Lyc;
        
        Ci[k]+= tau_tot;
    }

    return;
}

//==================================================================================================
double compute_dDI_dt_Lyc_absorption(double z,
                                     const vars_PDE_def &V,
                                     const vector<double> &xi,
                                     const vector<double> &yi,
                                     const vector<double> &Int_li)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    double dDI_dz=0.0;

    for(int k=0; k<(int)xi.size(); k++)
        dDI_dz+= pow(xi[k], 2) * V.K_Lyc_x[k] * Int_li[k] * yi[k];

    return dDI_dz / kappa_emission;
}

//==================================================================================================
double compute_d2DI_dtdrho_Lyc_absorption(double z,
                                          const vars_PDE_def &V,
                                          const vector<double> &xi,
                                          const vector<double> &yi,
                                          const vector<double> &Int_li)
{
    double kappa_emission=-V.tau_C/V.Hz/(1.0+z);
    double d2DI_dzdrho=0.0;
    
    for(int k=0; k<(int)xi.size(); k++)
        d2DI_dzdrho+= pow(xi[k], 2) * V.dK_drho_Lyc_x[k] * Int_li[k] * yi[k];
    
    return d2DI_dzdrho / kappa_emission;
}

//==================================================================================================
//==================================================================================================
