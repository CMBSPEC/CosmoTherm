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
                        vector<double> &Ci,
                        vector<double> &Di)
{
    double kappa_Lyc=-const_cl/V.Hz/(1.0+z);
    double Tg=V.Tg, Te=V.Te, rho=Te/Tg;
    // without including corrections to the populations this may be better
    //double Tg=V.Tg, Te=V.cosm->Te(z), rho=Te/Tg;
    double Ne=V.Ne, Np=V.Np, NHI1s=V.cosm->N1s(z);
    double NHeI1s=V.cosm->NHeI1s(z), NHeII1s=V.cosm->NHeII1s(z);
    
    double NHI1s_eq=Ne*Np*fHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*fHeI1s_eq(Te);
    double NHeII1s_eq=Ne*V.NHeIII*fHeII1s_eq(Te);

    //-----------------------------------------------------------------
    // each terms is dnx/dt = - sig * (N1s-N1s_eq exp(-xe)) * Dn
    // energy contribution d2DI/dxdt = x^2 (xc-x) dnx/dt
    // energy drho derivative d3DI/dxdtdrho = x^2 (xc-x) dnx/dtdrho
    //-----------------------------------------------------------------
    for(int k=0; k<(int)xi.size(); k++)
    {
        V.K_Lyc_x[k]=V.dK_drho_Lyc_x[k]=0.0;

        double nu=xi[k]*Tg/const_h_kb, xe=xi[k]/rho;
        double sigma=0.0, tau_tot=0.0;
        
        double xec=const_h_kb*nu_ion_Lyc_HI()/Te, xc, exp_mxe;
        if(xe>=xec)
        {
            xc=xec*rho; exp_mxe=exp(xec-xe); sigma=sigma_Lyc_HI(nu);
            tau_tot+=-sigma * (NHI1s-NHI1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k]+= -tau_tot * (xc-xi[k]);
            V.dK_drho_Lyc_x[k]+= -sigma * NHI1s_eq*exp_mxe * (xe-xec-1.5)/rho * (xc-xi[k]);
        }

        xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
        if(xe>=xec)
        {
            xc=xec*rho; exp_mxe=exp(xec-xe); sigma=sigma_Lyc_HeI(nu);
            tau_tot+=-sigma * (NHeI1s-NHeI1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k]+= -tau_tot * (xc-xi[k]);
            V.dK_drho_Lyc_x[k]+= -sigma * NHeI1s_eq*exp_mxe * (xe-xec-1.5)/rho * (xc-xi[k]);
        }

        xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
        if(xe>=xec)
        {
            xc=xec*rho; exp_mxe=exp(xec-xe); sigma=sigma_Lyc_HeII(nu);
            tau_tot+=-sigma * (NHeII1s-NHeII1s_eq*exp_mxe);
            // heating integrals
            V.K_Lyc_x[k]+= -tau_tot * (xc-xi[k]);
            V.dK_drho_Lyc_x[k]+= -sigma * NHeII1s_eq*exp_mxe * (xe-xec-1.5)/rho * (xc-xi[k]);
        }
 
        // dt_dz * tau_nu_dt
        tau_tot           *=kappa_Lyc;
        V.K_Lyc_x[k]      *=kappa_Lyc;
        V.dK_drho_Lyc_x[k]*=kappa_Lyc;
        
        Ci[k]+= tau_tot;
        // ensures that equilibrium is nbb(Te)
        Di[k]+= tau_tot * ( nbb_func(xi[k])-nbb_func(xe) );
    }

    return;
}

//==================================================================================================
double compute_virtual_dDI_dz_Lyc_absorption(double z,
                                             const vars_PDE_def &V,
                                             const vector<double> &xi,
                                             const vector<double> &yi,
                                             const vector<double> &Int_li)
{
    double Tg=V.Tg, Te=V.Te, rho=Te/Tg;
    double dDI_dz=0.0;

    for(int k=0; k<(int)xi.size(); k++)
    {
        double Dy=yi[k]+nbb_func(xi[k])-nbb_func(xi[k]/rho);
        dDI_dz+= pow(xi[k], 2) * V.K_Lyc_x[k] * Int_li[k] * Dy;
    }
    
    return dDI_dz;
}

//==================================================================================================
double compute_virtual_d2DI_dzdrho_Lyc_absorption(double z,
                                                  const vars_PDE_def &V,
                                                  const vector<double> &xi,
                                                  const vector<double> &yi,
                                                  const vector<double> &Int_li)
{
    double Tg=V.Tg, Te=V.Te, rho=Te/Tg;
    double d2DI_dzdrho=0.0;
    
    for(int k=0; k<(int)xi.size(); k++)
        {
            double Dy=yi[k]+nbb_func(xi[k])-nbb_func(xi[k]/rho);
            d2DI_dzdrho+= pow(xi[k], 2) * V.dK_drho_Lyc_x[k] * Int_li[k] * Dy;
        }
    
    return d2DI_dzdrho;
}

//==================================================================================================
//==================================================================================================
