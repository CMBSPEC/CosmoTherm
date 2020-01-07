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
    //double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();
    
    double NHI1s_eq=Ne*Np*gHI1s_eq(Te);
    //double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);
    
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
        
        V.DXHI1s_Lyc_x[k]=0.0;
        
        double nu=xi[k]*Tg/const_h_kb, xe=xi[k]/rho;
        double csigma=0.0, tauc=0.0, muc=0.0, Dxc=0.0;
        double xc, exp_mmuxe, Dneq, dmucxe_drho;
        
        double xec=const_h_kb*nu_ion_Lyc_HI()/Te;
        if(xe>=xec)
        {
            // safe HI Ly-c index for faster integral evaluation [safty buffer of -10 added]
            if(!index_is_set){ Lyc_index_HI=max(0, k-10); index_is_set=1; }
            
            muc=log(NHI1s/NHI1s_eq)-xec;
            dmucxe_drho=(1.5+xec-xe)/rho; // d(muc+xe)/drho
            muc=0.0;
            dmucxe_drho=-xe/rho;

            xc=xec*rho; exp_mmuxe=exp(-muc-xe);
            csigma=kappa_Lyc*sigma_Lyc_HI(nu);
            tauc= NHI1s * csigma * (1.0-exp_mmuxe);
            Dxc=xi[k]-xc;
            Dneq=nbb_func(muc+xe)-nbb_func(xi[k]);
            Dneq=0.0;

            // absorption terms
            Ci[k]+=-tauc;
//            Di[k]+= tauc * Dneq;

            // related heating integrals
            V.K_Lyc_x      [k] +=-tauc * Dxc;
            V.dK_drho_Lyc_x[k] +=-NHI1s * csigma * exp_mmuxe * dmucxe_drho * Dxc;

//            V.KS_Lyc_x[k]+= tauc * Dxc * Dneq;
//            V.dKS_drho_Lyc_x[k]+=-NHI1s * csigma * exp_mmuxe * dmucxe_drho * Dxc * (1.0+nbb_func(xi[k]));
            
            // photo-ionization rates
            V.DXHI1s_Lyc_x[k]+=-tauc * compute_N_g(V.Tg, 1.0)/V.NH;
            
            // convert to integral bin
            double Int_fac=pow(xi[k], 2) * Int_li[k];
            V.K_Lyc_x       [k]*=Int_fac;
            V.dK_drho_Lyc_x [k]*=Int_fac;

            V.KS_Lyc_x      [k]*=Int_fac;
            V.dKS_drho_Lyc_x[k]*=Int_fac;
            
            V.DXHI1s_Lyc_x  [k]*=Int_fac;
        }
/*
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
*/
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
    
    for(int k=Lyc_index_HI; k<(int)yi.size(); k++)
        d2DI_dzdrho+=V.dK_drho_Lyc_x[k]*yi[k]+V.dKS_drho_Lyc_x[k];

    return d2DI_dzdrho;
}

//==================================================================================================
double compute_DXHI1s_Lyc_absorption(const vars_PDE_def &V,
                                     const vector<double> &yi)
{
    double dDN_dz=0.0;
    
    for(int k=Lyc_index_HI; k<(int)yi.size(); k++)
        dDN_dz += V.DXHI1s_Lyc_x[k] * yi[k];
    
    return dDN_dz;
}

//==================================================================================================
//==================================================================================================
