//====================================================================================================================
//
// The code computes plasma emissivities given a spectral distortion from a blackbody at the electron temperature.
// All outputs are in units Ne Nc c sigT.
//
// Author: Jens Chluba and Abir Sarkar
// The University of Manchester
//
// Date: Oct-Nov 2017
//====================================================================================================================
// 15.04.2018: added options for normalization of photon production rate in bin
// 10.03.2018: added setup for centered bins (only affects bf-part)
// 08.01.2018: added escape probabilies and setup for pre-computed N1s solution

//====================================================================================================================
// Standards
//====================================================================================================================
#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//====================================================================================================================
// Relevant external lib files
//====================================================================================================================
#include "Cosmos.h"
#include "Atom.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Patterson.h"
#include "Atomic_Source_term.h"

//====================================================================================================================
// settings for code
//====================================================================================================================
bool do_Nnu=1;                      // return N_nu=<2 nu^2/c^2 * dnx_dt>_bin instead of occupation number <dnx_dt>_bin
bool stim_emission=1;               // if factor (1+n_bb) is present or taken out; default == 1
bool do_per_Dnu=0;                  // devide by Dnu_bin
int verbosity_Atomic_Source_term=0;

#define center_bins                       // if defined then centered bins are used

//====================================================================================================================
// tuning parameters for free-bound transistions
//====================================================================================================================
double thresh_fac=500.0;           // free-bound cross section maximally up to this times the threshold

double eps_fb=1.0e-6;              // define width of free-bound emission profile based on exponential cutoff

//====================================================================================================================
using namespace std;

//====================================================================================================================
void Set_do_Nnu(){ do_Nnu=1; return; }             // return N_nu=<2 nu^2/c^2 * dnx_dt>_bin
void unSet_do_Nnu(){ do_Nnu=0; return; }           // return <dnx_dt>_bin

void Set_Norm_per_Dnu(){ do_per_Dnu=1; return; }   // <dn_dt>_bin / Dnu_bin
void unSet_Norm_per_Dnu(){ do_per_Dnu=0; return; } // <dn_dt>_bin

//====================================================================================================================
// locate frequency bin
//====================================================================================================================
int find_frequency_bin(const vector<double> &Earr, double E_nnp, unsigned long j=0)
{
    locate_JC(&Earr[0], Earr.size(), E_nnp, &j);
    return j;
}

//====================================================================================================================
double one_m_expmx(double x)
{
    //==============================================================================================
    // for small x use series expansion for 1-exp(-x)
    //==============================================================================================
    if(x<=0.001) return x*(1.0+(-0.5+(1.0/6+(-1.0/24+(1.0/120-1.0/720*x)*x)*x)*x)*x);
    else return 1.0-exp(-x);
}

double fi_eq(int i, double T, Gas_of_Atoms &HIA)
{
    double qe=pow(TWOPI*const_me_gr*HIA.Level(i).Get_mu_red()*const_kB*T/const_h/const_h, 1.5);
    return (2.0*HIA.Level(i).Get_l()+1.0)*exp(const_h_kb*HIA.Level(i).Get_nu_ion()/T)/qe;
}

double fi_eq(int n, int l, double T, Gas_of_Atoms &HIA)
{ return fi_eq(HIA.Get_Level_index(n, l), T, HIA); }

double xc_atom(int i, double T, Gas_of_Atoms &HIA)
{ return const_h_kb*HIA.Level(i).Get_nu_ion()/T; }

double xc_atom(int n, int l, double T, Gas_of_Atoms &HIA)
{ return xc_atom(HIA.Get_Level_index(n, l), T, HIA); }

//====================================================================================================================
double mu_func(double x, double (*Dn_n_f)(double)){ return -Dn_n_f(x)*one_m_expmx(x); }   // == -Dn/npl/(1+npl)
double Dn_n_m_one(double x){ return -1.0; }

//====================================================================================================================
//
// integral of distortion part over photoionization cross section
//
//====================================================================================================================
struct Data_for_Integral
{
    double Tbb;
    Electron_Level *Level;
    int n, l;
    double (*Dn_n_p)(double);
};

//====================================================================================================================
// correction to photo-ionization rate
//====================================================================================================================
double Integrand_Dn(double lnnu, void *p)
{
    Data_for_Integral *V=((Data_for_Integral *) p);
    
    double nu=exp(lnnu);
    double x=nu*const_h_kb/V->Tbb;
    double sigma_nl=V->Level->sig_phot_ion_lim(nu);
    return nu*pow(nu/const_cl, 2)*sigma_nl*exp(-x)*V->Dn_n_p(x)/one_m_expmx(x);
}

double R_nl_c_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double))
{
    Data_for_Integral IData;
    IData.Tbb=Tbb; IData.Level=&HA.Level(n, l); IData.n=n; IData.l=l; IData.Dn_n_p=Dn_n_fptr;
    
    void *p=&IData;
    double nua=HA.Level(n, l).Get_nu_ion();
    double epsrel=1.0e-6, epsabs=1.0e-100, r=0.0;
    
    r+=Integrate_using_Patterson_adaptive(log(nua), log(nua*5.0), epsrel, epsabs, Integrand_Dn, p);
    r+=Integrate_using_Patterson_adaptive(log(nua*5.0), log(nua*thresh_fac), epsrel, max(epsabs, abs(r*epsrel/100.0)), Integrand_Dn, p);
    
    return 2.0*FOURPI*r;
}

double R_c_nl_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double))
{
    double DR=R_nl_c_Dn(n, l, HA, Tbb, Dn_n_fptr);
    double Snl=S_fb_Dn(n, l, HA, Tbb, Dn_n_fptr);
    return (DR+Snl)*fi_eq(n, l, Tbb, HA);
}

//====================================================================================================================
// source term integral Si == Dalpha/fi - Dbeta
//====================================================================================================================
double Integrand_Sfb(double lnnu, void *p)
{
    Data_for_Integral *V=((Data_for_Integral *) p);
    
    double nu=exp(lnnu);
    double x=nu*const_h_kb/V->Tbb;
    double sigma_nl=V->Level->sig_phot_ion_lim(nu);
    // this is like Eq. (7c) in paper
    return -nu*pow(nu/const_cl, 2)*sigma_nl*exp(-x)*V->Dn_n_p(x);
}

double S_fb_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double))
{
    Data_for_Integral IData;
    IData.Tbb=Tbb; IData.Level=&HA.Level(n, l); IData.n=n; IData.l=l; IData.Dn_n_p=Dn_n_fptr;
    
    void *p=&IData;
    double nua=HA.Level(n, l).Get_nu_ion();
    double epsrel=1.0e-6, epsabs=1.0e-100, r=0.0;
    
    r+=Integrate_using_Patterson_adaptive(log(nua), log(nua*5.0), epsrel, epsabs, Integrand_Sfb, p);
    r+=Integrate_using_Patterson_adaptive(log(nua*5.0), log(nua*thresh_fac), epsrel, max(epsabs, abs(r*epsrel/100.0)), Integrand_Sfb, p);
    
    return 2.0*FOURPI*r;
}

//====================================================================================================================
//
// bound-bound conductances
//
//====================================================================================================================
void compute_conductances_bb(int n, int np, int bin, const vector<double> &nuarr, double qe, double (*Dn_n_f)(double),
                             Gas_of_Atoms &HIA, double Tg, double Hz, double N1s, bool Lyn_esc,
                             const vector<double> &bi, vector<double> &Garr)
{
#ifndef center_bins
    double Dnu=nuarr[bin+1]-nuarr[bin];
#else
    double Dnu=(nuarr[bin+1]-nuarr[bin-1])*0.5;
#endif

    // rewrote qnl * R_n_np = qnplp * R_np_n; also np>n
    Transition_Data_A T;
    double x21=const_h_kb*HIA.Level(1).nu_ul(np, n)/Tg;
    double stim=(stim_emission ? 1.0/one_m_expmx(x21) : 1.0);                   // == (1+nij) or 1
    double mu21=mu_func(x21, Dn_n_f);
    double Dn_n=Dn_n_f(x21), ex=exp(-x21);
    if(!do_Nnu) stim*=pow(const_cl/HIA.Level(1).nu_ul(np, n), 2)/(2.0*FOURPI);  // conversion to occupation #
    if(do_per_Dnu) stim/=Dnu;                                                   // devide by Dnu_bin

    double q_nplp_gwp=exp(const_h_kb*HIA.Level(np, 0).Get_nu_ion()/Tg);
    
    // Ly-n escape probability
    stim*=(Lyn_esc && n==1 ? TM_Pesc_Lyn(np, Hz, N1s, HIA) : 1.0);
    
    for(int l=0; l<n; l++)
    {
        int in=HIA.Get_Level_index(n, l);
        
        for(int lp=l-1; lp<=l+1; lp+=2)
        {
            if(lp>=0 && lp<np) // dipole transitions only
            {
                int inp=HIA.Get_Level_index(np, lp);

                // (np>n, lp) --> (n, l)
                T=HIA.Level(np, lp).Get_Data_A(n, l);
                double qnplp=(2.0*lp+1.0)*q_nplp_gwp;
                double R_np_n=T.A21*stim;
                
                // neglecting terms O(b_i * Dn/n)
                //Garr[bin]+=qnplp/qe*(bi[inp]-bi[in]+mu21)*R_np_n;
                // including all non-linear terms
                Garr[bin]+=qnplp/qe*(bi[inp]*(1.0+Dn_n*ex)-bi[in]*(1.0+Dn_n)+mu21)*R_np_n;
            }
        }
    }

    return;
}

//====================================================================================================================
void compute_G_res_bb(Gas_of_Atoms &HIA, double Tg, double Hz, double N1s, bool Lyn_esc,
                      double (*Dn_n_f)(double),
                      const vector<double> &nuarr, const vector<double> &bi,
                      vector<double> &Garr)
{
    int nShells=HIA.Get_nShells();
    double qe=pow(TWOPI*const_me_gr*HIA.Level(1, 0).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);

    //--------------------------------------------------------------------------------------
    // all bound bound transitions
    //--------------------------------------------------------------------------------------
    for(int n=1; n<nShells; n++)
    {
        for(int np=n+1; np<=nShells; np++)
        {
            double nu_nnp=HIA.Level(1).nu_ul(np, n);
            int bin=find_frequency_bin(nuarr, nu_nnp);
            
            if(bin<=1 || bin>=(int)nuarr.size()-1) continue;
            else compute_conductances_bb(n, np, bin, nuarr, qe, Dn_n_f, HIA, Tg, Hz, N1s, Lyn_esc, bi, Garr);
        }
    }
    
    return;
}

//====================================================================================================================
//
// free-bound conductances
//
//====================================================================================================================
void compute_G_res_fb_serial(Gas_of_Atoms &HIA, double Tg, double Hz, double N1s, double Te,
                             bool Lyc_esc, double (*Dn_n_fptr)(double),
                             const vector<double> &nuarr, const vector<double> &bi,
                             vector<double> &Garr)
{
    //--------------------------------------------------------------------------------------
    // add photoionization profile for unresolved states + DT terms
    //--------------------------------------------------------------------------------------
    int nShells=HIA.Get_nShells();
    double qe=pow(TWOPI*const_me_gr*HIA.Level(1).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);
    double Dnu_th=-const_kB*Tg/const_h*log(eps_fb);
    
    vector<double> f_nu(nuarr.size()), f_mu21(nuarr.size()), f_Dnu_stim(nuarr.size());
    
    Garr[0]=Garr[nuarr.size()-1]=0.0;
    for(int kE=1; kE<(int)nuarr.size()-1; kE++)
    {
#ifndef center_bins
        double nu=(nuarr[kE+1]+nuarr[kE])*0.5;
        double Dnu=nuarr[kE+1]-nuarr[kE];
#else
        double nu=nuarr[kE];
        double Dnu=(nuarr[kE+1]-nuarr[kE-1])*0.5;
#endif
        double x=const_h_kb*nu/Tg;
        double stim=(stim_emission ? exp(-x)/one_m_expmx(x) : exp(-x)); // == npl or npl / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);              // conversion to N_nu
        if(do_per_Dnu) stim/=Dnu;                                       // devide by Dnu_bin
        
        f_nu[kE]=nu;
        f_Dnu_stim[kE]=Dnu*stim;
        //f_mu21[kE]=mu_func(x, Dn_n_fptr);
        f_mu21[kE]=-Dn_n_fptr(x)/(1.0+exp(-x)/one_m_expmx(x));
        Garr[kE]=0.0; // reset
    }
    
    for(int n=2; n<=nShells; n++)
    {
        double nu_nnp=HIA.Level(n, 0).Get_nu_ion();
        int bin=find_frequency_bin(nuarr, nu_nnp);
        int bin_up=find_frequency_bin(nuarr, min(nu_nnp*thresh_fac, nu_nnp+Dnu_th), bin);
        
        if(bin<=1 || bin>=(int)nuarr.size()-1) continue;
        else
        {
            double xc=const_h_kb*HIA.Level(n, 0).Get_nu_ion()/Tg;
            double q_nl_gw=exp(xc);
            // add Ly-c escape if required
            q_nl_gw*=(Lyc_esc && n==1 ? TM_Pesc_Lyc(Hz, N1s, Te, HIA) : 1.0);

            for(int kE=bin; kE<(int)min(nuarr.size(), bin_up)-1; kE++)
            {
                for(int l=0; l<n; l++)
                {
                    int in=HIA.Get_Level_index(n, l);
                    
                    double sig_nu=HIA.Level(n, l).sig_phot_ion_lim(f_nu[kE]);
                    double Dnu_dbeta_dnu=f_Dnu_stim[kE]*sig_nu;
                    double qnl=(2.0*l+1.0)*q_nl_gw;

                    Garr[kE]+=qnl/qe*(f_mu21[kE]-bi[in])*Dnu_dbeta_dnu;
                }
            }
        }
    }

	return;
}

//====================================================================================================================
void compute_G_res_fb_parallel(Gas_of_Atoms &HIA, double Tg, double Hz, double N1s, double Te,
                               bool Lyc_esc, double (*Dn_n_fptr)(double),
                               const vector<double> &nuarr, const vector<double> &bi,
                               vector<double> &Garr)
{
    //--------------------------------------------------------------------------------------
    // add photoionization profile for unresolved states + DT terms
    //--------------------------------------------------------------------------------------
    int ntotHI=HIA.Get_total_number_of_Levels();
    double qe=pow(TWOPI*const_me_gr*HIA.Level(1).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);
    double Dnu_th=-const_kB*Tg/const_h*log(eps_fb);

    vector<double> f_nu(nuarr.size()), f_mu21(nuarr.size()), f_Dnu_stim(nuarr.size());
    vector<vector<double> > Gloc(ntotHI);

    Garr[0]=Garr[nuarr.size()-1]=0.0;
    for(int kE=1; kE<(int)nuarr.size()-1; kE++)
    {
#ifndef center_bins
        double nu=(nuarr[kE+1]+nuarr[kE])*0.5;
        double Dnu=nuarr[kE+1]-nuarr[kE];
#else
        double nu=nuarr[kE];
        double Dnu=(nuarr[kE+1]-nuarr[kE-1])*0.5;
#endif
        double x=const_h_kb*nu/Tg;
        double stim=(stim_emission ? exp(-x)/one_m_expmx(x) : exp(-x)); // == npl or npl / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);              // conversion to N_nu
        if(do_per_Dnu) stim/=Dnu;                                       // devide by Dnu_bin

        f_nu[kE]=nu;
        f_Dnu_stim[kE]=Dnu*stim;
        //f_mu21[kE]=mu_func(x, Dn_n_fptr);
        f_mu21[kE]=-Dn_n_fptr(x)/(1.0+exp(-x)/one_m_expmx(x));
        Garr[kE]=0.0; // reset
    }

#pragma omp parallel for default(shared) schedule(dynamic)
    for(int nl=0; nl<ntotHI; nl++)
    {
        Electron_Level &EL=HIA.Level(nl);
        Gloc[nl].resize(nuarr.size(), 0.0);
        
        double nu_nnp=EL.Get_nu_ion();
        int bin=find_frequency_bin(nuarr, nu_nnp);
        int bin_up=find_frequency_bin(nuarr, min(nu_nnp*thresh_fac, nu_nnp+Dnu_th), bin);
        
        if(bin<=1 || bin>=(int)nuarr.size()-1) continue;
        else
        {
            double xc=const_h_kb*EL.Get_nu_ion()/Tg;
            double q_nl_gw=exp(xc);
            // add Ly-c escape if required
            q_nl_gw*=(Lyc_esc && nl==0 ? TM_Pesc_Lyc(Hz, N1s, Te, HIA) : 1.0);
            
            for(int kE=bin; kE<(int)min(nuarr.size(), bin_up)-1; kE++)
            {
                double sig_nu=EL.sig_phot_ion_lim(f_nu[kE]);
                double Dnu_dbeta_dnu=f_Dnu_stim[kE] * sig_nu;
                double qnl=(2.0*EL.Get_l()+1.0)*q_nl_gw;

                Gloc[nl][kE]=qnl/qe*(f_mu21[kE]-bi[nl])*Dnu_dbeta_dnu;
            }
        }
    }

    // copy to array for return
    for(int nl=0; nl<ntotHI; nl++)
        for(int kE=1; kE<(int)nuarr.size()-1; kE++) Garr[kE]+=Gloc[nl][kE];

    return;
}

//====================================================================================================================
void compute_G_res_fb(Gas_of_Atoms &HIA, double Tg, double Hz, double N1s, double Te,
                      bool Lyc_esc, double (*Dn_n_fptr)(double),
                      const vector<double> &nuarr, const vector<double> &bi,
                      vector<double> &Garr)
{
#ifdef NOOPENMP
    compute_G_res_fb_serial(HIA, Tg, Hz, N1s, Te, Lyc_esc, Dn_n_fptr, nuarr, bi, Garr);
#else
    compute_G_res_fb_serial(HIA, Tg, Hz, N1s, Te, Lyc_esc, Dn_n_fptr, nuarr, bi, Garr);
    //compute_G_res_fb_parallel(HIA, Tg, Hz, N1s, Te, Lyc_esc, Dn_n_fptr, nuarr, bi, Garr);
#endif
    return;
}

//====================================================================================================================
//
// compute the conductances given b_i and conditions of the meadium
//
//====================================================================================================================
void compute_bb_fb_conductances(bool Lyn_esc, bool Lyc_esc,
                                all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                const vector<double> &xarr,
                                const vector<double> &bi,
                                bool do_bb, bool do_fb,
                                double (*Dn_n_f)(double x),
                                vector<double> &dnx_dt)
{
    //================================================================================================
    // return if nothing to do
    //================================================================================================
    if(!do_bb && !do_fb) return;
    
    //================================================================================================
    // info
    //================================================================================================
    int nShells=HIA.Get_nShells();
    // make lower frequency not too close to threshold to avoid that emission is lost...
    double numin=min(HIA.Level(nShells, 0).Get_nu_ion(), HIA.Level(0).nu_ul(nShells, nShells-1))*0.85;
    double numax=HIA.Level(0).Get_nu_ion()*thresh_fac; // thresh_fac ~ 20 or 30
    
    //================================================================================================
    // select frequencies to compute things at
    //================================================================================================
    int nx=xarr.size(), ixmin=nx;
    vector<double> nuarr;
    for(int k=0; k<nx; k++)
    {
        double nu=xarr[k]*D.Tg/const_h_kb;
        
        if(nu>=numin)
        {
            if(nu>numax) break;
            nuarr.push_back(nu);
            if(ixmin>k) ixmin=k; // save lowest index for later output part
        }
    }
    
    if(verbosity_Atomic_Source_term>0) cout << " computing emission at " << nuarr.size() << " frequencies." << endl;
    
    //================================================================================================
    // get emission in bins
    //================================================================================================
    vector<double> Garrbb(nuarr.size(), 0.0);
    if(do_bb) compute_G_res_bb(HIA, D.Tg, D.Hz, D.N1s, Lyn_esc, Dn_n_f, nuarr, bi, Garrbb);
    
    vector<double> Garrfb(nuarr.size(), 0.0);
    if(do_fb) compute_G_res_fb(HIA, D.Tg, D.Hz, D.N1s, D.Te, Lyc_esc, Dn_n_f, nuarr, bi, Garrfb);
    
    //================================================================================================
    // return result
    //================================================================================================
    for(int k=0; k<nx; k++) dnx_dt[k]=0.0;
    
    for(int m=0; m<(int)nuarr.size(); m++)
    {
        dnx_dt[ixmin+m]=(Garrbb[m]+Garrfb[m])/const_sigT;  // in units of sigma_T
        //cout << nuarr[m] << " " << dnx_dt[ixmin+m] << endl;
    }
    
    return;
}

//====================================================================================================================
//
// evaluate recombination rates and distortion integrals
//
//====================================================================================================================
void compute_R_nl_c_bb(int neq, bool Lyc_esc,
                       const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                       double (*Dn_n_f)(double x),
                       const vector<double> &Ric_coll_vec,
                       vector<double> &Ric_vec, vector<double> &Si)
{
    //================================================================================================
    // ground state treated separately
    //================================================================================================
    double fac_Lyc=(Lyc_esc ? TM_Pesc_Lyc(D.Hz, D.N1s, D.Te, HIA) : 1.0);
    double DRbf=R_nl_c_Dn(1, 0, HIA, D.Tg, Dn_n_f);
    Ric_vec[0]=fac_Lyc*(HIA.Level(0).R_nl_c(D.Tg)+DRbf)+Ric_coll_vec[0];
    // distortion correction term
    Si[0]=fac_Lyc*S_fb_Dn(1, 0, HIA, D.Tg, Dn_n_f);

    // integrals have to be done one by one because of interpolations in HIA.
#pragma omp parallel for default(shared) schedule(dynamic)  // seems to be the optimal configuration
    for(int m=1; m<neq; m++)
        Ric_vec[m]=HIA.Level(m).R_nl_c(D.Tg)+Ric_coll_vec[m];
#pragma omp barrier

#pragma omp parallel for default(shared) schedule(dynamic)  // seems to be the optimal configuration
    for(int m=1; m<neq; m++)
    {
        DRbf=R_nl_c_Dn(HIA.Level(m).Get_n(), HIA.Level(m).Get_l(), HIA, D.Tg, Dn_n_f);
        Ric_vec[m]+=DRbf;
    }
#pragma omp barrier

    // distortion correction term
#pragma omp parallel for default(shared) schedule(dynamic)  // seems to be the optimal configuration
    for(int m=1; m<neq; m++)
        Si[m]=S_fb_Dn(HIA.Level(m).Get_n(), HIA.Level(m).Get_l(), HIA, D.Tg, Dn_n_f);
#pragma omp barrier
    //================================================================================================

    return;
}

//====================================================================================================================
//
// evaluate remaining source term
//
//====================================================================================================================
void add_bb_source_terms(int neq, bool Lyn_esc,
                         const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                         double (*Dn_n_f)(double x),
                         vector<double> &Si)
{
    //================================================================================================
    // set up remaining source terms
    //================================================================================================
    for(int m=0; m<neq; m++)
    {
        int n=HIA.Level(m).Get_n(), l=HIA.Level(m).Get_l();
        
        //============================================================================================
        // add all the transitions downward from the level m
        //============================================================================================
        Transition_Data_A T;
        int nt=HIA.Level(m).Get_n_down_lm1();
        double x21;
        
        for(int k=0; k<nt; k++)
        {
            T=HIA.Level(m).Get_Data_A_lm1(k);
            x21=const_h_kb*T.Dnu/D.Tg;
            // add Ly-n escape probability
            double fac=(Lyn_esc && T.np==1 ? TM_Pesc_Lyn(n, D.Hz, D.N1s, HIA) : 1.0);
            Si[m]+=fac*T.A21*Dn_n_f(x21);
        }
        
        nt=HIA.Level(m).Get_n_down_lp1();
        for(int k=0; k<nt; k++)
        {
            T=HIA.Level(m).Get_Data_A_lp1(k);
            x21=const_h_kb*T.Dnu/D.Tg;
            Si[m]+=T.A21*Dn_n_f(x21);
        }
        
        //============================================================================================
        // add all the transitions into the level from l-1 and l+1 levels with np>n
        //============================================================================================
        double gw=2.0*l+1.0, gwp;
        
        for(int np=n+1; np<=HIA.Get_nShells(); np++)
            for(int lp=l-1; lp<=l+1; lp+=2)
                if(lp>=0 && lp<np)
                {
                    T=HIA.Level(np, lp).Get_Data_A(n, l);
                    x21=const_h_kb*T.Dnu/D.Tg;
                    gwp=2.0*lp+1;
                    // add Ly-n escape probability
                    double fac=(Lyn_esc && n==1 ? TM_Pesc_Lyn(np, D.Hz, D.N1s, HIA) : 1.0);
                    Si[m]-=fac*T.A21*gwp/gw*exp(-x21)*Dn_n_f(x21);
                }
    }

    return;
}

//====================================================================================================================
//
// evaluate approximate quasi-stationary solution
//
//====================================================================================================================
void compute_QS_sol_2s_2p(int neq,
                          const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                          double (*Dn_n_f)(double x),
                          const vector<double> &Ric_vec, const vector<double> &Si,
                          double &sol_X2s, double &sol_X2p)
{
    //================================================================================================
    // return quasi-stationary solutions
    //================================================================================================
    double DR_c_nl=(R_nl_c_Dn(2, 0, HIA, D.Tg, Dn_n_f)+Si[1])*fi_eq(2, 0, D.Tg, HIA);
    
    sol_X2s=( (HIA.Level(1).R_c_nl(D.Tg)+DR_c_nl)*D.Ne*D.Np
               +D.N1s*const_HI_A2s_1s_0*exp(-const_h_kb*HIA.Level(2, 0).Get_Dnu_1s()/D.TCMB) )
                /(const_HI_A2s_1s_0+Ric_vec[1])/D.NH;
    
    double A21_eff=TM_Pesc_Lyn(2, D.Hz, D.N1s, HIA)*HIA.Level(2, 1).Get_A21(1, 0);
    DR_c_nl=(R_nl_c_Dn(2, 1, HIA, D.Tg, Dn_n_f)+Si[2])*fi_eq(2, 1, D.Tg, HIA);
    
    sol_X2p=( (HIA.Level(2).R_c_nl(D.Tg)+DR_c_nl)*D.Ne*D.Np
               +3.0*D.N1s*A21_eff*exp(-const_h_kb*HIA.Level(2, 1).Get_Dnu_1s()/D.TCMB) )
                /(A21_eff+Ric_vec[2])/D.NH;
    
    return;
}

//====================================================================================================================
//
// main call of code
//
//--------------------------------------------------------------------------------------------------------------------
// N1s_mode == 0: b1s is computed internally [two iterations, first for standard CCR part]
//          == 1: b1s is set to provided solution
// Lyn_esc  == 0: set Pesc = 1.0, 1: use Sobolev for Lyn       [only at z<30000]
// Lyc_esc  == 0: set Pesc = 1.0, 1: use CS2007 for Lyc-escape [only at z<30000]
//--------------------------------------------------------------------------------------------------------------------
// vector<vector<double> > bi: will contain solutions for each iteration
//====================================================================================================================
void compute_source_terms_atomic(int N1s_mode, bool Lyn_esc, bool Lyc_esc,
                                 all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                 const vector<double> &xarr,
                                 vector<vector<double> > &bi, Sparse_Matrix &Mat,
                                 //----------------------------------------------
                                 double (*Dn_n_func_DT)(double x),
                                 double (*Dn_n_func_dist)(double x),
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dt)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIA.Get_total_number_of_Levels();

    //================================================================================================
    // Vectors storing rates and the departure coefficients
    //================================================================================================
    vector<double> Ric_vec(neq);          // photoionization rates
    vector<double> Ric_coll_vec(neq, 0);  // collisional ionization coefficient
    vector<double> Si(neq);
    if(bi.size()==0){ bi.resize(2); bi[0].resize(neq, 0.0); bi[1].resize(neq, 0.0); }
    
    //================================================================================================
    // start computations
    //================================================================================================
    if(verbosity_Atomic_Source_term>0) cout << " Computing atomic rates for Tg= " << D.Tg << endl;
    
    //================================================================================================
    // add collisional ionization
    //================================================================================================
    add_Cic_ci(D.Te, D.Ne, HIA, Ric_coll_vec);

    //================================================================================================
    // recombination rates and source term contributions
    //================================================================================================
    int it_max=1;
    double (*fptr)(double)=Dn_n_func_DT;
    if(N1s_mode==0){ it_max=2; N1s_mode=1; }
    
    compute_R_nl_c_bb(neq, Lyc_esc, D, HIA, fptr, Ric_coll_vec, Ric_vec, Si);
    
    // save quasi-stationary solutions for X2s and X2p (has to be done before adding the bb-sources)
    compute_QS_sol_2s_2p(neq, D, HIA, fptr, Ric_vec, Si, D.sol_X2s, D.sol_X2p);

    // add bound-bound source terms
    add_bb_source_terms(neq, Lyn_esc, D, HIA, fptr, Si);
    
    double DS1s=Si[0]; // save info of evaluation for later
    
    for(int it=0; it<it_max; it++)
    {
        if(it==1)
        {
            //============================================================================================
            // compute correction to 1s-equation given the solutions for b_i^CR
            //============================================================================================
            vector<double> row_K(neq);
            Get_row_nl(0, neq, Lyn_esc, D, HIA, fptr, row_K, Ric_vec);
            for(int k=0; k<neq; k++) DS1s-=row_K[k]*bi[it-1][k];  // subtracting this restores b1s=b1s_rec

            //============================================================================================
            // update rates with distortions included
            //============================================================================================
            fptr=Dn_n_func_dist;
            
            compute_R_nl_c_bb(neq, Lyc_esc, D, HIA, fptr, Ric_coll_vec, Ric_vec, Si);
            
            // save quasi-stationary solutions for X2s and X2p (has to be done before adding the bb-sources)
            compute_QS_sol_2s_2p(neq, D, HIA, fptr, Ric_vec, Si, D.sol_X2s, D.sol_X2p);

            // add bound-bound source terms
            add_bb_source_terms(neq, Lyn_esc, D, HIA, fptr, Si);

            // substract correction for ground-level imbalance; this ensures b1s=b1s_rec
            Si[0]-=DS1s;
            N1s_mode=0;
        }
        
        //------------------------------------------------------------------------------------------------
        // if N1s_mode==0 --> just use source term as given
        // if N1s_mode==1 --> set Si[0]=b1s_solution (for given 1s solution)
        //------------------------------------------------------------------------------------------------
        Si[0]=(N1s_mode==0 ? Si[0] : D.N1s/D.N1s_eq-1.0);

        //================================================================================================
        // fill transition matrix M_ij = Gamma_i delta_ij - (1-d_ij) R_i-->j
        //================================================================================================
        compute_transition_matrix(neq, N1s_mode, Lyn_esc, D, HIA, fptr, Ric_vec, Mat);
        
        //================================================================================================
        // Solve system
        //================================================================================================
        if(verbosity_Atomic_Source_term>0) cout << " Solving System for departure coefficients" << endl;
        
        double tol=1.0e-16;
        Solve_LA_system(Mat, Si, bi[it], tol);
        if(N1s_mode==1) bi[it][0]=D.N1s/D.N1s_eq-1.0;

        //for(int m=0; m<neq; m++) cout << " it= " << it << " z= " << D.z << " " << bi[it][m] << endl;
    }

    //================================================================================================
    // print of departure coefficients
    //================================================================================================
    if(verbosity_Atomic_Source_term>1) for(int m=0; m<neq; m++)
    {
        cout << D.Tg/2.725-1.0 << " " << bi[0][m] << " " << Si[m]
             << " n= " << HIA.Level(m).Get_n()
             << " l= " << HIA.Level(m).Get_l()
             << " i= " << m << endl;
    }
    if(verbosity_Atomic_Source_term>2) wait_f_r();

    //================================================================================================
    // compute emission term dn_dt_atomic for given x=hnu/kT values
    //================================================================================================

    return;
}


//====================================================================================================================
//
// version with one iteration only using fully quasi-stationary solution only
//
//====================================================================================================================
void compute_source_terms_atomic(bool Lyn_esc, bool Lyc_esc,
                                 all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                 const vector<double> &xarr,
                                 vector<double> &bi, Sparse_Matrix &Mat,
                                 //----------------------------------------------
                                 double (*Dn_n_func_dist)(double x),
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dt)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIA.Get_total_number_of_Levels();
    
    //================================================================================================
    // Vectors storing rates and the departure coefficients
    //================================================================================================
    vector<double> Ric_vec(neq);          // photoionization rates
    vector<double> Ric_coll_vec(neq, 0);  // collisional ionization coefficient
    vector<double> Si(neq);
    if(bi.size()==0) bi.resize(neq, 0.0);
    
    //================================================================================================
    // start computations
    //================================================================================================
    if(verbosity_Atomic_Source_term>0) cout << " Computing atomic rates for Tg= " << D.Tg << endl;
    
    //================================================================================================
    // add collisional ionization
    //================================================================================================
    add_Cic_ci(D.Te, D.Ne, HIA, Ric_coll_vec);
    
    //================================================================================================
    // recombination rates and source term contributions
    //================================================================================================
    double (*fptr)(double)=Dn_n_func_dist;
    
    compute_R_nl_c_bb(neq, Lyc_esc, D, HIA, fptr, Ric_coll_vec, Ric_vec, Si);
    
    // save quasi-stationary solutions for X2s and X2p (has to be done before adding the bb-sources)
    compute_QS_sol_2s_2p(neq, D, HIA, fptr, Ric_vec, Si, D.sol_X2s, D.sol_X2p);
    
    // add bound-bound source terms
    add_bb_source_terms(neq, Lyn_esc, D, HIA, fptr, Si);
    
    //================================================================================================
    // fill transition matrix M_ij = Gamma_i delta_ij - (1-d_ij) R_i-->j
    //================================================================================================
    compute_transition_matrix(neq, 0, Lyn_esc, D, HIA, fptr, Ric_vec, Mat);

    //================================================================================================
    // Solve system
    //================================================================================================
    if(verbosity_Atomic_Source_term>0) cout << " Solving System for departure coefficients" << endl;
    
    double tol=1.0e-8;
    Solve_LA_system(Mat, Si, bi, tol);
    
    //================================================================================================
    // print of departure coefficients
    //================================================================================================
    if(verbosity_Atomic_Source_term>1) for(int m=0; m<neq; m++)
    {
        cout << D.Tg/2.725-1.0 << " " << bi[m] << " " << Si[m]
             << " n= " << HIA.Level(m).Get_n()
             << " l= " << HIA.Level(m).Get_l()
             << " i= " << m << endl;
    }
    if(verbosity_Atomic_Source_term>2) wait_f_r();

    //================================================================================================
    // compute emission term dn_dt_atomic for given x=hnu/kT values
    //================================================================================================
    compute_bb_fb_conductances(Lyn_esc, Lyc_esc, D, HIA, xarr, bi, do_bb, do_fb, fptr, dnx_dt);
    
    return;
}

//====================================================================================================================
// only add Ly-c absorption with simple equilibrium b1s
//====================================================================================================================
void compute_source_term_Lyc_eq(all_z_dep_vars &D, Gas_of_Atoms &HIA,
                                const vector<double> &xarr,
                                //----------------------------------------------
                                double (*Dn_n_func_dist)(double x),
                                vector<double> &dnx_dt)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIA.Get_total_number_of_Levels();
    vector<double> bi(neq, 0.0);
    double (*fptr)(double)=Dn_n_func_dist;
    
    //================================================================================================
    // compute emission term dn_dt_atomic for given x=hnu/kT values
    //================================================================================================
    compute_bb_fb_conductances(0, 0, D, HIA, xarr, bi, 0, 1, fptr, dnx_dt);
    
    return;
}

//====================================================================================================================
//
// free-free output for comparison
//
//====================================================================================================================
void compute_source_term_ff(const all_z_dep_vars &D,
                            double (*Dn_n_f)(double x),
                            const vector<double> &xarr,
                            vector<double> &dnx_dt)
{
    double The=const_kb_mec2*D.Te;
    double sigma_i=3.8e-33*const_sigT/pow(The, 3.5); // approximate free-free coefficient

    for(int k=0; k<(int)xarr.size()-1; k++)
    {
        double nu =(xarr[k+1]+xarr[k])*0.5*D.Tg/const_h_kb;
        double Dnu=(xarr[k+1]-xarr[k])    *D.Tg/const_h_kb;
        double x=const_h_kb*nu/D.Te;
        double stim=(stim_emission ? exp(-x) : exp(-x)*one_m_expmx(x)); // exp(-x) or exp(-x) / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);              // conversion to N_nu
        if(do_per_Dnu) stim/=Dnu;                                       // devide by Dnu_bin

        // simple approximation according Draine book but given in this form by Chluba et al. 2017
        double Z=1.0, nuff=255.33e+9/Z*pow(D.Te/1.0e+3, 1.5), gffH=1.0+log(1.0+pow(nuff/nu, 0.55132));
        Z=2.0; nuff=255.33e+9/Z*pow(D.Te/1.0e+3, 1.5); double gffHe=1.0+log(1.0+pow(nuff/nu, 0.55132));
        
        dnx_dt[k]=-Dnu*sigma_i*stim*(D.Np/D.NH*gffH+4.0*D.NHeIII/D.NH*gffHe)/pow(x, 3)*Dn_n_f(x);
        //dnx_dt[k]=-Dnu*sigma_i*stim*(D.Np/D.NH+4.0*D.NHeIII/D.NH)*Dnu/pow(x, 3)*Dn_n_f(x); // gff=1

        dnx_dt[k]/=const_sigT;
    }
    
    return;
}

//====================================================================================================================
//
// double compton output for comparison
//
//====================================================================================================================
void compute_source_term_dc(const all_z_dep_vars &D,
                            double (*Dn_n_f)(double x),
                            const vector<double> &xarr,
                            vector<double> &dnx_dt)
{
    double sigma_i = 1.7e-20*const_sigT*pow(1.0 + D.z, 2); // approximate emission coefficient for DC
    
    for(int k=0; k<(int)xarr.size()-1; k++)
    {
        double nu =(xarr[k+1]+xarr[k])*0.5*D.Tg/const_h_kb;
        double Dnu=(xarr[k+1]-xarr[k])    *D.Tg/const_h_kb;
        double x=const_h_kb*nu/D.Te;
        double stim=(stim_emission ? exp(-x) : exp(-x)*one_m_expmx(x)); // exp(-x) or exp(-x) / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);              // conversion to N_nu
        if(do_per_Dnu) stim/=Dnu;                                       // devide by Dnu_bin

        double gdc=exp(-2.0*x)*(1.0+(3.0/2.0+(29.0/24.0+(11.0/16.0+5.0/12.0*x)*x)*x)*x);
        
        dnx_dt[k]=-Dnu*sigma_i/D.NH*stim*gdc/pow(x, 3)*Dn_n_f(x);
        dnx_dt[k]/=const_sigT;
    }
    
    return;
}

//====================================================================================================================
//
// compute bin-averaged cross section
//
//====================================================================================================================
void compute_cross_sections_atomic(double Tg, double Te,
                                   Gas_of_Atoms &HIA,
                                   const vector<double> &xarr,
                                   bool do_bb, bool do_fb,
                                   vector<double> &sigma)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIA.Get_total_number_of_Levels();
    int nShells=HIA.Get_nShells();
    double numin=min(HIA.Level(nShells, 0).Get_nu_ion(), HIA.Level(0).nu_ul(nShells, nShells-1))*0.95;
    //double numax=HIA.Level(0).Get_nu_ion()*thresh_fac; // thresh_fac ~ 20 or 30
    double numax=HIA.Level(0).Get_nu_ion()*1.0e+4; // thresh_fac ~ 20 or 30
    vector<double> b0(neq, 0.0);

    //================================================================================================
    // start computations
    //================================================================================================
    if(verbosity_Atomic_Source_term>0) cout << " Computing cross section for Te= " << Te << endl;

    //================================================================================================
    // compute emission term dn_dt_atomic for given x=hnu/kT values
    //================================================================================================
    int nx=xarr.size(), ixmin=nx;
    // select frequencies to compute things at
    vector<double> nuarr;
    for(int k=0; k<nx; k++)
    {
        double nu=xarr[k]*Tg/const_h_kb;
        
        if(nu>=numin)
        {
            if(nu>numax) break;
            nuarr.push_back(nu);
            if(ixmin>k) ixmin=k; // save lowest index for later output part
        }
    }
    
    if(verbosity_Atomic_Source_term>0) cout << " computing sigma at " << nuarr.size() << " frequencies." << endl;
    
    //================================================================================================
    // get emission in bins
    //================================================================================================
    vector<double> Garrbb(nuarr.size(), 0.0);
    if(do_bb) compute_G_res_bb(HIA, Te, 0, 0, 0, Dn_n_m_one, nuarr, Garrbb, b0);
    
    vector<double> Garrfb(nuarr.size(), 0.0);
    if(do_fb) compute_G_res_fb(HIA, Te, 0, 0, 0, 0, Dn_n_m_one, nuarr, b0, Garrfb);
    
    //================================================================================================
    // return result
    //================================================================================================
    for(int k=0; k<nx; k++) sigma[k]=0.0;
    
    for(int m=0; m<(int)nuarr.size(); m++)
    {
        sigma[ixmin+m]=(Garrbb[m]+Garrfb[m])/const_sigT;  // in units of sigma_T
        //cout << nuarr[m] << " " << sigma[ixmin+m] << endl;
    }

    return;
}

//====================================================================================================================
//====================================================================================================================
