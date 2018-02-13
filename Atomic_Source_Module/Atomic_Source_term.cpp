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
int verbosity_Atomic_Source_term=0;

//====================================================================================================================
// tuning parameters for free-bound transistions
//====================================================================================================================
double thresh_fac=50.0;            // free-bound cross section maximally up to this times the threshold

double eps_fb=1.0e-6;              // define width of free-bound emission profile based on exponential cutoff

//====================================================================================================================
using namespace std;

//====================================================================================================================
void Set_do_Nnu(){ do_Nnu=1; return; }   // return N_nu=<2 nu^2/c^2 * dnx_dt>_bin
void unSet_do_Nnu(){ do_Nnu=0; return; } // return <dnx_dt>_bin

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

//====================================================================================================================
double mu_func(double x, double (*Dn_n_fptr)(double)){ return -Dn_n_fptr(x)*one_m_expmx(x); }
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

double Integrand_Dn(double lnnu, void *p)
{
    Data_for_Integral *V=((Data_for_Integral *) p);
    
    double nu=exp(lnnu);
    double x=nu*const_h_kb/V->Tbb;
    //double sigma_nl=V->Level->sig_phot_ion(nu);
    double sigma_nl=V->Level->sig_phot_ion_lim(nu);
    
    // this is like Eq. (7c) in paper
    return -nu*pow(nu/const_cl, 2)*sigma_nl*exp(-x)*V->Dn_n_p(x);
}


double R_nl_c_Dn(int n, int l, Gas_of_Atoms &HA, double Tbb, double (*Dn_n_fptr)(double))
{
    Data_for_Integral IData;
    IData.Tbb=Tbb; IData.Level=&HA.Level(n, l); IData.n=n; IData.l=l; IData.Dn_n_p=Dn_n_fptr;
    
    void *p=&IData;
    double nua=HA.Level(n, l).Get_nu_ion();
    double epsrel=1.0e-6, epsabs=1.0e-100, r=0.0;
    
    r+=Integrate_using_Patterson_adaptive(log(nua), log(nua*5.0), epsrel, epsabs, Integrand_Dn, p);
    r+=Integrate_using_Patterson_adaptive(log(nua*5.0), log(nua*thresh_fac), epsrel, r*epsrel/100.0, Integrand_Dn, p);
    
    return 2.0*FOURPI*r;
}

//====================================================================================================================
//
// bound-bound conductances
//
//====================================================================================================================
void compute_conductances_bb(int n, int np, int bin, double qe, double (*Dn_n_fptr)(double),
                             Gas_of_Atoms &HIAtom, double Tg,
                             vector<double> &Garr, vector<double> &bi)
{
    // rewrote qnl * R_n_np = qnplp * R_np_n; also np>n
    Transition_Data_A T;
    double x21=const_h_kb*HIAtom.Level(1).nu_ul(np, n)/Tg;
    double stim=(stim_emission ? 1.0/one_m_expmx(x21) : 1.0);              // == (1+nij) or 1
    double mu21=mu_func(x21, Dn_n_fptr);
    if(!do_Nnu) stim*=pow(const_cl/HIAtom.Level(1).nu_ul(np, n), 2)/(2.0*FOURPI);  // conversion to occupation #
    
    double q_nplp_gwp=exp(const_h_kb*HIAtom.Level(np, 0).Get_nu_ion()/Tg);
    
    for(int l=0; l<n; l++)
    {
        int in=HIAtom.Get_Level_index(n, l);
        
        for(int lp=l-1; lp<=l+1; lp+=2)
        {
            if(lp>=0 && lp<np) // dipole transitions only
            {
                int inp=HIAtom.Get_Level_index(np, lp);

                // (np>n, lp) --> (n, l)
                T=HIAtom.Level(np, lp).Get_Data_A(n, l);
                double qnplp=(2.0*lp+1.0)*q_nplp_gwp;
                double R_np_n=T.A21*stim;
                
                Garr[bin]+=qnplp/qe*(bi[inp]-bi[in]+mu21)*R_np_n;
            }
        }
    }

    return;
}

//====================================================================================================================
void compute_G_res_bb(Gas_of_Atoms &HIAtom, double Tg, double (*Dn_n_fptr)(double),
                      const vector<double> &nuarr, vector<double> &Garr, vector<double> &bi)
{
    int nShells=HIAtom.Get_nShells();
    double qe=pow(TWOPI*const_me_gr*HIAtom.Level(1, 0).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);

    //--------------------------------------------------------------------------------------
    // all bound bound transitions
    //--------------------------------------------------------------------------------------
    for(int n=1; n<nShells; n++)
    {
        for(int np=n+1; np<=nShells; np++)
        {
            double nu_nnp=HIAtom.Level(1).nu_ul(np, n);
            int bin=find_frequency_bin(nuarr, nu_nnp);
            
            if(bin<=0 || bin>=(int)nuarr.size()) continue;
            else compute_conductances_bb(n, np, bin, qe, Dn_n_fptr, HIAtom, Tg, Garr, bi);
        }
    }
    
    return;
}

//====================================================================================================================
//
// free-bound conductances
//
//====================================================================================================================
void compute_G_res_fb_serial(Gas_of_Atoms &HIAtom, double Tg, double (*Dn_n_fptr)(double),
                             const vector<double> &nuarr, vector<double> &Garr, vector<double> &bi)
{
    //--------------------------------------------------------------------------------------
    // add photoionization profile for unresolved states + DT terms
    //--------------------------------------------------------------------------------------
    int nShells=HIAtom.Get_nShells();
    double qe=pow(TWOPI*const_me_gr*HIAtom.Level(1).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);
    double Dnu_th=-const_kB*Tg/const_h*log(eps_fb);
    
    vector<double> f_nu(nuarr.size()), f_mu21(nuarr.size()), f_Dnu_stim(nuarr.size());
    
    for(int kE=0; kE<(int)nuarr.size()-1; kE++)
    {
        double nu=(nuarr[kE+1]+nuarr[kE])*0.5;
        double Dnu=nuarr[kE+1]-nuarr[kE];
        double x=const_h_kb*nu/Tg;
        double stim=(stim_emission ? exp(-x)/one_m_expmx(x) : exp(-x)); // == npl or npl / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);  // conversion to N_nu
        
        f_nu[kE]=nu;
        f_Dnu_stim[kE]=Dnu*stim;
        f_mu21[kE]=mu_func(x, Dn_n_fptr);
        Garr[kE]=0.0; // reset
    }
    
    for(int n=1; n<=nShells; n++)
    {
        double nu_nnp=HIAtom.Level(n, 0).Get_nu_ion();
        int bin=find_frequency_bin(nuarr, nu_nnp);
        int bin_up=find_frequency_bin(nuarr, min(nu_nnp*thresh_fac, nu_nnp+Dnu_th), bin);
        
        if(bin<=0 || bin>=(int)nuarr.size()-1) continue;
        else
        {
            double xc=const_h_kb*HIAtom.Level(n, 0).Get_nu_ion()/Tg;
            double q_nl_gw=exp(xc);

            for(int kE=bin; kE<(int)min(nuarr.size(), bin_up)-1; kE++)
            {
                for(int l=0; l<n; l++)
                {
                    int in=HIAtom.Get_Level_index(n, l);
                    
                    double sig_nu=HIAtom.Level(n, l).sig_phot_ion_lim(f_nu[kE]);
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
void compute_G_res_fb_parallel_II(Gas_of_Atoms &HIAtom, double Tg, double (*Dn_n_fptr)(double),
                                  const vector<double> &nuarr, vector<double> &Garr, vector<double> &bi)
{
    //--------------------------------------------------------------------------------------
    // add photoionization profile for unresolved states + DT terms
    //--------------------------------------------------------------------------------------
    int ntotHI=HIAtom.Get_total_number_of_Levels();
    double qe=pow(TWOPI*const_me_gr*HIAtom.Level(1).Get_mu_red()*const_kB*Tg/const_h/const_h, 1.5);
    double Dnu_th=-const_kB*Tg/const_h*log(eps_fb);

    vector<double> f_nu(nuarr.size()), f_mu21(nuarr.size()), f_Dnu_stim(nuarr.size());
    vector<vector<double> > Gloc(ntotHI);

    for(int kE=0; kE<(int)nuarr.size()-1; kE++)
    {
        double nu=(nuarr[kE+1]+nuarr[kE])*0.5;
        double Dnu=nuarr[kE+1]-nuarr[kE];
        double x=const_h_kb*nu/Tg;
        double stim=(stim_emission ? exp(-x)/one_m_expmx(x) : exp(-x)); // == npl or npl / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);  // conversion to N_nu

        f_nu[kE]=nu;
        f_Dnu_stim[kE]=Dnu*stim;
        f_mu21[kE]=mu_func(x, Dn_n_fptr);
        Garr[kE]=0.0; // reset
    }

#pragma omp parallel for default(shared) schedule(dynamic)
    for(int nl=0; nl<ntotHI; nl++)
    {
        Electron_Level &EL=HIAtom.Level(nl);
        Gloc[nl].resize(nuarr.size(), 0.0);
        
        double nu_nnp=EL.Get_nu_ion();
        int bin=find_frequency_bin(nuarr, nu_nnp);
        int bin_up=find_frequency_bin(nuarr, min(nu_nnp*thresh_fac, nu_nnp+Dnu_th), bin);
        
        if(bin<=0 || bin>=(int)nuarr.size()-1) continue;
        else
        {
            double xc=const_h_kb*EL.Get_nu_ion()/Tg;
            double q_nl_gw=exp(xc);
            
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
        for(int kE=0; kE<(int)nuarr.size()-1; kE++) Garr[kE]+=Gloc[nl][kE];

    return;
}

//====================================================================================================================
void compute_G_res_fb(Gas_of_Atoms &HIAtom, double Tg, double (*Dn_n_fptr)(double),
                      const vector<double> &nuarr, vector<double> &Garr,
                      vector<double> &bi)
{
#ifdef NOOPENMP
    compute_G_res_fb_serial(HIAtom, Tg, Dn_n_fptr, nuarr, Garr, bi);
#else
    //compute_G_res_fb_serial(HIAtom, Tg, Dn_n_fptr, nuarr, Garr, bi);
    compute_G_res_fb_parallel_II(HIAtom, Tg, Dn_n_fptr, nuarr, Garr, bi);
#endif
    return;
}

//====================================================================================================================
//
// main call of code
//
//====================================================================================================================
void compute_source_terms_atomic(const all_z_dep_vars &D, Gas_of_Atoms &HIAtom,
                                 const vector<double> &xarr,
                                 vector<double> &bi, Sparse_Matrix &Mat,
                                 bool do_bb, bool do_fb,
                                 double (*Dn_n_fptr)(double),
                                 vector<double> &dnx_dt)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIAtom.Get_total_number_of_Levels();
    int nShells=HIAtom.Get_nShells();
    double numin=min(HIAtom.Level(nShells, 0).Get_nu_ion(), HIAtom.Level(0).nu_ul(nShells, nShells-1))*0.95;
    double numax=HIAtom.Level(0).Get_nu_ion()*thresh_fac; // thresh_fac ~ 20 or 30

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
    add_Cic_ci(D.Te, D.Ne, HIAtom, Ric_coll_vec);
    
    //================================================================================================
    // updating temperature dependent integrals
    //================================================================================================
#pragma omp parallel for default(shared) schedule(dynamic)  // seems the optimal configuration
    for(int m=0; m<neq; m++)
    {
        Ric_vec[m]=HIAtom.Level(m).R_nl_c(D.Tg)+Ric_coll_vec[m];
        // distortion correction term
        Si[m]=R_nl_c_Dn(HIAtom.Level(m).Get_n(), HIAtom.Level(m).Get_l(), HIAtom, D.Tg, Dn_n_fptr);
    }
    
    //================================================================================================
    // fill transition matrix M_ij = Gamma_i delta_ij - (1-d_ij) R_i-->j
    //================================================================================================
    compute_transition_matrix(neq, D, HIAtom, Ric_vec, Mat);
    
    //================================================================================================
    // set up remaining source term
    //================================================================================================
    for(int m=0; m<neq; m++)
    {
        //============================================================================================
        // add all the transitions downward from the level
        //============================================================================================
        Transition_Data_A T;
        int nt=HIAtom.Level(m).Get_n_down_lm1();
        double x21;
        
        for(int k=0; k<nt; k++)
        {
            T=HIAtom.Level(m).Get_Data_A_lm1(k);
            x21=const_h_kb*T.Dnu/D.Tg;
            Si[m]+=T.A21*Dn_n_fptr(x21);
        }
        
        nt=HIAtom.Level(m).Get_n_down_lp1();
        for(int k=0; k<nt; k++)
        {
            T=HIAtom.Level(m).Get_Data_A_lp1(k);
            x21=const_h_kb*T.Dnu/D.Tg;
            Si[m]+=T.A21*Dn_n_fptr(x21);
        }
        
        //============================================================================================
        // add all the transitions into the level from l-1 and l+1 levels with np>n
        //============================================================================================
        int n=HIAtom.Level(m).Get_n(), l=HIAtom.Level(m).Get_l();
        double gw=2.0*l+1.0, gwp;
        
        for(int np=n+1; np<=nShells; np++)
            for(int lp=l-1; lp<=l+1; lp+=2)
                if(lp>=0 && lp<np)
                {
                    T=HIAtom.Level(np, lp).Get_Data_A(n, l);
                    x21=const_h_kb*T.Dnu/D.Tg;
                    gwp=2.0*lp+1;
                    Si[m]-=T.A21*gwp/gw*Dn_n_fptr(x21)*exp(-x21);
                }
    }

    //================================================================================================
    // Solve system
    //================================================================================================
    if(verbosity_Atomic_Source_term>0) cout << " Solving System for departure coefficients" << endl;
    
    double tol=1.0e-8;
    Solve_LA_system(Mat, Si, bi, tol);
    
    for (int m=0; m<neq; m++){ if(fabs(bi[m])<=1.0e-14) bi[m]=0.0; }
    
    //================================================================================================
    // print of departure coefficients
    //================================================================================================
    if(verbosity_Atomic_Source_term>1) for(int m=0; m<neq; m++)
    {
        cout << D.Tg/2.725-1.0 << " " << bi[m]
             << " n= " << HIAtom.Level(m).Get_n()
             << " l= " << HIAtom.Level(m).Get_l()
             << " i= " << m << endl;
    }
    if(verbosity_Atomic_Source_term>2) wait_f_r();

    //================================================================================================
    // compute emission term dn_dt_atomic for given x=hnu/kT values
    //================================================================================================
    int nx=xarr.size(), ixmin=nx;
    // select frequencies to compute things at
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
    if(do_bb) compute_G_res_bb(HIAtom, D.Tg, Dn_n_fptr, nuarr, Garrbb, bi);
    
    vector<double> Garrfb(nuarr.size(), 0.0);
    if(do_fb) compute_G_res_fb(HIAtom, D.Tg, Dn_n_fptr, nuarr, Garrfb, bi);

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
// free-free output for comparison
//
//====================================================================================================================
void compute_source_term_ff(const all_z_dep_vars &D,
                            const vector<double> &xarr,
                            double (*Dn_n_fptr)(double),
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
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);  // conversion to N_nu
        
        // simple approximation according Draine book but given in this form by Chluba et al. 2017
        double Z=1.0, nuff=255.33e+9/Z*pow(D.Te/1.0e+3, 1.5), gffH=1.0+log(1.0+pow(nuff/nu, 0.55132));
        Z=2.0; nuff=255.33e+9/Z*pow(D.Te/1.0e+3, 1.5); double gffHe=1.0+log(1.0+pow(nuff/nu, 0.55132));
        
        dnx_dt[k]=-Dnu*sigma_i*stim*(D.Np/D.NH*gffH+4.0*D.NHeIII/D.NH*gffHe)/pow(x, 3)*Dn_n_fptr(x);
        //dnx_dt[k]=-Dnu*sigma_i*stim*(D.Np/D.NH+4.0*D.NHeIII/D.NH)*Dnu/pow(x, 3)*Dn_n_fptr(x); // gff=1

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
                            const vector<double> &xarr,
                            double (*Dn_n_fptr)(double),
                            vector<double> &dnx_dt)
{
    double sigma_i = 1.7e-20*const_sigT*pow(1.0 + D.z, 2); // approximate free-free coefficient for DC
    
    for(int k=0; k<(int)xarr.size()-1; k++)
    {
        double nu =(xarr[k+1]+xarr[k])*0.5*D.Tg/const_h_kb;
        double Dnu=(xarr[k+1]-xarr[k])    *D.Tg/const_h_kb;
        double x=const_h_kb*nu/D.Te;
        double stim=(stim_emission ? exp(-x) : exp(-x)*one_m_expmx(x)); // exp(-x) or exp(-x) / (1+npl)
        if(do_Nnu) stim*=(2.0*FOURPI)*pow(nu/const_cl, 2);  // conversion to N_nu
        
        double gdc=exp(-2.0*x);
        
        dnx_dt[k]=-Dnu*sigma_i/D.NH*stim*gdc/pow(x, 3)*Dn_n_fptr(x);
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
                                   Gas_of_Atoms &HIAtom,
                                   const vector<double> &xarr,
                                   bool do_bb, bool do_fb,
                                   vector<double> &sigma)
{
    //================================================================================================
    // Total Number of equations = nshells*(nshells+1)/2
    //================================================================================================
    int neq=HIAtom.Get_total_number_of_Levels();
    int nShells=HIAtom.Get_nShells();
    double numin=min(HIAtom.Level(nShells, 0).Get_nu_ion(), HIAtom.Level(0).nu_ul(nShells, nShells-1))*0.95;
    //double numax=HIAtom.Level(0).Get_nu_ion()*thresh_fac; // thresh_fac ~ 20 or 30
    double numax=HIAtom.Level(0).Get_nu_ion()*1.0e+4; // thresh_fac ~ 20 or 30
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
    if(do_bb) compute_G_res_bb(HIAtom, Te, Dn_n_m_one, nuarr, Garrbb, b0);
    
    vector<double> Garrfb(nuarr.size(), 0.0);
    if(do_fb) compute_G_res_fb(HIAtom, Te, Dn_n_m_one, nuarr, Garrfb, b0);
    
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
