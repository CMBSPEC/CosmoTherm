//====================================================================================================================
//
// The code computes the conductances for a set of "resolved" levels of the hydrogen atom.
//
// Author: Jens Chluba
// Johns Hopkins University
// 
// Date: 28-July-2014
//====================================================================================================================
// 08.01.2018: added escape probabilies and setup for pre-computed N1s solution
// 06.10.2015: the upper frequecny bin for the fb spectrum is now explicitly determined for every call. This made
//             the conductance precision independent of the lower redshift point and is more accurate for high-z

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
#include "Atom.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Patterson.h"
#include "Atomic_Source_term.h"

//====================================================================================================================
// for xmgrace output
//====================================================================================================================
#ifdef GRACE_DEFINED
#include "./Grace_functions.cpp"
#include "./Grace_functions_Recfast.cpp"
bool out_put_GRACE=1;       // to show movie or not
int GR_output_step=1;       // how many steps are shown in movie
#endif

//====================================================================================================================
// cosmology object
//====================================================================================================================
#include "Cosmos.h"

double const_HI_A2s_1s = const_HI_A2s_1s_0;                         // initial setting of the values
double const_sigT      = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

#include "constants.Recfast.h"
namespace RECFAST_atomic_constants
{
    double RF_Lam2s1sH = 8.22458; // Recfast++ default value (old value)
}

//====================================================================================================================
// some settings for codes
//====================================================================================================================
int output_precision=6;
int verbosity=0;
bool output_spec=0;
bool fbb=1, ffb=1;

bool add_ff_eff=1;
bool add_e_scat=1;
bool add_Ly_c=1;

//====================================================================================================================
// distortion mode settings
//====================================================================================================================
int nz=800;                            // this defines the nu-resolution
double zmin=7.0e+2, zmax=3.0e+5, zin=2.0e+5;
double xmin=1.0e-4, xmax=150.0;

int nShells=10;
int distortion_mode=2; // ==0: just LCDM DT/T; ==1: y-distortion; ==2: mu-distortion
//double Dr_r_0=6.0e-5; // , xc=0.01;
double Dr_r_0=4.0e-5; // , xc=0.01;
//double Dr_r_0=1.0e-10; // , xc=0.01;
string ending="_III";

//====================================================================================================================
// escape probability and ground-state treatment
//====================================================================================================================
int N1s_mode=0;                    // N1s_mode == 0: b1s is computed internally; == 1: b1s is set to provided solution
bool Lyn_esc=1, Lyc_esc=1;
bool add_b1s_tau=1;                //add_b1s_tau=1 => use b1s-modified source function in Lyc evolution;
bool include_DTe=1;
//====================================================================================================================

using namespace std;

//====================================================================================================================
// these functions are model functions; later they will be replaced with spline function for the numerical results
//====================================================================================================================
double xc_func(double z)
{
    //sreturn 0.0000001;
    
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*4.55e-10*(1.0+z)), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);
    
    return pow(pow(x_dc, 2)+pow(x_br, 2), 0.5);
}

//--------------------------------------------------------------------------------------------------------------------
// standard mu(x) approximation from Sunyaev & Zeldovich, 1970
//--------------------------------------------------------------------------------------------------------------------
double mu_model_mu(double x, double Dr_r, double xc){ return 1.4*Dr_r*exp(-xc/x); }

//--------------------------------------------------------------------------------------------------------------------
// equivalent of chemical potential for y-distortion, Dn == y * x e^x/(e^x-1)^2 * [ x * coth(x/2) - 4 ]
// <--> mu(x) = - Dn / [ n_pl (1+n_pl) ]
// Comment: here x==xe is used. It should really be x=xg, but this is a small correction
//--------------------------------------------------------------------------------------------------------------------
double mu_model_y(double x, double Dr_r, double dum)
{ return -Dr_r/4.0*x*( x*(1.0+exp(-x))/one_m_expmx(x) - 4.0); }
//{ return -Dr_r/4.0*exp(-1.0/pow(x/0.01, 2))*x*( x*(1.0+exp(-x))/one_m_expmx(x) - 4.0); }
//{ return -Dr_r*x*( x*(1.0+exp(-x))/one_m_expmx(x) - 4.0); }

double mu_zero(double x, double Dr_r, double xc){ return 0.0; }

double (*mu_model)(double x, double Dr_r, double xc);

//====================================================================================================================
double glob_z, glob_DTg_Te_rec, glob_DTg_Te_dist;  // DTg_Te=Tg/Te-1

//--------------------------------------------------------------------------------------------------------------------
// for pure temperature shift
//--------------------------------------------------------------------------------------------------------------------
double Dn_n_func_DT_small(double x, double DTg_Te){ return x/one_m_expmx(x)*DTg_Te; }  // DT/T << 1
double Dn_n_func_DT(double x, double DTg_Te)
{
    double xg=x/(1.0+DTg_Te);
    return -one_m_expmx(xg-x)/one_m_expmx(xg); // == nbb(Tg)/nbb(Te)-1
}

double Dn_n_y(double x, double Dr_r)
{
    double d=one_m_expmx(x);
    return Dr_r/4.0*x/d*( x*(1.0+exp(-x))/d - 4.0);
}

double Dn_n_func_rec(double x)
{ return Dn_n_func_DT(x, glob_DTg_Te_rec); }

double Dn_n_mu(double x, double z, double Tg, double Dr_r)
{
    // x==xg
    double Te=Tg*(1.0+1.4*Dr_r*0.4561), xe=x*Tg/Te;
    double mu=mu_model_mu(xe, Dr_r, xc_func(zin));
    return -one_m_expmx(mu+xe-x)/one_m_expmx(xe+mu);
}

//--------------------------------------------------------------------------------------------------------------------
// general switching between different spectra cases
//--------------------------------------------------------------------------------------------------------------------
// switch distortion on at z<~zin
double switch_dist(double z){ return (1.0-tanh((z-zin)/(zin*0.05)))/2.0; }
    
double Dn_n_model(double x, double z)
{
    // assumption is that mu << 1
    double xc=xc_func(z);
    double mux=mu_model(x, Dr_r_0, xc)*switch_dist(z);

    //return -one_m_expmx(mux)/one_m_expmx(x+mux);
    return Dn_n_func_DT(x, glob_DTg_Te_dist)-mux/one_m_expmx(x); // Dn/n|mu == - mu * [1+n_pl(Te)]
}

//====================================================================================================================
double Dn_n_f_explicit(double x){ return Dn_n_model(x, glob_z); }

int G_nx, G_istart=0;
vector<double> G_xa, G_Dn_n;

double Dn_n_f(double x)
{
    return Dn_n_f_explicit(x);
    
    double y, dy;
    int npol=2;
    polint_JC(&G_xa[0], &G_Dn_n[0], G_nx, log(x), G_istart, npol, &y, &dy);
    
    return y;
}

//====================================================================================================================
// approximate effect of electron scattering
//====================================================================================================================
double DI_sc_bin_approx_Intensity(double DIi, double xi, double dxi, double dum, double xl, double xu, double yg)
{
    //double alpha=1.0, beta=1.0;  // CS solution with simulated scattering
    //double alpha=3.0, beta=1.0;  // ZS solution
    double f=exp(-xi)*(1.0+xi*xi/2.0), alpha=(3.0-2.0*f)/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-f);

    double a=-log(xi)-alpha*yg+log(1.0+xi*yg), gamma=yg/beta;
    
    double zl=(a-2.0*gamma+log(xl))/(2.0*sqrt(gamma));
    double El=erf_JC(zl);
    double zu=(a-2.0*gamma+log(xu))/(2.0*sqrt(gamma));
    double Eu=erf_JC(zu);
    
    return DIi * (exp(-a+gamma)/xi) * (Eu-El)/2.0 * dxi/(xu-xl);
}

//====================================================================================================================
// discretized in number
//====================================================================================================================
double DI_sc_bin_approx_Number(double DIi, double xi, double dxi, double xj, double xl, double xu, double yg)
{
    //double alpha=1.0, beta=1.0;  // CS solution with simulated scattering
    //double alpha=3.0, beta=1.0;  // ZS solution
    double f=exp(-xi)*(1.0+xi*xi/2.0), alpha=(3.0-2.0*f)/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-f);
    
    double xif=xi*exp(alpha*yg)/(1.0+xi*yg), gamma=yg/beta;
    double zl=log(xif/xl)/(2.0*sqrt(gamma)), zu=log(xif/xu)/(2.0*sqrt(gamma));
    double El=erf_JC(zl), Eu=erf_JC(zu);
    
    return DIi * (xj/xi) * (El-Eu)/2.0 * dxi/(xu-xl);
}

//====================================================================================================================
void add_effect_of_electron_scattering(double DIi, int index, double yg,
                                       const vector<double> &xarr,
                                       int inumin, int inumax, vector<double> &SDarr)
{
    if(!add_e_scat){ SDarr[index]+=DIi; return; }
    
    //double (*DI_esc)(double, double, double, double, double, double, double)=DI_sc_bin_approx_Intensity;
    double (*DI_esc)(double, double, double, double, double, double, double)=DI_sc_bin_approx_Number;

    if(yg>=1.0e-7 && DIi!=0.0)
    {
        double eps=1.0e-5;
        double xi=xarr[index], xl, xu, dxi;

        // compute bin properties centered on grid-point
        if(index==0){ dxi=xarr[index+1]-xarr[index]; xl=xi-dxi/2.0; xu=(xarr[index+1]+xi)/2.0; }
        else if(index==inumax-1){ dxi=xarr[index]-xarr[index-1]; xl=(xi+xarr[index-1])/2.0; xu=xi+dxi/2.0; }
        else{ dxi=(xarr[index+1]-xarr[index-1])/2.0; xl=(xi+xarr[index-1])/2.0; xu=(xarr[index+1]+xi)/2.0; }
        
        double DIc=DI_esc(DIi, xi, dxi, xi, xl, xu, yg), DIj;
        SDarr[index]+=DIc;
        
        for(int j=index+1; j+1<inumax; j++)
        {
            xl=(xarr[j]+xarr[j-1])/2.0; xu=(xarr[j+1]+xarr[j])/2.0;
            DIj=DI_esc(DIi, xi, dxi, xarr[j], xl, xu, yg);
            SDarr[j]+=DIj;
            if(DIj/DIc<=eps) break;
        }
        
        for(int j=index-1; j-1>=inumin; j--)
        {
            xl=(xarr[j]+xarr[j-1])/2.0; xu=(xarr[j+1]+xarr[j])/2.0;
            DIj=DI_esc(DIi, xi, dxi, xarr[j], xl, xu, yg);
            SDarr[j]+=DIj;
            if(DIj/DIc<=eps) break;
        }
    }
    else SDarr[index]+=DIi;
    
    return;
}

//====================================================================================================================
void evolve_distortion(double ze, double zs, Cosmos &cosm, const vector<double> &xa, vector<double> &DIa)
{
    int nx=xa.size();
    double dy=cosm.y_gamma(ze, zs);
    double tauff_a=(add_ff_eff ? cosm.tau_ff(0.1, zs)-cosm.tau_ff(0.1, ze) : 0.0);
    vector<double> SDarr(nx, 0.0);
    
    // lower boundary handled explicitly
    double x=xa[0];
    // add free-free absorption
    double tauff=tauff_a*(x<=1.0 ? log(2.25/x)/(x*x)/(log(2.25/0.1)/0.01) : 0.0); // simple rescaling
    double DIi=(add_ff_eff ? DIa[0]*exp(-tauff) : DIa[0]);
    // add electron scattering
    add_effect_of_electron_scattering(DIi, 0, dy, xa, 0, nx, SDarr);
    
    for(int f=1; f<nx; f++)
    {
        x=xa[f];
        // add free-free absorption
        tauff=tauff_a*(x<=1.0 ? log(2.25/x)/(x*x)/(log(2.25/0.1)/0.01) : 0.0); // simple rescaling
        DIi=(add_ff_eff ? DIa[f]*exp(-tauff) : DIa[f]);
        // add electron scattering
        add_effect_of_electron_scattering(DIi, f, dy, xa, 0, nx, SDarr);
    }
    
    for(int f=0; f<nx; f++) DIa[f]=SDarr[f];
    
    return;
}

//====================================================================================================================
//
// evolve ff with small Dz steps; xa == hnu/kTg
//
//====================================================================================================================
void compute_dtaux_ff_approx(double z, double Tg, double Te, double dz,
                             Cosmos &cosm, const vector<double> &xa,
                             vector<double> &dtaux_ff)
{
    double Ne=cosm.Ne(z), Np=cosm.Np(z), NHeII=cosm.NHeII(z), NHeIII=cosm.NHeIII(z);
    double dtauT_dz=const_sigT*const_cl*Ne/(cosm.H(z)*(1.0+z));
    double fac=const_alpha/TWOPI*pow(const_lambdac, 3)/sqrt(3.0*TWOPI)/pow(const_kb_mec2*Te, 3.5);
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        double xe=xa[i]*Tg/Te;
        double xeff1=255.33*pow(Te/1.0e+4, 1.5)*const_h_kb/Te, xeff2=xeff1/2.0;
        double gff1=1.0+log(1.0+pow(xeff1/xe, sqrt(3.0)/PI));  // Draine 2011
        double gff2=1.0+log(1.0+pow(xeff2/xe, sqrt(3.0)/PI));  // Draine 2011
        double KBR=fac*((Np+NHeII)*gff1+4.0*NHeIII*gff2);
        
        dtaux_ff[i]= dtauT_dz * KBR * (1.0-exp(-xe))/pow(xe, 3) * dz;
    }
    
    return;
}

void evolve_distortion_ff(double zs, double ze, double dlnz,
                          Cosmos &cosm, const vector<double> &xa,
                          vector<double> &DIa)
{
    // DIa(x) with respect to bb at T=Tg is given; xa == hnu/kTg
    int nx=xa.size();
    vector<double> dtaux_ff(nx, 0.0);
    
    for(double z=zs; z>=ze; z-=z*dlnz)
    {
        double Tg=cosm.TCMB(z);
        double Te=cosm.Te(z)+Tg*(distortion_mode==1 ? 5.4*Dr_r_0/4.0 : 0.4561*1.4*Dr_r_0);
        
        compute_dtaux_ff_approx(z, Tg, Te, z*dlnz, cosm, xa, dtaux_ff);
        
        for(int f=0; f<nx; f++)
        {
            double xg=xa[f], xe=xg*Tg/Te;
            double DIT=(exp(-xe)/one_m_expmx(xe)-exp(-xg)/one_m_expmx(xg))*pow(xg, 3) * 270.0e+6; // Jy/sr
            //DIa[f]+=-DIa[f]*dtaux_ff[f]+DIT*dtaux_ff[f];
            double emtau=exp(-dtaux_ff[f]);
            DIa[f]+=DIa[f]*(emtau-1.0)+DIT*(1.0-emtau);
        }
    }
    
    return;
}

//====================================================================================================================
void output_spectral_evolve_ff(double z, string end,
                               const vector<double> &xarr,
                               const vector<double> &DI)
{
    string filename = "./outputs/spectral_evolution_ff_";
    filename+=to_string(z)+end;
    ofstream ofile(filename.c_str());
    ofile.precision(output_precision);
    
    ofile << "# nu | DI |  at z =" << z << endl;
    for(int k=0; k<(int)xarr.size(); k++)
    {
        ofile << scientific << xarr[k] << " ";
        ofile << scientific << Dn_n_y(xarr[k], Dr_r_0)*one_m_expmx(xarr[k])/xarr[k] << " ";
        ofile << scientific << DI[k]/(270.0e+6*pow(xarr[k], 4)*exp(-xarr[k])/pow(one_m_expmx(xarr[k]), 2))
        << endl;
    }
    
    ofile.close();
    
    return;
}

//====================================================================================================================
//
// evolution of spectral distortion including free-free and Ly-c absorption
//
//====================================================================================================================
struct Data_for_Integral
{
    double z, nu_z;
    Electron_Level *Level;
    Cosmos *cosm;
};

double Integrand_tau_Lyc(double lgzt, void *p)
{
    Data_for_Integral *V=((Data_for_Integral *) p);
  
    double zt=exp(lgzt);
    double nu_zt = V->nu_z*(1.0+zt)/(1.0+V->z); // at zt = z --> nu_zt == nu_z; at zt>z --> nu_zt > nu_z
    double fac_z=V->cosm->N1s(zt)/V->cosm->H(zt)/(1.0+zt);
    double sigma_nl=V->Level->sig_phot_ion_lim(nu_zt);
    
    return zt*const_cl*sigma_nl*fac_z;
}

double tau_Lyc(double x, double z, double zs, double Tg_z, Gas_of_Atoms &HA, Cosmos &cosm)
{
    // x   == hnu/kTg @ current redshift z
    // nu_z== x*kTg/h is real frequency this corresponds to at that redshift
    
    Data_for_Integral IData;
    IData.Level=&HA.Level(1, 0); IData.z=z; IData.nu_z=x*Tg_z/const_h_kb; IData.cosm=&cosm;
    void *p=&IData;
    double epsrel=1.0e-6, epsabs=1.0e-100;
    
    // when is nu_c == nu_z * (1+zc)/(1+z) --> z_c = nu_c/nu_z*(1+z)-1 == redshift at which current photon dropped below nuc
    double zmin=max(z, HA.Level(1, 0).Get_nu_ion()/IData.nu_z*(1.0+IData.z)-1.0);

    double r=Integrate_using_Patterson_adaptive(log(zmin), log(zs), epsrel, epsabs, Integrand_tau_Lyc, p);
    
    return r;
}

void main_distortion_evolution(double z, double zs,
                               Cosmos &cosm, Gas_of_Atoms &HIA,
                               const vector<double> &xarr,
                               vector<double> &Dn_n_mod)
{
    double tcmb = cosm.TCMB(z);
    double y = Dr_r_0/4.0;
    double Te_Tg = 1.0+5.4*y;
    double DTe_Tg = 5.4*y;

    if(z>=zs)
    {
        for(int k=0; k<(int)xarr.size(); k++) Dn_n_mod[k] = Dn_n_y(xarr[k]*Te_Tg, Dr_r_0);
        return;
    }
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double xg=xarr[k]*Te_Tg;
        double dtaulyc = tau_Lyc(xg, z, zs, tcmb, HIA, cosm);
        double dtauff = cosm.tau_ff(xg, zs)-cosm.tau_ff(xg, z);
        double tau=dtauff+dtaulyc;
        
        //cout << dtauff << " " << dtaulyc << endl;
        
        Dn_n_mod[k] = Dn_n_y(xg, Dr_r_0)*exp(-tau) + Dn_n_func_DT(xg, DTe_Tg)*(1.0-exp(-tau));
    }
    
    return;
    
}

void output_spectral_evolve_data(double z, string end,
                                 Gas_of_Atoms &HIA,
                                 const vector<double> &xarr,
                                 const vector<double> &Dn_n_mod)

{
    string filename = "./outputs/spectral_evolution_";
    filename+=to_string(z)+end;
    ofstream ofile(filename.c_str());
    ofile.precision(output_precision);
    
    ofile << "# nu | Dn_y |  at z =" << z << endl;
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double fact1 = one_m_expmx(xarr[k])/xarr[k];
        ofile << scientific << xarr[k] << " ";
        ofile << scientific << Dn_n_y(xarr[k], Dr_r_0)*fact1 << " ";
        ofile << scientific << Dn_n_mod[k]*fact1 << endl;
    }
    
    ofile.close();
    
    return;
}

//====================================================================================================================
//
// output to file
//
//====================================================================================================================
void output_spectral_data(all_z_dep_vars &D, string end,
                          double (*Dn_n_f)(double x),
                          const vector<double> &xarr,
                          const vector<double> &dnx_dt_Hy,
                          const vector<double> &dnx_dt_He,
                          const vector<double> &dnx_ff_dt,
                          const vector<double> &dnx_dc_dt)
{
    string filename = "./outputs/spectral_data_";
    filename+=to_string(D.z)+end;
    
    cout << filename << " " << D.z << endl;
    
    ofstream ofile(filename.c_str());
    ofile.precision(output_precision);
    ofile << "# nu| E [eV] | dnnu_dt | dnnu_ff_dt | Dn/n at z =" << D.z << endl;
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double nu = xarr[k]*D.Tg*const_kB/const_h;
        ofile << scientific << nu << " " << xarr[k]*D.Tg*const_kB/const_e << " ";
        // dn/dt where overall coefficient is NH Ne c sigT
        ofile << scientific << D.Np/D.NH*dnx_dt_Hy[k] + D.NHeIII/D.NH*dnx_dt_He[k] << " ";
        ofile << scientific << dnx_ff_dt[k] << " " << dnx_dc_dt[k] << " ";
        ofile << scientific << Dn_n_f(xarr[k]) << endl;
    }

    ofile.close();

    return;
}

//====================================================================================================================
void output_distortion(string end, const vector<double> &xarr, double Tg,
                       const vector<double> &DI_nu_HI, const vector<double> &DI_nu_HeII)
{
    end=(add_e_scat ? "_w_e-sc" : "")+end;
    end=(add_ff_eff ? "_w_ff" : "")+end;
    string filename = "./outputs/distortion_data"+end;
    ofstream ofile(filename.c_str());
    ofile.precision(output_precision);
    ofile << "# x | nu [GHz] | DI_nu " << endl;
    
    glob_z=0.0;
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double nu = xarr[k]*Tg*const_kB/const_h;
        double Dn=(Dn_n_f(xarr[k])-Dn_n_func_DT(xarr[k], glob_DTg_Te_dist))*exp(-xarr[k])/one_m_expmx(xarr[k])
                   +(distortion_mode==2 ? 0.4561*1.4*Dr_r_0 : 0)*xarr[k]*exp(-xarr[k])/pow(one_m_expmx(xarr[k]), 2);
        
        ofile << scientific << xarr[k] << " " << nu/1.0e+9 << " "
              << DI_nu_HI[k] << " " << DI_nu_HeII[k] << " " << DI_nu_HI[k]+DI_nu_HeII[k] << " "
              << Dn*pow(xarr[k], 3.0)*270.0e+6 << " "                     // in Jy/sr
              << Dn/(xarr[k]*exp(-xarr[k])/pow(one_m_expmx(xarr[k]), 2)); // DT/T
        ofile << endl;
    }
    
    ofile.close();
    
    return;
}

//====================================================================================================================
//
// do intergral over DNnu/dnu
//
//====================================================================================================================
double compute_DNnu_integral(all_z_dep_vars &D, const vector<double> &xarr, const vector<double> &dnx_dt)
{
    double r=0.0, x0=0.0;
    
    int nx=dnx_dt.size();
    for(int i=0; i<nx; i++)
        if(xarr[i]>x0) r+=dnx_dt[i];
    
    return r;
}

//====================================================================================================================
//
// write departure coefficients
//
//====================================================================================================================
void write_bi(all_z_dep_vars &D, Gas_of_Atoms &HIA, const vector<double> &bi, ofstream &ofile)
{
    int neq=HIA.Get_total_number_of_Levels();
    
    ofile << D.z << " ";
    for(int i=0; i<neq; i++) ofile << bi[i] << " ";
    ofile << D.N1s/D.N1s_eq-1.0 << endl;
    
    return;
}

//====================================================================================================================
//
// write populations and other info
//
//====================================================================================================================
void write_Xi(all_z_dep_vars &D, double (*Dn_n_f)(double x), double NeNc_NH,
              Gas_of_Atoms &HIA, const vector<double> &bi, ofstream &ofile)
{
    int neq=HIA.Get_total_number_of_Levels();
    ofile << D.z << " ";
    for(int i=0; i<neq; i++) ofile << (bi[i]+1.0)*NeNc_NH*fi_eq(i, D.Tg, HIA) << " ";
    
    ofile << D.N1s/D.NH << " " << D.N1s_eq/D.NH << " " << (bi[0]+1.0)*NeNc_NH*fi_eq(0, D.Tg, HIA)-D.N1s/D.NH << " ";
    
    // write Ly-a rate
    double Hz3=D.Hz*pow(1.0+D.z, 3), N2p_eq=NeNc_NH*D.NH*fi_eq(2, 1, D.Tg, HIA);
    double Pesc_Lyn=TM_Pesc_Lyn(2, D.Hz, D.N1s, HIA);
    double Pesc_Lyc=TM_Pesc_Lyc(D.Hz, D.N1s, D.Te, HIA);
    double x21=const_h_kb*HIA.Level(2, 1).Get_Dnu_1s()/D.Tg;
    double Dn_n=Dn_n_f(x21), np=(1.0+Dn_n)*exp(-x21)/one_m_expmx(x21);
    double DR21=( bi[2]*(1.0+np) - bi[0]*exp(x21)*np - Dn_n )
                *Pesc_Lyn*HIA.Level(2, 1).Get_A21(1, 0)*N2p_eq*const_cl*const_h/FOURPI/Hz3;

    // Ly-c rate
    double N1s_eq=NeNc_NH*fi_eq(1, 0, D.Tg, HIA)*D.NH;
    double DRic=R_nl_c_Dn(1, 0, HIA, D.Tg, Dn_n_f), Ric=HIA.Level(1, 0).R_nl_c(D.Tg);
    double Si=S_fb_Dn(1, 0, HIA, D.Tg, Dn_n_f);
    double DR1sc=( Si - (Ric+DRic)*bi[0] )*Pesc_Lyc*N1s_eq*const_cl*const_h/FOURPI/Hz3;

    // H-c rate
    DRic=R_nl_c_Dn(2, 1, HIA, D.Tg, Dn_n_f); Ric=HIA.Level(2, 1).R_nl_c(D.Tg);
    Si=S_fb_Dn(2, 1, HIA, D.Tg, Dn_n_f);
    double DR2pc=( Si - (Ric+DRic)*bi[2] )*N2p_eq*const_cl*const_h/FOURPI/Hz3;

    ofile << DR21*1e+23 << " " << DR1sc*1e+23 << " " << " " << DR2pc*1e+23 << " "
          << Pesc_Lyn << " " << Pesc_Lyc << " " << D.sol_X2s << " " << D.sol_X2p << " "
          << D.sol_X2s/(NeNc_NH*fi_eq(2, 0, D.Tg, HIA))-1.0 << " "
          << D.sol_X2p/(NeNc_NH*fi_eq(2, 1, D.Tg, HIA))-1.0 << " "
          << R_nl_c_Dn(2, 0, HIA, D.Tg, Dn_n_f) << " " << HIA.Level(2, 0).R_nl_c(D.Tg) << " "
          << S_fb_Dn(2, 0, HIA, D.Tg, Dn_n_f);
    
    ofile << endl;
    return;
}

//====================================================================================================================
//
// prepartion for files
//
//====================================================================================================================
void open_file(string name, ofstream &ofile)
{
    ofile.open(name.c_str());
    ofile.precision(output_precision);

    return;
}

//====================================================================================================================
//
// evolve ff and Lyc with small Dz steps; xa == hnu/kTg
//
//====================================================================================================================
void compute_dtaux_ff(double z, double Tg, double Te, double dz,
                      Cosmos &cosm, const vector<double> &xa,
                      vector<double> &dtaux_ff)
{
    double Ne=cosm.Ne(z), Np=cosm.Np(z), NHeII=cosm.NHeII(z), NHeIII=cosm.NHeIII(z);
    double dtauT_dz=const_sigT*const_cl*Ne/(cosm.H(z)*(1.0+z));
    double fac=const_alpha/TWOPI*pow(const_lambdac, 3)/sqrt(3.0*TWOPI)/pow(const_kb_mec2*Te, 3.5);
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        double xe=xa[i]*Tg/Te;
        double xeff1=255.33*pow(Te/1.0e+4, 1.5)*const_h_kb/Te, xeff2=xeff1/2.0;
        double gff1=1.0+log(1.0+pow(xeff1/xe, sqrt(3.0)/PI));  // Draine 2011
        double gff2=1.0+log(1.0+pow(xeff2/xe, sqrt(3.0)/PI));  // Draine 2011
        double KBR=fac*((Np+NHeII)*gff1+4.0*NHeIII*gff2);
        
        dtaux_ff[i]= dtauT_dz * KBR * (1.0-exp(-xe))/pow(xe, 3) * dz;
    }
    
    return;
}

void compute_dtaux_lyc(double z, double Tg, double Te, double dz, double b_1s,
                       Cosmos &cosm, Gas_of_Atoms &HA, const vector<double> &xa,
                       vector<double> &dtaux_lyc)
{
    double N1s_eq=cosm.Ne(z)*cosm.Np(z)*fi_eq(1, 0, Tg, HA);
    double fac_z=N1s_eq/cosm.H(z)/(1.0+z);
    double nuc=HA.Level(0).Get_nu_ion();
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        double nu_z=xa[i]*Tg/const_h_kb;
        if(nu_z<nuc) continue;
        
        double xe=xa[i]*Tg/Te;
        double fac_dep=(add_b1s_tau ? 1.0+b_1s-exp(-xe) : 1.0-exp(-xe));
        double sigma_nl=HA.Level(1, 0).sig_phot_ion_lim(nu_z);
        
        dtaux_lyc[i]=const_cl*sigma_nl*fac_z*fac_dep*dz;
    }
    
    return;
}

void compute_dtaux_lyc_H_He(double z, double Tg, double Te, double dz,
                            double b_1s, double b_1s_HeII,
                            Cosmos &cosm, Gas_of_Atoms &HA, Gas_of_Atoms &HeIIA,
                            const vector<double> &xa,
                            vector<double> &dtaux_lyc, vector<double> &dtaux_lyc_HeII)
{
    double N1s_eq=cosm.Ne(z)*cosm.Np(z)*fi_eq(1, 0, Tg, HA);
    double fac_z=N1s_eq/cosm.H(z)/(1.0+z);
    // HeII
    double N1s_eq_HeII=cosm.Ne(z)*cosm.NHeIII(z)*fi_eq(1, 0, Tg, HeIIA);
    double fac_z_HeII=N1s_eq_HeII/cosm.H(z)/(1.0+z);
    
    for(int i=0; i<(int)xa.size(); i++)
    {
        double nu_z=xa[i]*Tg/const_h_kb;
        double xe=xa[i]*Tg/Te;
        
        if(nu_z>=HA.Level(0).Get_nu_ion())
        {
            double fac_dep=(add_b1s_tau ? 1.0+b_1s-exp(-xe) : 1.0-exp(-xe));
            double sigma_nl=HA.Level(1, 0).sig_phot_ion_lim(nu_z);
            dtaux_lyc[i]=const_cl*sigma_nl*fac_z*fac_dep*dz;
        }
        
        if(nu_z>=HeIIA.Level(0).Get_nu_ion())
        {
            double fac_dep=(add_b1s_tau ? 1.0+b_1s_HeII-exp(-xe) : 1.0-exp(-xe));
            double sigma_nl=HeIIA.Level(1, 0).sig_phot_ion_lim(nu_z);
            dtaux_lyc_HeII[i]=const_cl*sigma_nl*fac_z_HeII*fac_dep*dz;
        }
    }
    
    return;
}

//====================================================================================================================
double DTe_Compton_eq(double z, double Tg, const vector<double> &xga, vector<double> &DIa)
{
    double r=0.0;
    for(int k=1; k<(int)xga.size()-1; k++)
    {
        double x=xga[k], x3=pow(x, 3);
        double Dn=DIa[k]/(x3*270.0e+6);
        double Dx=(xga[k+1]-xga[k-1])*0.5;
        r+=Dx*x3*( x*(1.0+exp(-x))/one_m_expmx(x)-4.0 )*Dn/(4.0*G31_Int_pl);
    }
    
    return r;
}

//====================================================================================================================
void evolve_distortion_Ly_c_Recfast(double ze, double zs, double dlnz,
                                    Cosmos &cosm, Gas_of_Atoms &HA, Gas_of_Atoms &HeIIA,
                                    const vector<double> &xa, vector<double> &DIa)
{
    // DIa(x) with respect to bb at T=Tg is given; xa == hnu/kTg
    int nx=xa.size();
    vector<double> dtaux_lyc(nx, 0.0), dtaux_lyc_HeII(nx, 0.0), SDarr(nx, 0.0);
    
    for(double z=zs; z>=ze; z-=z*dlnz)
    {
        double Tg=cosm.TCMB(z);
        double Te=cosm.Te(z);
        
        double N1s_eq=cosm.Ne(z)*cosm.Np(z)*fi_eq(1, 0, Te, HA);
        double s1s=cosm.N1s(z)/N1s_eq, b_1s=s1s-1.0;
        //
        double N1s_eq_HeII=cosm.Ne(z)*cosm.NHeIII(z)*fi_eq(1, 0, Te, HeIIA);
        double s1s_HeII=cosm.NHeII1s(z)/N1s_eq_HeII, b_1s_HeII=s1s_HeII-1.0;

        for(int f=0; f<nx; f++) dtaux_lyc[f]=dtaux_lyc_HeII[f]=0.0;

        //if(add_Ly_c) compute_dtaux_lyc(z, Tg, Te, z*dlnz, b_1s, cosm, HA, xa, dtaux_lyc);
        if(add_Ly_c) compute_dtaux_lyc_H_He(z, Tg, Te, z*dlnz, b_1s, b_1s_HeII, cosm, HA, HeIIA, xa, dtaux_lyc, dtaux_lyc_HeII);
        
        for(int f=0; f<nx; f++)
        {
            double xg=xa[f], xe=xg*Tg/Te, emtau=1.0;
            
            // add free-free & Ly-c absorption & emission from background
            if(dtaux_lyc[f]+dtaux_lyc_HeII[f]>0.0)
            {
                emtau=exp(-dtaux_lyc[f]-dtaux_lyc_HeII[f]);
                DIa[f]+=DIa[f]*(emtau-1.0);
            }

            // add Ly-c source term from departure coefficient
            if(add_b1s_tau && dtaux_lyc[f]>0.0)
            {
                emtau=exp(-dtaux_lyc[f]);
                double n_eq = 1.0/(s1s*exp(xe)-1.0);
                
                DIa[f]+=n_eq * pow(xg, 3) * 270.0e+6 *(1.0-emtau);
            }

            // add Ly-c source term from departure coefficient for HeII
            if(add_b1s_tau && dtaux_lyc_HeII[f]>0.0)
            {
                emtau=exp(-dtaux_lyc_HeII[f]);
                double n_eq = 1.0/(s1s_HeII*exp(xe)-1.0);
                
                DIa[f]+=n_eq * pow(xg, 3) * 270.0e+6 *(1.0-emtau);
            }
        }
    }
    
    return;
}

//====================================================================================================================
//
// main evolve Recfast Ly-c
//
//====================================================================================================================
int main_Recfast_Ly_c_evolution(Cosmos &cosm, Gas_of_Atoms &HyA, Gas_of_Atoms &HeIIA)

{
    //================================================================================================
    // prepare grace output
    //================================================================================================
#ifdef GRACE_DEFINED
    if(out_put_GRACE) prepare_Grace_Recfast();
#endif

    //================================================================================================
    // setup redshift and frequecny grid
    //================================================================================================
    double nz=800;
    double zmin=500, zmax=2.0e+4;
    double xmin=0.1, xmax=100.0;

    double dlnz=log(zmax/zmin)/(nz-1);
    double Dlnx=log(xmax/xmin);
    int nx=Dlnx/dlnz+1;
    
    vector<double> xarr(nx), I_in(nx, 0.0), I_eq(nx, 0.0), I_evolved(nx, 0.0), zarr(nz);
    
    init_xarr(xmin, xmax, &xarr[0], nx, 1, 0);
    init_xarr(zmin, zmax, &zarr[0], nz, 1, 0);

    //================================================================================================
    // initialize spectra
    //================================================================================================
    double Te=cosm.Te(zmax), TCMB=cosm.TCMB(zmax);
    double N1s_eq=cosm.Ne(zmax)*cosm.Np(zmax)*fi_eq(1, 0, Te, HyA);
    double s1s=cosm.N1s(zmax)/N1s_eq, mu1s=log(s1s);
    
    for(int f=0; f<(int)xarr.size(); f++)
    {
        double x=xarr[f], xe=x*TCMB/Te, xc=HyA.Level(0).Get_nu_ion()*const_h/const_kB/Te;
        I_in[f]= exp(-x)/one_m_expmx(x) * pow(x, 3) * 270.0e+6;            // Jy/sr
        I_eq[f]=I_in[f];
        if(xe>=xc) I_eq[f]=exp(-xe-mu1s)/one_m_expmx(xe+mu1s) * pow(x, 3) * 270.0e+6; // Jy/sr
        I_evolved[f]=I_in[f];
    }
    
    //================================================================================================
    // main computation of source term; return \int_bin dn_dt dnu in units of Ne NH c sigma_T
    //================================================================================================
    double zi, zs=zarr.back();
    for(int i=nz-2; i>=0; i--)
    {
        zi=zarr[i];
        
        cout << " Redshift " << zi << endl;
        
        // compute equilibrium spectrum at zi
        double Te=cosm.Te(zi), TCMB=cosm.TCMB(zi), xc=HyA.Level(0).Get_nu_ion()*const_h/const_kB/Te;
        double N1s_eq=cosm.Ne(zi)*cosm.Np(zi)*fi_eq(1, 0, Te, HyA);
        double s1s=cosm.N1s(zi)/N1s_eq, mu1s=log(s1s);
        
        for(int f=0; f<(int)xarr.size(); f++)
        {
            double x=xarr[f], xe=x*TCMB/Te;
            if(xe>=xc) I_eq[f]=exp(-xe-mu1s)/one_m_expmx(xe+mu1s) * pow(x, 3) * 270.0e+6; // Jy/sr
        }

        // evolve spectrum under Ly-c
        evolve_distortion_Ly_c_Recfast(zi, zs, dlnz, cosm, HyA, HeIIA, xarr, I_evolved);

        //==============================================================================================
        // output to grace (JPEG)
        //==============================================================================================
#ifdef GRACE_DEFINED
        if (!(i%GR_output_step) && out_put_GRACE && GraceIsOpen())
            
            output_Grace_Recfast_Lyc(zi, TCMB, xarr, I_in, I_eq, I_evolved);
#endif

        zs=zi;
    }
    
    wait_f_r();

    //==============================================================================================
    // Flush the output buffer and close Grace
    //==============================================================================================
#ifdef GRACE_DEFINED
    if(out_put_GRACE && GraceIsOpen()) GraceClose();
#endif

    return 0;
}

//====================================================================================================================
//
// main call of code
//
//====================================================================================================================
int main(int narg, char *args[])

{
    int ZHe=2; double AHe=const_malpha_mp; //const_malpha_mp comes from physical_consts.h
    int ZHy=1; double AHy=1.0;
    cout.precision(10);

    if(distortion_mode==0) mu_model=mu_zero;
    else if(distortion_mode==1) mu_model=mu_model_y;
    else if(distortion_mode==2) mu_model=mu_model_mu;

    //================================================================================================
    // Cosmology object
    //================================================================================================
    double h100=0.71, T0=2.725, Yp=0.24, Neff=3.046;
    double zstart=1.0e+7, zend=1.0;
    double Om0=0.26, Omb=0.044, OmL=0.0, Omk=0.0;
    double Omegas[7]={Om0+OmL+Omk, Om0*h100*h100, Omb*h100*h100, OmL, 1.14, 0, 1};
    
    Cosmos cosm(h100, T0, Yp, Omegas, zstart, zend, Neff);
    cosm.init_splines();
    
    //================================================================================================
    // Setting up the hydrogen atom need to be done ONCE only before creating the tables
    //================================================================================================
    Gas_of_Atoms HyAtom(nShells, ZHy, AHy, 0, 1, 0);
    Gas_of_Atoms HeAtom(nShells, ZHe, AHe, 0, 1, 0);
    // workspace for LA routine
    Sparse_Matrix MatHI;
    Sparse_Matrix MatHeII;
    
    Set_do_Nnu();
    //unSet_do_Nnu();
    
    //================================================================================================
    // switch on collisions
    //================================================================================================
    Set_l_changing_cols(); Set_n_changing_cols(); Set_i_changing_cols();
    
    //================================================================================================
    // switch on collisions
    //================================================================================================
    main_Recfast_Ly_c_evolution(cosm, HyAtom, HeAtom);
    exit(0);

    //================================================================================================
    // external x-grid
    //================================================================================================
    double dlnz=log(zmax/zmin)/(nz-1);
    double Dlnx=log(xmax/xmin);
    int nx=Dlnx/dlnz+1;
    
    all_z_dep_vars D;
    vector<double> xarr(nx), I_nu_out_HI(nx, 0.0), I_nu_out_HeII(nx, 0.0), zarr(nz);
    vector<double> dnx_dt_Hy(nx, 0.0), dnx_dt_He(nx, 0.0), dnx_ff_dt(nx, 0.0), dnx_dc_dt(nx, 0.0);
    vector<double> biHI, biHeII;
    //vector<vector<double> > biHI, biHeII;

    init_xarr(xmin, xmax, &xarr[0], nx, 1, 0);
    init_xarr(zmin, zmax, &zarr[0], nz, 1, 0);
    
    G_nx=nx; G_xa=xarr; G_Dn_n.resize(nx);
    for(int k=0; k<nx; k++) G_xa[k]=log(xarr[k]);

    //================================================================================================
    // prepare files
    //================================================================================================
    if(distortion_mode==0) ending+="_DT.dat";
    else if(distortion_mode==1) ending+="_y.dat";
    else if(distortion_mode==2) ending+="_mu.dat";
    else{ cerr << " Distortion mode not know..." << endl; exit(1); }
    string add="_nS_"+int_to_string(nShells)+ending;
    
    ofstream Nfile;
    open_file("./outputs/N_nu_dot_evolve_atomic"+add, Nfile);

    // hydrogen
    ofstream bifileHI, bifileHIrec;
    open_file("./outputs/bi_atomic_HI"+add, bifileHI);
    ofstream XifileHI, XifileHIrec;
    open_file("./outputs/Xi_atomic_HI"+add, XifileHI);

    if(N1s_mode==1) {
        open_file("./outputs/bi_atomic_HI_rec"+add, bifileHIrec);
        open_file("./outputs/Xi_atomic_HI_rec"+add, XifileHIrec);
    }
    
    // helium files
    ofstream bifileHeII;
    open_file("./outputs/bi_atomic_HeII"+add, bifileHeII);
    
    ofstream XifileHeII;
    open_file("./outputs/Xi_atomic_HeII"+add, XifileHeII);

    //================================================================================================
    // output examples of the spectrum
    //================================================================================================
    //vector<double> Dn_n_mod(nx, 0.0);
    //double zf=2300, zs=40000;
    //main_distortion_evolution(zf, zs, cosm, HyAtom, xarr, Dn_n_mod);
    //output_spectral_evolve_data(zf, ending, HyAtom, xarr, Dn_n_mod);
    //exit(0);

    //================================================================================================
    // solve PDE explicitly for ff-absorption only
    //================================================================================================
/*    double zf=100, zs=100000;
    vector<double> DIa(nx, 0.0);
    for(int f=0; f<(int)xarr.size(); f++)
    {
        double fac=exp(-xarr[f])/one_m_expmx(xarr[f])*pow(xarr[f], 3)*270.0e+6;
        if(distortion_mode==1) DIa[f]=Dn_n_y(xarr[f], Dr_r_0)*fac;
        if(distortion_mode==2) DIa[f]=Dn_n_mu(xarr[f], zs, cosm.TCMB(zs), Dr_r_0)*fac;
    }
    
    evolve_distortion_ff(zs, zf, 5.0e-3, cosm, xarr, DIa);
    output_spectral_evolve_ff(zf, ending, xarr, DIa);
    exit(0);
*/
    //================================================================================================
    // prepare grace output
    //================================================================================================
#ifdef GRACE_DEFINED
    if(out_put_GRACE) prepare_Grace();
#endif
    
    //================================================================================================
    // main computation of source term; return \int_bin dn_dt dnu in units of Ne NH c sigma_T
    //================================================================================================
    for(int i=nz-1; i>=0; i--)
    {
        // Tg == Te since B_nu(Te) is used as reference
        D.z=zarr[i]; D.Tg=cosm.Te(D.z); D.TCMB=cosm.TCMB(D.z); D.Te=cosm.Te(D.z);
        D.NH=cosm.NH(D.z); D.Ne=cosm.Ne(D.z); D.Np=cosm.Np(D.z);
        D.NHeII=cosm.NHeII(D.z); D.NHeIII=cosm.NHeIII(D.z);
        D.Hz=cosm.H(D.z);
        glob_z=D.z; glob_DTg_Te_rec=(include_DTe ? cosm.TCMB(D.z)/D.Te-1.0 : 0.0);
        
        // use Compton equilbrium temperatures to describe matters
        double DTe_dist=0.0;
        if(distortion_mode==1) DTe_dist=cosm.TCMB(D.z)*5.4*Dr_r_0/4.0;
        else if(distortion_mode==2) DTe_dist=0; // cosm.TCMB(D.z)*0.4561*1.4*Dr_r_0;
        glob_DTg_Te_dist=(include_DTe ? cosm.TCMB(D.z)/(D.Te+DTe_dist*switch_dist(D.z))-1.0 : 0.0);
        
        //============================================================================================
        // compute and output departure coefficients to file
        //============================================================================================
        D.N1s_eq=D.Ne*D.Np*fi_eq(1, 0, D.Tg, HyAtom); D.N1s=(D.z<3350 ? cosm.N1s(D.z) : D.N1s_eq);
        
        for(int k=0; k<nx; k++)
        {
            G_Dn_n[k]=Dn_n_f_explicit(xarr[k]);
            if(xarr[k]<35.0) G_Dn_n[k]+=(I_nu_out_HI[k]+I_nu_out_HeII[k])
                                         *one_m_expmx(xarr[k])*exp(xarr[k])/(270.0e+6*pow(xarr[k], 3));
        }
        compute_source_terms_atomic(Lyn_esc, Lyc_esc, D, HyAtom, xarr, biHI, MatHI,
                                    Dn_n_f, fbb, ffb, dnx_dt_Hy);

        write_bi(D, HyAtom, biHI, bifileHI);
        write_Xi(D, Dn_n_f, D.Ne*D.Np/D.NH, HyAtom, biHI, XifileHI);

        if(D.z>3500)
        {
            D.N1s_eq=D.Ne*D.NHeIII*fi_eq(1, 0, D.Te, HeAtom); D.N1s=D.N1s_eq; // no real HeII sol at this point
            
            compute_source_terms_atomic(Lyn_esc, Lyc_esc, D, HeAtom, xarr, biHeII, MatHeII,
                                        Dn_n_f, fbb, ffb, dnx_dt_He);
            
            write_bi(D, HeAtom, biHeII, bifileHeII);
            write_Xi(D, Dn_n_f, D.Ne*D.NHeIII/D.NH, HeAtom, biHeII, XifileHeII);
        }
        else for(int k=0; k<nx; k++) dnx_dt_He[k]=0.0;

        cout << D.z << endl;

/*        compute_source_terms_atomic(N1s_mode, Lyn_esc, Lyc_esc, D, HyAtom, xarr,
                                    biHI, MatHI, Dn_n_func_rec, Dn_n_f,
                                    fbb, ffb, dnx_dt_Hy);
        
        write_bi(D, HyAtom, biHI[0], bifileHIrec);
        write_Xi(D, Dn_n_func_rec, D.Ne*D.Np/D.NH, HyAtom, biHI[0], XifileHIrec);

        if(N1s_mode==0)
        {
            write_bi(D, HyAtom, biHI[1], bifileHI);
            write_Xi(D, Dn_n_f, D.Ne*D.Np/D.NH, HyAtom, biHI[1], XifileHI);
        }
 
        if(D.z>3500)
        {
            D.N1s_eq=D.Ne*D.NHeIII*fi_eq(1, 0, D.Te, HeAtom); D.N1s=D.N1s_eq; // no real HeII sol at this point
 
            compute_source_terms_atomic(N1s_mode, Lyn_esc, Lyc_esc, D, HeAtom, xarr,
                                        biHeII, MatHeII, Dn_n_func_rec, Dn_n_f,
                                        fbb, ffb, dnx_dt_He);
            
            write_bi(D, HeAtom, biHeII[0], bifileHeII);
            write_Xi(D, Dn_n_func_rec, D.Ne*D.NHeIII/D.NH, HeAtom, biHeII[0], XifileHeII);
        }
*/
        //============================================================================================
        // output source terms to file
        //============================================================================================
        compute_source_term_ff(D, Dn_n_f, xarr, dnx_ff_dt);
        compute_source_term_dc(D, Dn_n_f, xarr, dnx_dc_dt);
        
        if(output_spec && i%10==0)
            output_spectral_data(D, add, Dn_n_f, xarr, dnx_dt_Hy, dnx_dt_He, dnx_ff_dt, dnx_dc_dt);
        
        //============================================================================================
        // do intergral over DNnu/dnu
        //============================================================================================
        double DNdot_Hy=compute_DNnu_integral(D, xarr, dnx_dt_Hy);
        double DNdot_He=compute_DNnu_integral(D, xarr, dnx_dt_He);
        double DNdot_ff=compute_DNnu_integral(D, xarr, dnx_ff_dt);
        double DNdot_dc=compute_DNnu_integral(D, xarr, dnx_dc_dt);

        Nfile << scientific << D.z << " "
              << D.Np/D.NH*DNdot_Hy << " " << D.NHeIII/D.NH*DNdot_He << " "
              << D.Np/D.NH*DNdot_Hy + D.NHeIII/D.NH*DNdot_He << " "
              << DNdot_ff << " " << DNdot_dc << " ";
        Nfile << endl;

        //============================================================================================
        // add emission and electron scatting to total emission spectrum and background
        //============================================================================================
        if(i<nz-1)
        {
            for(int f=0; f<nx; f++)
            {
                double fac_Inu=const_cl*const_h/FOURPI/D.Hz/pow(1.0+D.z, 3)*1.0e+23; // [Jy / sr]
                I_nu_out_HI  [f]+=const_sigT*D.Ne*D.Np    *dnx_dt_Hy[f]*fac_Inu;
                I_nu_out_HeII[f]+=const_sigT*D.Ne*D.NHeIII*dnx_dt_He[f]*fac_Inu;
            }
            
            evolve_distortion(D.z, zarr[i+1], cosm, xarr, I_nu_out_HI);
            evolve_distortion(D.z, zarr[i+1], cosm, xarr, I_nu_out_HeII);
        }
        
        if(i%10==0) output_distortion(add, xarr, cosm.TCMB(0), I_nu_out_HI, I_nu_out_HeII);

        if(verbosity>3) wait_f_r();
        
        //==============================================================================================
        // output to grace (JPEG)
        //==============================================================================================
#ifdef GRACE_DEFINED
        if (!(i%GR_output_step) && out_put_GRACE && GraceIsOpen())
            
            output_Grace(D.z, D.Tg, D.Te, xarr, I_nu_out_HI);
#endif
    }

    //================================================================================================
    // output final integrated distortion
    //================================================================================================
    output_distortion(add, xarr, cosm.TCMB(0), I_nu_out_HI, I_nu_out_HeII);
    
    //================================================================================================
    // some redshift dependent functions
    //================================================================================================
    ofstream xcfile("./outputs/xc_Te_evolve.dat");
    xcfile.precision(output_precision);
    xcfile << "# z | x_c | DTg/Te" << endl;
    
    for(int k=0; k<nz; k++)
    {
        double xc_val = xc_func(zarr[k]);
        xcfile << scientific << zarr[k] << " " << xc_val << " " << cosm.TCMB(zarr[k])/cosm.Te(zarr[k])-1.0;
        xcfile << scientific << " " << cosm.Ne(zarr[k])/cosm.NH(zarr[k]);
        xcfile << endl;
    }
    
    //================================================================================================
    // Cleanup
    //================================================================================================
    xcfile.close();
    Nfile.close();
    
    bifileHI.close();
    XifileHI.close();
    if(N1s_mode==1) {
        bifileHIrec.close();
        XifileHIrec.close();
    }
    
    bifileHeII.close();
    XifileHeII.close();

    //==============================================================================================
    // Flush the output buffer and close Grace
    //==============================================================================================
#ifdef GRACE_DEFINED
    if(out_put_GRACE && GraceIsOpen()) GraceClose();
#endif

    return 0;
}

//====================================================================================================================
//====================================================================================================================
