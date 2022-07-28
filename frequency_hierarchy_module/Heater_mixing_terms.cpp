//==================================================================================================
//
// class to provide ell-dependent heating functions from temperature mixing
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2022
// last modification   : July 2022
//
//==================================================================================================

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//==================================================================================================
// required libs
//==================================================================================================
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "freq_hierarchy.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// main heater class
//==================================================================================================
class Heater_mixing: public Heating_function
{
private:
    double k;          // heater at this large scale mode

    double k0{0.05}, AS{2.4e-9}, nS{0.96}, nrun{0.0};

    double Theta(int ieta, double k, int ell);
    double kt_integral(int ieta, double kp, int ell);
    double kp_integral(int ieta, double kD, int ell);

public:

    double P_S(double k){ return 2.0*PI2/pow(k, 3)*AS*pow(k/k0, nS-1.0+0.5*nrun*log(k/k0)); }
    double Mhat(int ieta, double kp, double kt, int ell);

    Heater_mixing(double k);
    Heater_mixing(double k, double k0, double AS, double nS, double nrun);
    ~Heater_mixing();
}

//==================================================================================================
// constructor and destructor
//==================================================================================================
Heater_mixing::Heater_mixing(double k)
{
    this->k=k;

    // load database

    // create heating functions on eta grid
}

Heater_mixing::Heater_mixing(double k, double k0, double AS, double nS, double nrun)
{
    this->k0=k0;
    this->AS=AS;
    this->nS=nS;
    this->nrun=nrun;

    Heater_mixing(k);
}

Heater_mixing::~Heater_mixing()
{

}

//==================================================================================================
// interpolate transfer functions
//==================================================================================================
double Theta(int ieta, double k, int ell)
{
    return 0.0;
}

//==================================================================================================
// heating matrix elements
//==================================================================================================
double Heater_mixing::Mhat(int ieta, double kp, double kt, int ell)
{
    if(ell==0) return 9.0/2.0*Theta(ieta, kp, 2)*Theta(ieta, kt, 2);
    if(ell==1) return 0.0;
    if(ell==2) return -9.0/14.0*Theta(ieta, kp, 2)*Theta(ieta, kt, 2);

    return 0.0;
}

//==================================================================================================
// ktilde integral
//==================================================================================================
struct kt_integral_info
{
    double kp;
    int ell, ieta;
    Heater_mixing *H;
}

double dkt_integral(double kt, void *p)
{
    kt_integral_info *Info =(kt_integral_info *) p;

    double Pfac=1.0+Info->H->P_S(kt)*(1.0/Info->H->P_S(kp)+1.0/Info->H->P_S(k));
    double M=Info->H->Mhat(Info->ieta, Info->kp, kt, Info->ell);

    return kt/(4.0*k*kp) * Pfac * M;
}

double Heater_mixing::kt_integral(int ieta, double kp, int ell)
{
    double kl=fabs(kT-kp), ku=fabs(kT+kp);
    double epsabs=1.0e-20, epsrel=1.0e-6;

    ktilde_integral_info D={kp, ell, ieta, this};

    return Integrate_using_Patterson_adaptive(kl, ku, epsInt, epsabs, dkt_integral, &D);
}

//==================================================================================================
// kp integral
//==================================================================================================
struct kp_integral_info
{
    int ell, ieta;
    Heater_mixing *H;
}

double dkp_integral(double kp, void *p)
{
    kp_integral_info *Info =(kp_integral_info *) p;

    double Mav=Info->H->kt_integral(Info->ieta, kp, Info->ell);

    return kp*kp/(2.0*PI2) * Info->H->P_S(kp) * Mav;
}

double Heater_mixing::kp_integral(int ieta, double kD, int ell)
{
    double kl=1.0e-4, ku=5.0*max(10.0, kD), r=0.0;
    double epsabs=1.0e-20, epsrel=1.0e-4;
    int neval=0;

    kp_integral_info D={ell, ieta, this};
    Integrate_using_Chebyshev(kl, ku, 8, epsrel, epsabs, dkp_integral, &D, &neval, &r);

    return r;
}


/*
//==================================================================================================
//
// approximate heating rates
//
//==================================================================================================
struct Int_info
{
    double eta;
    double H;
    double taudot, dtau_deta;
    double AT;
    double k0;
    double nT;
    double k, kp, z;
};

double P_T_tilde_func(double k, double AT, double k0, double nT)
{   return AT*pow(k/k0, nT); }

//==================================================================================================
//
// k-space window functions
//
//==================================================================================================
double Int_window_scalar(double lnz, void *p)
{
    double z=exp(lnz);
    Int_info *D=(Int_info *)p;
    D->H=cosmos.H(z);
    D->taudot=1.0/cosmos.t_eg(z);
    double k=D->k/const_Mpc, kD=cosmos.k_D(z);
    double rs=cosmos.r_s(z);
    
    double fac=1.4*0.81*32.0/45.0*pow(const_cl*k*z, 2)/D->taudot/D->H*exp(-pow(z/1.98e+6, 2.5));
    
    return fac*exp(-2.0*pow(k/kD, 2))*2.0*pow(sin(k*rs), 2);
}

double Window_function_scalar(double k)
{
    Int_info D;
    D.k=k;
    
    void *p=&D;
    double a=log(5.0e+4), b=log(1.0e+7);
    double epsrel=1.0e-5, epsabs=1.0e-300;
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, Int_window_scalar, p);
}

double Window_function_scalar_approx(double k)
{
    return 2.8*0.81*( exp( -pow(k/1360.0, 2)/(1.0+pow(k/260.0, 0.3)+k/340.0) ) - exp( -pow(k/32.0, 2) ) );
}

double Window_function_scalar_approx_y(double k)
{
    return 0.5*0.81*exp( -pow(k/32.0, 2) );
}

//==================================================================================================
double Int_window_scalar_kkp(double lnz, void *p)
{
    double z=exp(lnz);
    Int_info *D=(Int_info *)p;
    D->H=cosmos.H(z);
    D->taudot=1.0/cosmos.t_eg(z);
    double k=D->k/const_Mpc, kp=D->kp/const_Mpc, kD=cosmos.k_D(z);
    double rs=cosmos.r_s(z);
    
    double Jbb=exp(-pow(z/1.98e+6, 2.5));
    
    //double Jmu=1.0;
    double Jmu=1.0-exp(-pow(z/5.8e+4, 1.88));
    
    //double Jy=1.0/(1.0+pow(z/6.0e+4, 2.58));
    //double Jmu=1.0-Jy;
    
    double fac=1.4*0.81*32.0/45.0*pow(const_cl*z, 2)*k*kp/D->taudot/D->H*Jbb*Jmu;
    
    if(approximate_sinsin) return fac*exp(-(k*k+kp*kp)/kD/kD)*( cos((kp-k)*rs) );

    return fac*exp(-(k*k+kp*kp)/kD/kD)*2.0*sin(k*rs)*sin(kp*rs);
//    return fac*exp(-(k*k+kp*kp)/kD/kD);
}

double Window_function_scalar(double k, double kp)
{
    Int_info D;
    D.k=k;
    D.kp=kp;
    
    void *p=&D;
    double a=log(1.0e+3), b=log(1.0e+7);
//    double a=log(5.0e+4), b=log(1.0e+7);
    double epsrel=1.0e-5, epsabs=1.0e-300;
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, Int_window_scalar_kkp, p);
}

//==================================================================================================
double Int_window_scalar_kkp_y(double lnz, void *p)
{
    double z=exp(lnz);
    Int_info *D=(Int_info *)p;
    D->H=cosmos.H(z);
    D->taudot=1.0/cosmos.t_eg(z);
    double k=D->k/const_Mpc, kp=D->kp/const_Mpc, kD=cosmos.k_D(z);
    double rs=cosmos.r_s(z);
    
    double Jbb=exp(-pow(z/1.98e+6, 2.5));
    double Jy=1.0/(1.0+pow(z/6.0e+4, 2.58));
    Jy=1.0;
    
    double fac=0.25*0.81*32.0/45.0*pow(const_cl*z, 2)*k*kp/D->taudot/D->H*Jbb*Jy;
    
    if(approximate_sinsin) return fac*exp(-(k*k+kp*kp)/kD/kD)*( cos((kp-k)*rs) );
    return fac*exp(-(k*k+kp*kp)/kD/kD)*2.0*sin(k*rs)*sin(kp*rs);

//    return fac*exp(-(k*k+kp*kp)/kD/kD);
}

double Window_function_scalar_y(double k, double kp)
{
    Int_info D;
    D.k=k;
    D.kp=kp;
    
    void *p=&D;
    //double a=log(1.0e+3), b=log(1.0e+7);
    double a=log(1.0e+3), b=log(5.0e+4);
    double epsrel=5.0e-6, epsabs=1.0e-300;
    return Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, Int_window_scalar_kkp_y, p);
}

//==================================================================================================
//
// main call of CosmoTherm. Here parameters are handled.
//
//==================================================================================================
int main(int narg, char *args[])
{
    string filename=args[narg-1], mode="", ending;
    
    if(narg==1){}
    else if(narg==2)
    {
        mode=args[narg-1];
    }
    else if(narg==3)
    {
        string solvermode=args[narg-2];
        mode=args[narg-2];
    }
    else{ cerr << " Too many/few parameters " << endl; exit(1); }
     
    print_message(" Entering Window_function v1.0");
    
    set_cosmology();
    string path="./outputs/";
    
    if(mode=="")
    {
    }
    else if(mode=="Window")
    {
        double kl=1.0e-2, km=1.0e+6;
        int np=350;
        vector<double> karr(np);
        init_xarr(kl, km, &karr[0], np, 1, 0);
        
        string fname=path+"Window_func.dat";
        ofstream ofile(fname.c_str());
        ofile.precision(16);
        
        for(int k=0; k<np; k++)
        {
            ofile << karr[k] << " "
//                             << Window_function_scalar(karr[k]) << " "
                             << Window_function_scalar(karr[k], karr[k]) << " "
//                             << Window_function_scalar(karr[k], karr[k]*1.05) << " "
//                             << Window_function_scalar(karr[k], karr[k]*1.1) << " "
                             << Window_function_scalar_approx(karr[k]) << " "
                             << endl;
            
            cout << karr[k] << endl;
        }

        ofile.close();
    }
    else if(mode=="Windowy")
    {
        double kl=1.0e-1, km=1.0e+4;
        int np=350;
        vector<double> karr(np);
        init_xarr(kl, km, &karr[0], np, 1, 0);
        
        string fname=path+"Window_func_y.dat";
        ofstream ofile(fname.c_str());
        ofile.precision(16);
        
        for(int k=0; k<np; k++)
        {
            ofile << karr[k] << " "
//                  << Window_function_scalar_y(karr[k], karr[k]) << " "
                  << Window_function_scalar_y(karr[k], karr[k]*1.1) << " "
                  << Window_function_scalar_approx_y(karr[k]) << " "
                  << endl;
            
            cout << karr[k] << endl;
        }

        ofile.close();
    }
    
    print_message(" Exiting Window_function v1.0");

    return 0;
}
*/
//==================================================================================================
//==================================================================================================
