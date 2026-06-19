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
#include "Cosmos.h"

#include "freq_hierarchy.hpp"
#include "Heater_mixing_terms.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// constructor and destructor
//==================================================================================================
Heater_mixing::Heater_mixing(Cosmos &cosm, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;

    init();
}

Heater_mixing::Heater_mixing(Cosmos &cosm, double k, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;
    this->k=k;

    init();
}

Heater_mixing::Heater_mixing(Cosmos &cosm, double k, double k0, double AS, double nS, double nrun, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;
    this->k=k;
    this->k0=k0;
    this->AS=AS;
    this->nS=nS;
    this->nrun=nrun;

    init();
}

Heater_mixing::~Heater_mixing()
{
}

//==================================================================================================
// init function with real setup
//==================================================================================================
void Heater_mixing::init()
{
    R_nu=cosm.R_Nu(1.0e+10);
    
    //----------------------------------------------------------------------------------------------
    // load database
    //----------------------------------------------------------------------------------------------
    string path=(string)THERMALIZEPATH+"./Transfer_Database/", str;
    ifstream ifile;
    int numk, numz;
    
    cout << " Heater_mixing::init() : loading database from directory " << path << endl << endl;
    
    Theta_arr.resize(1+lmax);
    
    for(int ell=0; ell<=lmax; ell++)
    {
        ifile.open((path+"Theta_"+int_to_string(ell)+".dat").c_str(), ios::in | std::ios::binary);
        if(!ifile) throw_error("Heater_mixing::init","file not found", 5);
 
        // get kvalues
        ifile >> str; ifile >> numk;
        k_arr.resize(numk);
        for(int ik=0; ik<numk; ik++) ifile >> k_arr[ik];
        
        // get zvalues
        ifile >> str; ifile >> numz;
        z_arr.resize(numz);
        for(int iz=0; iz<numz; iz++) ifile >> z_arr[numz-1-iz];

        // read data block
        Theta_arr[ell].resize(numz, vector<double>(numk));
        
        for(int iz=0; iz<numz; iz++)
            for(int ik=0; ik<numk; ik++) ifile >> Theta_arr[ell][numz-1-iz][ik];
        
        ifile.close();
    }

    lk_arr.resize(numk);
    for(int ik=0; ik<numk; ik++) lk_arr[ik]=log(k_arr[ik]);
}

void Heater_mixing::write_k_slices(string fname, int ell)
{
    ofstream ofile(fname.c_str());
    ofile.precision(12);
    
    vector<vector<double>> Theta_k=Theta_arr[ell];

    for(int ik=0; ik<Get_nk(); ik++)
    {
        ofile << k_arr[ik] << " ";
        
        for(int iz=0; iz<Get_nz(); iz++)
            ofile << Theta_k[iz][ik] << " ";
        
        ofile << endl;
    }
    
    ofile.close();
}

unsigned long Heater_mixing::Get_z_index(double z)
{
    unsigned long j=0;
    locate_JC(&z_arr[0], Get_nz(), z, &j);
    
    return j;
}

//==================================================================================================
// save time by updating redshift terms once only
//==================================================================================================
void Heater_mixing::update_redshift(int z)
{
    if(zeval!=z)
    {
        zeval=z;
        
        // polarization included
        if(with_polarization)
        {
            kD=cosm.k_D(z);
            polfac=8.0/15.0;
        }
        // no polarization
        else
        {
            kD=cosm.k_D_nopol(z);
            polfac=4.0/9.0;
        }

        rs=cosm.r_s(z);
        
        taudot=1.0/(cosm.t_eg(z) * (1.0+z));
        dtau_C_dlnz=-cosm.dtau_C_dz(z) * (1.0+z);
        
        R_b=cosm.R_bg(z);
        cs=const_cl*cosm.c_s(z);
        Hc=cosm.H(z)/const_cl/(1.0+z);
    }
    
    return;
}

//==================================================================================================
// quickly generate all Pell(x) up to lmax
//==================================================================================================
vector<double> Heater_mixing::generate_Legendre_P(double x, int lmax)
{
    vector<double> Pell(lmax+1, 0.0);
    Pell[0]=1.0; Pell[1]=x;
    
    // generate all values for P_ell(mu12)
    for(int l=2; l<=lmax; l++)
        Pell[l]=( (2.0*l-1)*x*Pell[l-1]-(l-1)*Pell[l-2] ) / l;
    
    return Pell;
}

//==================================================================================================
// quickly generate all dPell(x)/dx up to lmax
//==================================================================================================
vector<double> Heater_mixing::generate_Legendre_dP(double x, vector<double> &Pell)
{
    int lmax=Pell.size()-1;
    vector<double> dPell(lmax+1, 0.0);
    dPell[0]=0.0; dPell[1]=1;
    
    // generate all values for P_ell(mu12)
    for(int l=2; l<=lmax; l++)
        dPell[l]= l*Pell[l-1]+x*dPell[l-2];
    
    return dPell;

}

//==================================================================================================
// analytic transfer functions
//==================================================================================================
double Heater_mixing::Theta1g_tc(int iz, double k) // JC: this does not really work at all...
{
    update_redshift(z_arr[iz]);
    
    double k_phys=k/const_Mpc;
    double A=1.0/(1.0+4.0/15.0*R_nu);
    double T0= 1.0/ pow(1.0+R_b, 0.25) * A*cos(k_phys*rs) * exp( -pow(k_phys/kD, 2.0) );
    double T1= cs / pow(1.0+R_b, 0.25) * A*sin(k_phys*rs) * exp( -pow(k_phys/kD, 2.0) );

    //double x=k_phys*cs/const_cl*R_b/taudot;
    //return T1*x/sqrt(1.0+x*x);
    //return - R_b/taudot * (k_phys*T0/3.0+Hc*T1);
    return - R_b/taudot * (k_phys*T0/3.0+Hc*T1) / (1.0+R_b);
    //return R_b*k_phys/taudot / sqrt(3.0*(1.0+R_b));
}

double Heater_mixing::Theta2_tc_CG(int iz, double k)
{
    update_redshift(z_arr[iz]);
    
    double k_phys=k/const_Mpc;
    double A=1.0-0.338*R_nu, B=-7.16e-2-0.418*R_nu;
    double T2A= polfac * k_phys/taudot / pow(1.0+R_b, 0.25);

    return T2A * cs * ( A*sin(k_phys*rs) - B*cos(k_phys*rs) ) * exp( -pow(k_phys/kD, 2.0) );
}

double Heater_mixing::Theta2_tc(int iz, double k)
{
    update_redshift(z_arr[iz]);
    
    double k_phys=k/const_Mpc;
    double fudge=0.99755/pow(1.0+R_b, 0.05);
    double A=1.0/(1.0+4.0/15.0*R_nu) * fudge;
    double T2A= polfac * k_phys/taudot / pow(1.0+R_b, 0.25);

//    //return T2A * cs * A*sqrt(0.5) * exp( -pow(k_phys/kD, 2.0) );
//    //if(k>1.0e+2) return T2A * cs * A*sqrt(0.5) * exp( -pow(k_phys/kD, 2.0) );
    return T2A * cs * A*sin(k_phys*rs) * exp( -pow(k_phys/kD, 2.0) );
}

double Heater_mixing::Theta_tc(int iz, double k, int ell)
{
    if(ell==1) return Theta1g_tc(iz, k);
    else if(ell==2) return Theta2_tc(iz, k);
    return 0.0;
}

//==================================================================================================
// interpolate transfer functions
//==================================================================================================
double Heater_mixing::Theta(int iz, double k, int ell)
{
    if(ell>lmax) return 0.0;
    
    if(use_TC_approx) return Theta_tc(iz, k, ell);
    
    if(k>k_arr.back() || (k<kD/2.0 && z_arr[iz]>5.0e+3) ) return Theta_tc(iz, k, ell);
    
    // get k-index
    if(!check_xrange(log(k), lk_arr, 0, "Heater_mixing::Theta")) return 0.0;

    // interpolate in logk
    double y, dy;
    polint_JC(&lk_arr[0], &Theta_arr[ell][iz][0], Get_nk(), log(k), istart, npol, &y, &dy);
    
    return y;
}

//==================================================================================================
// heating matrix elements
//==================================================================================================
double Heater_mixing::Mhat(int iz, double k1, double k2, int ell)
{
    update_redshift(z_arr[iz]);

    double Mell=0.0;

    if(ell==0) Mell=  9.0/ 2.0*Theta(iz, k1, 2)*Theta(iz, k2, 2)
                         + 3.0*Theta(iz, k1, 1)*Theta(iz, k2, 1)
                         + 7.0*Theta(iz, k1, 3)*Theta(iz, k2, 3)
                         + 9.0*Theta(iz, k1, 4)*Theta(iz, k2, 4)
                         +11.0*Theta(iz, k1, 5)*Theta(iz, k2, 5)
                         +13.0*Theta(iz, k1, 6)*Theta(iz, k2, 6);
    
    else if(ell==1) Mell=    9.0/5.0*Theta(iz, k1, 1)*Theta(iz, k2, 2)
                          -27.0/10.0*Theta(iz, k1, 2)*Theta(iz, k2, 3)
                          +      4.0*Theta(iz, k1, 3)*Theta(iz, k2, 4)
                          +      5.0*Theta(iz, k1, 4)*Theta(iz, k2, 5)
                          +      6.0*Theta(iz, k1, 5)*Theta(iz, k2, 6);
    
    else if(ell==2) Mell= -9.0/14.0*Theta(iz, k1, 2)*Theta(iz, k2, 2);

    return Mell*dtau_C_dlnz;
}

//==================================================================================================
// general heating element with angle dependence of modes
//==================================================================================================
double Heater_mixing::Mhat(int iz, double k, double k1, double k2, int ell)
{
    update_redshift(z_arr[iz]);

    double Mell=0.0;
    double mu1 =( k*k + (k1-k2)*(k1+k2) )/(2.0*k *k1);
    double mu2 =(-k*k + (k1-k2)*(k1+k2) )/(2.0*k *k2);
    double mu12=(-k*k +  k1*k1 + k2*k2  )/(2.0*k1*k2);

    if(ell==0)
    {
        vector<double> Pell=generate_Legendre_P(mu12, lmax);
        
        // quadrupole and dipole terms always
        Mell = 9.0/2.0*Theta(iz, k1, 2)*Theta(iz, k2, 2) * Pell[2]
                 + 3.0*Theta(iz, k1, 1)*Theta(iz, k2, 1) * Pell[1];
        
        for(int l=3; l<=lmax; l++)
            Mell += (2.0*l+1)*Theta(iz, k1, l)*Theta(iz, k2, l) * Pell[l];
    }
    
    else if(ell==1)
    {
        vector<double> Pell =generate_Legendre_P (mu12, lmax);
        vector<double> dPell=generate_Legendre_dP(mu12, Pell);

        // quadrupole and dipole terms always
        Mell=-0.5*(Theta(iz, k1, 0)*Theta(iz, k2, 1)*mu2 + Theta(iz, k2, 0)*Theta(iz, k1, 1)*mu1)
             -0.4* Theta(iz, k1, 1)*Theta(iz, k2, 2)*(mu2*dPell[2]-mu1*dPell[1])
             +0.5* Theta(iz, k2, 1)*Theta(iz, k1, 2)*(mu1*dPell[2]-mu2*dPell[1]);
        
        for(int l=2; l<lmax; l++)
        {
            double P1llp1=mu2*dPell[l+1]-mu1*dPell[l];
            double P1lp1l=mu1*dPell[l+1]-mu2*dPell[l];
            
            Mell +=-0.5*Theta(iz, k1, l)*Theta(iz, k2, l+1)*P1llp1
                   +0.5*Theta(iz, k2, l)*Theta(iz, k1, l+1)*P1lp1l;
            
            if(l==3) Mell += -0.1 * Theta(iz, k2, l)*Theta(iz, k1, l+1)*P1lp1l;
        }
    }
    
    else if(ell==2)
    {
        vector<double> P1ell=generate_Legendre_P(mu1, 2);
        vector<double> P2ell=generate_Legendre_P(mu2, 2);

        // only up to quadrupole terms
        Mell = 9.0/20.0*(Theta(iz, k1, 0)*Theta(iz, k2, 2)*P2ell[2] - Theta(iz, k2, 0)*Theta(iz, k1, 2)*P1ell[2]);
        Mell+=-0.33    * Theta(iz, k1, 1)*Theta(iz, k2, 1)*(3.0*mu1*mu2-mu12    );
        Mell+=-9.0/28.0* Theta(iz, k1, 2)*Theta(iz, k2, 2)*(3.0*mu1*mu2*mu12-1.0);
    }

    else if(ell==3)
    {
        // only up to quadrupole terms
        Mell = 9.0/35.0* Theta(iz, k1, 1)*Theta(iz, k2, 2)*(5.0*mu1*mu2*mu2-2.0*mu2*mu12-mu1);
        Mell+=-9.0/28.0* Theta(iz, k2, 1)*Theta(iz, k1, 1)*(5.0*mu2*mu1*mu1-2.0*mu1*mu12-mu2);
    }

    return Mell*dtau_C_dlnz;
}

double Heater_mixing::Mhat_av(int iz, double k, double k1, int ell)
{
    update_redshift(z_arr[iz]);

    double Mell=0.0;
    double xi1 =k/k1;

    if(ell==0)
    {
        // quadrupole and dipole terms always
        Mell = 9.0/2.0*pow(Theta(iz, k1, 2), 2) + 3.0*pow(Theta(iz, k1, 1), 2);
        
        for(int l=3; l<=lmax; l++)
            Mell += (2.0*l+1)*pow(Theta(iz, k1, l), 2);
    }
    
    else if(ell==1)
    {
        double Theta0=Theta(iz, k1, 0);
        double Theta1=Theta(iz, k1, 1);
        double Theta2=Theta(iz, k1, 2);
        // quadrupole and dipole terms always
        Mell=xi1*(Theta0*Theta1/3.0 + 17.0/15.0*Theta1*Theta2 );
    }
    
    else if(ell==2)
    {
        double Theta0=Theta(iz, k1, 0);
        double Theta1=Theta(iz, k1, 1);
        double Theta2=Theta(iz, k1, 2);
        // only up to quadrupole terms
        Mell = 11.0/125.0 * Theta1*Theta1;
        Mell+=  9.0/100.0 * Theta0*Theta2;
        Mell+=  9.0/35.0  * Theta2*Theta2;
        Mell*=xi1*xi1;
    }

    return Mell*dtau_C_dlnz;
}

//==================================================================================================
// k2 integral
//==================================================================================================
double epsrel_g1=1.0e-4;
double epsrel_g2=1.0e-5;

struct k2_integral_info
{
    double k1;
    int ell, iz;
    Heater_mixing *H;
};

double dk2_integral(double k2, void *p)
{
    k2_integral_info *Info =(k2_integral_info *) p;

    double k1=Info->k1, k=Info->H->Get_k();
    double P=Info->H->P_S(k), P1=Info->H->P_S(k1), P2=Info->H->P_S(k2);

    double Pfac=1.0+P2/P+P2/P1;
    double M=Info->H->Mhat(Info->iz, k, k1, k2, Info->ell);

    // extra factor of 1/2 to have 12/5 fNL
    return k2/(4.0*k*k1) * Pfac * M;
}

double Heater_mixing::k2_integral_full(int iz, double k1, int ell)
{
    double kl=fabs(k-k1), ku=fabs(k+k1);
    double epsabs=1.0e-4, epsrel=epsrel_g1;

    k2_integral_info D={k1, ell, iz, this};

    return Integrate_using_Patterson_adaptive(kl, ku, epsrel, epsabs, dk2_integral, &D);
}

double Heater_mixing::k2_integral(int iz, double k1, int ell)
{
    double r=1.0e-50;

    //return Mhat_av(iz, k, k1, ell);
    
    // when the k-vector is a very small perturbation, integral analytic
    if(k/k1<1.0e-3) r=Mhat_av(iz, k, k1, ell);
    else r=k2_integral_full(iz, k1, ell);
        
    return r;
}

//==================================================================================================
// k1 integral
//==================================================================================================
struct k1_integral_info
{
    int ell, iz;
    Heater_mixing *H;
};

double dk1_integral(double k1, void *p)
{
    k1_integral_info *Info =(k1_integral_info *) p;

    double Mav=Info->H->k2_integral(Info->iz, k1, Info->ell);

    return Info->H->Delta_S(k1)/k1 * Mav;
}

double dk1_integral_log(double lk1, void *p)
{
    double k1=exp(lk1);
    return k1*dk1_integral(k1, p);
}

double Heater_mixing::k1_integral(int iz, int ell)
{
    update_redshift(z_arr[iz]);
    no_Chebyshev_alert();
    
    double kmin=1.0e-4, kmax=5.0*max(1.0, kD*const_Mpc);
    //double kmin=1.0e-4, kmax=1.0e+6;
    double kl=log(kmin), ku=log(kmax);
    double r=0.0, epsabs=1.0e-15, epsrel=epsrel_g2;
    int neval=0;

    k1_integral_info D={ell, iz, this};

    double ka=kl, kb, r1;
    int nkint=25*log10(kmax/kmin);
    vector<double> kTint;
    init_xarr(kmin, kmax, kTint, nkint, 1, 0);
    
    for(int j=0; j<nkint; j++)
    {
        kb=min(ku, log(kTint[j])); r1=0.0;
        Integrate_using_Chebyshev(ka, kb, 8, epsrel, epsabs, dk1_integral_log, &D, &neval, &r1);
        r+=r1; epsabs=max(epsabs, abs(r)*epsrel/1.0);
        ka=kb;
    }
    
    Chebyshev_alert();

    return r;
}

//==================================================================================================
//==================================================================================================
